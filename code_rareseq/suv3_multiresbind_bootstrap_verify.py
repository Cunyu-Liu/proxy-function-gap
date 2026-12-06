"""Independent gene-bootstrap reproduction for the SUV3 SUPV3L1 Multi-resBind arm.

Read-only on the saved per-fold prediction NPZs and the frozen 1000-draw receipt.
Re-implements the tie-last weighted AP/AUROC of ro60_gene_uncertainty in pure
numpy/float64 (no torch, no CUDA, no project imports), validates the point
estimates and the legacy 1000-draw per-combo intervals against
full_summary_supv3l1.tsv, then runs a 10,000-draw gene bootstrap (seed 20261204)
whose every draw carries both pair members and all four source-encoder
combinations, yielding per-combo AND joint 4-combo mean CIs for multi-head
AP/AUROC. Writes new suffixed receipts only; never rewrites any legacy file.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ENCODERS = ("rnafm", "rinalmo")
CELLS = ("HepG2", "K562")
SEED = 20261204
DRAWS = 10000


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def ranked(score, y):
    order = np.argsort(-score, kind="stable")
    values = score[order]
    # index of the last row of each descending tie group (tie-last)
    boundaries = np.flatnonzero(np.diff(values)) + 1
    last = np.concatenate([boundaries, [len(values)]]) - 1
    return order, last, y[order]


def weighted_metrics(w, ranking):
    order, last, y = ranking
    sorted_w = w[:, order]
    tp = np.cumsum(sorted_w * y, axis=1)[:, last]
    total = np.cumsum(sorted_w, axis=1)[:, last]
    fp = total - tp
    recall = tp / tp[:, -1:]
    fpr = fp / fp[:, -1:]
    drecall = np.diff(recall, axis=1, prepend=np.zeros_like(recall[:, :1]))
    ap = (drecall * tp / np.maximum(total, 1.0)).sum(1)
    rc = np.concatenate([np.zeros_like(recall[:, :1]), recall], axis=1)
    fc = np.concatenate([np.zeros_like(fpr[:, :1]), fpr], axis=1)
    auc = (np.diff(fc, axis=1) * (rc[:, 1:] + rc[:, :-1]) / 2.0).sum(1)
    return np.stack([ap, auc], axis=1)


class Combo:
    def __init__(self, source, enc, folder):
        self.source, self.enc = source, enc
        self.blocks = []
        genes_all = []
        for f in range(5):
            with np.load(folder / f"{enc}_{source}.f{f}.full.npz") as d:
                genes = d["genes"].astype(str)
                y = d["y"].astype(np.float64)
                multi, head = d["multi"], d["head"]
                np.testing.assert_array_equal(y, np.repeat([1.0, 0.0], len(genes)))
                assert multi.shape[0] == head.shape[0] == 3
                rankings = [(ranked(multi[s], y), ranked(head[s], y)) for s in range(3)]
                self.blocks.append((genes, rankings))
                genes_all.append(genes)
        self.gene_names = np.unique(np.concatenate(genes_all))
        self.n = len(self.gene_names)
        self.gidx = [np.tile(np.searchsorted(self.gene_names, g), 2) for g, _ in self.blocks]

    def effect(self, weights):
        out = np.zeros((len(weights), 2), dtype=np.float64)
        total = np.zeros(len(weights), dtype=np.float64)
        for gidx, (_, rankings) in zip(self.gidx, self.blocks):
            w = weights[:, gidx]
            mass = w.sum(1) / 2.0
            d = sum(weighted_metrics(w, a) - weighted_metrics(w, b) for a, b in rankings) / len(rankings)
            out += d * mass[:, None]
            total += mass
        return out / total[:, None]


def draw_batches(rng, n, total, batch):
    done = 0
    while done < total:
        size = min(batch, total - done)
        yield rng.multinomial(n, np.full(n, 1.0 / n), size=size).astype(np.float64)
        done += size


def ci(samples):
    # returns [metric][quantile]: [[ap_lo, ap_hi], [auroc_lo, auroc_hi]]
    return np.quantile(samples, [0.025, 0.975], axis=0).T


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dir", type=Path, required=True, help="artifacts/suv3/multiresbind mirror")
    p.add_argument("--batch", type=int, default=250)
    a = p.parse_args()
    folder = a.dir / "SUPV3L1"
    summary = pd.read_csv(a.dir / "full_summary_supv3l1.tsv", sep="\t").set_index(["source", "encoder"])

    combos = [Combo(f"SUPV3L1_{c}", e, folder) for c in CELLS for e in ENCODERS]
    assert len({c.n for c in combos}) == 1, "gene universe differs across combos"
    n = combos[0].n
    for c in combos:
        np.testing.assert_array_equal(c.gene_names, combos[0].gene_names)

    # 1) point estimates must equal the frozen receipt
    point = np.stack([c.effect(np.ones((1, n)))[0] for c in combos])
    ref = np.stack([[summary.loc[(c.source, c.enc), "delta_ap"],
                     summary.loc[(c.source, c.enc), "delta_auroc"]] for c in combos])
    np.testing.assert_allclose(point, ref, rtol=0, atol=1e-12)

    # 2) reproduce the legacy 1000-draw per-combo CI (script batching [16]*62+[8])
    rng = np.random.default_rng(SEED)
    legacy = [[] for _ in combos]
    for size in [16] * 62 + [8]:
        w = rng.multinomial(n, np.full(n, 1.0 / n), size=size).astype(np.float64)
        for i, c in enumerate(combos):
            legacy[i].append(c.effect(w))
    legacy_ci = np.stack([ci(np.concatenate(s)) for s in legacy])
    rec_ci = np.stack([[summary.loc[(c.source, c.enc), m + "_lo"],
                        summary.loc[(c.source, c.enc), m + "_hi"]]
                       for c in combos for m in ("delta_ap", "delta_auroc")]).reshape(len(combos), 2, 2)
    np.testing.assert_allclose(legacy_ci, rec_ci, rtol=0, atol=1e-9)

    # 3) 10,000-draw joint bootstrap: one gene resample per draw carries all 4 combos
    rng = np.random.default_rng(SEED)
    per = [[] for _ in combos]
    for w in draw_batches(rng, n, DRAWS, a.batch):
        eff = np.stack([c.effect(w) for c in combos])  # (4, B, 2)
        for i in range(len(combos)):
            per[i].append(eff[i])
    per = [np.concatenate(s) for s in per]  # each (DRAWS, 2)
    mean_draws = np.stack(per).mean(0)  # (DRAWS, 2) equal-weight 4-combo mean
    new_ci = np.stack([ci(s) for s in per])
    mean_ci = ci(mean_draws)
    mean_point = point.mean(0)
    np.testing.assert_allclose(mean_draws.mean(0), mean_point, rtol=0, atol=0.02)

    rows = []
    for i, c in enumerate(combos):
        rows.append(dict(
            source=c.source, encoder=c.enc, genes=n,
            pairs=int(summary.loc[(c.source, c.enc), "pairs"]),
            delta_ap=point[i, 0], ap_lo=new_ci[i, 0, 0], ap_hi=new_ci[i, 0, 1],
            delta_auroc=point[i, 1], auroc_lo=new_ci[i, 1, 0], auroc_hi=new_ci[i, 1, 1],
            ap_excludes_zero=bool(new_ci[i, 0, 0] > 0 or new_ci[i, 0, 1] < 0),
            legacy_ap_lo=rec_ci[i, 0, 0], legacy_ap_hi=rec_ci[i, 0, 1],
        ))
    rows.append(dict(
        source="MEAN_4combo", encoder="all", genes=n, pairs=447,
        delta_ap=mean_point[0], ap_lo=mean_ci[0, 0], ap_hi=mean_ci[0, 1],
        delta_auroc=mean_point[1], auroc_lo=mean_ci[1, 0], auroc_hi=mean_ci[1, 1],
        ap_excludes_zero=bool(mean_ci[0, 0] > 0 or mean_ci[0, 1] < 0),
        legacy_ap_lo=None, legacy_ap_hi=None,
    ))
    frame = pd.DataFrame(rows)
    frame.to_csv(a.dir / "gene_bootstrap_10k_supv3l1.tsv", sep="\t", index=False)

    inputs = {f"SUPV3L1/{e}_SUPV3L1_{c}.f{f}.full.npz": sha256(folder / f"{e}_SUPV3L1_{c}.f{f}.full.npz")
              for c in CELLS for e in ENCODERS for f in range(5)}
    inputs["full_summary_supv3l1.tsv"] = sha256(a.dir / "full_summary_supv3l1.tsv")
    receipt = dict(
        status="passed",
        kind="independent_gene_bootstrap_reproduction",
        arm="SUV3 SUPV3L1 Multi-resBind optional (G6); descriptive only",
        method="pure numpy float64 tie-last weighted AP/AUROC; gene resample carries both members + all 4 combos",
        seed=SEED, draws=DRAWS, genes=n,
        point_estimate_matches_receipt_atol=1e-12,
        legacy_1000draw_ci_reproduced_atol=1e-9,
        legacy_draw_mechanism="multinomial(n,1/n), batches [16]*62+[8] (matches e5_multiresbind_external.py)",
        new_draw_mechanism="multinomial(n,1/n), seed 20261204, 10000 draws, common across combos",
        mean_aggregation="equal-weight 4 combos (each pair-weighted across folds via gene mass)",
        per_combo=rows[:-1], mean_4combo=rows[-1],
        inputs_sha256=inputs,
        code_sha256=sha256(__file__),
        note="new suffixed receipts only; no legacy/main-result file rewritten",
    )
    (a.dir / "gene_bootstrap_10k_supv3l1.json").write_text(json.dumps(receipt, indent=2) + "\n")
    pd.set_option("display.width", 220)
    print(frame.to_string(index=False, float_format=lambda x: f"{x:.6f}"), flush=True)
    print("legacy 1000-draw CI reproduced:", np.allclose(legacy_ci, rec_ci, rtol=0, atol=1e-9), flush=True)


if __name__ == "__main__":
    main()
