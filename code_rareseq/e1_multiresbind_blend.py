"""Calibrate a fixed Multi-resBind/head rank average on source validation and test its transfer."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr

from e1_frozen_baselines import require_cuda
from e1_long_context_overlap import nearest_training_center
from e1_multiresbind import ResidualBind, independent_forward
from e1_multiresbind_data import TileMap
from e1_multiresbind_evaluate import METRICS, checked_metrics
from e1_multiresbind_specificity import predict
from e1_pysster_complementarity import percentiles
from e1_pysster_verify import interval
from e5_multiresbind_external import bootstrap
from e5_multiresbind_external_data import ASSAYS


def sequence_bytes(raw):
    return np.ascontiguousarray(raw[:, :, 0]).view("V150").ravel()


def validation_panel(folder, mapper, tiles, training, train_sequences, sequence):
    with np.load(folder / "retrieval.npz") as ref:
        ids, y = ref["val_id"], ref["val_y"]
    cols = pd.Series(ids).str.split("|", regex=False, expand=True)
    points = pd.DataFrame(dict(chrom=cols[1], center=cols[2].astype(int), strand=cols[3]))
    keys = mapper.keys(points)
    idx = pd.Index(tiles.tile_key).get_indexer(keys)
    if (idx[keys >= 0] < 0).any():
        raise ValueError("A complete source validation tile is missing from the input archive")
    rows = np.flatnonzero((idx >= 0) & tiles.valid.to_numpy()[idx])
    test = tiles.iloc[idx[rows]]
    distance = nearest_training_center(test, training)
    seen = np.isin(sequence[idx[rows]], train_sequences)
    keep = (distance >= 150) & ~seen
    return dict(
        ids=ids,
        y=y,
        rows=rows[keep],
        tile=idx[rows[keep]],
        total=len(y),
        invalid=len(y) - len(rows),
        physical=int((distance < 150).sum()),
        exact=int(seen.sum()),
    )


def separate_calibration(tiles, sequence, target, target_sequence):
    if (nearest_training_center(target, tiles) < 150).any() or np.isin(target_sequence, sequence).any():
        raise ValueError("Target and source percentile reference overlap at 150 nt")


def blended(mref, href, m, h, device):
    qq = []
    for reference, query in ((mref, m), (href, h)):
        p = percentiles(reference, query, device)
        probe = np.linspace(0, len(query) - 1, 12, dtype=int)
        independent = [
            ((reference < x).sum() + (reference <= x).sum()) / (2 * len(reference)) for x in query[probe]
        ]
        np.testing.assert_allclose(
            p[probe].cpu().numpy(), independent, atol=np.finfo(np.float64).eps, rtol=0
        )
        qq.append(p)
    return ((qq[0] + qq[1]) / 2).cpu().numpy()


def compare(y, multi, head, calibration, device, reference, external):
    mval, hval, winner = calibration
    mix = blended(mval, hval, multi, head, device)
    scores = dict(multi=multi, head=head, blend=mix)
    metrics = {tag: checked_metrics(y, pred, device) for tag, pred in scores.items()}
    for tag in ("multi", "head"):
        prefix = "baseline" if tag == "head" and not external else tag
        names = ("ap", "auroc") if external else METRICS
        for name in names:
            np.testing.assert_allclose(
                metrics[tag][METRICS.index(name)], reference[prefix + "_" + name], atol=1e-12, rtol=0
            )
    metrics["selected"] = metrics[winner]
    for tag in ("multi", "head", "selected"):
        metrics["gain_" + tag] = metrics["blend"] - metrics[tag]
    fields = {
        tag + "_" + name: value for tag, values in metrics.items() for name, value in zip(METRICS, values)
    }
    return fields, mix


def run(args):
    work = args.root / "e1_multiresbind_cross_cell_20261204"
    strict = args.root / "e1_tail_cross_cell_strict_20261204"
    external = args.root / "e5/external_multiresbind_20261204"
    out = work / "blend"
    out.mkdir(exist_ok=True)
    pilot = args.phase == "pilot"
    stage = "pilot" if pilot else "full"
    for path in (work, external):
        if json.loads((path / f"{stage}.json").read_text())["status"] != "passed":
            raise ValueError(f"Unaccepted base scores in {path}")
    device, hardware = require_cuda()
    code = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    cfg = json.loads((strict / "rnafm_full_config.json").read_text())
    mapper = TileMap(Path(cfg["windows_dir"]).parent / "splits/region_fold_map.id90.tsv")
    names = (work / "rbps.txt").read_text().split()
    sources = sorted(pd.read_csv(work / "target_coverage.tsv", sep="\t").source.unique())
    tiles = pd.read_csv(work / "tiles.tsv.gz", sep="\t").rename(columns={"tile_start": "center"})
    raw = np.load(work / "inputs.npy")
    sequence = sequence_bytes(raw)
    data = torch.as_tensor(raw, device=device)
    eref = pd.read_csv(external / f"{stage}_tasks.tsv", sep="\t").set_index(
        ["source", "fold", "seed", "encoder"]
    )
    ref = pd.read_csv(work / f"{stage}_tasks.tsv", sep="\t").set_index(
        ["source", "fold", "seed", "baseline"]
    )
    external_data = {}
    for rbp in ASSAYS:
        base = external / rbp
        external_data[rbp] = (
            pd.read_csv(base / "pairs.tsv.gz", sep="\t").query("retained"),
            pd.read_csv(base / "tiles.tsv.gz", sep="\t", usecols=["chrom", "strand", "center"]),
            sequence_bytes(np.load(base / "inputs.npy", mmap_mode="r")),
        )
    seeds = [0] if pilot else range(3)
    folds = [0] if pilot else range(1, 5)
    source_stats, internal_rows, external_rows = [], [], []
    for cell in ("HepG2", "K562"):
        for f in folds:
            with np.load(work / f"{cell}.f{f}.splits.npz") as sp:
                train = sp["train"]
            train_seq = np.unique(sequence[train])
            models = {}
            for seed in seeds:
                folder = work / "models" / f"{cell}.f{f}.s{seed}"
                model = ResidualBind(len(names)).to(device)
                model.load_state_dict(
                    torch.load(folder / "best.pt", map_location=device, weights_only=True)
                )
                models[seed] = model.eval()
            for source in (s for s in sources if s.endswith("_" + cell)):
                rbp = source.rsplit("_", 1)[0]
                source_dir = f"{source}.f{f}"
                val = validation_panel(
                    strict / "rnafm" / source_dir, mapper, tiles, tiles.iloc[train], train_seq, sequence
                )
                rows = val["rows"]
                idx, inv = np.unique(val["tile"], return_inverse=True)
                np.testing.assert_array_equal(tiles.fold.to_numpy()[idx], (f + 1) % 5)
                val_y = val["y"][rows]
                if np.unique(val_y).size != 2:
                    raise ValueError(f"Empty source validation class in {source_dir}")
                mvals = {
                    s: predict(m, data, torch.as_tensor(idx, device=device), code)[:, names.index(rbp)]
                    .cpu()
                    .numpy()[inv]
                    for s, m in models.items()
                }
                probe = np.linspace(0, len(rows) - 1, 3, dtype=int)
                for seed, model in models.items():
                    raw_logits = independent_forward(model, raw[val["tile"][probe]])[:, names.index(rbp)]
                    np.testing.assert_allclose(
                        torch.from_numpy(raw_logits).sigmoid().numpy(),
                        torch.from_numpy(mvals[seed][probe]).double().sigmoid().numpy(),
                        atol=3e-4,
                        rtol=0,
                    )
                with np.load(work / f"{source_dir}.target.npz") as tt:
                    test = {k: tt[k] for k in ("ids", "y", "rows", "indices")}
                target_idx = np.unique(test["indices"])
                separate_calibration(
                    tiles.iloc[idx], sequence[idx], tiles.iloc[target_idx], sequence[target_idx]
                )
                if rbp in ASSAYS:
                    pairs, etiles, eseq = external_data[rbp]
                    ep = pairs[pairs.fold == f]
                    ei = np.unique(np.r_[ep.pos_tile, ep.neg_tile])
                    separate_calibration(tiles.iloc[idx], sequence[idx], etiles.iloc[ei], eseq[ei])
                for enc in ("rnafm", "rinalmo"):
                    src = strict / enc / source_dir
                    with np.load(src / "retrieval.npz") as saved:
                        for k in ("id", "y"):
                            np.testing.assert_array_equal(
                                saved["val_" + k], val["ids" if k == "id" else "y"]
                            )
                            np.testing.assert_array_equal(
                                saved["test_" + k][test["rows"]], test["ids" if k == "id" else "y"]
                            )
                    if rbp in ASSAYS:
                        with np.load(external / rbp / f"{enc}_{source_dir}.{stage}.npz") as scores:
                            np.testing.assert_array_equal(scores["pair_id"], ep.pair_id)
                            np.testing.assert_array_equal(scores["genes"], ep.gene)
                            ey, em, eh = scores["y"], scores["multi"], scores["head"]
                            np.testing.assert_array_equal(ey, np.repeat([1, 0], len(ep)))
                    for seed in seeds:
                        with np.load(src / f"s{seed}.npz") as head:
                            hval, htest = head["val"][rows], head["test"][test["rows"]]
                        mval = mvals[seed]
                        map50, hap50 = [checked_metrics(val_y, p, device)[1] for p in (mval, hval)]
                        winner = "multi" if map50 >= hap50 else "head"
                        cal = mval, hval, winner
                        info = dict(source=source, rbp=rbp, encoder=enc, fold=f, seed=seed, winner=winner)
                        source_stats.append(
                            dict(
                                **info,
                                source_rows=val["total"],
                                retained=len(rows),
                                positive=int(val_y.sum()),
                                unique_tiles=len(idx),
                                invalid=val["invalid"],
                                physical=val["physical"],
                                exact=val["exact"],
                                val_multi_ap50=map50,
                                val_head_ap50=hap50,
                                spearman=spearmanr(hval, mval).statistic,
                            )
                        )
                        pred_dir = out / "predictions" / f"{enc}_{source_dir}.s{seed}"
                        pred_dir.mkdir(exist_ok=True, parents=True)
                        np.savez_compressed(
                            pred_dir / "validation.npz",
                            ids=val["ids"][rows],
                            rows=rows,
                            tile=val["tile"],
                            y=val_y,
                            multi=mval,
                            head=hval,
                        )
                        modeldir = work / "models" / f"{cell}.f{f}.s{seed}"
                        with np.load(modeldir / f"{source}.target.npz") as saved:
                            for k, v in (("ids", "ids"), ("tile", "indices"), ("labels", "y")):
                                np.testing.assert_array_equal(saved[k], test[v])
                            mt = saved["logits"]
                        measures, mix = compare(
                            test["y"],
                            mt,
                            htest,
                            cal,
                            device,
                            ref.loc[source, f, seed, "head_" + enc],
                            False,
                        )
                        internal_rows.append(dict(**info, n=len(mix), **measures))
                        np.savez_compressed(
                            pred_dir / "internal.npz", ids=test["ids"], y=test["y"], blend=mix
                        )
                        if rbp in ASSAYS:
                            measures, mix = compare(
                                ey, em[seed], eh[seed], cal, device, eref.loc[source, f, seed, enc], True
                            )
                            external_rows.append(
                                dict(**info, assay=ASSAYS[rbp][1], pairs=len(ep), **measures)
                            )
                            np.savez_compressed(
                                pred_dir / "external.npz", pair_id=ep.pair_id, y=ey, blend=mix
                            )
    if len(internal_rows) != 36 * len(folds) * len(seeds) or len(external_rows) != 8 * len(folds) * len(
        seeds
    ):
        raise ValueError("Incomplete cross-cell or external comparison")
    summary_internal(pd.DataFrame(internal_rows), out, args.phase)
    summary_external(pd.DataFrame(external_rows), external, out, args.phase, stage, device)
    pd.DataFrame(source_stats).to_csv(out / f"{args.phase}_calibration.tsv", sep="\t", index=False)
    receipt = dict(
        status="passed",
        internal=len(internal_rows),
        external=len(external_rows),
        gene_bootstraps=1000,
        cuda=hardware,
    )
    (out / f"{args.phase}.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(receipt, flush=True)


def summary_internal(frame, out, phase):
    frame.to_csv(out / f"{phase}_internal_tasks.tsv", sep="\t", index=False)
    cols = [c for c in frame if c.endswith(tuple("_" + m for m in METRICS))]
    proteins = frame.groupby(["encoder", "rbp"])[cols].mean().reset_index()
    proteins.to_csv(out / f"{phase}_per_rbp.tsv", sep="\t", index=False)
    summary = []
    for enc, g in proteins.groupby("encoder"):
        rec = dict(encoder=enc, proteins=len(g), **g[cols].mean().to_dict())
        for c in (name for name in cols if name.startswith("gain_")):
            rec[c + "_lo"], rec[c + "_hi"] = interval(g[c].to_numpy())
            rec[c + "_wins"] = int((g[c] > 0).sum())
        summary.append(rec)
    pd.DataFrame(summary).to_csv(out / f"{phase}_internal_summary.tsv", sep="\t", index=False)


def summary_external(frame, external, out, phase, stage, device):
    frame.to_csv(out / f"{phase}_external_tasks.tsv", sep="\t", index=False)
    summary = []
    cols = [c for c in frame if c.endswith(("_ap", "_auroc"))]
    for (enc, source, assay), g in frame.groupby(["encoder", "source", "assay"]):
        rbp = source.rsplit("_", 1)[0]
        blocks = []
        for f, part in g.groupby("fold"):
            base = f"{enc}_{source}.f{f}"
            with np.load(external / rbp / f"{base}.{stage}.npz") as saved:
                block = dict(gene=saved["genes"], y=saved["y"], multi=[], head=[], selected=[], blend=[])
                for row in part.sort_values("seed").itertuples():
                    m, h = saved["multi"][row.seed], saved["head"][row.seed]
                    block["multi"].append(m)
                    block["head"].append(h)
                    block["selected"].append(m if row.winner == "multi" else h)
                    with np.load(out / "predictions" / f"{base}.s{row.seed}" / "external.npz") as mix:
                        np.testing.assert_array_equal(mix["pair_id"], saved["pair_id"])
                        block["blend"].append(mix["blend"])
            blocks.append(block)
        rec = dict(
            assay=assay,
            source=source,
            encoder=enc,
            pairs=sum(len(b["gene"]) for b in blocks),
            genes=len(np.unique(np.concatenate([b["gene"] for b in blocks]))),
        )
        rec.update(dict(zip(cols, np.average(g[cols], weights=g.pairs, axis=0))))
        for tag in ("multi", "head", "selected"):
            records = [dict(gene=b["gene"], y=b["y"], multi=b["blend"], heads=b[tag]) for b in blocks]
            observed, ci = bootstrap(records, device)
            for i, m in enumerate(("ap", "auroc")):
                c = "gain_" + tag + "_" + m
                np.testing.assert_allclose(observed[i], rec[c], rtol=0, atol=1e-12)
                rec[c + "_lo"], rec[c + "_hi"] = ci[:, i]
        summary.append(rec)
    pd.DataFrame(summary).to_csv(out / f"{phase}_external_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--phase", choices=("pilot", "confirmation"), required=True)
    run(p.parse_args())
