#!/usr/bin/env python3
"""Compare frozen and composition-residualized embeddings on held-out P0 windows.
Projection, scaling and binary logistic fitting use training data and CUDA.
The sampling unit is a stranded genomic window within an experiment.
"""
import argparse
import json
import os
from itertools import product

import numpy as np
import pandas as pd
import torch
from torch.nn import functional as F
from sklearn.metrics import average_precision_score, roc_auc_score

from p0_proxy_probe import load_emb, u_frac, gc_frac

BASES = "ACGU"
KMERS = ["".join(p) for p in product(BASES, repeat=3)]
KMER_IDX = {k: i for i, k in enumerate(KMERS)}


def composition_features(seq):
    seq = seq.upper().replace("T", "U")
    n = max(len(seq), 1)
    vec = np.zeros(2 + len(KMERS), dtype=np.float32)
    vec[0] = u_frac(seq)
    vec[1] = gc_frac(seq)
    for i in range(len(seq) - 2):
        k = seq[i:i + 3]
        j = KMER_IDX.get(k)
        if j is not None:
            vec[2 + j] += 1.0
    vec[2:] /= max(len(seq) - 2, 1)
    return vec


def train_mask(frame, seed):
    loci = pd.MultiIndex.from_frame(frame[["chrom", "start", "end", "strand"]])
    group, unique = pd.factorize(loci, sort=True)
    slots = np.random.default_rng(seed).permutation(len(unique))
    train = np.zeros(len(unique), dtype=bool)
    train[slots[:int(0.8 * len(unique))]] = True
    return train[group]


def cuda_matrix(array):
    return torch.as_tensor(array, device="cuda", dtype=torch.float64)


def projection(features, embedding, indices):
    # A 3-mer spectrum can have linearly dependent columns.
    c = cuda_matrix(features[indices])
    inverse = torch.linalg.pinv(c, rtol=1e-7)
    beta = c.new_zeros((c.shape[1], embedding.shape[1]))
    for first in range(0, len(indices), 512):
        sl = slice(first, first + 512)
        beta.addmm_(inverse[:, sl], cuda_matrix(embedding[indices[sl]]))
    return beta


def binding_scores(train, labels, test):
    # Same binary L2 objective as liblinear C=1, including its synthetic intercept.
    x = cuda_matrix(train)
    y = cuda_matrix(labels)
    mean = x.mean(dim=0)
    x.sub_(mean)
    sum_squares = torch.zeros_like(mean)
    for block in x.split(512):
        sum_squares.add_(block.square().sum(dim=0))
    scale = (sum_squares / len(y)).sqrt()
    scale[scale == 0] = 1
    x.div_(scale)
    weights = x.new_zeros(x.shape[1] + 1, requires_grad=True)
    solver = torch.optim.LBFGS([weights], lr=1, max_iter=100, line_search_fn="strong_wolfe",
                               tolerance_grad=1e-6, tolerance_change=1e-13)

    def closure():
        solver.zero_grad()
        logits = x @ weights[:-1] + weights[-1]
        loss = F.binary_cross_entropy_with_logits(logits, y) + weights.square().sum() / (2 * len(y))
        loss.backward()
        return loss

    previous = float("inf")
    while True:
        solver.step(closure)
        loss = closure().item()
        gradient = weights.grad.abs().max().item()
        if gradient <= 1e-5:
            break
        if not np.isfinite(loss) or previous - loss <= 1e-13:
            raise RuntimeError(f"CUDA logistic solver stalled: loss={loss} gradient={gradient}")
        previous = loss
    with torch.no_grad():
        scores = []
        for first in range(0, len(test), 512):
            block = cuda_matrix(test[first:first + 512]).sub_(mean).div_(scale)
            scores.append((block @ weights[:-1] + weights[-1]).cpu().numpy())
    return np.concatenate(scores), gradient


def experiment(emb, win, neg, seed, out, name):
    win = win.assign(track="pos")
    frame = pd.concat([win, neg[neg.track.isin(["neg1c", "neg2"])]], ignore_index=True)
    train = train_mask(frame, seed)
    positive = frame.track.eq("pos").to_numpy()
    features = np.stack([composition_features(s) for s in frame.seq])
    vectors = []
    for kind, part in (("pos", frame[positive]), ("neg", frame[~positive])):
        arr, lookup = emb[kind]
        vectors.append(arr[[lookup[w] for w in part.window_id]])
    x = np.concatenate(vectors).astype(np.float32, copy=False)
    beta = projection(features, x, np.flatnonzero(train & positive))
    # Apply the fixed projection in chunks to keep both encoder jobs within GPU memory.
    residual = np.empty_like(x)
    for i in range(0, len(x), 2048):
        sl = slice(i, i + 2048)
        residual[sl] = (cuda_matrix(x[sl]) - cuda_matrix(features[sl]) @ beta).cpu().numpy()
    record = {}
    for track in ("neg1c", "neg2"):
        eligible = positive | frame.track.eq(track).to_numpy()
        tr = np.flatnonzero(train & eligible)
        if len(tr) > 20000:
            tr = np.random.default_rng(seed).choice(tr, 20000, replace=False)
        te = np.flatnonzero(~train & eligible)
        saved = dict(train_ids=frame.window_id.iloc[tr].to_numpy(dtype=str),
                     test_ids=frame.window_id.iloc[te].to_numpy(dtype=str), label=positive[te])
        for tag, arr in (("orig", x), ("resid", residual)):
            scores, gradient = binding_scores(arr[tr], positive[tr], arr[te])
            record[f"{tag}_{track}"] = roc_auc_score(positive[te], scores)
            record[f"{tag}_{track}_auprc"] = average_precision_score(positive[te], scores)
            record[f"{tag}_{track}_grad"] = gradient
            saved[tag] = scores
        np.savez_compressed(os.path.join(out, f"{name}.{track}.npz"), **saved)
        record[f"n_train_{track}"] = len(tr)
        record[f"n_test_{track}"] = len(te)
    return record


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--emb-dir", default="/root/rareseq/data/e0/emb")
    ap.add_argument("--windows-dir", default="/root/rareseq/data/e0/windows")
    ap.add_argument("--neg-dir", default="/root/rareseq/data/e0/neg")
    ap.add_argument("--positives-audit", default="/root/rareseq/data/e0/positives_audit.tsv")
    ap.add_argument("--exps-file", default="/root/rareseq/data/e0/main_exps.txt")
    ap.add_argument("--model", default="rnafm")
    ap.add_argument("--out", required=True)
    ap.add_argument("--rbps", default="")
    ap.add_argument("--n-per-tier", type=int, default=6)
    ap.add_argument("--seed", type=int, default=20261129)
    ap.add_argument("--resume-log", action="append", default=[],
                    help="Earlier stdout log for this same model, split, and output directory")
    args = ap.parse_args()
    if not torch.cuda.is_available():
        raise RuntimeError("P0 residualization requires CUDA")
    print("CUDA", torch.cuda.get_device_name(), torch.__version__, flush=True)
    os.makedirs(args.out, exist_ok=True)

    audit = pd.read_csv(args.positives_audit, sep="\t")
    per_rbp = audit.groupby("rbp")["n_sites"].sum()
    q1, q2 = per_rbp.quantile([1 / 3, 2 / 3])
    tiers = {r: "tail" if v <= q1 else ("head" if v > q2 else "mid") for r, v in per_rbp.items()}
    freq = per_rbp.to_dict()
    exps = [l.strip() for l in open(args.exps_file) if l.strip()]
    rbp_of = lambda e: e.rsplit("_", 1)[0]
    by_rbp = {}
    for e in exps:
        by_rbp.setdefault(rbp_of(e), []).append(e)
    rbps = sorted(by_rbp, key=lambda r: freq.get(r, 0))
    if args.rbps:
        sel_rbps = [r.strip() for r in args.rbps.split(",") if r.strip()]
    else:
        tail = [r for r in rbps if tiers.get(r) == "tail"][: args.n_per_tier]
        head = [r for r in rbps if tiers.get(r) == "head"][-args.n_per_tier:]
        sel_rbps = tail + head
    sel_exps = []
    for r in sel_rbps:
        cands = by_rbp[r]
        k562 = [e for e in cands if e.endswith("K562")]
        sel_exps.append((k562 or cands)[0])
    print("SELECTED", sel_exps, flush=True)

    completed = {}
    for log in args.resume_log:
        with open(log) as handle:
            for line in handle:
                if line.startswith('{"experiment":'):
                    rec = json.loads(line)
                    completed[rec["experiment"]] = rec
    rows = []
    for e in sel_exps:
        if e in completed:
            rec = completed[e]
            files = [os.path.join(args.out, f"{e}.{track}.npz") for track in ("neg1c", "neg2")]
            if all(os.path.isfile(f) for f in files):
                rows.append(rec)
                print("RESUMED", e, flush=True)
                continue
        emb = load_emb(args.emb_dir, e, args.model)
        columns = ["window_id", "chrom", "start", "end", "strand", "seq"]
        win = pd.read_csv(os.path.join(args.windows_dir, f"{e}.windows.tsv"), sep="\t", usecols=columns)
        neg = pd.read_csv(os.path.join(args.neg_dir, f"{e}.negatives.tsv"), sep="\t", usecols=columns + ["track"])
        rec = {"experiment": e, "rbp": rbp_of(e), "tier": tiers[rbp_of(e)]}
        rec.update(experiment(emb, win, neg, args.seed, args.out, e))
        orig = rec["orig_neg1c"] - 0.5
        rec["comp_frac_neg1c"] = (rec["orig_neg1c"] - rec["resid_neg1c"]) / orig if orig > 0 else np.nan
        rows.append(rec)
        print(json.dumps(rec), flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.out, "residual_probe.tsv"), sep="\t", index=False)
    summary = {
        "model": args.model, "n_exps": len(df), "n_defined_fraction": int(df.comp_frac_neg1c.count()),
        "protocol": "p0_residual_v2_window_holdout", "seed": args.seed, "device": torch.cuda.get_device_name(),
        "torch": str(torch.__version__), "inputs": vars(args),
        "orig_neg1c_mean": float(df.orig_neg1c.mean()), "resid_neg1c_mean": float(df.resid_neg1c.mean()),
        "orig_neg2_mean": float(df.orig_neg2.mean()), "resid_neg2_mean": float(df.resid_neg2.mean()),
        "comp_frac_neg1c_mean": float(df.comp_frac_neg1c.mean()),
        "by_tier": {t: {"orig_neg1c": float(g.orig_neg1c.mean()), "resid_neg1c": float(g.resid_neg1c.mean()),
                        "comp_frac": float(g.comp_frac_neg1c.mean())} for t, g in df.groupby("tier")},
    }
    json.dump(summary, open(os.path.join(args.out, "residual_summary.json"), "w"), indent=2)
    print("SUMMARY", json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
