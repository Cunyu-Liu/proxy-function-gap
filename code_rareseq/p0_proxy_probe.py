#!/usr/bin/env python3
"""P0 proxy->function probe experiment (pre-registration P0_代理功能探针预注册_2026-11-29.md).

Cheap mechanism test on cached frozen embeddings; no encoder training.
Probes: composition (U-fraction regression), RBP identity, binding (pos vs neg1c/neg2),
cross-RBP transfer matrix + permutation control. Linear (sklearn), fixed seed.
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.multiclass import OneVsRestClassifier
from sklearn.metrics import roc_auc_score, r2_score
from sklearn.preprocessing import StandardScaler




def fit_logistic(X, y, seed=0, cap=20000):
    rng = np.random.default_rng(seed)
    if len(X) > cap:
        idx = rng.choice(len(X), cap, replace=False)
        X, y = X[idx], y[idx]
    sc = StandardScaler().fit(X)
    Xs = sc.transform(X)
    if len(np.unique(y)) > 2:
        clf = OneVsRestClassifier(LogisticRegression(max_iter=300, C=1.0, solver="liblinear"), n_jobs=4)
    else:
        clf = LogisticRegression(max_iter=300, C=1.0, solver="liblinear")
    clf.fit(Xs, y)
    return sc, clf


def load_emb(emb_dir, name, model):
    out = {}
    for kind in ("pos", "neg"):
        stem = os.path.join(emb_dir, f"{name}.{kind}.{model}")
        arr = np.load(stem + ".npy", mmap_mode="r")
        ids = [l.strip() for l in open(stem + ".ids")]
        out[kind] = (arr, {w: i for i, w in enumerate(ids)})
    return out


def u_frac(seq):
    seq = seq.upper()
    return seq.count("U") / max(len(seq), 1)


def gc_frac(seq):
    seq = seq.upper()
    return (seq.count("G") + seq.count("C")) / max(len(seq), 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--emb-dir", default="/root/rareseq/data/e0/emb")
    ap.add_argument("--windows-dir", default="/root/rareseq/data/e0/windows")
    ap.add_argument("--neg-dir", default="/root/rareseq/data/e0/neg")
    ap.add_argument("--positives-audit", default="/root/rareseq/data/e0/positives_audit.tsv")
    ap.add_argument("--exps-file", default="/root/rareseq/data/e0/main_exps.txt")
    ap.add_argument("--model", default="rnafm")
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-per-tier", type=int, default=6)
    ap.add_argument("--rbps", default="", help="comma-separated RBP names; overrides head/tail selection (e.g. E5 holdout set for P0-4)")
    ap.add_argument("--seed", type=int, default=20261129)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    audit = pd.read_csv(args.positives_audit, sep="\t")
    per_rbp = audit.groupby("rbp")["n_sites"].sum()
    q1, q2 = per_rbp.quantile([1 / 3, 2 / 3])
    tiers = {r: "tail" if v <= q1 else ("head" if v > q2 else "mid") for r, v in per_rbp.items()}
    freq = per_rbp.to_dict()
    exps = [l.strip() for l in open(args.exps_file) if l.strip()]
    rbp_of = lambda e: e.rsplit("_", 1)[0]
    # select experiments: spread head/tail by frequency, prefer K562
    by_rbp = {}
    for e in exps:
        by_rbp.setdefault(rbp_of(e), []).append(e)
    rbps = sorted(by_rbp, key=lambda r: freq.get(r, 0))
    if args.rbps:
        want = [r.strip() for r in args.rbps.split(",") if r.strip()]
        missing = [r for r in want if r not in by_rbp]
        if missing:
            raise ValueError(f"RBPs not in exps file: {missing}")
        sel_rbps = want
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

    # load embeddings + sequences + composition
    data = {}
    for e in sel_exps:
        emb = load_emb(args.emb_dir, e, args.model)
        win = pd.read_csv(os.path.join(args.windows_dir, f"{e}.windows.tsv"), sep="\t", usecols=["window_id", "seq"])
        neg = pd.read_csv(os.path.join(args.neg_dir, f"{e}.negatives.tsv"), sep="\t", usecols=["window_id", "seq", "track"])
        pos_ids = win.window_id.tolist()
        pos_idx = [emb["pos"][1][w] for w in pos_ids]
        Xpos = np.asarray(emb["pos"][0][pos_idx], dtype=np.float32)
        upos = np.array([u_frac(s) for s in win.seq])
        neg1c = neg[neg.track == "neg1c"]
        neg2 = neg[neg.track == "neg2"]
        n1_idx = [emb["neg"][1][w] for w in neg1c.window_id]
        n2_idx = [emb["neg"][1][w] for w in neg2.window_id]
        Xn1 = np.asarray(emb["neg"][0][n1_idx], dtype=np.float32)
        Xn2 = np.asarray(emb["neg"][0][n2_idx], dtype=np.float32)
        data[e] = dict(rbp=rbp_of(e), Xpos=Xpos, upos=upos, Xn1=Xn1, Xn2=Xn2,
                       un1=np.array([u_frac(s) for s in neg1c.seq]))

    def split(n):
        idx = rng.permutation(n)
        k = int(0.8 * n)
        return idx[:k], idx[k:]

    report = {"selected": sel_exps, "composition": {}, "rbp_identity": {}, "binding": {}, "predictions": {}}

    # 1. composition probe: embedding -> U-fraction (pooled positives)
    Xc = np.concatenate([data[e]["Xpos"] for e in sel_exps])
    yc = np.concatenate([data[e]["upos"] for e in sel_exps])
    tr, te = split(len(Xc))
    sc = StandardScaler().fit(Xc[tr])
    ridge = Ridge(alpha=1.0).fit(sc.transform(Xc[tr]), yc[tr])
    r2 = r2_score(yc[te], ridge.predict(sc.transform(Xc[te])))
    report["composition"]["u_fraction_r2"] = float(r2)

    # 2. RBP identity probe (positives, multi-class) + permutation control
    Xi = np.concatenate([data[e]["Xpos"] for e in sel_exps])
    yi = np.concatenate([np.full(len(data[e]["Xpos"]), i) for i, e in enumerate(sel_exps)])
    tr, te = split(len(Xi))
    sci, clf = fit_logistic(Xi[tr], yi[tr], seed=args.seed)
    acc = float(clf.score(sci.transform(Xi[te]), yi[te]))
    proba = clf.predict_proba(sci.transform(Xi[te]))
    auroc = float(roc_auc_score(yi[te], proba, multi_class="ovo", average="macro"))
    yperm = rng.permutation(yi)
    scp, clfp = fit_logistic(Xi[tr], yperm[tr], seed=args.seed + 1)
    acc_perm = float(clfp.score(scp.transform(Xi[te]), yperm[te]))
    report["rbp_identity"] = {"accuracy": acc, "macro_auroc": auroc, "permutation_accuracy": acc_perm,
                              "chance": 1.0 / len(sel_exps)}

    # 3. binding probes per experiment (pos vs neg1c / neg2)
    for e in sel_exps:
        d = data[e]
        for track, Xn in [("neg1c", d["Xn1"]), ("neg2", d["Xn2"])]:
            X = np.concatenate([d["Xpos"], Xn])
            y = np.concatenate([np.ones(len(d["Xpos"])), np.zeros(len(Xn))])
            tr, te = split(len(X))
            sc, clf = fit_logistic(X[tr], y[tr], seed=args.seed)
            au = float(roc_auc_score(y[te], clf.predict_proba(sc.transform(X[te]))[:, 1]))
            report["binding"].setdefault(e, {})[track] = au

    # 4. cross-RBP transfer matrix (train pos vs neg1c on A, test on B)
    models = {}
    for e in sel_exps:
        d = data[e]
        X = np.concatenate([d["Xpos"], d["Xn1"]])
        y = np.concatenate([np.ones(len(d["Xpos"])), np.zeros(len(d["Xn1"]))])
        sc, clf = fit_logistic(X, y, seed=args.seed)
        models[e] = (sc, clf)
    transfer = np.zeros((len(sel_exps), len(sel_exps)))
    for i, a in enumerate(sel_exps):
        sc, clf = models[a]
        for j, b in enumerate(sel_exps):
            d = data[b]
            X = np.concatenate([d["Xpos"], d["Xn1"]])
            y = np.concatenate([np.ones(len(d["Xpos"])), np.zeros(len(d["Xn1"]))])
            transfer[i, j] = roc_auc_score(y, clf.predict_proba(sc.transform(X))[:, 1])
    report["transfer_matrix"] = {"exps": sel_exps, "auroc": transfer.tolist()}
    off = transfer[~np.eye(len(sel_exps), dtype=bool)]
    report["transfer_offdiag_mean"] = float(off.mean())
    report["transfer_diag_mean"] = float(np.diag(transfer).mean())

    # predictions
    neg1c_mean = np.mean([report["binding"][e]["neg1c"] for e in sel_exps])
    neg2_mean = np.mean([report["binding"][e]["neg2"] for e in sel_exps])
    report["predictions"] = {
        "P0_1_composition_r2_gt_0.5": bool(r2 > 0.5),
        "P0_1_identity_above_chance": bool(acc > 1.0 / len(sel_exps) + 0.05),
        "P0_1_permutation_collapses": bool(acc_perm < acc - 0.1),
        "P0_3_neg2_lower_than_neg1c": bool(neg2_mean < neg1c_mean),
        "binding_neg1c_mean": float(neg1c_mean), "binding_neg2_mean": float(neg2_mean),
        "transfer_offdiag_lt_diag": bool(off.mean() < np.diag(transfer).mean()),
    }
    with open(os.path.join(args.out, "p0_report.json"), "w") as h:
        json.dump(report, h, indent=2)
    print("P0_DONE", json.dumps(report["predictions"], indent=2), flush=True)


if __name__ == "__main__":
    main()