#!/usr/bin/env python3
"""P0 residualization probe — decisive test of "most binding discrimination is composition".

Regress composition (U-fraction, GC, 3-mer spectrum) out of frozen embeddings, then
re-train the binding probe on the residual. If binding AUROC collapses toward chance,
composition carries most of the linear binding signal; if it stays high, composition is
a substantial-but-not-dominant component. CPU-only on cached embeddings; same split seed
as p0_proxy_probe for comparability. Reports original vs residualized AUROC per RBP/tier.
"""
import argparse
import json
import os
from itertools import product

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from p0_proxy_probe import load_emb, u_frac, gc_frac, fit_logistic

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


def residualize(Xtrain, Ctrain, Xapply, Capply):
    beta, *_ = np.linalg.lstsq(Ctrain, Xtrain, rcond=None)
    return Xapply - Capply @ beta


def binding_auc(Xpos, Xneg, seed):
    n = len(Xpos)
    rng = np.random.default_rng(seed)
    idx = rng.permutation(n)
    k = int(0.8 * n)
    tr, te = idx[:k], idx[k:]
    X = np.vstack([Xpos, Xneg])
    y = np.concatenate([np.ones(n), np.zeros(len(Xneg))])
    ptr = np.concatenate([tr, n + np.arange(len(Xneg))])
    pte = np.concatenate([te, n + np.arange(len(Xneg))])
    sc, clf = fit_logistic(X[ptr], y[ptr], seed=seed)
    score = clf.decision_function(sc.transform(X[pte]))
    return roc_auc_score(y[pte], score)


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
    args = ap.parse_args()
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

    rows = []
    for e in sel_exps:
        emb = load_emb(args.emb_dir, e, args.model)
        win = pd.read_csv(os.path.join(args.windows_dir, f"{e}.windows.tsv"), sep="\t", usecols=["window_id", "seq"])
        neg = pd.read_csv(os.path.join(args.neg_dir, f"{e}.negatives.tsv"), sep="\t", usecols=["window_id", "seq", "track"])
        pos_idx = [emb["pos"][1][w] for w in win.window_id]
        Xpos = np.asarray(emb["pos"][0][pos_idx], dtype=np.float32)
        Cpos = np.array([composition_features(s) for s in win.seq])
        n1 = neg[neg.track == "neg1c"]; n2 = neg[neg.track == "neg2"]
        Xn1 = np.asarray(emb["neg"][0][[emb["neg"][1][w] for w in n1.window_id]], dtype=np.float32)
        Xn2 = np.asarray(emb["neg"][0][[emb["neg"][1][w] for w in n2.window_id]], dtype=np.float32)
        Cn1 = np.array([composition_features(s) for s in n1.seq])
        Cn2 = np.array([composition_features(s) for s in n2.seq])
        # residualize against composition mapping fitted on positives
        Rpos = residualize(Xpos, Cpos, Xpos, Cpos)
        Rn1 = residualize(Xpos, Cpos, Xn1, Cn1)
        Rn2 = residualize(Xpos, Cpos, Xn2, Cn2)
        rec = {"experiment": e, "rbp": rbp_of(e), "tier": tiers.get(rbp_of(e), "?")}
        for tag, (Xp, Xa, Xb) in {"orig": (Xpos, Xn1, Xn2), "resid": (Rpos, Rn1, Rn2)}.items():
            rec[f"{tag}_neg1c"] = binding_auc(Xp, Xa, args.seed)
            rec[f"{tag}_neg2"] = binding_auc(Xp, Xb, args.seed)
        rec["comp_frac_neg1c"] = 1.0 - (rec["resid_neg1c"] - 0.5) / max(rec["orig_neg1c"] - 0.5, 1e-9)
        rows.append(rec)
        print(json.dumps(rec), flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.out, "residual_probe.tsv"), sep="\t", index=False)
    summary = {
        "model": args.model, "n_exps": len(df),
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