#!/usr/bin/env python3
"""Method-candidate verdict: per-tier test deltas vs E1 frozen BCE and vs strongest baseline.
Strongest baseline = per-metric max(BCE, kNN) on the same fold. Used for M-A / M-LDAM gates.
Inputs are accepted aggregate TSVs; no training. Prints tier table and writes verdict TSV.
"""
import argparse
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", required=True, help="method test_metrics.tsv (tier/track/auroc/auprc) or modern_results.tsv")
    ap.add_argument("--e1", required=True, help="e1_cv_by_fold.tsv (fold/track/split/tier/auroc_modern/...)")
    ap.add_argument("--fold", type=int, default=0)
    ap.add_argument("--split", default="test")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    m = pd.read_csv(args.method, sep="\t")
    if "split" in m.columns:
        m = m[m.split == args.split]
    if "fold" in m.columns:
        m = m[m.fold == args.fold]
    mg = m.groupby(["track", "tier"])[["auroc", "auprc"]].mean()

    e1 = pd.read_csv(args.e1, sep="\t")
    e1 = e1[(e1.fold == args.fold) & (e1.split == args.split)]
    rows = []
    for (track, tier), row in mg.iterrows():
        ref = e1[(e1.track == track) & (e1.tier == tier)]
        if ref.empty:
            continue
        ref = ref.iloc[0]
        best_auroc = max(ref.auroc_modern, ref.auroc_knn)
        best_auprc = max(ref.auprc_modern, ref.auprc_knn)
        rows.append({"track": track, "tier": tier,
                     "method_auroc": row.auroc, "method_auprc": row.auprc,
                     "bce_auroc": ref.auroc_modern, "bce_auprc": ref.auprc_modern,
                     "d_auroc_vs_bce": row.auroc - ref.auroc_modern,
                     "d_auprc_vs_bce": row.auprc - ref.auprc_modern,
                     "d_auroc_vs_best": row.auroc - best_auroc,
                     "d_auprc_vs_best": row.auprc - best_auprc})
    v = pd.DataFrame(rows)
    v.to_csv(args.out, sep="\t", index=False)
    pd.set_option("display.width", 200)
    print(v.round(5).to_string(index=False))
    tail = v[v.tier == "tail"]
    print("\nTAIL vs strongest baseline:")
    print(tail[["track", "d_auroc_vs_best", "d_auprc_vs_best"]].round(5).to_string(index=False))
    print("VERDICT_SAVED", args.out)


if __name__ == "__main__":
    main()