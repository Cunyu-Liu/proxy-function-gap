"""Compare TROVE2 alternative-background head-minus-retrieval gains with the primary panel."""

import argparse
import json
from pathlib import Path

import pandas as pd


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--primary", type=Path, required=True)
    p.add_argument("--altbg", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    prim = pd.read_csv(args.primary, sep="\t").set_index(["encoder", "source", "subset"])
    rows = []
    for variant in sorted(d for d in args.altbg.iterdir() if d.is_dir()):
        summary = variant / "source_summary.tsv"
        if not summary.exists():
            continue
        matching = json.loads((variant / "matching.json").read_text())
        verification = json.loads((variant / "verification.json").read_text())
        if verification.get("status") != "passed":
            raise ValueError(f"Unverified variant: {variant}")
        alt = pd.read_csv(summary, sep="\t")
        for row in alt.itertuples():
            base = prim.loc[(row.encoder, row.source, row.subset)]
            rows.append(
                dict(
                    variant=variant.name,
                    encoder=row.encoder,
                    source=row.source,
                    subset=row.subset,
                    pairs=row.min_pairs,
                    variant_genes=matching["genes"],
                    head_ap=row.head_ap,
                    knn_ap=row.knn_ap,
                    gain_ap=row.gain_ap,
                    primary_gain_ap=base.gain_ap,
                    ap_sign_preserved=bool((row.gain_ap > 0) == (base.gain_ap > 0)),
                    head_auroc=row.head_auroc,
                    knn_auroc=row.knn_auroc,
                    gain_auroc=row.head_auroc - row.knn_auroc,
                    primary_gain_auroc=base.head_auroc - base.knn_auroc,
                )
            )
    frame = pd.DataFrame(rows)
    args.out.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.out / "altbg_vs_primary.tsv", sep="\t", index=False)
    print(frame.to_string(index=False))


if __name__ == "__main__":
    main()