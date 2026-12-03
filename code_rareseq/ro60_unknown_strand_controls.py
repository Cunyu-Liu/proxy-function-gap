"""Re-evaluate paired Ro60 endpoints after excluding controls near unstranded deposited peaks."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from e1_frozen_baselines import require_cuda
from e5_multiresbind_external import bootstrap
from ro60_iclip_background import interval_index, touches
from ro60_iclip_windows import BED


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    root = parser.parse_args().root
    gm = root / "e5/ro60_iclip_2015/gm_matched"
    ext = root / "e5/external_multiresbind_20261204"
    read = lambda p: pd.read_csv(p, sep="\t")
    pos, neg = [read(gm / f"TROVE2_GM12878_iCLIP.{name}.tsv") for name in ("windows", "negatives")]
    np.testing.assert_array_equal(pos[["pair_id", "gene"]], neg[["pair_id", "gene"]])
    peaks = pd.read_csv(gm / "all_peaks.hg38.bed", sep="\t", names=BED)
    unknown = peaks[~peaks.strand.isin(["+", "-"])].assign(strand=".")
    ix = interval_index(unknown)
    conflicts = neg[[touches(ix, (r.chrom, "."), r.start - 300, r.end + 300) for r in neg.itertuples()]]
    out = root / "e5/ro60_iclip_2015/unknown_strand_sensitivity"
    out.mkdir(exist_ok=True)
    conflicts.drop(columns="seq").to_csv(out / "excluded_controls.tsv", sep="\t", index=False)
    device, _ = require_cuda()
    rows = []
    matrices = {
        "retrieval": read(gm / "source_summary.tsv")
        .query("subset=='all'")
        .set_index(["source", "encoder"]),
        "multitask": read(ext / "full_summary.tsv")
        .query("source.str.startswith('TROVE2')")
        .set_index(["source", "encoder"]),
    }
    for method, frame in matrices.items():
        for (source, enc), ref in frame.iterrows():
            blocks = []
            n_original = n_filtered = 0
            for fold in range(5):
                retrieval = method == "retrieval"
                path = (
                    gm / f"scores_{enc}" / f"{source}.f{fold}.npz"
                    if retrieval
                    else ext / "TROVE2" / f"{enc}_{source}.f{fold}.full.npz"
                )
                with np.load(path) as saved:
                    if retrieval:
                        ids = pos.pair_id.to_numpy()
                        np.testing.assert_array_equal(
                            saved["ids"], np.r_[pos.window_id.to_numpy(), neg.window_id.to_numpy()]
                        )
                        gene = pos.gene.to_numpy()
                        comparison = np.broadcast_to(saved["knn"], saved["head"].shape)
                        y = np.repeat([1, 0], len(ids))
                    else:
                        ids = saved["pair_id"]
                        gene = saved["genes"]
                        y = saved["y"]
                        comparison = saved["multi"]
                    selected = ~np.isin(ids, conflicts.pair_id)
                    both = np.tile(selected, 2)
                    np.testing.assert_array_equal(y, np.repeat([1, 0], len(ids)))
                    blocks.append(
                        dict(
                            gene=gene[selected],
                            y=y[both],
                            multi=saved["head"][:, both],
                            heads=comparison[:, both],
                        )
                    )
                    n_original += len(ids)
                    n_filtered += int(selected.sum())
            point, ci = bootstrap(blocks, device)
            old = ref.gain_ap if method == "retrieval" else -ref.delta_ap
            rows.append(
                dict(
                    comparator=method,
                    source=source,
                    encoder=enc,
                    original_pairs=n_original // 5 if method == "retrieval" else n_original,
                    retained_pairs=n_filtered // 5 if method == "retrieval" else n_filtered,
                    primary_head_minus_ap=old,
                    filtered_head_minus_ap=point[0],
                    ap_lo=ci[0, 0],
                    ap_hi=ci[1, 0],
                    filtered_head_minus_auroc=point[1],
                    auroc_lo=ci[0, 1],
                    auroc_hi=ci[1, 1],
                )
            )
    result = pd.DataFrame(rows)
    result.to_csv(out / "summary.tsv", sep="\t", index=False)
    print(
        result[
            [
                "comparator",
                "encoder",
                "source",
                "retained_pairs",
                "primary_head_minus_ap",
                "filtered_head_minus_ap",
                "ap_lo",
                "ap_hi",
            ]
        ].to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    main()
