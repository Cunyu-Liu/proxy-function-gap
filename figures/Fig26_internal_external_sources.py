"""Compare a head with Multi-resBind inside eCLIP and on a second assay for the same target."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from pubstyle import PALETTE, apply_publication_style, finalize

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "E5_OOD/results/external_multiresbind_20261204"


def paired_table():
    fits = pd.read_csv(DATA / "full_internal_external_same_source.tsv", sep="\t")
    published = pd.read_csv(DATA / "full_summary.tsv", sep="\t").set_index(["source", "encoder"])
    records = []
    for (source, encoder), g in fits.groupby(["source", "encoder"]):
        if g[["fold", "seed"]].drop_duplicates().shape[0] != 15 or len(g) != 15:
            raise ValueError(f"Incomplete source fit panel for {source}, {encoder}")
        internal, external = -100 * np.average(
            g[["internal_multi_minus_head_ap50", "external_multi_minus_head_ap"]],
            weights=g.pairs,
            axis=0,
        )
        ref = published.loc[(source, encoder), :]
        np.testing.assert_allclose(external, -100 * ref.delta_ap, atol=1e-10, rtol=0)
        records.append(
            dict(
                source=source,
                encoder=encoder,
                pairs=int(ref.pairs),
                genes=int(ref.genes),
                eclip_head_minus_multi=internal,
                external_head_minus_multi=external,
                external_lo=-100 * ref.delta_ap_hi,
                external_hi=-100 * ref.delta_ap_lo,
                ordering_changes=bool(internal * external < 0),
            )
        )
    return pd.DataFrame(records)


def main():
    data = paired_table()
    data.to_csv(DATA / "full_matching_pair_weighted.tsv", sep="\t", index=False)
    data = data.set_index(["source", "encoder"])
    apply_publication_style(font_size=11, axes_linewidth=0.7)
    fig, axes = plt.subplots(1, 2, figsize=(7.9, 3.35), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.18, right=0.985, bottom=0.32, top=0.76, wspace=0.11)
    labels = []
    for ax, target, celltype, letter in zip(axes, ["SSB", "TROVE2"], ["HEK293T", "GM12878"], "AB"):
        labels.clear()
        for i, (cell, enc) in enumerate(
            (("HepG2", "rnafm"), ("HepG2", "rinalmo"), ("K562", "rnafm"), ("K562", "rinalmo"))
        ):
            row = data.loc[(f"{target}_{cell}", enc)]
            y = 3 - i
            x, xx = row.eclip_head_minus_multi, row.external_head_minus_multi
            ax.plot([x, xx], [y + 0.1, y - 0.1], color=PALETTE["neutral"], linewidth=1.2, zorder=1)
            ax.hlines(
                y - 0.1, row.external_lo, row.external_hi, color=PALETTE["blue_main"], linewidth=1.6
            )
            ax.scatter(
                x, y + 0.1, facecolor="white", edgecolor=PALETTE["ink"], marker="o", s=29, zorder=3
            )
            ax.scatter(xx, y - 0.1, color=PALETTE["blue_main"], marker="s", s=25, zorder=3)
            labels.append(f"{cell}   {'RNA-FM' if enc=='rnafm' else 'RiNALMo'}")
        ax.axvline(0, color=PALETTE["gray"], ls="--", lw=0.8)
        ax.axhline(1.5, color=PALETTE["grid"], lw=0.8)
        ax.set_title(f"{letter}   {target}  ·  {celltype}", loc="left", pad=17, fontsize=12)
        ax.text(
            0,
            1.018,
            f"{int(row.pairs):,} external pairs · {int(row.genes):,} genes",
            transform=ax.transAxes,
            va="bottom",
            fontsize=9,
            color=PALETTE["gray"],
        )
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.set_ylim(-0.52, 3.5)
    axes[0].set_yticks([3, 2, 1, 0], labels)
    fig.supxlabel("Frozen head minus Multi-resBind (AP percentage points)", y=0.15, fontsize=10)
    keys = [
        Line2D([], [], color=PALETTE["ink"], ls="none", marker="o", mfc="white", ms=6),
        Line2D([], [], color=PALETTE["blue_main"], ls="-", marker="s", ms=5),
    ]
    fig.legend(
        keys,
        ["Cross-cell eCLIP (AP50)", "Independent assay (AP, 95% gene interval)"],
        loc="lower center",
        ncol=2,
        bbox_to_anchor=(0.55, 0.005),
        fontsize=9,
    )
    finalize(fig, HERE / "Fig26_internal_external_sources", formats=("pdf", "png"), dpi=320)
    plt.close(fig)


if __name__ == "__main__":
    main()
