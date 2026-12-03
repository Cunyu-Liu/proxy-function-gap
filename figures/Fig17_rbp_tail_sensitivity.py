"""Plot E1 fold-macro paired AUPRC differences for the nine tail RBPs."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from pubstyle import PALETTE as P, apply_publication_style, finalize

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--data", type=Path)
parser.add_argument("--out", type=Path, default=HERE)
parser.add_argument("--library", choices=["representatives", "all"], default="representatives",
                    help="Use the original cluster representatives or the same training rows as BCE")
args = parser.parse_args()
equal = args.library == "all"
result_dir = "e1_tail_same_library_20261204" if equal else "e1_rbp_sensitivity_20261203"
data = args.data or HERE.parent / "E1_强基线/results" / result_dir
unit = pd.read_csv(data / "per_rbp.tsv", sep="\t")
summary = pd.read_csv(data / "summary.tsv", sep="\t").query("metric == 'auprc'")
if equal:
    unit = unit.rename(columns={"auprc_difference": "d_auprc"})
    names = {"rnafm": "RNA-FM", "rinalmo": "RiNALMo"}
    for table in (unit, summary):
        table["encoder"] = table.encoder.map(names)
else:
    unit = unit.query("tier == 'tail'")
    summary = summary.query("tier == 'tail'")
rbps = sorted(unit.rbp.unique())
apply_publication_style(font_size=11, axes_linewidth=.9)
fig, axes = plt.subplots(1, 2, figsize=(8.1, 4.7), sharex=True, sharey=True)
fig.subplots_adjust(left=.14, bottom=.20, top=.79, right=.98, wspace=.15)
styles = [("RNA-FM", P["blue_main"], "o", .12), ("RiNALMo", P["teal"], "D", -.12)]
for ax, (track, title) in zip(axes, [("neg1c", "Transcript background"), ("neg2", "Other RBP sites")]):
    ax.set_title(f"{title} ({track})", loc="left", fontsize=12, pad=10)
    ax.axvline(0, ls="--", lw=.9, color=P["gray"])
    ax.axhline(len(rbps)-.28, lw=.7, color=P["grid"])
    for encoder, color, marker, offset in styles:
        g = unit[(unit.track == track) & (unit.encoder == encoder)].set_index("rbp").loc[rbps]
        ax.scatter(100*g.d_auprc, np.arange(len(rbps))+offset, s=28, c=color, marker=marker, zorder=3)
        row = summary[(summary.track == track) & (summary.encoder == encoder)].iloc[0]
        assert np.isclose(row.delta, g.d_auprc.mean())
        ax.errorbar(100*row.delta, len(rbps)+.5+offset,
                    xerr=[[100*(row.delta-row.lo)], [100*(row.hi-row.delta)]],
                    fmt=marker, color=color, lw=1.4, markersize=5, capsize=3)
    ax.grid(axis="x", color=P["grid"], lw=.5)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
axes[0].set_yticks([*range(len(rbps)), len(rbps)+.5], [*rbps, "Mean"])
axes[0].set_ylim(len(rbps)+1.03, -.65)
axes[0].set_xlim(-.25, max(unit.d_auprc.max(), summary.hi.max())*100+.4)
reference = "full-library kNN" if equal else "kNN"
fig.supxlabel(f"AUPRC difference, BCE head minus {reference} (percentage points)", y=.078, fontsize=11)
fig.legend([Line2D([], [], ls="", marker=m, color=c, markersize=6) for _, c, m, _ in styles],
           [v[0] for v in styles], loc="upper center", bbox_to_anchor=(.56, .98), ncol=2)
fig.text(.14, .015, "Mean intervals use 10,000 paired resamples of the nine RBPs.", fontsize=9, color=P["gray"])
stem = "Fig19_rbp_equal_library" if equal else "Fig17_rbp_tail_sensitivity"
finalize(fig, args.out / stem, formats=("pdf", "png"), dpi=350)
