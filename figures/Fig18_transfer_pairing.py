"""Plot pair-specific ranked spectrum similarity and transfer AUROC for the 12 P0 proteins."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

from pubstyle import PALETTE, apply_publication_style, finalize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "code_rareseq"))
from p0_kmer_transfer import ranked_edges

DATA = HERE / "data_20261128"
reports = [json.loads((DATA / file).read_text())["transfer_matrix"]
           for file in ("p0_report.json", "p0_report_rinalmo.json")]
tests = [json.loads((DATA / "p0_transfer_node_test" / enc / "p0_kmer_transfer.json").read_text())
         for enc in ("rnafm", "rinalmo")]
names = tests[0]["exps"]
if any(x["exps"] != names for x in [*reports, *tests]):
    raise ValueError("RBP order differs between source matrices")
labels = [name.rsplit("_", 1)[0] for name in names]
matrices = [tests[0]["similarity_matrix"], *(r["auroc"] for r in reports)]
n = len(names)
mask = np.eye(n, dtype=bool)
values = [np.ma.array(ranked_edges(np.asarray(m), adjust=True) * np.sqrt(n*(n-1)), mask=mask)
          for m in matrices]
limit = max(np.abs(v).max() for v in values)
titles = ["3-mer similarity", "RNA-FM transfer", "RiNALMo transfer"]
colors = LinearSegmentedColormap.from_list("residuals", [PALETTE["blue_main"], "#FAFAF8", "#AC4836"])
colors.set_bad("#C6C6C6")
apply_publication_style(font_size=10, axes_linewidth=.65)
fig, axs = plt.subplots(1, 3, figsize=(10.2, 4.3))
fig.subplots_adjust(left=.084, right=.988, bottom=.34, top=.85, wspace=.12)
for j, (ax, data, title) in enumerate(zip(axs, values, titles)):
    im = ax.imshow(data, cmap=colors, vmin=-limit, vmax=limit, interpolation="nearest")
    ax.set_title(title, fontsize=11, pad=9)
    ax.set_xticks(range(n), labels, rotation=65, ha="right", rotation_mode="anchor", fontsize=7)
    ax.set_yticks(range(n), labels if j == 0 else [""]*n, fontsize=7)
    ax.tick_params(length=0, pad=3)
    ax.axhline(5.5, lw=.8, color=PALETTE["ink"])
    ax.axvline(5.5, lw=.8, color=PALETTE["ink"])
    for spine in ax.spines.values():
        spine.set_visible(False)
axs[0].set_ylabel("Source protein", fontsize=10)
fig.text(.53, .18, "Target protein", ha="center", fontsize=10)
cax = fig.add_axes([.34, .095, .39, .022])
bar = fig.colorbar(im, cax=cax, orientation="horizontal")
bar.set_ticks([v for v in (-3,-2,-1,0,1,2,3) if abs(v) <= limit])
bar.outline.set_visible(False)
bar.ax.tick_params(length=2, pad=2, labelsize=7)
fig.text(.535, .006, "Rank residual (standard deviations)", ha="center", fontsize=9)
finalize(fig, HERE / "Fig18_transfer_pairing", formats=("pdf", "png"), dpi=350)
