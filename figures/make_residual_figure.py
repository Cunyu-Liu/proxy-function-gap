#!/usr/bin/env python3
"""Fig16: residualization decomposition — composition is a minor component of binding
discrimination, and tail RBPs depend on it less than head (cross-encoder).
Data: p0_residual_v1/, p0_residual_rinalmo_v1/ residual_probe.tsv.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pubstyle import PALETTE as P, apply_publication_style, panel_label, clean_grid, finalize

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "figures" / "data_20261128"
OUT = ROOT / "figures"
apply_publication_style(font_size=15, axes_linewidth=2.0)

rf = pd.read_csv(DATA / "p0_residual_v1" / "residual_probe.tsv", sep="\t")
rn = pd.read_csv(DATA / "p0_residual_rinalmo_v1" / "residual_probe.tsv", sep="\t")

fig, axes = plt.subplots(1, 2, figsize=(14, 5.2), gridspec_kw={"width_ratios": [1.25, 1.0]})

# (a) per-RBP composition fraction, both encoders, sorted by RNA-FM fraction
ax = axes[0]
order = rf.sort_values("comp_frac_neg1c").rbp.tolist()
y = np.arange(len(order))
rfi = rf.set_index("rbp").loc[order]
rni = rn.set_index("rbp").loc[order]
tier_color = {"head": P["blue_main"], "tail": P["red_strong"]}
for k, rbp in enumerate(order):
    tier = rfi.loc[rbp, "tier"]
    ax.plot([rfi.loc[rbp, "comp_frac_neg1c"], rni.loc[rbp, "comp_frac_neg1c"]], [k, k],
            color=P["neutral"], lw=1.4, zorder=1)
ax.scatter(rfi.comp_frac_neg1c, y, c=[tier_color[t] for t in rfi.tier], s=60, zorder=3,
           edgecolor="black", linewidth=0.6, label="RNA-FM")
ax.scatter(rni.comp_frac_neg1c, y, c=[tier_color[t] for t in rni.tier], s=60, zorder=3,
           marker="D", edgecolor="black", linewidth=0.6, label="RiNALMo")
ax.axvline(0.0, color=P["ink"], lw=1.2)
ax.axvline(0.5, color=P["gray"], ls="--", lw=1.3)
ax.text(0.5, len(order) - 0.3, " 'most' = 0.5", fontsize=10, color=P["gray"], va="top")
ax.set_yticks(y); ax.set_yticklabels(order, fontsize=11)
ax.set_xlabel("composition fraction of above-chance binding signal")
ax.set_xlim(-0.15, 0.55)
ax.set_title("Per-RBP: composition is minor\n(circle=RNA-FM, diamond=RiNALMo; color=tier)", pad=10)
clean_grid(ax, "x")
panel_label(ax, "a")
from matplotlib.lines import Line2D
handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=P["blue_main"], markeredgecolor="black", markersize=9, label="head"),
           Line2D([0], [0], marker="o", color="w", markerfacecolor=P["red_strong"], markeredgecolor="black", markersize=9, label="tail")]
ax.legend(handles=handles, loc="lower right", fontsize=11, title="tier", title_fontsize=11)

# (b) mean composition fraction by tier x encoder
ax = axes[1]
tiers = ["head", "tail"]
rf_m = [rf[rf.tier == t].comp_frac_neg1c.mean() for t in tiers]
rn_m = [rn[rn.tier == t].comp_frac_neg1c.mean() for t in tiers]
x = np.arange(2)
b1 = ax.bar(x - 0.19, rf_m, 0.36, color=P["blue_main"], edgecolor="black", linewidth=1.2, label="RNA-FM")
b2 = ax.bar(x + 0.19, rn_m, 0.36, color=P["teal"], edgecolor="black", linewidth=1.2, label="RiNALMo")
for bars in (b1, b2):
    for r in bars:
        ax.text(r.get_x() + r.get_width() / 2, r.get_height() + 0.004,
                f"{r.get_height()*100:.1f}%", ha="center", fontsize=12, fontweight="bold")
ax.axhline(0.5, color=P["gray"], ls="--", lw=1.3)
ax.text(1.42, 0.5, "'most'", fontsize=10, color=P["gray"], va="center")
ax.set_xticks(x); ax.set_xticklabels(["head", "tail"], fontsize=14)
ax.set_ylabel("mean composition fraction")
ax.set_ylim(0, 0.55)
ax.set_title("Tail depends on composition\nLESS than head (both encoders)", pad=10)
ax.legend(fontsize=11, loc="upper right")
clean_grid(ax, "y")
panel_label(ax, "b")

fig.suptitle("Residualization: binding discrimination is largely non-composition", fontsize=17, fontweight="bold", y=1.03)
fig.tight_layout()
saved = finalize(fig, OUT / "Fig16_residualization_decomposition_20261202", formats=("png", "pdf", "svg"), dpi=600)
print("FIG16_SAVED", [str(p) for p in saved])
# numeric parity
assert abs(rf.comp_frac_neg1c.mean() - 0.06941413194024579) < 1e-6
assert abs(rn.comp_frac_neg1c.mean() - 0.041210525206820094) < 1e-6
print("NUMERIC_PARITY_OK")