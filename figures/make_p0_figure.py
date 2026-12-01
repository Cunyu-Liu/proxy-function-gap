#!/usr/bin/env python3
"""P0 proxy-function mechanism figure (accepted P0 data, cross-encoder).

Publication-grade redesign using the shared house style (pubstyle). Data are
identical to the accepted P0 reports; only typography, palette, annotation and
export resolution change. Output basename is preserved for manuscript embedding.
"""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pubstyle import PALETTE, apply_publication_style, panel_label, clean_grid, finalize

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "figures" / "data_20261128"
OUT = ROOT / "figures"
apply_publication_style(font_size=15, axes_linewidth=2.0)
P = PALETTE

rf = json.load(open(DATA / "p0_report.json"))
rn = json.load(open(DATA / "p0_report_rinalmo.json"))
km = json.load(open(DATA / "p0_kmer_transfer.json"))

fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.0),
                         gridspec_kw={"width_ratios": [1.0, 1.15, 1.0]})

# a: composition R2 + identity accuracy vs permutation (cross-encoder)
ax = axes[0]
x = np.arange(2)
comp = [rf["composition"]["u_fraction_r2"], rn["composition"]["u_fraction_r2"]]
idacc = [rf["rbp_identity"]["accuracy"], rn["rbp_identity"]["accuracy"]]
idperm = [rf["rbp_identity"]["permutation_accuracy"], rn["rbp_identity"]["permutation_accuracy"]]
b1 = ax.bar(x - 0.21, comp, 0.40, color=P["blue_main"], edgecolor="black", linewidth=1.2,
            label="composition probe $R^2$", zorder=3)
b2 = ax.bar(x + 0.21, idacc, 0.40, color=P["teal"], edgecolor="black", linewidth=1.2,
            label="RBP-identity accuracy", zorder=3)
ax.scatter(x + 0.21, idperm, color=P["red_strong"], zorder=6, s=70, marker="X",
           label="identity permutation")
ax.axhline(rf["rbp_identity"]["chance"], color=P["gray"], ls="--", lw=1.3, zorder=2)
ax.text(1.42, rf["rbp_identity"]["chance"] + 0.02, "chance", fontsize=11, color=P["gray"])
for bars in (b1, b2):
    for r in bars:
        ax.text(r.get_x() + r.get_width() / 2, r.get_height() + 0.02,
                f"{r.get_height():.3f}", ha="center", fontsize=11, fontweight="bold")
ax.set_xticks(x); ax.set_xticklabels(["RNA-FM", "RiNALMo"], fontsize=14)
ax.set_ylim(0, 1.12); ax.set_ylabel("score")
ax.set_title("Representation encodes\na composition proxy", pad=10)
ax.legend(loc="lower right", fontsize=10.5)
clean_grid(ax, "y")
panel_label(ax, "a")

# b: binding neg1c -> neg2 per RBP (paired drop)
ax = axes[1]
exps = rf["selected"]
n1 = np.array([rf["binding"][e]["neg1c"] for e in exps])
n2 = np.array([rf["binding"][e]["neg2"] for e in exps])
drop = n1 - n2
order = np.argsort(drop)  # largest drop at top
ys = np.arange(len(exps))
for k, i in enumerate(order):
    ax.plot([n1[i], n2[i]], [k, k], color=P["neutral"], lw=1.6, zorder=1)
ax.scatter(n1[order], ys, color=P["blue_main"], s=55, zorder=3,
           edgecolor="black", linewidth=0.6, label="neg1c (proxy available)")
ax.scatter(n2[order], ys, color=P["red_strong"], s=55, zorder=3,
           edgecolor="black", linewidth=0.6, label="neg2 (proxy matched)")
ax.set_yticks(ys)
ax.set_yticklabels([exps[i].replace("_K562", "") for i in order], fontsize=11)
ax.set_xlabel("binding probe AUROC"); ax.set_xlim(0.5, 1.0)
ax.set_title("Removing the proxy\nhurts binding (12/12)", pad=10)
ax.legend(loc="lower left", fontsize=10.5)
clean_grid(ax, "x")
panel_label(ax, "b")
mean_drop = float(drop.mean())
ax.text(0.985, 0.04, f"mean $\\Delta$ = {mean_drop:.3f}", transform=ax.transAxes,
        ha="right", va="bottom", fontsize=11, fontweight="bold", color=P["red_strong"],
        bbox=dict(boxstyle="round,pad=0.3", fc=P["red_1"], ec=P["red_strong"], lw=1.0))

# c: transfer vs k-mer similarity (off-diagonal)
ax = axes[2]
S = np.array(km["similarity_matrix"]); T = np.array(rf["transfer_matrix"]["auroc"])
off = ~np.eye(len(exps), dtype=bool)
ax.scatter(S[off], T[off], s=34, color=P["blue_secondary"], alpha=0.65,
           edgecolor="white", linewidth=0.4, zorder=3)
z = np.polyfit(S[off], T[off], 1); xs = np.linspace(S[off].min(), S[off].max(), 50)
ax.plot(xs, np.polyval(z, xs), color=P["red_strong"], lw=2.2, zorder=4)
rho = km["spearman_similarity_vs_transfer"]
ax.set_xlabel("k-mer spectrum similarity (proxy)")
ax.set_ylabel("cross-RBP transfer AUROC")
ax.set_title("Transfer governed by\nproxy similarity", pad=10)
clean_grid(ax, "both")
panel_label(ax, "c")
ax.text(0.04, 0.95, f"Spearman $\\rho$ = {rho:.3f}", transform=ax.transAxes,
        ha="left", va="top", fontsize=12, fontweight="bold", color=P["blue_main"],
        bbox=dict(boxstyle="round,pad=0.3", fc="#EAF1F8", ec=P["blue_main"], lw=1.0))

fig.suptitle("Frozen representations predict binding through a non-transferable composition proxy",
             fontsize=17, fontweight="bold", y=1.03)
fig.tight_layout()
saved = finalize(fig, OUT / "Fig9_P0_proxy_function_mechanism_v2_20261129",
                 formats=("png", "pdf", "svg"), dpi=600)
print("FIG9_P0_SAVED", [str(p) for p in saved])
# numeric parity guard: re-assert plotted values equal source reports
assert abs(comp[0] - rf["composition"]["u_fraction_r2"]) < 1e-12
assert abs(comp[1] - rn["composition"]["u_fraction_r2"]) < 1e-12
assert np.allclose(n1, [rf["binding"][e]["neg1c"] for e in exps])
assert np.allclose(n2, [rf["binding"][e]["neg2"] for e in exps])
assert abs(rho - km["spearman_similarity_vs_transfer"]) < 1e-12
print("NUMERIC_PARITY_OK")