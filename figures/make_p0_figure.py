#!/usr/bin/env python3
"""P0 proxy-function mechanism figure (accepted P0 data, cross-encoder)."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "figures" / "data_20261128"
OUT = ROOT / "figures"
PAL = {"blue": "#0F4D92", "teal": "#42949E", "red": "#B64342", "light": "#ABDDF1", "neutral": "#CFCECE"}
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "font.size": 11,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 1.1,
                     "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none"})

rf = json.load(open(DATA / "p0_report.json"))
rn = json.load(open(DATA / "p0_report_rinalmo.json"))
km = json.load(open(DATA / "p0_kmer_transfer.json"))

fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))

# a: composition R2 + identity accuracy vs permutation (cross-encoder)
ax = axes[0]
x = np.arange(2)
comp = [rf["composition"]["u_fraction_r2"], rn["composition"]["u_fraction_r2"]]
ax.bar(x - 0.2, comp, 0.38, color=PAL["blue"], alpha=0.9, label="composition probe R²")
idacc = [rf["rbp_identity"]["accuracy"], rn["rbp_identity"]["accuracy"]]
idperm = [rf["rbp_identity"]["permutation_accuracy"], rn["rbp_identity"]["permutation_accuracy"]]
ax.bar(x + 0.2, idacc, 0.38, color=PAL["teal"], alpha=0.9, label="RBP-identity accuracy")
ax.scatter(x + 0.2, idperm, color=PAL["red"], zorder=5, s=40, marker="x", label="identity permutation")
ax.axhline(rf["rbp_identity"]["chance"], color=PAL["neutral"], ls="--", lw=1)
ax.text(1.45, rf["rbp_identity"]["chance"] + 0.02, "chance", fontsize=8, color="#666")
for xi, v in zip(x - 0.2, comp):
    ax.text(xi, v + 0.02, f"{v:.3f}", ha="center", fontsize=9)
ax.set_xticks(x); ax.set_xticklabels(["RNA-FM", "RiNALMo"])
ax.set_ylim(0, 1.1); ax.set_ylabel("score")
ax.set_title("a  Representation encodes composition proxy", fontsize=11)
ax.legend(fontsize=8, loc="lower right")
ax.grid(axis="y", color="#EEE", lw=0.7); ax.set_axisbelow(True)

# b: binding neg1c -> neg2 per RBP (paired drop)
ax = axes[1]
exps = rf["selected"]
n1 = [rf["binding"][e]["neg1c"] for e in exps]
n2 = [rf["binding"][e]["neg2"] for e in exps]
for i, e in enumerate(exps):
    ax.plot([n1[i], n2[i]], [i, i], color=PAL["neutral"], lw=1, zorder=1)
ax.scatter(n1, range(len(exps)), color=PAL["blue"], s=28, zorder=3, label="neg1c (proxy available)")
ax.scatter(n2, range(len(exps)), color=PAL["red"], s=28, zorder=3, label="neg2 (proxy matched)")
ax.set_yticks(range(len(exps))); ax.set_yticklabels([e.replace("_K562", "") for e in exps], fontsize=7)
ax.set_xlabel("binding probe AUROC"); ax.set_xlim(0.5, 1.0)
ax.set_title("b  Removing composition proxy hurts binding", fontsize=11)
ax.legend(fontsize=8, loc="lower left")
ax.grid(axis="x", color="#EEE", lw=0.7); ax.set_axisbelow(True)

# c: transfer vs k-mer similarity (off-diagonal)
ax = axes[2]
S = np.array(km["similarity_matrix"]); T = np.array(rf["transfer_matrix"]["auroc"])
off = ~np.eye(len(exps), dtype=bool)
ax.scatter(S[off], T[off], s=22, color=PAL["blue"], alpha=0.6)
z = np.polyfit(S[off], T[off], 1); xs = np.linspace(S[off].min(), S[off].max(), 50)
ax.plot(xs, np.polyval(z, xs), color=PAL["red"], lw=1.5)
ax.set_xlabel("k-mer spectrum similarity (proxy)"); ax.set_ylabel("cross-RBP transfer AUROC")
ax.set_title(f"c  Transfer governed by proxy similarity (ρ={km['spearman_similarity_vs_transfer']:.3f})", fontsize=11)
ax.grid(color="#EEE", lw=0.7); ax.set_axisbelow(True)

fig.suptitle("P0 mechanism: frozen representation's binding prediction relies on a non-transferable composition proxy",
             fontsize=12.5, y=1.02)
fig.tight_layout()
for ext in ("png", "pdf", "svg"):
    fig.savefig(OUT / f"Fig9_P0_proxy_function_mechanism_v2_20261129.{ext}", dpi=300, bbox_inches="tight")
print("FIG9_P0_SAVED")