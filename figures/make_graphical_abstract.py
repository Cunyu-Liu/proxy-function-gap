#!/usr/bin/env python3
"""Fig0 graphical abstract: the proxy-function gap (method-paper hero figure).
Conceptual schematic, house palette. Numbers are accepted P0 values (cross-encoder).
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import matplotlib.patheffects as pe

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "figures"
PAL = {"blue": "#0F4D92", "blue2": "#3775BA", "teal": "#42949E", "red": "#B64342",
       "green": "#8BCF8B", "neutral": "#CFCECE", "ink": "#272727", "bg": "#F2F6FA"}
plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
                     "pdf.fonttype": 42, "svg.fonttype": "none"})

fig, ax = plt.subplots(figsize=(12.6, 4.6))
ax.set_xlim(0, 12.6); ax.set_ylim(0, 4.6); ax.axis("off")

def box(x, y, w, h, text, fc, ec, fs=11, tc="white", bold=True, lw=1.6):
    p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                       fc=fc, ec=ec, lw=lw, zorder=3)
    ax.add_patch(p)
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=fs,
            color=tc, fontweight="bold" if bold else "normal", zorder=4, linespacing=1.25)

def arrow(x1, y1, x2, y2, color, lw=2.4, style="-|>", ls="-", alpha=1.0):
    a = FancyArrowPatch((x1, y1), (x2, y2), arrowstyle=style, mutation_scale=16,
                        color=color, lw=lw, linestyle=ls, alpha=alpha, zorder=2,
                        shrinkA=2, shrinkB=2)
    ax.add_patch(a)

# Left: input + encoder
box(0.15, 2.55, 1.75, 1.0, "RNA sequence\n5′-…ACGU…-3′", PAL["bg"], PAL["neutral"], fs=10.5, tc=PAL["ink"])
box(2.25, 2.45, 1.95, 1.2, "Frozen encoder\nRNA-FM / RiNALMo", PAL["blue"], PAL["blue"], fs=11)
arrow(1.92, 3.05, 2.23, 3.05, PAL["ink"], lw=2.0)
ax.text(3.22, 2.25, "embedding h(x)", ha="center", fontsize=9, color=PAL["ink"], style="italic")

# Middle: two signal paths
arrow(4.22, 3.25, 5.55, 3.55, PAL["blue"], lw=5.0, alpha=0.9)
arrow(4.22, 2.85, 5.55, 2.05, PAL["teal"], lw=1.6, alpha=0.9)
box(5.6, 3.15, 3.05, 0.95, "Composition proxy\ntransferable · R²≈0.995", PAL["blue"], PAL["blue"], fs=10.5)
box(5.6, 1.55, 3.05, 0.95, "RBP-specific function\nweak · identity acc 0.43", PAL["teal"], PAL["teal"], fs=10.5)
ax.text(7.12, 2.78, "proxy–function gap", ha="center", fontsize=11.5, color=PAL["red"], fontweight="bold")

# Right: two evaluation regimes
arrow(8.67, 3.62, 9.55, 3.62, PAL["blue"], lw=2.6)
arrow(8.67, 2.02, 9.55, 1.35, PAL["teal"], lw=1.8)
box(9.6, 3.15, 2.85, 0.95, "Proxy available\nneg1c · closed set", PAL["bg"], PAL["blue"], fs=10, tc=PAL["ink"])
box(9.6, 0.85, 2.85, 0.95, "Proxy removed\nneg2 · whole-RBP OOD", PAL["bg"], PAL["red"], fs=10, tc=PAL["ink"])
ax.text(11.02, 4.28, "tail advantage survives", ha="center", fontsize=9.5, color=PAL["blue"], fontweight="bold")
ax.text(11.02, 0.62, "collapse / ordering reverses", ha="center", fontsize=9.5, color=PAL["red"], fontweight="bold")

# Bottom: method question
box(2.25, 0.25, 6.4, 0.85,
    "Can principled long-tail interventions close the gap?\nM-A shared proxy + residual · M-LDAM frequency margin · M-B test-time aggregation",
    "white", PAL["ink"], fs=9.8, tc=PAL["ink"], bold=False, lw=1.3)
arrow(7.12, 1.53, 7.12, 1.12, PAL["red"], lw=1.8, ls="--")
ax.text(8.95, 0.67, "tested under strict\nfalsification gates", ha="left", va="center",
        fontsize=8.8, color=PAL["ink"], style="italic")

fig.suptitle("The proxy–function gap in frozen RNA sequence models", fontsize=15, fontweight="bold",
             color=PAL["ink"], y=1.0)
fig.tight_layout(pad=1)
for ext in ("png", "pdf", "svg"):
    fig.savefig(OUT / f"Fig0_graphical_abstract_proxy_function_gap_20261129.{ext}", dpi=300, bbox_inches="tight")
print("FIG0_GRAPHICAL_ABSTRACT_SAVED")