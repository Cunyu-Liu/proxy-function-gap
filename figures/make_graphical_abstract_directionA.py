#!/usr/bin/env python3
"""Fig0 graphical abstract — direction A (confirmed): frozen RNA models encode binding
specificity beyond composition; apparent instability is largely a measurement artifact.
Conceptual schematic, house palette. Numbers: residualization (RNA-FM 6.9%/RiNALMo 4.1%).
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "figures"
PAL = {"blue": "#0F4D92", "blue2": "#3775BA", "teal": "#42949E", "red": "#B64342",
       "green": "#8BCF8B", "neutral": "#CFCECE", "ink": "#272727", "bg": "#F2F6FA"}
from pubstyle import apply_publication_style, finalize
apply_publication_style(font_size=15, axes_linewidth=2.0)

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

# Middle: binding specificity dominant (thick), composition minor (thin)
arrow(4.22, 3.05, 5.55, 3.55, PAL["teal"], lw=5.0, alpha=0.9)
arrow(4.22, 2.85, 5.55, 2.05, PAL["blue"], lw=1.6, alpha=0.9)
box(5.6, 3.15, 3.05, 0.95, "Binding specificity\nlargely non-composition\n~93% retained after residualization", PAL["teal"], PAL["teal"], fs=9.5)
box(5.6, 1.55, 3.05, 0.95, "Composition\ndecodable R²≈0.995\ngoverns transfer (ρ=0.44)", PAL["blue"], PAL["blue"], fs=9.5)
ax.text(7.12, 2.78, "composition minor for binding", ha="center", fontsize=10.5, color=PAL["red"], fontweight="bold")

# Right: closed-set robust vs apparent instability
arrow(8.67, 3.62, 9.55, 3.62, PAL["teal"], lw=2.6)
arrow(8.67, 2.02, 9.55, 1.35, PAL["blue"], lw=1.8)
box(9.6, 3.15, 2.85, 0.95, "Closed-set binding\nrobust non-composition signal", PAL["bg"], PAL["teal"], fs=9.5, tc=PAL["ink"])
box(9.6, 0.85, 2.85, 0.95, "Apparent instability\nnegative construction + protocol", PAL["bg"], PAL["red"], fs=9.5, tc=PAL["ink"])
ax.text(11.02, 4.28, "tail advantage real", ha="center", fontsize=9.5, color=PAL["teal"], fontweight="bold")
ax.text(11.02, 0.62, "largely measurement artifact", ha="center", fontsize=9, color=PAL["red"], fontweight="bold")

# Bottom: head-level fixes negative
box(2.25, 0.25, 6.4, 0.85,
    "Head-level long-tail fixes: prespecified negatives\nM-A shared residual · M-LDAM frequency margin · M-B test-time aggregation",
    "white", PAL["ink"], fs=9.5, tc=PAL["ink"], bold=False, lw=1.3)
arrow(7.12, 1.53, 7.12, 1.12, PAL["red"], lw=1.8, ls="--")
ax.text(8.95, 0.67, "strict falsification gates;\nR3 capacity control pending", ha="left", va="center",
        fontsize=8.8, color=PAL["ink"], style="italic")

fig.suptitle("Frozen RNA models encode binding specificity beyond composition", fontsize=15, fontweight="bold",
             color=PAL["ink"], y=1.0)
fig.tight_layout(pad=1)
finalize(fig, OUT / "Fig0_graphical_abstract_directionA_20261202", formats=("png", "pdf", "svg"), dpi=600)
print("FIG0_DIRECTIONA_SAVED")