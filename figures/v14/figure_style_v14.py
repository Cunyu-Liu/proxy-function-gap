"""Shared publication style for the V14 main figures (2026-12-03).

House style (replaces the v13 Okabe-Ito board), distilled from the
figures4papers design theory + plot-is-all-you-need gallery references:

  method blue   #0F4D92 (primary) / #3775BA (secondary)
  gain greens   #DDF3DE / #AADCA9 / #8BCF8B
  contrast reds #F6CFCB / #E9A6A1 / #B64342
  neutrals      #CFCECE / #767676 / #4D4D4D
  highlight     #FFD700 (sparingly, single callout)

Rules: Helvetica/Arial stack; top/right spines off; frameless legends;
explicit y-limits; bars with black edges 1.5-3; values annotated directly;
significant = filled, non-significant = hollow; >=7 pt text everywhere;
editable vector text (pdf.fonttype 42, svg.fonttype none); deterministic
rebuild (fixed metadata / hashsalt); tight_layout(pad=2) or explicit axes;
PNG 300 dpi + 600 dpi, PDF and SVG for every figure.
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

P = {
    "blue_main": "#0F4D92",
    "blue_secondary": "#3775BA",
    "green_1": "#DDF3DE",
    "green_2": "#AADCA9",
    "green_3": "#8BCF8B",
    "red_1": "#F6CFCB",
    "red_2": "#E9A6A1",
    "red_strong": "#B64342",
    "neutral": "#CFCECE",
    "neutral_mid": "#767676",
    "neutral_dark": "#4D4D4D",
    "highlight": "#FFD700",
}
INK = "#4D4D4D"
GRID = "#E3E3E3"
WHITE = "#FFFFFF"
BLUE_TINT = "#E9EFF6"
RED_TINT = "#FBEFEE"
GREEN_TINT = "#EFF8EF"

SOFTWARE = "v14-figures-20261203"

BAR_EDGE = dict(edgecolor="black", linewidth=1.5)


def apply_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "font.size": 8,
        "axes.titlesize": 8.5,
        "axes.labelsize": 8,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.5,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.linewidth": 1.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "svg.fonttype": "none",
        "svg.hashsalt": SOFTWARE,
        "pdf.fonttype": 42,
        "pdf.use14corefonts": False,
        "savefig.facecolor": WHITE,
        "figure.facecolor": WHITE,
        "lines.linewidth": 1.2,
        "lines.markersize": 5.5,
        "figure.dpi": 150,
        "mathtext.default": "regular",
    })


def panel_label(ax, letter, dx=-0.14, dy=1.06, fontsize=11):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=fontsize,
            fontweight="bold", va="bottom", ha="left", color=INK)


def clean(ax, grid=False):
    if grid:
        ax.grid(color=GRID, lw=0.5, zorder=0)
        ax.set_axisbelow(True)
    ax.tick_params(length=3, width=0.9)


def sig_kwargs(color, significant, edge=None, lw=1.3):
    """Filled when significant, hollow otherwise (hard style rule)."""
    if significant:
        return dict(markerfacecolor=color, markeredgecolor=edge or color,
                    markeredgewidth=lw)
    return dict(markerfacecolor=WHITE, markeredgecolor=edge or color,
                markeredgewidth=lw)


def draw_ci(ax, x, ci, y, color, significant, marker="o", ms=5.5,
            lw=1.2, cap=0.12, zorder=4, edge=None):
    """Dot-interval mark (gallery oa-tech-pone-0258309-f05): horizontal
    frozen CI + end caps + point estimate; filled = significant."""
    ax.plot([ci[0], ci[1]], [y, y], color=color, lw=lw, zorder=zorder - 1)
    for cx in ci:
        ax.plot([cx, cx], [y - cap, y + cap], color=color, lw=lw,
                zorder=zorder - 1)
    ax.plot(x, y, marker=marker, ms=ms, ls="", color=color, zorder=zorder,
            **sig_kwargs(color, significant, edge=edge))


def value_label(ax, x, y, text, color=INK, dx=0.0, fontsize=7.5, **kw):
    ax.text(x + dx, y, text, va="center", ha="left", fontsize=fontsize,
            color=color, **kw)


def save(fig, basename, here):
    """PDF + SVG + PNG(300) + PNG(600), deterministic metadata."""
    for suffix in ("png", "png600", "pdf", "svg"):
        kw = {"bbox_inches": "tight", "pad_inches": 0.06, "facecolor": WHITE}
        if suffix == "png":
            kw.update(dpi=300, metadata={"Software": SOFTWARE})
            name = f"{basename}.png"
        elif suffix == "png600":
            kw.update(dpi=600, metadata={"Software": SOFTWARE})
            name = f"{basename}_600dpi.png"
        elif suffix == "pdf":
            kw["metadata"] = {"CreationDate": None, "Creator": SOFTWARE,
                              "ModDate": None}
            name = f"{basename}.pdf"
        else:
            kw["metadata"] = {"Date": None}
            name = f"{basename}.svg"
        fig.savefig(here / name, **kw)
    plt.close(fig)