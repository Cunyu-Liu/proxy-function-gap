"""Shared publication style for the V13 main figures (2026-12-01).

Hard palette: Okabe-Ito colorblind-safe board.
  blue #0072B2 (primary), vermillion #D55E00, green #009E73,
  purple #CC79A7, orange #E69F00, sky #56B4E9; text gray #4D4D4D.
Significant = filled, non-significant = hollow. Compact Nature-style
multi-panel, lowercase bold panel letters, no baked-in figure titles,
editable vector text (pdf.fonttype 42, svg.fonttype none), deterministic
rebuild (fixed metadata / hashsalt).
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OI = {
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "orange": "#E69F00",
    "sky": "#56B4E9",
}
INK = "#4D4D4D"
GRID = "#D9D9D9"
WHITE = "#FFFFFF"

SOFTWARE = "v13-figures-20261201"


def apply_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8,
        "axes.titlesize": 8,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.linewidth": 0.8,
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
        "lines.markersize": 5,
        "figure.dpi": 150,
        "mathtext.default": "regular",
    })


def panel_label(ax, letter, dx=-0.14, dy=1.06, fontsize=10):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=fontsize,
            fontweight="bold", va="bottom", ha="left", color=INK)


def clean(ax, grid=True):
    if grid:
        ax.grid(color=GRID, lw=0.5, zorder=0)
        ax.set_axisbelow(True)
    ax.tick_params(length=3, width=0.8)


def sig_kwargs(color, significant, edge=None, lw=1.2):
    """Filled when significant, hollow otherwise (hard style rule).

    Returns Line2D-compatible marker kwargs (plot / errorbar / legend).
    """
    if significant:
        return dict(markerfacecolor=color, markeredgecolor=edge or color,
                    markeredgewidth=lw)
    return dict(markerfacecolor=WHITE, markeredgecolor=edge or color,
                markeredgewidth=lw)


def save(fig, basename, here):
    for suffix in ("png", "pdf", "svg"):
        kw = {"bbox_inches": "tight", "pad_inches": 0.06, "facecolor": WHITE}
        if suffix == "png":
            kw.update(dpi=300, metadata={"Software": SOFTWARE})
        elif suffix == "pdf":
            kw["metadata"] = {"CreationDate": None, "Creator": SOFTWARE,
                              "ModDate": None}
        else:
            kw["metadata"] = {"Date": None}
        fig.savefig(here / f"{basename}.{suffix}", **kw)
    plt.close(fig)
