"""Shared publication style for ProxyFunctionGap figures.

Implements the scientific-figure-making house style: semantic palette, frameless
spines (top/right off), sans-serif fallback stack, vector-safe text export.
Import and call apply_publication_style() once before building any figure.
"""
import matplotlib

PALETTE = {
    "blue_main": "#0F4D92",
    "blue_secondary": "#3775BA",
    "green_1": "#DDF3DE", "green_2": "#AADCA9", "green_3": "#8BCF8B",
    "red_1": "#F6CFCB", "red_2": "#E9A6A1", "red_strong": "#B64342",
    "neutral": "#CFCECE", "highlight": "#FFD700",
    "teal": "#42949E", "violet": "#9A4D8E",
    "ink": "#272727", "gray": "#767676", "grid": "#EAEAEA",
}
DEFAULT_COLORS = [PALETTE["blue_main"], PALETTE["green_3"], PALETTE["red_strong"],
                  PALETTE["teal"], PALETTE["violet"], PALETTE["neutral"]]


def apply_publication_style(font_size=16, axes_linewidth=2.2, use_tex=False):
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "font.size": font_size,
        "axes.linewidth": axes_linewidth,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": PALETTE["ink"],
        "axes.labelcolor": PALETTE["ink"],
        "xtick.color": PALETTE["ink"],
        "ytick.color": PALETTE["ink"],
        "text.color": PALETTE["ink"],
        "axes.titlesize": font_size + 1,
        "axes.titleweight": "bold",
        "axes.labelsize": font_size,
        "xtick.labelsize": font_size - 2,
        "ytick.labelsize": font_size - 2,
        "legend.frameon": False,
        "legend.fontsize": font_size - 3,
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "text.usetex": use_tex,
        "axes.grid": False,
    })


def panel_label(ax, letter, x=-0.14, y=1.06, fontsize=22):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=fontsize,
            fontweight="bold", va="bottom", ha="left", color=PALETTE["ink"])


def clean_grid(ax, axis="y"):
    ax.grid(axis=axis, color=PALETTE["grid"], lw=0.8)
    ax.set_axisbelow(True)


def finalize(fig, out_base, formats=("png", "pdf", "svg"), dpi=600, pad=0.06):
    from pathlib import Path
    out_base = Path(out_base)
    out_base.parent.mkdir(parents=True, exist_ok=True)
    saved = []
    for ext in formats:
        p = out_base.with_suffix("." + ext)
        fig.savefig(p, dpi=dpi, bbox_inches="tight", pad_inches=pad,
                    facecolor="white")
        saved.append(p)
    return saved