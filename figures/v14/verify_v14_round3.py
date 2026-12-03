#!/usr/bin/env python3
"""V14 verification round 3: render audit.

Rebuilds every figure in-memory (no files written) and audits the rendered
text artists:
  1. every visible text >= 7 pt;
  2. every text bbox inside the figure bbox (1 pt tolerance);
  3. no pairwise text overlap (intersection / min-area > 0.10 flagged);
  4. PNG deliverables exist at the declared 300 / 600 dpi sizes.
"""
from __future__ import annotations

import struct
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib.text import Text

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import build_v14_figures as b

FAIL = []
N_TEXT = 0


def png_size(path):
    with open(path, "rb") as f:
        head = f.read(33)
    w, h = struct.unpack(">II", head[16:24])
    return w, h


def audit(fig, name):
    global N_TEXT
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    fw, fh = fig.bbox.width, fig.bbox.height
    # stale tick labels (kept on tick objects after limit changes) are not
    # drawn; exclude them from the audit
    active, alltick = set(), set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            vmin, vmax = sorted(axis.get_view_interval())
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                alltick.update([tick.label1, tick.label2])
                if vmin <= tick.get_loc() <= vmax:
                    active.update([tick.label1, tick.label2])
    stale = alltick - active
    texts = []
    for t in fig.findobj(match=Text):
        if t in stale:
            continue
        if not t.get_visible() or not t.get_text().strip():
            continue
        if t.get_text() in ("", " "):
            continue
        fs = t.get_fontsize()
        N_TEXT += 1
        if fs < 7.0:
            FAIL.append(f"{name}: font {fs:.1f}pt < 7pt: {t.get_text()[:40]!r}")
        bb = t.get_window_extent(renderer=renderer)
        if (bb.x0 < -1 or bb.y0 < -1 or bb.x1 > fw + 1 or bb.y1 > fh + 1):
            ax = t.axes
            pos = tuple(round(v, 3) for v in ax.get_position().bounds) if ax else None
            FAIL.append(f"{name}: text out of figure bounds: "
                        f"{t.get_text()[:40]!r} bbox=({bb.x0:.0f},{bb.y0:.0f},"
                        f"{bb.x1:.0f},{bb.y1:.0f}) fig=({fw:.0f},{fh:.0f}) "
                        f"axes={pos}")
        texts.append((t.get_text(), bb))
    for i in range(len(texts)):
        ti, bi = texts[i]
        for j in range(i + 1, len(texts)):
            tj, bj = texts[j]
            ix = max(0.0, min(bi.x1, bj.x1) - max(bi.x0, bj.x0))
            iy = max(0.0, min(bi.y1, bj.y1) - max(bi.y0, bj.y0))
            inter = ix * iy
            if inter <= 0:
                continue
            amin = min(bi.width * bi.height, bj.width * bj.height)
            if amin > 0 and inter / amin > 0.10:
                FAIL.append(f"{name}: text overlap {inter / amin:.2f}: "
                            f"{ti[:32]!r} @({bi.x0:.0f},{bi.y0:.0f}) vs "
                            f"{tj[:32]!r} @({bj.x0:.0f},{bj.y0:.0f})")


def main():
    captured = {}
    orig_save = b.save

    def capture(fig, basename, here):
        audit(fig, basename)
        captured[basename] = True
        import matplotlib.pyplot as plt
        plt.close(fig)

    b.save = capture
    b.fig1()
    b.fig2()
    b.fig3()
    b.fig4()
    b.fig5()
    b.save = orig_save
    assert len(captured) == 5

    # dpi / size audit of the saved PNGs (7.2in wide canvases + tight bbox)
    for base in ["Figure1_rgs_v3_multisurface", "Figure2_ablations_degeneracy",
                 "Figure3_external", "Figure4_ctc_certificates",
                 "Figure5_gate_increment"]:
        w3, h3 = png_size(HERE / f"{base}.png")
        w6, h6 = png_size(HERE / f"{base}_600dpi.png")
        if abs(w6 / w3 - 2.0) > 0.02 or abs(h6 / h3 - 2.0) > 0.02:
            FAIL.append(f"{base}: 600dpi PNG not 2x the 300dpi PNG")
        if w3 < 2000:
            FAIL.append(f"{base}: 300dpi PNG width {w3} < 2000px")
        print(f"{base}: png300 {w3}x{h3}, png600 {w6}x{h6}")

    print(f"round3: {N_TEXT} text artists audited, {len(FAIL)} issues")
    for f in FAIL:
        print("ISSUE:", f)
    return 1 if FAIL else 0


if __name__ == "__main__":
    raise SystemExit(main())