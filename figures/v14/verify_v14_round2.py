#!/usr/bin/env python3
"""V14 verification round 2: deterministic rebuild.

Runs build_v14_figures.py twice more and requires every deliverable
(PDF/SVG/PNG300/PNG600), v14_plot_data.json and both manifests to be
byte-identical across runs (fixed metadata / hashsalt, no timestamps).
"""
from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = []
for base in ["Figure1_rgs_v3_multisurface", "Figure2_ablations_degeneracy",
             "Figure3_external", "Figure4_ctc_certificates",
             "Figure5_gate_increment"]:
    FILES += [f"{base}.pdf", f"{base}.svg", f"{base}.png", f"{base}_600dpi.png"]
FILES += ["v14_plot_data.json", "source_manifest_v14.json",
          "figure_manifest_v14.json"]


def hashes():
    return {f: hashlib.sha256((HERE / f).read_bytes()).hexdigest()
            for f in FILES}


def main():
    h0 = hashes()
    for run in (1, 2):
        r = subprocess.run([sys.executable, str(HERE / "build_v14_figures.py")],
                           capture_output=True, text=True, cwd=HERE)
        if r.returncode != 0:
            print(f"rebuild {run} failed:\n{r.stdout}\n{r.stderr}")
            return 1
        h = hashes()
        diff = [f for f in FILES if h[f] != h0[f]]
        if diff:
            print(f"rebuild {run}: NON-DETERMINISTIC files: {diff}")
            return 1
        print(f"rebuild {run}: all {len(FILES)} deliverables byte-identical")
    print("round2: PASS (deterministic rebuild, 2 extra runs)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())