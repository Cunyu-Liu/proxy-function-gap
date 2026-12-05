#!/usr/bin/env python3
"""Automated render and data audit for Figure 6."""
import hashlib
import json
from pathlib import Path

import fitz
import pandas as pd
from PIL import Image

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DATA = ROOT / "deliverables/reports/docs/gate_head_inventory_benchmark_20261205.csv"
BASE = HERE / "Figure6_gate_head_benchmark"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    frame = pd.read_csv(DATA)
    assert len(frame) == 100
    assert set(frame.inventory) == {"GBA1", "GCK", "Parkin", "RAD51D"}
    assert set(frame.pilot_size) == {50, 100, 200, 400, 600}
    assert set(frame.policy) == {"always_primary", "always_fallback", "utility", "dual", "stable_gate"}
    checks = []
    for inventory in sorted(frame.inventory.unique()):
        part = frame[frame.inventory == inventory]
        for policy in ("utility", "dual", "stable_gate"):
            vals = part[part.policy == policy].sort_values("pilot_size").loss_sd.to_numpy()
            assert len(vals) == 5 and (vals >= 0).all()
            checks.append({"inventory": inventory, "policy": policy, "min": float(vals.min()), "max": float(vals.max())})

    files = [BASE.with_suffix(".pdf"), BASE.with_suffix(".svg"), BASE.with_suffix(".png"), Path(str(BASE) + "_600dpi.png")]
    assert all(p.exists() and p.stat().st_size > 1000 for p in files)
    for p in files:
        if p.suffix == ".png":
            with Image.open(p) as im:
                assert im.width >= 2000 and im.height >= 1400

    doc = fitz.open(files[0])
    text = "\n".join(page.get_text() for page in doc)
    for token in ("GBA1", "GCK", "Parkin", "RAD51D", "utility-only", "dual", "stable-gate", "always-primary", "always-fallback"):
        assert token in text, token
    spans = []
    for page in doc:
        rect = page.rect
        for block in page.get_text("dict")["blocks"]:
            for line in block.get("lines", []):
                for span in line.get("spans", []):
                    if not span["text"].strip():
                        continue
                    x0, y0, x1, y1 = span["bbox"]
                    assert x0 >= -1 and y0 >= -1 and x1 <= rect.width + 1 and y1 <= rect.height + 1, span
                    assert span["size"] >= 6.9, span
                    spans.append(span)
    svg = files[1].read_text()
    assert "<text" in svg and "utility-only" in svg and "stable-gate" in svg
    manifest = {
        "figure": "Figure6_gate_head_benchmark",
        "data_rows": len(frame),
        "data_extrema": checks,
        "files": {p.name: {"bytes": p.stat().st_size, "sha256": sha(p)} for p in files},
        "pdf_text_spans": len(spans),
        "min_font_pt": min(s["size"] for s in spans),
        "all_text_inside_page": True,
        "svg_editable_text": True,
        "all_pass": True,
    }
    (HERE / "Figure6_gate_head_benchmark_manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    print(json.dumps({"all_pass": True, "files": len(files), "spans": len(spans), "min_font_pt": manifest["min_font_pt"]}))


if __name__ == "__main__":
    main()
