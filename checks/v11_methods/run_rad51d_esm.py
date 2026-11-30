#!/usr/bin/env python3
"""RAD51D ESM2 pretrained-proxy external benefit surface (frozen protocol, tie-robust).

Entry point; execution library esm_common.py; protocol rad51d_esm_frozen_protocol.json.
New model family on the read-only ridge-v1 position-cluster split; NOT a blind test
(test already seen by ridge v1; disclosed in protocol). One-shot test evaluation.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from esm_common import run_surface

if __name__ == "__main__":
    run_surface("rad51d")