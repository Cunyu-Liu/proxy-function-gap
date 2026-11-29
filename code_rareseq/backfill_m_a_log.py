#!/usr/bin/env python3
"""Backfill M-A selection runs into the append-only experiment log.

m_a_residual.py did not integrate RunLogger (contract gap); completed configs are
recorded here from their saved train_metrics.json, explicitly marked as backfill.
Future runs log directly. Idempotent: skips run_ids already present.
"""
import hashlib
import json
import os
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from e1_locked_logger import E1RunLogger

BASE = "/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/m_a_functional_calibration_v1"
LOG = "/home/ProxyFunctionGap/logs/experiments.jsonl"
CODE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "m_a_residual.py")

existing = set()
with open(LOG) as f:
    for line in f:
        try:
            existing.add(json.loads(line).get("run_id"))
        except Exception:
            pass

sha = hashlib.sha256(open(CODE, "rb").read()).hexdigest()
lg = E1RunLogger(LOG, "M_A", "functional-calibration")
added = 0
for tag in sorted(os.listdir(BASE)):
    d = os.path.join(BASE, tag)
    tm = os.path.join(d, "train_metrics.json")
    if not os.path.isfile(tm):
        te = os.path.join(d, "test_metrics.tsv")
        if os.path.isfile(te):
            rid = f"M_A-{tag}-backfill"
            if rid in existing:
                continue
            mt = datetime.fromtimestamp(os.path.getmtime(te), tz=timezone.utc).isoformat()
            lg.rec = {
                "run_id": rid, "stage": "M_A", "kind": "functional-calibration",
                "start_utc": mt, "end_utc": mt, "host": os.uname().nodename[:6],
                "config": {"fold": 0, "tracks": "neg1c,neg2", "tag": tag, "skip_test": False},
                "seed": 0, "data_version": "e0-v2-id90-strict3train-main",
                "inputs": [BASE], "code_version": sha,
                "status": "completed", "metrics": {"test_metrics_file": te}, "outputs": [d],
                "notes": "BACKFILL: first unselected M-A run (rank8 shrink1); metrics in test_metrics.tsv; "
                         "trainer lacked RunLogger integration; timestamp is file mtime approximation.",
            }
            lg._append()
            added += 1
            print("BACKFILLED", rid, "(test-run)")
        continue
    rid = f"M_A-{tag}-backfill"
    if rid in existing:
        continue
    m = json.load(open(tm))
    mt = datetime.fromtimestamp(os.path.getmtime(tm), tz=timezone.utc).isoformat()
    parts = tag.split("_")
    trk = parts[1] if len(parts) > 2 and parts[1] in ("neg1c", "neg2") else "neg1c,neg2"
    lg.rec = {
        "run_id": rid, "stage": "M_A", "kind": "functional-calibration",
        "start_utc": mt, "end_utc": mt, "host": os.uname().nodename[:6],
        "config": {"fold": 0, "tracks": trk, "rank": m.get("rank"), "shrink": m.get("shrink"),
                   "seed": 0, "skip_test": not os.path.isfile(os.path.join(d, "test_metrics.tsv")),
                   "min_delta": 0.001, "tag": tag},
        "seed": 0, "data_version": "e0-v2-id90-strict3train-main",
        "inputs": [BASE], "code_version": sha,
        "status": "completed", "metrics": m, "outputs": [d],
        "notes": "BACKFILL from train_metrics.json: trainer lacked RunLogger integration; "
                 "timestamps are file mtime approximations. Selection driver log: "
                 "/home/ProxyFunctionGap/logs/m_a_select_driver.log",
    }
    lg._append()
    added += 1
    print("BACKFILLED", rid, "val_tail_auprc=", m.get("val_tail_auprc"))
print("M_A_BACKFILL_DONE added=", added)