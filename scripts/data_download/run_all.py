#!/usr/bin/env python3
"""Run all six external-surface data-availability scripts and aggregate results.

  python3 run_all.py --mode dry-run --out-dir results/dry_run_20261201
  python3 run_all.py --mode audit-local --out-dir results/audit_local_20261201

audit-local default directories point at the frozen local staging copies
(relative to the workspace root); surfaces without a complete local copy are
reported as skipped (their raw hashes are verified read-only on the analysis
server instead — see REPRODUCIBILITY_APLUS_20261201.md).
"""
import argparse
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
SURFACES = ["gba1", "rad51d", "rbm20", "etis", "gse349290", "gse304851"]
DEFAULT_LOCAL = {
    "etis": ROOT / ".pool_staging/etis_staging/data",
    "gse349290": ROOT / ".pool_staging/v11_methods",
    "gse304851": ROOT / ".pool_staging/v11_methods",
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mode", choices=["dry-run", "audit-local"], default="dry-run")
    p.add_argument("--out-dir", default=str(HERE / "results"))
    p.add_argument("--timeout", type=int, default=40)
    args = p.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = {"mode": args.mode, "surfaces": {},
               "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}
    for s in SURFACES:
        script = HERE / f"download_{s}.py"
        out = out_dir / f"{s}_{args.mode.replace('-', '_')}.json"
        cmd = [sys.executable, str(script), "--mode", args.mode,
               "--out", str(out), "--timeout", str(args.timeout)]
        if args.mode == "audit-local":
            local = DEFAULT_LOCAL.get(s)
            if local is None or not local.exists():
                summary["surfaces"][s] = {"skipped": True,
                                          "reason": "no complete local frozen copy; raw hashes verified read-only on the analysis server"}
                continue
            cmd += ["--local", str(local)]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        try:
            result = json.loads(out.read_text())
            summary["surfaces"][s] = {"pass": result["pass"], "n_checks": result["n_checks"],
                                      "n_failed": result["n_failed"], "result_json": str(out)}
        except (OSError, ValueError):
            summary["surfaces"][s] = {"pass": False, "error": proc.stderr[-2000:],
                                      "returncode": proc.returncode}
    ran = [v for v in summary["surfaces"].values() if not v.get("skipped")]
    summary["n_surfaces_run"] = len(ran)
    summary["n_surfaces_pass"] = sum(1 for v in ran if v.get("pass"))
    summary["total_checks"] = sum(v.get("n_checks", 0) for v in ran)
    summary["total_failed"] = sum(v.get("n_failed", 0) for v in ran)
    summary["pass"] = bool(ran) and all(v.get("pass") for v in ran)
    path = out_dir / f"summary_{args.mode.replace('-', '_')}.json"
    path.write_text(json.dumps(summary, indent=1, ensure_ascii=False) + "\n")
    print(json.dumps(summary, indent=1, ensure_ascii=False))
    return 0 if summary["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
