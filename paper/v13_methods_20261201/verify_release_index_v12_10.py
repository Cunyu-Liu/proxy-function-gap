#!/usr/bin/env python3
"""Three-round independent hash verification of release_index_v12_10.json (2026-12-03 figure-unification release).

Round 1: hashlib.sha256 (Python stdlib)
Round 2: shasum -a 256 (Perl/coreutils external binary)
Round 3: openssl dgst -sha256 (OpenSSL external binary)

Each round independently recomputes sha256 + byte size for every indexed
artifact, compares against the index, and checks the file still exists. A final
cross-round check requires all three paths to agree per file. Also guards:
index self-hash recorded per round; no duplicate paths; every entry has
non-empty source. Output: release_index_v12_10_verification.json.
"""
import hashlib
import json
import os
import subprocess
from datetime import datetime, timezone

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
INDEX = os.path.join(ROOT, "deliverables/paper/release_index_v12_10.json")
OUT = os.path.join(ROOT, "deliverables/paper/release_index_v12_10_verification.json")


def h_hashlib(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def h_shasum(p):
    r = subprocess.run(["shasum", "-a", "256", p], capture_output=True, text=True, check=True)
    return r.stdout.split()[0]


def h_openssl(p):
    r = subprocess.run(["openssl", "dgst", "-sha256", p], capture_output=True, text=True, check=True)
    return r.stdout.strip().rsplit("=", 1)[1].strip()


ROUNDS = [("round1_hashlib", h_hashlib), ("round2_shasum", h_shasum), ("round3_openssl", h_openssl)]


def main():
    with open(INDEX, encoding="utf-8") as f:
        index = json.load(f)
    arts = index["artifacts"]
    paths = [e["path"] for e in arts]
    assert len(paths) == len(set(paths)), "duplicate paths in index"
    assert all(e.get("source") for e in arts), "entry missing source"

    report = {
        "index": "deliverables/paper/release_index_v12_10.json",
        "verified_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_artifacts": len(arts),
        "rounds": {},
    }
    per_round_hashes = {}
    for name, fn in ROUNDS:
        results = []
        n_fail = 0
        for e in arts:
            p = os.path.join(ROOT, e["path"])
            row = {"path": e["path"]}
            if not os.path.isfile(p):
                row.update(status="FAIL", reason="missing file")
                n_fail += 1
            else:
                got = fn(p)
                size = os.path.getsize(p)
                ok = got == e["sha256"] and size == e["bytes"]
                row.update(status="PASS" if ok else "FAIL",
                           sha256=got, bytes=size,
                           index_sha256=e["sha256"], index_bytes=e["bytes"])
                if not ok:
                    n_fail += 1
            results.append(row)
        per_round_hashes[name] = {r["path"]: r.get("sha256") for r in results}
        report["rounds"][name] = {
            "method": name.split("_", 1)[1],
            "n_checks": len(results),
            "n_fail": n_fail,
            "index_self_sha256": fn(INDEX),
            "all_pass": n_fail == 0,
            "results": results,
        }

    cross = []
    for e in arts:
        vals = {per_round_hashes[rn][e["path"]] for rn, _ in ROUNDS}
        ok = len(vals) == 1 and None not in vals and vals == {e["sha256"]}
        if not ok:
            cross.append({"path": e["path"], "status": "FAIL"})
    report["cross_round_agreement"] = {
        "n_checks": len(arts), "n_fail": len(cross),
        "all_pass": not cross, "failures": cross,
    }
    report["all_pass"] = all(r["all_pass"] for r in report["rounds"].values()) and not cross
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=1)
        f.write("\n")
    for rn, _ in ROUNDS:
        r = report["rounds"][rn]
        print(f"{rn}: {r['n_checks']} checks, {r['n_fail']} fail, index_sha256={r['index_self_sha256'][:16]}…")
    print(f"cross-round: {len(cross)} fail; ALL_PASS={report['all_pass']}")
    print(f"wrote {OUT}")
    if not report["all_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()