#!/usr/bin/env python3
"""Pre-registered position-cluster split builder (identity-only, no labels).

DAS-v1 Tier-2b fresh-inventory confirmatory run requires >=30 test clusters
(position clusters), dev boundary-cut audit before test, k=16 / round-9.
Split is deterministic SHA256 position-hash, frozen seed, assigned BEFORE any
label access. Cluster unit = UniProt position (mirrors DAS-v1 frozen position
cluster bootstrap unit). FGFR2 uses one library-level split shared by all 13
score sets (same variant library => cross-drug surfaces are NOT independent).
Standard library only. No GPU.
"""
import csv, json, hashlib, os
from collections import defaultdict

ROOT = os.path.dirname(os.path.abspath(__file__))
MAN = os.path.join(ROOT, "manifests")
SPLIT_SEED = 20261206
TRAIN_CUT = 0.6
DEV_CUT = 0.8
MIN_TEST_CLUSTERS = 30

def u01(seed, surface_id, pos):
    h = hashlib.sha256(f"{seed}|{surface_id}|{pos}".encode()).hexdigest()
    return int(h, 16) / float(1 << 256)

def assign(pos, surface_id):
    u = u01(SPLIT_SEED, surface_id, pos)
    return "train" if u < TRAIN_CUT else ("dev" if u < DEV_CUT else "test")

def load_positions(tsv, poscol):
    pos_rows = defaultdict(int)
    with open(os.path.join(ROOT, tsv), newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pos_rows[int(r[poscol])] += 1
    return pos_rows

def build_surface(surface_id, tsv, poscol, n_rows_expected):
    pos_rows = load_positions(tsv, poscol)
    assert sum(pos_rows.values()) == n_rows_expected, (surface_id, sum(pos_rows.values()), n_rows_expected)
    split = {}
    counts = {"train": {"positions": 0, "rows": 0}, "dev": {"positions": 0, "rows": 0}, "test": {"positions": 0, "rows": 0}}
    for pos in sorted(pos_rows):
        a = assign(pos, surface_id)
        split[pos] = a
        counts[a]["positions"] += 1
        counts[a]["rows"] += pos_rows[pos]
    out_tsv = os.path.join(MAN, f"split_{surface_id}.tsv")
    with open(out_tsv, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["uniprot_pos", "split", "n_rows", "hash_u01"])
        for pos in sorted(split):
            w.writerow([pos, split[pos], pos_rows[pos], f"{u01(SPLIT_SEED, surface_id, pos):.12f}"])
    return {
        "surface_id": surface_id, "cluster_unit": "uniprot_position",
        "split_seed": SPLIT_SEED, "train_cut": TRAIN_CUT, "dev_cut": DEV_CUT,
        "hash_rule": "u01 = int(sha256(f'{seed}|{surface_id}|{pos}'),16)/2**256; train<0.6<=dev<0.8<=test",
        "n_positions": len(split), "n_rows": sum(pos_rows.values()),
        "counts": counts, "test_clusters_ge_30": counts["test"]["positions"] >= MIN_TEST_CLUSTERS,
        "split_tsv": f"manifests/split_{surface_id}.tsv",
        "split_tsv_sha256": hashlib.sha256(open(out_tsv, "rb").read()).hexdigest(),
        "position_assignment": {str(p): split[p] for p in sorted(split)},
    }

def main():
    idman = json.load(open(os.path.join(MAN, "identity_manifest.json")))
    fg = idman["fgfr2"]["per_set"]["00001329-a-3"]
    met = idman["met"]
    surfaces = {}
    surfaces["fgfr2_P21802_461_780"] = build_surface(
        "fgfr2_P21802_461_780", fg["identity_tsv"], "uniprot_pos", fg["n_rows"])
    surfaces["met_P08581_1059_1345"] = build_surface(
        "met_P08581_1059_1345", met["identity_tsv"], "uniprot_pos", met["n_rows"])
    manifest = {
        "schema_version": "1.0",
        "built_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat(),
        "discipline": "identity-only position-hash split frozen before any label access; no label parsed",
        "min_test_clusters_required": MIN_TEST_CLUSTERS,
        "fgfr2_library_split_shared_by_all_13_sets": True,
        "surfaces": surfaces,
    }
    json.dump(manifest, open(os.path.join(MAN, "split_manifest.json"), "w"), indent=1)
    for sid, s in surfaces.items():
        c = s["counts"]
        print(f"{sid}: positions={s['n_positions']} rows={s['n_rows']} "
              f"train={c['train']['positions']}p/{c['train']['rows']}r "
              f"dev={c['dev']['positions']}p/{c['dev']['rows']}r "
              f"test={c['test']['positions']}p/{c['test']['rows']}r "
              f"test>=30={s['test_clusters_ge_30']}")

if __name__ == "__main__":
    main()