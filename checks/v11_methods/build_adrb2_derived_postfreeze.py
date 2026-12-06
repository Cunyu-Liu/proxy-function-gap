#!/usr/bin/env python3
"""POST-FREEZE derived-table build for ADRB2: first functional-label access for this surface.

Asserts the frozen protocol SHA (both the checks-side record and the run-root record),
re-applies the identity eligibility rules exactly as in the pre-freeze audit, attaches
the DMS_score column (FIRST label parse, post-freeze only), drops non-finite scores
(mechanical filter, count disclosed), and verifies the identity frame is identical to
the pre-freeze variants-only table. DMS_score_bin is never parsed.

One-shot: an existing postfreeze_manifest.json aborts the build (no overwrite).
"""
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_prospective_double_arm_adrb2_v1"
HERE = Path(__file__).resolve().parent
ASSAY = "ADRB2_HUMAN_Jones_2020"
MUT_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$")


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha(path):
    return sha_bytes(Path(path).read_bytes())


def main():
    proto_path = HERE / "prospective_double_arm_adrb2_frozen_protocol.json"
    digest = sha_bytes(proto_path.read_bytes())
    recorded_here = (HERE / "protocol_adrb2_sha256.txt").read_text().strip()
    recorded_root = (ROOT / "protocol/protocol_sha256.txt").read_text().strip()
    assert digest == recorded_here == recorded_root, "protocol changed after freeze"
    P = json.loads(proto_path.read_text())
    audit = json.loads((ROOT / "protocol/prefrozen_audit_adrb2.json").read_text())
    assert audit["labels_read"] is False, "prefreeze audit must be identity-only"

    manifest_path = ROOT / "derived/postfreeze_manifest.json"
    assert not manifest_path.exists(), "one-shot: postfreeze derived already built, refusing overwrite"

    ref = "".join(l.strip() for l in (ROOT / "raw/adrb2_target_seq.fasta").read_text().splitlines()
                  if not l.startswith(">"))
    assert sha_bytes(ref.encode()) == P["surface"]["reference"]["sequence_sha256"]
    assert sha(ROOT / "raw/adrb2_target_seq.fasta") == P["surface"]["reference"]["fasta_file_sha256"]

    raw_path = ROOT / "raw" / (ASSAY + ".csv")
    assert sha(raw_path) == P["surface"]["raw_csv_sha256"], "raw assay CSV changed"
    raw = pd.read_csv(raw_path, usecols=["mutant", "mutated_sequence", "DMS_score"])
    assert len(raw) == audit["raw_rows"]

    rows, seen = [], set()
    skipped = {"mutant_unparseable": 0, "multi_mutant": 0, "synonymous": 0,
               "ref_mismatch": 0, "sequence_mismatch": 0, "duplicate_mutant": 0,
               "nonfinite_or_missing_sequence": 0}
    for r in raw.itertuples():
        mut = str(r.mutant)
        if ":" in mut or ";" in mut or "," in mut:
            skipped["multi_mutant"] += 1
            continue
        m = MUT_RE.match(mut)
        if m is None:
            skipped["mutant_unparseable"] += 1
            continue
        ro, pos, ao = m.group(1), int(m.group(2)), m.group(3)
        if ro == ao:
            skipped["synonymous"] += 1
            continue
        if not (1 <= pos <= len(ref)) or ref[pos - 1] != ro:
            skipped["ref_mismatch"] += 1
            continue
        seq = str(r.mutated_sequence)
        if seq in ("nan", "", "None"):
            skipped["nonfinite_or_missing_sequence"] += 1
            continue
        if seq != ref[:pos - 1] + ao + ref[pos:]:
            skipped["sequence_mismatch"] += 1
            continue
        if mut in seen:
            skipped["duplicate_mutant"] += 1
            continue
        seen.add(mut)
        rows.append({"hgvs": mut, "pos": pos, "ref": ro, "alt": ao, "sequence": seq,
                     "score": float(r.DMS_score)})
    frame = pd.DataFrame(rows).sort_values("hgvs").reset_index(drop=True)
    assert skipped == audit["skipped"], f"eligibility counts diverged from prefreeze audit: {skipped}"
    assert len(frame) == audit["kept_missense"]

    vo = pd.read_csv(ROOT / "derived/adrb2_variants_only.tsv.gz", sep="\t")
    assert sha(ROOT / "derived/adrb2_variants_only.tsv.gz") == P["surface"]["variants_only_sha256"]
    id_cols = ["hgvs", "pos", "ref", "alt", "sequence"]
    assert frame[id_cols].equals(vo[id_cols]), "identity frame diverged from pre-freeze audit"

    finite = np.isfinite(frame["score"].to_numpy())
    dropped = int((~finite).sum())
    frame = frame.loc[finite].reset_index(drop=True)
    for r in frame.itertuples():
        assert r.sequence[r.pos - 1] == r.alt and ref[r.pos - 1] == r.ref

    salt = P["surface"]["split"]["salt"]
    positions = sorted(frame["pos"].unique(),
                       key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    n = len(positions)
    n_train, n_dev = int(round(n * 0.7)), int(round(n * 0.15))
    train_p = set(positions[:n_train])
    dev_p = set(positions[n_train:n_train + n_dev])
    tr = frame["pos"].isin(train_p).to_numpy()
    dv = frame["pos"].isin(dev_p).to_numpy()
    te = ~(tr | dv)
    split = {"train_positions": len(train_p), "dev_positions": len(dev_p),
             "test_positions": int(frame.loc[te, "pos"].nunique()),
             "train_variants": int(tr.sum()), "dev_variants": int(dv.sum()),
             "test_variants": int(te.sum())}

    out = ROOT / "derived/adrb2_derived.tsv.gz"
    frame.to_csv(out, sep="\t", index=False)
    manifest = {
        "stage": "post_freeze_derived_build",
        "analysis_id": P["analysis_id"],
        "protocol_sha256": digest,
        "first_label_access": True,
        "label_columns_parsed": ["DMS_score"],
        "label_columns_never_parsed": ["DMS_score_bin"],
        "raw_csv_sha256": sha(raw_path),
        "nonfinite_dropped": dropped,
        "final_n": len(frame),
        "final_positions": int(frame["pos"].nunique()),
        "split_final": split,
        "split_prefrozen_identity": audit["split"],
        "split_unchanged": split == audit["split"],
        "feasibility": {"final_n_ge_1000": len(frame) >= 1000,
                        "dev_ge_200": split["dev_variants"] >= 200,
                        "test_ge_417": split["test_variants"] >= 417},
        "derived_sha256": sha_bytes(out.read_bytes()),
        "score_min": float(frame["score"].min()),
        "score_max": float(frame["score"].max()),
    }
    assert all(manifest["feasibility"].values()), manifest
    manifest_path.write_text(json.dumps(manifest, indent=1) + "\n")
    print(json.dumps(manifest, indent=1))


if __name__ == "__main__":
    main()