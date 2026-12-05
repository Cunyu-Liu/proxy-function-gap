#!/usr/bin/env python3
"""POST-FREEZE derived-table build: first functional-label access for this surface.

Asserts the frozen protocol SHA, re-applies the identity eligibility rules, attaches
the score column, drops non-finite scores (mechanical filter, count disclosed), and
verifies the identity frame is byte-identical to the pre-freeze variants-only table.
"""
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
       "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
       "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
       "Tyr": "Y", "Val": "V"}
HGVS_RE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|=)$")


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def main():
    proto_path = HERE / "prospective_double_arm_frozen_protocol.json"
    digest = sha_bytes(proto_path.read_bytes())
    recorded = (HERE / "protocol_sha256.txt").read_text().strip()
    assert digest == recorded, "protocol changed after freeze"
    P = json.loads(proto_path.read_text())
    audit = json.loads((HERE / "prefrozen_audit.json").read_text())
    ref = "".join(l.strip() for l in (HERE / "O60260.fasta").read_text().splitlines()
                  if not l.startswith(">"))
    assert sha_bytes(ref.encode()) == P["surface"]["reference"]["sequence_sha256"]

    raw = pd.read_csv(HERE / "parkin_mavedb_scores.csv")
    assert sha_bytes((HERE / "parkin_mavedb_scores.csv").read_bytes()) == P["surface"]["raw_csv_sha256"]
    rows, seen = [], set()
    for r in raw.itertuples():
        m = HGVS_RE.match(str(r.hgvs_pro))
        if m is None:
            continue
        r3, pos, a3 = m.groups()
        pos = int(pos)
        if a3 in ("Ter", "=") or a3 not in AA3 or r3 not in AA3:
            continue
        ro, ao = AA3[r3], AA3[a3]
        if not (1 <= pos <= len(ref)) or ref[pos - 1] != ro or ro == ao:
            continue
        if not (str(r.wt_aa) == ro and str(r.position) == str(pos) and str(r.variant_aa) == ao):
            continue
        if r.hgvs_pro in seen:
            continue
        seen.add(r.hgvs_pro)
        rows.append({"hgvs": r.hgvs_pro, "pos": pos, "ref": ro, "alt": ao,
                     "accession": r.accession, "score": float(r.score)})
    frame = pd.DataFrame(rows).sort_values("hgvs").reset_index(drop=True)
    assert len(frame) == audit["kept_missense"]

    vo = pd.read_csv(HERE / "parkin_variants_only.tsv.gz", sep="\t")
    assert frame[["hgvs", "pos", "ref", "alt", "accession"]].equals(
        vo[["hgvs", "pos", "ref", "alt", "accession"]]), "identity frame diverged from pre-freeze audit"

    finite = np.isfinite(frame["score"].to_numpy())
    dropped = int((~finite).sum())
    frame = frame.loc[finite].reset_index(drop=True)
    frame["sequence"] = [ref[:p - 1] + a + ref[p:] for p, a in zip(frame["pos"], frame["alt"])]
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

    out = HERE / "parkin_derived.tsv.gz"
    frame.to_csv(out, sep="\t", index=False)
    manifest = {
        "stage": "post_freeze_derived_build",
        "protocol_sha256": digest,
        "first_label_access": True,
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
    (HERE / "postfreeze_manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    print(json.dumps(manifest, indent=1))


if __name__ == "__main__":
    main()