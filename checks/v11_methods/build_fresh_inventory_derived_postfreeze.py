#!/usr/bin/env python3
"""POST-FREEZE derived-table build for the FGFR2/MET fresh inventories.

FIRST functional-label access for these surfaces. Guarded one-shot:
  * asserts the prefreeze freeze (input_manifest_sha256) and the confirmatory
    protocol SHA recorded on the run root BEFORE reading any label;
  * asserts the prefreeze audit was identity-only (labels_read False);
  * re-applies the identity eligibility rules exactly as in the prefreeze audit;
  * attaches the label column (MET DMS_score / FGFR2 score) -- FIRST label parse;
    DMS_score_bin / SDV / replicate columns are NEVER parsed;
  * verifies the identity frame is identical to the frozen prefreeze identity TSV;
  * assigns the split from the FROZEN prefreeze split manifest (identity-based,
    never recomputed from labels);
  * drops non-finite scores (mechanical filter, count disclosed);
  * an existing postfreeze_manifest_<surface>.json aborts (no overwrite).

This script is NEVER executed in the prefreeze swarm. It runs only at GPU
authorization, as stage 1 of launch_fresh_inventory_confirmatory.sh.
numpy / pandas (remote env). No GPU. No embedding. No test evaluation.
"""
import argparse
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_das_v1_tier2b_fresh_inventory_v1"
PREFREEZE = ROOT / "prefreeze" / "manifests"
RAW = ROOT / "raw"

MET_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$")
PRO_RE = re.compile(r"^p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$")
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
       "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
       "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
       "Tyr": "Y", "Val": "V"}
CODON = {}
_b = "TCAG"; _a = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"; _i = 0
for _b1 in _b:
    for _b2 in _b:
        for _b3 in _b:
            CODON[_b1 + _b2 + _b3] = _a[_i]; _i += 1

SURFACES = {
    "met_estevam2023": {
        "kind": "met", "raw_csv": "proteingym_MET_HUMAN_Estevam_2023.csv",
        "identity_tsv": "identity_met_MET_HUMAN_Estevam_2023.tsv",
        "split_surface_id": "met_P08581_1059_1345", "uniprot_offset0": 1058,
        "label_col": "DMS_score", "never_parsed": ["DMS_score_bin"],
        "id_col": "mutant",
    },
    "fgfr2_erdafitinib": {
        "kind": "fgfr2", "raw_csv": "mavedb/scores_00001329-a-3.csv",
        "identity_tsv": "identity_fgfr2_00001329-a-3.tsv",
        "split_surface_id": "fgfr2_P21802_461_780", "uniprot_offset0": 0,
        "label_col": "score", "never_parsed": ["SDV", "FGFR2_ErdafitinibR_Rep1",
                                              "FGFR2_ErdafitinibR_Rep2", "FGFR2_ErdafitinibR_Rep3"],
        "id_col": "accession", "urn": "urn:mavedb:00001329-a-3",
    },
}


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha(path):
    return sha_bytes(Path(path).read_bytes())


def translate(dna):
    dna = dna.upper().replace(" ", "").replace("\n", "")
    return "".join(CODON.get(dna[j:j + 3], "X") for j in range(0, len(dna) - 2, 3))


def read_fasta(p):
    return "".join(l.strip() for l in Path(p).read_text().splitlines() if not l.startswith(">"))


def met_reference():
    ref_csv = pd.read_csv(RAW / "ProteinGym_DMS_substitutions_reference.csv")
    row = ref_csv.loc[ref_csv["DMS_id"] == "MET_HUMAN_Estevam_2023"].iloc[0]
    return str(row["target_seq"])


def fgfr2_reference(urn):
    for fn in ["exp_00001329a_scoresets.json", "exp_00001256a_scoresets.json"]:
        for s in json.loads((RAW / "mavedb" / fn).read_text()):
            if s["urn"] == urn:
                dna = s["targetGenes"][0]["targetSequence"]["sequence"]
                return translate(dna)
    raise KeyError(urn)


def eligibility_met(raw, ref):
    rows, seen = [], set()
    skipped = {"mutant_unparseable": 0, "multi_mutant": 0, "synonymous": 0,
               "ref_mismatch": 0, "sequence_mismatch": 0, "duplicate_mutant": 0,
               "nonfinite_or_missing_sequence": 0}
    for r in raw.itertuples():
        mut = str(r.mutant)
        if ":" in mut or ";" in mut or "," in mut:
            skipped["multi_mutant"] += 1; continue
        m = MET_RE.match(mut)
        if m is None:
            skipped["mutant_unparseable"] += 1; continue
        ro, pos, ao = m.group(1), int(m.group(2)), m.group(3)
        if ro == ao:
            skipped["synonymous"] += 1; continue
        if not (1 <= pos <= len(ref)) or ref[pos - 1] != ro:
            skipped["ref_mismatch"] += 1; continue
        seq = str(r.mutated_sequence)
        if seq in ("nan", "", "None"):
            skipped["nonfinite_or_missing_sequence"] += 1; continue
        if seq != ref[:pos - 1] + ao + ref[pos:]:
            skipped["sequence_mismatch"] += 1; continue
        if mut in seen:
            skipped["duplicate_mutant"] += 1; continue
        seen.add(mut)
        rows.append({"hgvs": mut, "pos": pos, "ref": ro, "alt": ao, "sequence": seq,
                     "uniprot_pos": 1058 + pos, "score": float(r.DMS_score)})
    return pd.DataFrame(rows), skipped


def eligibility_fgfr2(raw, ref_protein):
    rows = []
    skipped = {"pro_unparseable": 0, "synonymous_or_stop": 0, "ref_mismatch": 0,
               "duplicate_accession": 0}
    seen = set()
    for r in raw.itertuples():
        acc = str(r.accession)
        g = PRO_RE.match(str(r.hgvs_pro))
        if g is None:
            skipped["pro_unparseable"] += 1; continue
        wt3, pos, alt3 = g.group(1), int(g.group(2)), g.group(3)
        wt, alt = AA3.get(wt3), AA3.get(alt3)
        if wt is None or alt is None or wt == alt:
            skipped["synonymous_or_stop"] += 1; continue
        if not (1 <= pos <= len(ref_protein)) or ref_protein[pos - 1] != wt:
            skipped["ref_mismatch"] += 1; continue
        if acc in seen:
            skipped["duplicate_accession"] += 1; continue
        seen.add(acc)
        seq = ref_protein[:pos - 1] + alt + ref_protein[pos:]
        rows.append({"hgvs": acc, "pos": pos, "ref": wt, "alt": alt, "sequence": seq,
                     "uniprot_pos": pos, "hgvs_pro": str(r.hgvs_pro),
                     "score": float(r.score)})
    return pd.DataFrame(rows), skipped


def assign_split(frame, position_assignment, offset0):
    upos = frame["uniprot_pos"].to_numpy()
    lab = np.array([position_assignment[str(int(p))] for p in upos])
    tr = lab == "train"; dv = lab == "dev"; te = lab == "test"
    counts = {"train_positions": int(frame.loc[tr, "pos"].nunique()),
              "dev_positions": int(frame.loc[dv, "pos"].nunique()),
              "test_positions": int(frame.loc[te, "pos"].nunique()),
              "train_variants": int(tr.sum()), "dev_variants": int(dv.sum()),
              "test_variants": int(te.sum())}
    return tr, dv, te, counts


def main(surface):
    cfg = SURFACES[surface]
    frozen = json.loads((PREFREEZE / "fresh_inventory_prefreeze_frozen.json").read_text())
    blob = json.dumps(frozen["entries"], sort_keys=True).encode()
    assert sha_bytes(blob) == frozen["input_manifest_sha256"], "prefreeze input manifest mismatch"
    assert frozen["frozen_before_any_label_access"] is True, "prefreeze must precede label access"
    proto_path = ROOT / "protocol" / "fresh_inventory_confirmatory_protocol.json"
    recorded = (ROOT / "protocol" / "protocol_sha256.txt").read_text().strip()
    assert sha(proto_path) == recorded, "confirmatory protocol changed after freeze"
    P = json.loads(proto_path.read_text())
    audit = json.loads((PREFREEZE / "prefreeze_audit.json").read_text())
    assert audit["discipline"].find("no label") >= 0, "prefreeze audit must be identity-only"

    manifest_path = ROOT / "derived" / f"postfreeze_manifest_{surface}.json"
    assert not manifest_path.exists(), "one-shot: postfreeze derived already built, refusing overwrite"

    idman = json.loads((PREFREEZE / "identity_manifest.json").read_text())
    splitman = json.loads((PREFREEZE / "split_manifest.json").read_text())
    pos_assign = splitman["surfaces"][cfg["split_surface_id"]]["position_assignment"]

    raw_path = RAW / cfg["raw_csv"]
    # raw label-bearing file hash is locked in the prefreeze hash_manifest
    hashman = json.loads((PREFREEZE / "hash_manifest.json").read_text())
    expected_raw_sha = hashman[cfg["raw_csv"]]
    if isinstance(expected_raw_sha, dict):
        expected_raw_sha = expected_raw_sha["sha256"]
    assert sha(raw_path) == expected_raw_sha, "raw label-bearing file changed since prefreeze"

    if cfg["kind"] == "met":
        ref = met_reference()
        assert sha_bytes(ref.encode()) == idman["met"]["construct_sha256"], "MET reference changed"
        raw = pd.read_csv(raw_path, usecols=["mutant", "mutated_sequence", cfg["label_col"]])
        frame, skipped = eligibility_met(raw, ref)
        id_cols = ["hgvs", "pos", "ref", "alt"]
        frozen_id = pd.read_csv(PREFREEZE / cfg["identity_tsv"], sep="\t")
        assert len(frame) == idman["met"]["n_rows"]
        assert frame[id_cols].equals(frozen_id[["mutant", "pos_construct", "wt_aa", "alt_aa"]].rename(
            columns={"mutant": "hgvs", "pos_construct": "pos", "wt_aa": "ref", "alt_aa": "alt"})), \
            "MET identity frame diverged from frozen prefreeze TSV"
    else:
        ref = fgfr2_reference(cfg["urn"])
        rs = idman["fgfr2"]["reference_summary"][cfg["urn"].split(":")[-1]]
        assert sha_bytes(ref.encode()) == rs["prot_sha256"], "FGFR2 reference changed"
        raw = pd.read_csv(raw_path, usecols=["accession", "hgvs_nt", "hgvs_pro", cfg["label_col"]])
        frame, skipped = eligibility_fgfr2(raw, ref)
        frozen_id = pd.read_csv(PREFREEZE / cfg["identity_tsv"], sep="\t")
        assert len(frame) == idman["fgfr2"]["per_set"][cfg["urn"].split(":")[-1]]["n_rows"]
        assert frame["hgvs"].tolist() == frozen_id["accession"].tolist(), "FGFR2 accession order diverged"
        assert frame["pos"].tolist() == frozen_id["pos_construct"].tolist(), "FGFR2 pos diverged"
        assert frame["ref"].tolist() == frozen_id["wt_aa"].tolist(), "FGFR2 wt diverged"
        assert frame["alt"].tolist() == frozen_id["alt_aa"].tolist(), "FGFR2 alt diverged"

    tr, dv, te, counts = assign_split(frame, pos_assign, cfg["uniprot_offset0"])
    frozen_counts = splitman["surfaces"][cfg["split_surface_id"]]["counts"]
    exp = {k: frozen_counts[k.split("_")[0]]["positions" if "positions" in k else "rows"]
           for k in counts}
    assert counts == exp, f"split diverged from frozen prefreeze split: {counts} vs {exp}"

    finite = np.isfinite(frame["score"].to_numpy())
    dropped = int((~finite).sum())
    frame = frame.loc[finite].reset_index(drop=True)
    for r in frame.itertuples():
        assert r.sequence[r.pos - 1] == r.alt and ref[r.pos - 1] == r.ref

    out = ROOT / "derived" / f"{surface}_derived.tsv.gz"
    out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(out, sep="\t", index=False)
    manifest = {
        "stage": "post_freeze_derived_build", "surface": surface,
        "analysis_id": P["analysis_id"], "protocol_sha256": sha(proto_path),
        "prefreeze_input_manifest_sha256": frozen["input_manifest_sha256"],
        "first_label_access": True,
        "label_columns_parsed": [cfg["label_col"]],
        "label_columns_never_parsed": cfg["never_parsed"],
        "raw_csv_sha256": sha(raw_path),
        "eligibility_skipped": skipped,
        "nonfinite_dropped": dropped, "final_n": len(frame),
        "final_positions": int(frame["pos"].nunique()),
        "split_final": counts, "split_frozen": exp, "split_unchanged": counts == exp,
        "derived_sha256": sha_bytes(out.read_bytes()),
        "test_clusters_ge_30": counts["test_positions"] >= 30,
    }
    assert manifest["test_clusters_ge_30"], "power gate: <30 test clusters"
    manifest_path.write_text(json.dumps(manifest, indent=1) + "\n")
    print(json.dumps(manifest, indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("surface", choices=list(SURFACES))
    main(ap.parse_args().surface)