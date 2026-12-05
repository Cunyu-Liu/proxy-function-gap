#!/usr/bin/env python3
"""Pre-freeze structural audit for Parkin Edinburgh activity surface (labels NOT read).

Reads only identity columns (accession, hgvs_pro, wt_aa, position, variant_aa) of the
MaveDB processed table; the score/FDR columns are never parsed before protocol freeze.
Outputs prefrozen_audit.json + parkin_variants_only.tsv.gz (identity-only derived table).
"""
import hashlib
import json
import re
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
       "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
       "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
       "Tyr": "Y", "Val": "V"}
HGVS_RE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|=)$")
SALT = "20261205parkin"
CODON = {}
BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
i = 0
for b1 in BASES:
    for b2 in BASES:
        for b3 in BASES:
            CODON[b1 + b2 + b3] = AAS[i]
            i += 1


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def read_fasta(path):
    lines = Path(path).read_text().splitlines()
    return "".join(l.strip() for l in lines if not l.startswith(">"))


def main():
    audit = {"surface": "parkin_activity", "urn": "urn:mavedb:00001281-a-2", "gse": "GSE335967",
             "salt": SALT, "labels_read": False}
    raw_path = HERE / "parkin_mavedb_scores.csv"
    audit["raw_csv_sha256"] = sha_bytes(raw_path.read_bytes())
    audit["raw_csv_bytes"] = raw_path.stat().st_size

    ref = read_fasta(HERE / "O60260.fasta")
    audit["uniprot_reference_length"] = len(ref)
    audit["uniprot_reference_sha256"] = sha_bytes(ref.encode())
    audit["uniprot_fasta_file_sha256"] = sha_bytes((HERE / "O60260.fasta").read_bytes())

    meta = json.loads((HERE / "scoreset_meta.json").read_text())
    audit["mavedb_num_variants"] = meta["numVariants"]
    audit["mavedb_license"] = meta["license"]["shortName"]
    tg = meta["targetGenes"][0]
    dna = tg["targetSequence"]["sequence"]
    prot = "".join(CODON[dna[j:j + 3]] for j in range(0, len(dna) - 2, 3))
    audit["target_dna_length"] = len(dna)
    audit["target_translation_stop_terminated"] = prot.endswith("*")
    prot = prot.rstrip("*")
    audit["target_translation_matches_uniprot"] = prot == ref
    audit["uniprot_offset"] = tg["externalIdentifiers"][0]["offset"]

    df = pd.read_csv(raw_path, usecols=["accession", "hgvs_pro", "wt_aa", "position", "variant_aa"],
                     dtype=str)
    audit["raw_rows"] = len(df)
    skipped = {"hgvs_unparseable": 0, "Ter": 0, "synonymous": 0, "ambiguous": 0,
               "ref_mismatch": 0, "identity_col_mismatch": 0, "duplicate_hgvs": 0}
    rows = []
    seen = set()
    for r in df.itertuples():
        m = HGVS_RE.match(str(r.hgvs_pro))
        if m is None:
            skipped["hgvs_unparseable"] += 1
            continue
        r3, pos, a3 = m.groups()
        pos = int(pos)
        if a3 == "Ter":
            skipped["Ter"] += 1
            continue
        if a3 == "=":
            skipped["synonymous"] += 1
            continue
        if a3 not in AA3 or r3 not in AA3:
            skipped["ambiguous"] += 1
            continue
        ro, ao = AA3[r3], AA3[a3]
        if not (1 <= pos <= len(ref)) or ref[pos - 1] != ro:
            skipped["ref_mismatch"] += 1
            continue
        if ro == ao:
            skipped["synonymous"] += 1
            continue
        if not (str(r.wt_aa) == ro and str(r.position) == str(pos)
                and str(r.variant_aa) == ao):
            skipped["identity_col_mismatch"] += 1
            continue
        if r.hgvs_pro in seen:
            skipped["duplicate_hgvs"] += 1
            continue
        seen.add(r.hgvs_pro)
        rows.append({"hgvs": r.hgvs_pro, "pos": pos, "ref": ro, "alt": ao,
                     "accession": r.accession})
    kept = pd.DataFrame(rows).sort_values("hgvs").reset_index(drop=True)
    audit["skipped"] = skipped
    audit["kept_missense"] = len(kept)
    audit["positions"] = int(kept["pos"].nunique())
    audit["position_min"] = int(kept["pos"].min())
    audit["position_max"] = int(kept["pos"].max())
    audit["missing_positions"] = sorted(set(range(1, len(ref) + 1)) - set(kept["pos"]))
    audit["ref_allele_assertions_passed"] = len(kept)

    positions = sorted(kept["pos"].unique(),
                       key=lambda p: hashlib.sha256(f"{SALT}:{p}".encode()).hexdigest())
    n = len(positions)
    n_train = int(round(n * 0.7))
    n_dev = int(round(n * 0.15))
    train_p = set(positions[:n_train])
    dev_p = set(positions[n_train:n_train + n_dev])
    split = np_split = {}
    tr = kept["pos"].isin(train_p)
    dv = kept["pos"].isin(dev_p)
    te = ~(tr | dv)
    split = {"train_positions": len(train_p), "dev_positions": len(dev_p),
             "test_positions": int(kept.loc[te, "pos"].nunique()),
             "train_variants": int(tr.sum()), "dev_variants": int(dv.sum()),
             "test_variants": int(te.sum())}
    audit["split"] = split
    audit["feasibility_dev_ge_200"] = split["dev_variants"] >= 200
    audit["feasibility_test_ge_417"] = split["test_variants"] >= 417

    kept["sequence"] = [ref[:p - 1] + a + ref[p:] for p, a in zip(kept["pos"], kept["alt"])]
    out = HERE / "parkin_variants_only.tsv.gz"
    kept.to_csv(out, sep="\t", index=False)
    audit["variants_only_sha256"] = sha_bytes(out.read_bytes())
    (HERE / "prefrozen_audit.json").write_text(json.dumps(audit, indent=1) + "\n")
    print(json.dumps(audit, indent=1))


if __name__ == "__main__":
    main()