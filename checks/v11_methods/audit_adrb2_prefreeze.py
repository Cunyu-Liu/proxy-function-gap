#!/usr/bin/env python3
"""Pre-freeze structural audit for ProteinGym ADRB2_HUMAN_Jones_2020 (labels NOT read).

Downloads (read-only):
  1. ProteinGym official reference file DMS_substitutions.csv (identity/target_seq only,
     no per-variant labels) -> extract the ADRB2_HUMAN_Jones_2020 row.
  2. The single assay member ADRB2_HUMAN_Jones_2020.csv from the official
     DMS_ProteinGym_substitutions.zip via HTTP range requests (whole zip NOT downloaded).
  3. UniProt P07550 fasta (reference cross-check, identity only).
  4. Crossref record for eLife DOI 10.7554/eLife.54895 (license metadata, aggregate).

Pre-freeze parsing uses ONLY identity columns (mutant, mutated_sequence) via
pandas usecols; DMS_score / DMS_score_bin are NEVER parsed before protocol freeze.
Outputs prefrozen_audit_adrb2.json + adrb2_variants_only.tsv.gz under the run root.
"""
import hashlib
import io
import json
import re
import struct
import sys
import urllib.request
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_prospective_double_arm_adrb2_v1"
RAW = ROOT / "raw"
DERIVED = ROOT / "derived"
ASSAY = "ADRB2_HUMAN_Jones_2020"
SALT = "20261205adrb2"
REF_URL = ("https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/"
           "reference_files/DMS_substitutions.csv")
ZIP_URL = ("https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/"
           "DMS_ProteinGym_substitutions.zip")
UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/P07550.fasta"
CROSSREF_URL = "https://api.crossref.org/works/10.7554/eLife.54895"
MUT_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$")


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def http_get(url, rng=None, timeout=120):
    req = urllib.request.Request(url, headers={"User-Agent": "prospective-audit/1.0"})
    if rng is not None:
        req.add_header("Range", f"bytes={rng[0]}-{rng[1]}")
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read(), dict(r.headers)


def fetch_zip_member(url, member_name):
    """Range-download one zip member without fetching the whole archive."""
    _, hdr = http_get(url, rng=(0, 0))
    head_req = urllib.request.Request(url, method="HEAD",
                                      headers={"User-Agent": "prospective-audit/1.0"})
    with urllib.request.urlopen(head_req, timeout=60) as r:
        total = int(r.headers["Content-Length"])
        accept = r.headers.get("Accept-Ranges", "")
    assert accept == "bytes", f"server does not support range requests: {accept}"
    tail, _ = http_get(url, rng=(max(0, total - 65558), total - 1))
    eocd = tail.rfind(b"PK\x05\x06")
    assert eocd >= 0, "EOCD not found"
    cd_size, cd_off = struct.unpack("<II", tail[eocd + 12:eocd + 20])
    if cd_off == 0xFFFFFFFF or cd_size == 0xFFFFFFFF:
        loc = tail.rfind(b"PK\x06\x07")
        assert loc >= 0, "zip64 EOCD locator not found"
        z64_off = struct.unpack("<Q", tail[loc + 8:loc + 16])[0]
        z64, _ = http_get(url, rng=(z64_off, z64_off + 55))
        assert z64[:4] == b"PK\x06\x06"
        cd_size, cd_off = struct.unpack("<QQ", z64[40:56])
    cd, _ = http_get(url, rng=(cd_off, cd_off + cd_size - 1))
    pos = 0
    entry = None
    while pos < len(cd):
        assert cd[pos:pos + 4] == b"PK\x01\x02"
        (flags, method, mtime, mdate, crc, csize, usize, nlen, elen, clen,
         disk, iattr, eattr, lho) = struct.unpack("<HHHHIIIHHHHHII", cd[pos + 8:pos + 46])
        name = cd[pos + 46:pos + 46 + nlen].decode("utf-8")
        if name == member_name or name.endswith("/" + member_name):
            extra = cd[pos + 46 + nlen:pos + 46 + nlen + elen]
            if csize == 0xFFFFFFFF or usize == 0xFFFFFFFF or lho == 0xFFFFFFFF:
                ep = 0
                while ep < len(extra):
                    hid, hsz = struct.unpack("<HH", extra[ep:ep + 4])
                    if hid == 0x0001:
                        vals = extra[ep + 4:ep + 4 + hsz]
                        vp = 0
                        if usize == 0xFFFFFFFF:
                            usize = struct.unpack("<Q", vals[vp:vp + 8])[0]; vp += 8
                        if csize == 0xFFFFFFFF:
                            csize = struct.unpack("<Q", vals[vp:vp + 8])[0]; vp += 8
                        if lho == 0xFFFFFFFF:
                            lho = struct.unpack("<Q", vals[vp:vp + 8])[0]; vp += 8
                    ep += 4 + hsz
            entry = dict(name=name, method=method, csize=csize, usize=usize,
                         lho=lho, crc=crc)
            break
        pos += 46 + nlen + elen + clen
    assert entry is not None, f"member {member_name} not in central directory"
    lh, _ = http_get(url, rng=(entry["lho"], entry["lho"] + 29))
    assert lh[:4] == b"PK\x03\x04"
    lnlen, lelen = struct.unpack("<HH", lh[26:30])
    data_off = entry["lho"] + 30 + lnlen + lelen
    comp, _ = http_get(url, rng=(data_off, data_off + entry["csize"] - 1))
    if entry["method"] == 8:
        data = zlib.decompressobj(-15).decompress(comp)
    elif entry["method"] == 0:
        data = comp
    else:
        raise RuntimeError(f"unsupported compression method {entry['method']}")
    assert len(data) == entry["usize"], "uncompressed size mismatch"
    assert zlib.crc32(data) & 0xFFFFFFFF == entry["crc"], "crc32 mismatch"
    return data, dict(total_zip_bytes=total, member=entry["name"],
                      member_compressed_bytes=entry["csize"],
                      member_uncompressed_bytes=entry["usize"])


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    DERIVED.mkdir(parents=True, exist_ok=True)
    audit = {"surface": "adrb2_jones2020", "assay": ASSAY, "salt": SALT,
             "labels_read": False}

    ref_bytes, _ = http_get(REF_URL)
    (RAW / "DMS_substitutions_reference.csv").write_bytes(ref_bytes)
    audit["reference_file_sha256"] = sha_bytes(ref_bytes)
    audit["reference_file_bytes"] = len(ref_bytes)
    refdf = pd.read_csv(io.BytesIO(ref_bytes), dtype=str)
    row = refdf.loc[refdf["DMS_id"] == ASSAY]
    assert len(row) == 1, "ADRB2 row not unique in reference file"
    row = row.iloc[0]
    audit["reference_row"] = {k: str(row[k]) for k in refdf.columns}
    ref = str(row["target_seq"])
    audit["reference_length"] = len(ref)
    audit["reference_sha256"] = sha_bytes(ref.encode())
    (RAW / "adrb2_target_seq.fasta").write_text(f">{ASSAY} target_seq\n{ref}\n")
    audit["reference_fasta_sha256"] = sha_bytes((RAW / "adrb2_target_seq.fasta").read_bytes())
    audit["reference_n_single_mutants"] = int(row["DMS_number_single_mutants"])

    up_bytes, _ = http_get(UNIPROT_URL)
    (RAW / "P07550.fasta").write_bytes(up_bytes)
    up_ref = "".join(l.strip() for l in up_bytes.decode().splitlines()
                     if not l.startswith(">"))
    audit["uniprot_P07550_length"] = len(up_ref)
    audit["uniprot_P07550_sha256"] = sha_bytes(up_ref.encode())
    audit["target_seq_equals_uniprot"] = ref == up_ref
    if ref != up_ref:
        audit["target_vs_uniprot_mismatch_positions"] = [
            i + 1 for i in range(min(len(ref), len(up_ref))) if ref[i] != up_ref[i]]

    cr_bytes, _ = http_get(CROSSREF_URL)
    (RAW / "crossref_elife_54895.json").write_bytes(cr_bytes)
    cr = json.loads(cr_bytes)["message"]
    audit["crossref_license"] = [l.get("URL") for l in cr.get("license", [])]
    audit["crossref_title"] = cr.get("title", [""])[0]
    audit["crossref_published"] = cr.get("published", cr.get("published-print", {}))

    data, zinfo = fetch_zip_member(ZIP_URL, ASSAY + ".csv")
    (RAW / (ASSAY + ".csv")).write_bytes(data)
    audit["raw_csv_sha256"] = sha_bytes(data)
    audit["raw_csv_bytes"] = len(data)
    audit["zip_range_fetch"] = zinfo

    df = pd.read_csv(io.BytesIO(data), usecols=["mutant", "mutated_sequence"], dtype=str)
    audit["raw_rows"] = len(df)
    audit["identity_columns_parsed"] = ["mutant", "mutated_sequence"]
    skipped = {"mutant_unparseable": 0, "multi_mutant": 0, "synonymous": 0,
               "ref_mismatch": 0, "sequence_mismatch": 0, "duplicate_mutant": 0,
               "nonfinite_or_missing_sequence": 0}
    rows = []
    seen = set()
    for r in df.itertuples():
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
        rows.append({"hgvs": mut, "pos": pos, "ref": ro, "alt": ao, "sequence": seq})
    kept = pd.DataFrame(rows).sort_values("hgvs").reset_index(drop=True)
    audit["skipped"] = skipped
    audit["kept_missense"] = len(kept)
    audit["positions"] = int(kept["pos"].nunique())
    audit["position_min"] = int(kept["pos"].min())
    audit["position_max"] = int(kept["pos"].max())
    audit["missing_positions"] = sorted(set(range(1, len(ref) + 1)) - set(kept["pos"]))
    audit["ref_allele_assertions_passed"] = len(kept)
    audit["sequence_reconstruction_assertions_passed"] = len(kept)
    wt = {}
    for r in kept.itertuples():
        wt.setdefault(r.pos, r.ref)
    audit["wt_reconstruction_matches_reference"] = "".join(
        wt[p] for p in sorted(wt)) == "".join(ref[p - 1] for p in sorted(wt))

    positions = sorted(kept["pos"].unique(),
                       key=lambda p: hashlib.sha256(f"{SALT}:{p}".encode()).hexdigest())
    n = len(positions)
    n_train, n_dev = int(round(n * 0.7)), int(round(n * 0.15))
    train_p = set(positions[:n_train])
    dev_p = set(positions[n_train:n_train + n_dev])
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
    audit["feasibility_n_ge_1000"] = len(kept) >= 1000

    out = DERIVED / "adrb2_variants_only.tsv.gz"
    kept.to_csv(out, sep="\t", index=False)
    audit["variants_only_sha256"] = sha_bytes(out.read_bytes())
    (ROOT / "protocol").mkdir(parents=True, exist_ok=True)
    (ROOT / "protocol/prefrozen_audit_adrb2.json").write_text(
        json.dumps(audit, indent=1) + "\n")
    slim = {k: v for k, v in audit.items() if k != "reference_row"}
    print(json.dumps(slim, indent=1))


if __name__ == "__main__":
    main()