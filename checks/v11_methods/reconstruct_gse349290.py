#!/usr/bin/env python3
"""GSE349290 5'UTR sequence reconstruction + polysome-MRL endpoint aggregation.

Fetches genomic tile sequences (GRCh38), builds WT/Mut constructs per strand, applies
SNV variants at the genomic offset, and aggregates the polysome-derived MRL-like endpoint
across batches/runs. Indel constructs are recorded separately (excluded from the primary
SNV pool, reported).
"""
import gzip
import json
import re
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
PARSED = json.loads((ROOT / "gse349290_parsed.json").read_text())
TILES = json.loads((ROOT / "gse349290_tiles.json").read_text())
CACHE = ROOT / "tile_cache"
CACHE.mkdir(exist_ok=True)
ACC = {"chr1": "NC_000001.11", "chr2": "NC_000002.12", "chr3": "NC_000003.12", "chr4": "NC_000004.12",
       "chr5": "NC_000005.10", "chr6": "NC_000006.12", "chr7": "NC_000007.14", "chr8": "NC_000008.11",
       "chr9": "NC_000009.12", "chr10": "NC_000010.11", "chr11": "NC_000011.10", "chr12": "NC_000012.12",
       "chr13": "NC_000013.11", "chr14": "NC_000014.9", "chr15": "NC_000015.10", "chr16": "NC_000016.10",
       "chr17": "NC_000017.11", "chr18": "NC_000018.10", "chr19": "NC_000019.10", "chr20": "NC_000020.11",
       "chr21": "NC_000021.9", "chr22": "NC_000022.11", "chrX": "NC_000023.11", "chrY": "NC_000024.10"}
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
TILE_LEN = 155


def fetch_tile(tchr, tstart):
    key = f"{tchr}_{tstart}"
    path = CACHE / f"{key}.fa"
    if path.exists():
        return path.read_text().strip()
    acc = ACC[tchr]
    url = (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}"
           f"&seq_start={tstart + 1}&seq_stop={tstart + TILE_LEN}&strand=1&rettype=fasta&retmode=text")
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=40) as handle:
                text = handle.read().decode()
            seq = "".join(line for line in text.splitlines() if not line.startswith(">")).upper()
            if len(seq) == TILE_LEN:
                path.write_text(seq)
                return seq
        except Exception:
            time.sleep(2 + attempt * 2)
    raise RuntimeError(f"fetch failed for {key}")


def rc(seq):
    return "".join(COMP[b] for b in reversed(seq))


def mrl(counts):
    free, s40 = counts[0], counts[1]
    pol = counts[2:10]
    total = free + s40 + sum(pol)
    if total <= 0:
        return None
    return sum((i + 1) * p for i, p in enumerate(pol)) / total


def main():
    tile_seqs = {}
    keys = list(TILES.keys())
    for i, key in enumerate(keys):
        tchr, tstart, strand = key.split(":")
        tile_seqs[key] = fetch_tile(tchr, int(tstart))
        if (i + 1) % 200 == 0:
            print(f"fetched {i + 1}/{len(keys)}", flush=True)
    print(f"all {len(keys)} tiles fetched", flush=True)

    ends = {}
    for path in sorted((ROOT / "gse349290").glob("GSM*_LIB-5_*.tsv.gz")):
        with gzip.open(path, "rt") as handle:
            handle.readline()
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                ends[parts[0]] = int(parts[2])
    rows = []
    indel = []
    for rid, d in PARSED.items():
        off0 = int(d["vstart"]) - int(d["tstart"])
        if ends.get(rid) != TILE_LEN or not (0 <= off0 < TILE_LEN):
            indel.append({"rid": rid, "reason": "geometry_inconsistent", "end": ends.get(rid), "offset": off0})
            continue
        key = f"{d['tchr']}:{d['tstart']}:{d['strand']}"
        seq = tile_seqs[key]
        construct = seq if d["strand"] == "f" else rc(seq)
        vstart, vend = int(d["vstart"]), int(d["vend"])
        tstart = int(d["tstart"])
        hgvs = d["hgvs"]
        m = re.search(r"([ACGT])[|>]([ACGT])", hgvs)
        if m and vend - vstart == 1:
            ref_t, alt_t = m.group(1), m.group(2)
            off = vstart - tstart
            if d["strand"] == "r":
                ref_g, alt_g = COMP[ref_t], COMP[alt_t]
            else:
                ref_g, alt_g = ref_t, alt_t
            if seq[off] != ref_g:
                indel.append({"rid": rid, "reason": "ref_mismatch", "genomic": seq[off], "expected": ref_g})
                continue
            mut_g = seq[:off] + alt_g + seq[off + 1:]
            mut_construct = mut_g if d["strand"] == "f" else rc(mut_g)
            allele = f"{ref_t}>{alt_t}"
        elif m and vend - vstart != 1:
            indel.append({"rid": rid, "reason": "snv_span_mismatch"})
            continue
        else:
            m2 = re.search(r"_([ACGT])-([ACGT])_", hgvs)
            if m2 and vend - vstart == 1:
                ref_t, alt_t = m2.group(1), m2.group(2)
                off = vstart - tstart
                ref_g, alt_g = (COMP[ref_t], COMP[alt_t]) if d["strand"] == "r" else (ref_t, alt_t)
                if seq[off] != ref_g:
                    indel.append({"rid": rid, "reason": "ref_mismatch2", "genomic": seq[off], "expected": ref_g})
                    continue
                mut_g = seq[:off] + alt_g + seq[off + 1:]
                mut_construct = mut_g if d["strand"] == "f" else rc(mut_g)
                allele = f"{ref_t}>{alt_t}"
            else:
                indel.append({"rid": rid, "reason": "indel_or_complex", "hgvs": hgvs})
                continue
        endpoint = mrl(d["counts"])
        rows.append({"rid": rid, "construct": construct if d["mr"] == "Ref" else mut_construct,
                     "mr": d["mr"], "allele": allele, "gene": d["gene"] or d["tx2"],
                     "transcript": d["tx"] or d["tx2"], "tile": key,
                     "endpoint_mrl": endpoint, "batch": d["b"], "run": d["r"]})
    frame = pd.DataFrame(rows)
    print("snv rows:", len(frame), "indel/complex excluded:", len(indel), flush=True)
    mut = frame.loc[frame["mr"] == "Mut"].groupby(["tile", "allele", "gene", "transcript"], as_index=False).agg(
        construct=("construct", "first"), endpoint_mrl=("endpoint_mrl", "mean"),
        n_runs=("endpoint_mrl", "size"))
    mut["mr"] = "Mut"
    ref = frame.loc[frame["mr"] == "Ref"].groupby(["tile", "gene", "transcript"], as_index=False).agg(
        construct=("construct", "first"), endpoint_mrl=("endpoint_mrl", "mean"),
        n_runs=("endpoint_mrl", "size"))
    ref["mr"] = "Ref"
    ref["allele"] = "WT"
    agg = pd.concat([mut, ref], ignore_index=True)
    agg = agg.loc[agg["endpoint_mrl"].notna()].reset_index(drop=True)
    agg.to_csv(ROOT / "gse349290_5utr_derived.tsv.gz", sep="\t", index=False, compression="gzip")
    (ROOT / "gse349290_indel_excluded.json").write_text(json.dumps(indel[:200], indent=1))
    print("derived constructs:", len(agg), flush=True)
    print("endpoint stats:", agg["endpoint_mrl"].describe().to_dict(), flush=True)
    print("mr counts:", agg["mr"].value_counts().to_dict(), flush=True)


if __name__ == "__main__":
    main()
