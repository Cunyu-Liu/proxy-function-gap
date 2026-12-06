#!/usr/bin/env python3
"""Identity-only inventory builder for FGFR2 (MaveDB) and MET (ProteinGym).

Discipline (DAS-v1 Tier-2b prefreeze):
  * Parse ONLY identity columns. MaveDB: accession, hgvs_nt, hgvs_splice, hgvs_pro.
    ProteinGym: mutant, mutated_sequence. Score / SDV / replicate / DMS_score /
    DMS_score_bin columns are NEVER read, converted, or aggregated.
  * MaveDB metadata fields scoreDistribution / scoreCalibrations are NEVER read.
  * Reference-allele assertions use the deposited reference sequence only.
  * Outputs: per-set identity TSVs + identity_manifest.json + hash_manifest.json.
No label access. No GPU. Standard library only.
"""
import csv, json, hashlib, re, os, sys
from collections import Counter

ROOT = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(ROOT, "raw")
MAN = os.path.join(ROOT, "manifests")
os.makedirs(MAN, exist_ok=True)

CODON = {}
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
i = 0
for b1 in bases:
    for b2 in bases:
        for b3 in bases:
            CODON[b1 + b2 + b3] = aas[i]; i += 1

def translate(dna):
    dna = dna.upper().replace(" ", "").replace("\n", "")
    prot = []
    for j in range(0, len(dna) - 2, 3):
        prot.append(CODON.get(dna[j:j+3], "X"))
    return "".join(prot)

def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def read_fasta(p):
    lines = open(p).read().splitlines()
    hdr = lines[0]
    seq = "".join(lines[1:]).replace(" ", "")
    return hdr, seq

AA3 = {"Ala":"A","Arg":"R","Asn":"N","Asp":"D","Cys":"C","Gln":"Q","Glu":"E",
       "Gly":"G","His":"H","Ile":"I","Leu":"L","Lys":"K","Met":"M","Phe":"F",
       "Pro":"P","Ser":"S","Thr":"T","Trp":"W","Tyr":"Y","Val":"V","Ter":"*"}
PRO_RE = re.compile(r"^p\.([A-Za-z]{3})(\d+)([A-Za-z]{3}|=|Ter|\*)$")
NT_RE = re.compile(r"^c\.(\d+)([ACGT])>([ACGT])$")
MET_RE = re.compile(r"^([A-Z])(\d+)([A-Z])$")

def load_fgfr2_meta():
    meta = {}
    for fn in ["exp_00001329a_scoresets.json", "exp_00001256a_scoresets.json"]:
        for s in json.load(open(os.path.join(RAW, "mavedb", fn))):
            tg = (s.get("targetGenes") or [{}])[0]
            tseq = (tg.get("targetSequence") or {})
            meta[s["urn"]] = {
                "urn": s["urn"], "title": s["title"],
                "numVariants_meta": s.get("numVariants"),
                "license": (s.get("license") or {}).get("shortName"),
                "license_long": (s.get("license") or {}).get("longName"),
                "publishedDate": s.get("publishedDate"),
                "creationDate": s.get("creationDate"),
                "targetGene_name": tg.get("name"),
                "targetSequence_type": tseq.get("sequenceType"),
                "targetSequence_dna": tseq.get("sequence"),
                "scoreColumns_declared": (s.get("datasetColumns") or {}).get("scoreColumns"),
                "primaryPublicationIdentifiers": s.get("primaryPublicationIdentifiers"),
            }
    return meta

def main():
    hash_manifest = {}
    def reg(rel):
        p = os.path.join(RAW, rel)
        hash_manifest[rel] = {"sha256": sha256_file(p), "bytes": os.path.getsize(p)}
    for rel in [
        "ProteinGym_DMS_substitutions_reference.csv",
        "ProteinGym_v1.3_DMS_ProteinGym_substitutions.zip",
        "proteingym_MET_HUMAN_Estevam_2023.csv",
        "mavedb/expset_00001329.json", "mavedb/expset_00001256.json",
        "mavedb/exp_00001329a_scoresets.json", "mavedb/exp_00001256a_scoresets.json",
        "mavedb/P21802.fasta", "mavedb/P08581.fasta",
        "crossref/met_biorxiv.json", "crossref/met_elife.json",
        "crossref/fgfr2_natgenet.json", "crossref/met_github_repo.json",
        "elife/elife-91619-v1.xml",
        "proteingym_bench/DMS_substitutions_Spearman_DMS_level.csv",
        "proteingym_bench/DMS_substitutions_Top_recall_DMS_level.csv",
        "mavedb/search_fgfr2.json", "mavedb/search_met.json",
    ]:
        if os.path.exists(os.path.join(RAW, rel)):
            reg(rel)

    _, p21802 = read_fasta(os.path.join(RAW, "mavedb/P21802.fasta"))
    _, p08581 = read_fasta(os.path.join(RAW, "mavedb/P08581.fasta"))

    # ---------------- FGFR2 ----------------
    meta = load_fgfr2_meta()
    fgfr2_sets = [u for u in meta if u.startswith("urn:mavedb:00001329-a-") and u != "urn:mavedb:00001329-a-1"]
    fgfr2_sets += ["urn:mavedb:00001256-a-1", "urn:mavedb:00001256-a-7", "urn:mavedb:00001256-a-9"]
    fgfr2_sets = sorted(fgfr2_sets, key=lambda u: (u.split(":")[2].split("-")[0], int(u.split("-")[-1])))

    fgfr2_identity = {}
    fgfr2_lib = {}
    ref_summary = {}
    for urn in fgfr2_sets:
        short = urn.split(":")[-1]
        rel = f"mavedb/scores_{short}.csv"
        reg(rel)
        m = meta[urn]
        dna = m["targetSequence_dna"]
        prot = translate(dna) if dna else None
        # map deposited reference protein to UniProt P21802
        mapping = None
        if prot:
            if prot == p21802:
                mapping = {"kind": "exact_full", "offset": 0}
            elif prot in p21802:
                mapping = {"kind": "substr_of_uniprot", "offset": p21802.find(prot)}
            elif p21802 in prot:
                mapping = {"kind": "uniprot_substr_of_ref", "offset": prot.find(p21802)}
            else:
                # kinase-window exact match search (sliding 60-mer)
                win = prot[450:510] if len(prot) >= 510 else prot[:60]
                idx = p21802.find(win)
                mapping = {"kind": "window_match", "window": win, "uniprot_idx": idx}
            if mapping["kind"] == "uniprot_substr_of_ref":
                mapping["offset"] = prot.find(p21802)
                mapping["extra_Cterm"] = prot[mapping["offset"] + len(p21802):]
                mapping["extra_Nterm"] = prot[:mapping["offset"]]
        ref_summary[short] = {
            "targetGene_name": m["targetGene_name"],
            "dna_len": len(dna) if dna else None,
            "prot_len": len(prot) if prot else None,
            "prot_sha256": hashlib.sha256(prot.encode()).hexdigest() if prot else None,
            "mapping_to_P21802": mapping,
            "license": m["license"], "publishedDate": m["publishedDate"],
            "title": m["title"], "numVariants_meta": m["numVariants_meta"],
        }
        rows = []
        cls = Counter(); mism = 0; posset = set(); lib = set()
        with open(os.path.join(RAW, rel), newline="") as f:
            r = csv.reader(f); h = next(r)
            ii = {c: h.index(c) for c in ["accession", "hgvs_nt", "hgvs_splice", "hgvs_pro"]}
            for row in r:
                acc, nt, spl, pro = (row[ii[c]] for c in ["accession", "hgvs_nt", "hgvs_splice", "hgvs_pro"])
                g = PRO_RE.match(pro)
                wt3 = pos = alt = None; ok = None; upos = None
                if g:
                    wt3, pos, alt3 = g.group(1), int(g.group(2)), g.group(3)
                    wt = AA3.get(wt3, "?"); alt = AA3.get(alt3, alt3)
                    if alt == "=": cls["synonymous"] += 1; alt = wt
                    elif alt == "*": cls["stop"] += 1
                    else: cls["missense"] += 1
                    posset.add(pos)
                    if prot and 1 <= pos <= len(prot):
                        ok = (prot[pos-1] == wt)
                        if not ok: mism += 1
                    if mapping and mapping.get("kind") == "exact_full":
                        upos = pos
                    elif mapping and mapping.get("kind") == "substr_of_uniprot":
                        upos = mapping["offset"] + pos
                    elif mapping and mapping.get("kind") == "uniprot_substr_of_ref":
                        upos = pos - mapping["offset"]
                    lib.add((wt, pos, alt))
                else:
                    cls["unparsed"] += 1
                rows.append({"accession": acc, "hgvs_nt": nt, "hgvs_splice": spl,
                             "hgvs_pro": pro, "wt_aa": wt if g else None,
                             "pos_construct": pos, "alt_aa": alt if g else None,
                             "uniprot_pos": upos, "ref_allele_ok": ok})
        fgfr2_lib[short] = lib
        prot_unique = len({(r["wt_aa"], r["pos_construct"], r["alt_aa"]) for r in rows if r["wt_aa"]})
        # write identity TSV (no scores)
        out = os.path.join(MAN, f"identity_fgfr2_{short}.tsv")
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(rows)
        reg_rel = f"../manifests/identity_fgfr2_{short}.tsv"
        fgfr2_identity[short] = {
            "urn": urn, "n_rows": len(rows), "n_protein_unique": prot_unique,
            "class_counts": dict(cls),
            "n_positions": len(posset), "pos_min": min(posset) if posset else None,
            "pos_max": max(posset) if posset else None,
            "ref_allele_mismatches": mism,
            "identity_tsv": f"manifests/identity_fgfr2_{short}.tsv",
            "identity_tsv_sha256": sha256_file(out),
            "raw_scores_csv": rel,
        }

    # library overlap across FGFR2 sets
    libs = list(fgfr2_lib.items())
    base_name, base_lib = libs[0]
    overlap = {}
    lib329 = fgfr2_lib.get("00001329-a-3", set())
    lib256 = fgfr2_lib.get("00001256-a-1", set())
    for name, lib in libs:
        overlap[name] = {"n": len(lib), "jaccard_vs_" + base_name: round(len(lib & base_lib) / len(lib | base_lib), 6),
                         "identical_to_base": lib == base_lib,
                         "subset_of_00001329_library": lib <= lib329}
    overlap_summary = {"lib_00001329_unique": len(lib329), "lib_00001256_unique": len(lib256),
                       "00001256_subset_of_00001329": lib256 <= lib329,
                       "intersection": len(lib256 & lib329), "only_00001329": len(lib329 - lib256)}

    # ---------------- MET ----------------
    met_rel = "proteingym_MET_HUMAN_Estevam_2023.csv"
    with open(os.path.join(RAW, "ProteinGym_DMS_substitutions_reference.csv"), newline="") as f:
        metref = [x for x in csv.DictReader(f) if x["DMS_id"] == "MET_HUMAN_Estevam_2023"][0]
    target_seq = metref["target_seq"]
    met_offset = p08581.find(target_seq)  # 0-based
    met_rows = []; mism = 0; posset = set(); cls = Counter()
    with open(os.path.join(RAW, met_rel), newline="") as f:
        r = csv.reader(f); h = next(r)
        mi = h.index("mutant"); si = h.index("mutated_sequence")
        for row in r:
            mut, seq = row[mi], row[si]
            g = MET_RE.match(mut)
            wt, pos, alt = g.group(1), int(g.group(2)), g.group(3)
            cls["missense" if wt != alt else "synonymous"] += 1
            posset.add(pos)
            ok = (target_seq[pos-1] == wt) and (seq[pos-1] == alt) and (len(seq) == len(target_seq))
            if not ok: mism += 1
            met_rows.append({"mutant": mut, "wt_aa": wt, "pos_construct": pos, "alt_aa": alt,
                             "uniprot_pos": met_offset + pos if met_offset >= 0 else None,
                             "ref_allele_ok": ok, "mutated_sequence_len": len(seq)})
    out = os.path.join(MAN, "identity_met_MET_HUMAN_Estevam_2023.tsv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(met_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(met_rows)
    met_identity = {
        "DMS_id": "MET_HUMAN_Estevam_2023", "UniProt_ID": "P08581",
        "n_rows": len(met_rows), "class_counts": dict(cls),
        "n_positions": len(posset), "pos_min": min(posset), "pos_max": max(posset),
        "ref_allele_mismatches": mism,
        "construct_len": len(target_seq),
        "construct_sha256": hashlib.sha256(target_seq.encode()).hexdigest(),
        "construct_to_P08581_offset0": met_offset,
        "uniprot_range_1based": [met_offset + 1, met_offset + len(target_seq)] if met_offset >= 0 else None,
        "identity_tsv": "manifests/identity_met_MET_HUMAN_Estevam_2023.tsv",
        "identity_tsv_sha256": sha256_file(out),
        "raw_csv": met_rel,
        "source_doi_biorxiv": "10.1101/2023.08.03.551866",
        "source_doi_elife": "10.7554/eLife.91619",
        "license": "CC BY 4.0 (eLife 2024, Crossref vor/am/tdm)",
    }

    identity_manifest = {
        "schema_version": "1.0",
        "built_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat(),
        "discipline": "identity-only; no label column parsed; no label statistic computed; MaveDB scoreDistribution/scoreCalibrations not read",
        "fgfr2": {"reference_uniprot": "P21802", "reference_len": len(p21802),
                  "per_set": fgfr2_identity, "reference_summary": ref_summary,
                  "library_overlap": overlap,
                  "library_overlap_summary": overlap_summary,
                  "excluded_set": {"urn": "urn:mavedb:00001329-a-1",
                                   "reason": "metadata inconsistency: title/targetGene=FGFR3, n=2784 != 2738; experiment-level FGFR2"}},
        "met": met_identity,
    }
    json.dump(identity_manifest, open(os.path.join(MAN, "identity_manifest.json"), "w"), indent=1)
    json.dump(hash_manifest, open(os.path.join(MAN, "hash_manifest.json"), "w"), indent=1)

    # console summary
    print("FGFR2 sets:", len(fgfr2_identity))
    for s, d in fgfr2_identity.items():
        rs = ref_summary[s]
        print(f"  {s}: n={d['n_rows']} pos={d['n_positions']}[{d['pos_min']}-{d['pos_max']}] "
              f"mism={d['ref_allele_mismatches']} cls={d['class_counts']} "
              f"ref={rs['targetGene_name']} dna={rs['dna_len']} prot={rs['prot_len']} map={rs['mapping_to_P21802']['kind'] if rs['mapping_to_P21802'] else None}")
    print("FGFR2 library overlap vs base:", {k: (v['n'], v['identical_to_base']) for k, v in overlap.items()})
    print("MET:", {k: met_identity[k] for k in ['n_rows','n_positions','pos_min','pos_max','ref_allele_mismatches','uniprot_range_1based','class_counts']})
    print("hash_manifest entries:", len(hash_manifest))

if __name__ == "__main__":
    main()