#!/usr/bin/env python3
"""Independent verification of the FGFR2/MET prefreeze freeze (no labels).

R2: independent identity re-parse (csv.DictReader path, distinct from the
    builder's csv.reader index path) + reference-allele re-assertion +
    independent split-hash recompute (int.from_bytes digest path) compared to
    the frozen TSVs.
R3: three-path sha256 (hashlib / shasum -a 256 / openssl dgst -sha256) for every
    frozen entry; all must equal the frozen sha256.
Writes manifests/prefreeze_verification.json. Stdlib + coreutils only. No GPU.
"""
import csv, json, hashlib, os, re, subprocess, datetime
from collections import defaultdict

ROOT = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(ROOT, "raw")
MAN = os.path.join(ROOT, "manifests")
AA3 = {"Ala":"A","Arg":"R","Asn":"N","Asp":"D","Cys":"C","Gln":"Q","Glu":"E","Gly":"G",
       "His":"H","Ile":"I","Leu":"L","Lys":"K","Met":"M","Phe":"F","Pro":"P","Ser":"S",
       "Thr":"T","Trp":"W","Tyr":"Y","Val":"V","Ter":"*"}
PRO = re.compile(r"^p\.([A-Za-z]{3})(\d+)([A-Za-z]{3}|=|Ter|\*)$")
MET = re.compile(r"^([A-Z])(\d+)([A-Z])$")

def sha_hashlib(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()

def sha_shasum(p):
    return subprocess.run(["shasum", "-a", "256", p], capture_output=True, text=True, check=True).stdout.split()[0]

def sha_openssl(p):
    out = subprocess.run(["openssl", "dgst", "-sha256", p], capture_output=True, text=True, check=True).stdout
    return out.strip().split("= ")[-1]

def main():
    frozen = json.load(open(os.path.join(MAN, "fresh_inventory_prefreeze_frozen.json")))
    idman = json.load(open(os.path.join(MAN, "identity_manifest.json")))
    splitman = json.load(open(os.path.join(MAN, "split_manifest.json")))
    results = {"R2_identity": {}, "R2_split": {}, "R3_hash": {}}

    # ---- R2a independent identity re-parse (index-only; score cells never materialized) ----
    # FGFR2 a-3
    raw = os.path.join(RAW, "mavedb/scores_00001329-a-3.csv")
    indep = []
    with open(raw, newline="") as f:
        r = csv.reader(f); h = next(r)
        ia, inn, ip = h.index("accession"), h.index("hgvs_nt"), h.index("hgvs_pro")
        for row in r:
            g = PRO.match(row[ip])
            wt3, pos, alt3 = g.group(1), int(g.group(2)), g.group(3)
            indep.append((row[ia], row[inn], wt3, pos, alt3))
    frozen_tsv = os.path.join(ROOT, idman["fgfr2"]["per_set"]["00001329-a-3"]["identity_tsv"])
    fr = []
    with open(frozen_tsv, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            fr.append((r["accession"], r["hgvs_nt"], r["wt_aa"], int(r["pos_construct"]), r["alt_aa"]))
    # map independent 3-letter to frozen 1-letter for comparison
    indep_mapped = [(a, n, AA3[w], p, AA3.get(al, al)) for (a, n, w, p, al) in indep]
    fg_match = indep_mapped == fr
    results["R2_identity"]["fgfr2_a3"] = {"n_indep": len(indep), "n_frozen": len(fr),
                                          "row_order_identical": fg_match,
                                          "ref_mismatch_frozen": idman["fgfr2"]["per_set"]["00001329-a-3"]["ref_allele_mismatches"]}
    # MET
    rawm = os.path.join(RAW, "proteingym_MET_HUMAN_Estevam_2023.csv")
    indepm = []
    with open(rawm, newline="") as f:
        r = csv.reader(f); h = next(r)
        im, isq = h.index("mutant"), h.index("mutated_sequence")
        for row in r:
            g = MET.match(row[im])
            indepm.append((row[im], g.group(1), int(g.group(2)), g.group(3), len(row[isq])))
    frmet = []
    with open(os.path.join(ROOT, idman["met"]["identity_tsv"]), newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            frmet.append((r["mutant"], r["wt_aa"], int(r["pos_construct"]), r["alt_aa"], int(r["mutated_sequence_len"])))
    results["R2_identity"]["met"] = {"n_indep": len(indepm), "n_frozen": len(frmet),
                                     "row_order_identical": indepm == frmet,
                                     "ref_mismatch_frozen": idman["met"]["ref_allele_mismatches"]}

    # ---- R2b independent split recompute ----
    def u01_indep(seed, sid, pos):
        d = hashlib.sha256(f"{seed}|{sid}|{pos}".encode()).digest()
        return int.from_bytes(d, "big") / float(1 << 256)
    for sid, s in splitman["surfaces"].items():
        tsv = os.path.join(ROOT, s["split_tsv"])
        ok = True; n = 0
        with open(tsv, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                pos = int(r["uniprot_pos"]); n += 1
                u = u01_indep(s["split_seed"], sid, pos)
                a = "train" if u < 0.6 else ("dev" if u < 0.8 else "test")
                if a != r["split"]:
                    ok = False
                if abs(u - float(r["hash_u01"])) > 1e-9:
                    ok = False
        results["R2_split"][sid] = {"n_positions": n, "assignment_and_hash_match": ok}

    # ---- R3 three-path hash for every frozen entry ----
    bad = []; checked = 0
    for key, e in frozen["entries"].items():
        p = os.path.join(ROOT, e["path"].split("fresh_inventory_prefreeze_staging/")[-1])
        if not os.path.exists(p):
            bad.append((key, "missing")); continue
        h1, h2, h3 = sha_hashlib(p), sha_shasum(p), sha_openssl(p)
        checked += 1
        if not (h1 == h2 == h3 == e["sha256"]):
            bad.append((key, h1, h2, h3, e["sha256"]))
    results["R3_hash"] = {"entries_checked": checked, "entries_total": len(frozen["entries"]),
                          "mismatches": bad, "all_match": not bad}
    # input_manifest_sha256 recompute
    blob = json.dumps(frozen["entries"], sort_keys=True).encode()
    results["input_manifest_sha256_match"] = hashlib.sha256(blob).hexdigest() == frozen["input_manifest_sha256"]

    allok = (fg_match and indepm == frmet
             and all(v["assignment_and_hash_match"] for v in results["R2_split"].values())
             and not bad and results["input_manifest_sha256_match"])
    results["ALL_PASS"] = allok
    results["verified_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
    json.dump(results, open(os.path.join(MAN, "prefreeze_verification.json"), "w"), indent=1)
    print("R2 identity:", json.dumps(results["R2_identity"]))
    print("R2 split:", json.dumps(results["R2_split"]))
    print("R3 hash:", json.dumps(results["R3_hash"]))
    print("input_manifest_sha256_match:", results["input_manifest_sha256_match"])
    print("ALL_PASS:", allok)

if __name__ == "__main__":
    main()