#!/usr/bin/env python3
"""Build RBM20 E-rich derived artifacts from MaveDB processed score tables (CPU, deterministic).

Primary surface: splicing assay HeLa Kyoto (urn:mavedb:00001332-a-2, n=1867).
Secondary surface: localization assay HeLa Kyoto (urn:mavedb:00001332-a-1, n=1865).
Same 107-aa E-rich domain library; endpoints nearly orthogonal (audited Spearman 0.034).

Sequence reconstruction: UniProt Q5T481 (1227 aa, identical to RefSeq NP_001127835.2).
Domain occupies full-length positions 839-945 (0-based offset 838), verified three ways:
(A) exact domain-string match in Q5T481; (B) methodText benign-10 full-length names map
to domain-local positions with matching ref alleles; (C) MaveDB variant-details
referenceHgvs (NP_001127835.2) offset = 838 on every parsed line.

Missense only (depositor tables contain no Ter/synonymous); ref allele asserted against
both domain and full-length reference; every mutant sequence = WT[:pos-1]+alt+WT[pos:].
"""
import csv
import gzip
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw_rbm20"
OUT = HERE / "derived_rbm20"

AA3TO1 = {'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C', 'Gln': 'Q',
          'Glu': 'E', 'Gly': 'G', 'His': 'H', 'Ile': 'I', 'Leu': 'L', 'Lys': 'K',
          'Met': 'M', 'Phe': 'F', 'Pro': 'P', 'Ser': 'S', 'Thr': 'T', 'Trp': 'W',
          'Tyr': 'Y', 'Val': 'V'}
AA1TO3 = {v: k for k, v in AA3TO1.items()}
OFFSET = 838
DOMAIN = ("DDRKENTMAENEAGKEEQEGMEESPQSVGRQEKEAEFSDPENTRTKKEQDWESESEAEGESWYPTNMEELVTV"
          "DEVGEEEDFIVEPDIPELEEIVPIDQKDKICPET")
PAT = re.compile(r'^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$')
SALT = "20261130rbm20"

SURFACES = {
    "splice": {"urn": "urn:mavedb:00001332-a-2", "raw": "scores_splicing.csv",
               "endpoint": "minigene splicing activity (HeLa Kyoto), limma logFC normalized to benign-10 mean; higher = more WT-like splicing"},
    "loc": {"urn": "urn:mavedb:00001332-a-1", "raw": "scores_localization.csv",
            "endpoint": "subcellular localization (HeLa Kyoto, image-enabled sorting), limma logFC normalized to benign-10 mean; higher = more WT-like (nuclear)"},
}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_fasta(path):
    lines = Path(path).read_text().splitlines()
    return "".join(l.strip() for l in lines if l and not l.startswith(">"))


def load_surface(raw_path, ref):
    rows = {}
    with open(raw_path) as fh:
        for r in csv.DictReader(fh):
            m = PAT.match(r["hgvs_pro"] or "")
            assert m, f"non-missense/unparsed hgvs: {r['hgvs_pro']}"
            ref3, lp, alt3 = m.group(1), int(m.group(2)), m.group(3)
            assert alt3 != "Ter" and alt3 != "="
            r1, a1 = AA3TO1[ref3], AA3TO1[alt3]
            assert r1 != a1
            assert 1 <= lp <= len(DOMAIN)
            assert DOMAIN[lp - 1] == r1, f"domain ref mismatch {r['hgvs_pro']}"
            fp = lp + OFFSET
            assert ref[fp - 1] == r1, f"full-length ref mismatch {r['hgvs_pro']}"
            hgvs = f"p.{ref3}{fp}{alt3}"
            assert hgvs not in rows, f"duplicate {hgvs}"
            sc, ap = float(r["score"]), float(r["adj_p"])
            assert sc == sc and ap == ap  # no NaN
            rows[hgvs] = {"hgvs": hgvs, "pos": fp, "pos_local": lp, "ref": r1, "alt": a1,
                          "sequence": ref[:fp - 1] + a1 + ref[fp:],
                          "score": sc, "adj_p": ap, "hgvs_local": r["hgvs_pro"]}
    return rows


def split_counts(rows):
    poss = sorted({v["pos"] for v in rows.values()},
                  key=lambda p: hashlib.sha256(f"{SALT}:{p}".encode()).hexdigest())
    n = len(poss)
    nt, nd = round(n * 0.7), round(n * 0.15)
    tr, de, te = set(poss[:nt]), set(poss[nt:nt + nd]), set(poss[nt + nd:])
    out = {"train_positions": len(tr), "dev_positions": len(de), "test_positions": len(te)}
    for nm, s in [("train", tr), ("dev", de), ("test", te)]:
        out[f"{nm}_variants"] = sum(1 for v in rows.values() if v["pos"] in s)
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ref = read_fasta(RAW / "Q5T481.fasta")
    assert len(ref) == 1227
    assert ref[OFFSET:OFFSET + len(DOMAIN)] == DOMAIN
    assert sha256(RAW / "Q5T481.fasta")  # recorded below
    np_ref = read_fasta(RAW / "NP_001127835.fasta")
    assert np_ref == ref, "RefSeq/UniProt isoform mismatch"

    audit = {"reference": {"uniprot": "Q5T481", "refseq": "NP_001127835.2",
                           "length": 1227, "identical_isoforms": True,
                           "sequence_sha256": hashlib.sha256(ref.encode()).hexdigest(),
                           "domain_offset_0based": OFFSET,
                           "domain_full_length_range": [OFFSET + 1, OFFSET + len(DOMAIN)]},
             "raw_sha256": {}, "surfaces": {}}
    for f in ["Q5T481.fasta", "NP_001127835.fasta", "scores_splicing.csv",
              "scores_localization.csv", "detail_splicing.json", "detail_localization.json"]:
        audit["raw_sha256"][f] = sha256(RAW / f)

    loaded = {}
    for nm, cfg in SURFACES.items():
        rows = load_surface(RAW / cfg["raw"], ref)
        loaded[nm] = rows
        cols = ["hgvs", "pos", "pos_local", "ref", "alt", "sequence", "score", "adj_p", "hgvs_local"]
        order = sorted(rows, key=lambda h: (rows[h]["pos"], h))
        path = OUT / f"rbm20_{nm}_derived.tsv.gz"
        with gzip.open(path, "wt", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for h in order:
                w.writerow({c: rows[h][c] for c in cols})
        sc = [v["score"] for v in rows.values()]
        audit["surfaces"][nm] = {
            "urn": cfg["urn"], "endpoint": cfg["endpoint"],
            "n": len(rows), "positions": len({v["pos"] for v in rows.values()}),
            "derived_file": path.name, "derived_sha256": sha256(path),
            "split": split_counts(rows),
            "score_min": min(sc), "score_max": max(sc),
            "score_mean": sum(sc) / len(sc),
            "adj_p_lt_0.05": sum(1 for v in rows.values() if v["adj_p"] < 0.05),
        }

    sp, loc = loaded["splice"], loaded["loc"]
    shared = sorted(set(sp) & set(loc))
    union = sorted(set(sp) | set(loc))
    audit["overlap"] = {"shared": len(shared), "splice_only": len(set(sp) - set(loc)),
                        "loc_only": len(set(loc) - set(sp)), "union": len(union)}

    def spearman(a, b):
        def rank(xs):
            order = sorted(range(len(xs)), key=lambda i: xs[i])
            rk = [0.0] * len(xs)
            i = 0
            while i < len(order):
                j = i
                while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
                    j += 1
                avg = (i + j) / 2 + 1
                for k in range(i, j + 1):
                    rk[order[k]] = avg
                i = j + 1
            return rk
        ra, rb = rank(a), rank(b)
        ma, mb = sum(ra) / len(ra), sum(rb) / len(rb)
        num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
        den = (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** 0.5
        return num / den if den > 0 else 0.0

    audit["cross_endpoint_spearman_shared"] = spearman(
        [sp[h]["score"] for h in shared], [loc[h]["score"] for h in shared])
    sig = [h for h in shared if sp[h]["adj_p"] < 0.05]
    audit["cross_endpoint_spearman_splice_sig_subset"] = {
        "n": len(sig),
        "rho": spearman([sp[h]["score"] for h in sig], [loc[h]["score"] for h in sig])}

    benign = [("Glu", 892, "Gly"), ("Thr", 845, "Arg"), ("Phe", 875, "Ser"),
              ("Phe", 875, "Ile"), ("Met", 846, "Val"), ("Thr", 845, "Lys"),
              ("Gln", 864, "Pro"), ("Phe", 875, "Val"), ("Ala", 873, "Thr"),
              ("Phe", 875, "Thr")]
    audit["benign10_normalization_check"] = {}
    for nm, rows in loaded.items():
        vals = []
        for ref3, fp, alt3 in benign:
            assert ref[fp - 1] == AA3TO1[ref3]
            vals.append(rows[f"p.{ref3}{fp}{alt3}"]["score"])
        audit["benign10_normalization_check"][nm] = {
            "mean": sum(vals) / len(vals),
            "note": "scores normalized to benign-10 mean; ~0 confirms direction/semantics"}

    ucols = ["hgvs", "pos", "pos_local", "ref", "alt", "sequence"]
    upath = OUT / "rbm20_union_sequences.tsv.gz"
    with gzip.open(upath, "wt", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ucols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for h in sorted(union, key=lambda h: (sp.get(h, loc.get(h))["pos"], h)):
            v = sp.get(h) or loc.get(h)
            w.writerow({c: v[c] for c in ucols})
    audit["union_file"] = upath.name
    audit["union_sha256"] = sha256(upath)

    (OUT / "rbm20_data_audit.json").write_text(json.dumps(audit, indent=1) + "\n")
    print(json.dumps(audit, indent=1))


if __name__ == "__main__":
    main()