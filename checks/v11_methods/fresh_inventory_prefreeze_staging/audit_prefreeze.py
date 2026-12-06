#!/usr/bin/env python3
"""Pre-freeze license + overlap + identity-integrity audit (read-only, no labels).

Produces prefreeze_audit.json. Evidence: official MaveDB/ProteinGym metadata,
Crossref license records, UniProt references, local identity manifests, and a
local grep confirming FGFR2/MET were never evaluated in this project.
Standard library only. No GPU. No label column parsed.
"""
import csv, json, hashlib, os, re
from collections import Counter

ROOT = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(ROOT, "raw")
MAN = os.path.join(ROOT, "manifests")

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

# Touched protein surfaces (DATA_AVAILABILITY.md + HANDOVER_20261201.md).
TOUCHED_PROTEINS = {
    "GBA1": "P04062", "RAD51D": "O75771", "GCK": "P35557", "RBM20": "Q5T481",
    "Parkin_PRKN": "O60260", "avGFP": "P42212", "TEM1_BLAT_ECOLX": "P62593",
    "GB1_proteinG": "P06654", "AAV2_capsid": "P03135",
}
RNA_SURFACES = ["HEK293T_N50_GSE232927", "Leppek_GSE173083", "Ogden_GSE139657",
                "Sample_GSE114002", "Cao_PC3", "GSE349290_polysome",
                "eTIS_GSE324577", "AAV9_production", "Tcell_MRL", "HepG2_defined_end"]

def main():
    idman = json.load(open(os.path.join(MAN, "identity_manifest.json")))
    hashman = json.load(open(os.path.join(MAN, "hash_manifest.json")))
    splitman = json.load(open(os.path.join(MAN, "split_manifest.json")))

    # ---- license audit (Crossref authoritative) ----
    fg_ng = json.load(open(os.path.join(RAW, "crossref/fgfr2_natgenet.json")))["message"]
    met_el = json.load(open(os.path.join(RAW, "crossref/met_elife.json")))["message"]
    met_gh = json.load(open(os.path.join(RAW, "crossref/met_github_repo.json")))
    fgfr2_licenses = sorted({s["license"] for s in idman["fgfr2"]["reference_summary"].values()})
    license_audit = {
        "fgfr2": {
            "mavedb_score_set_license": fgfr2_licenses,
            "mavedb_license_evidence": "raw/mavedb/exp_00001329a_scoresets.json + exp_00001256a_scoresets.json (license.shortName per set)",
            "underlying_paper": {"doi": "10.1038/s41588-025-02431-8",
                                 "title": fg_ng.get("title"),
                                 "container": fg_ng.get("container-title"),
                                 "published": fg_ng.get("published", {}).get("date-parts"),
                                 "license_urls": sorted({l.get("URL") for l in fg_ng.get("license", [])})},
            "redistribution_note": "MaveDB deposit CC BY-SA 4.0: ShareAlike applies to redistributed adaptations; evaluation/analysis use permitted; derived manifests must carry SA notice if redistributed.",
        },
        "met": {
            "proteingym_assay": "MET_HUMAN_Estevam_2023 (DMS_sub_94)",
            "underlying_paper_elife": {"doi": "10.7554/eLife.91619",
                                       "title": met_el.get("title"),
                                       "published": met_el.get("published", {}).get("date-parts"),
                                       "license_urls": sorted({l.get("URL") for l in met_el.get("license", [])})},
            "biorxiv_preprint_doi": "10.1101/2023.08.03.551866",
            "author_github": {"repo": "fraser-lab/MET_KinaseDomain_DMS",
                              "license_spdx": (met_gh.get("license") or {}).get("spdx_id"),
                              "default_branch": met_gh.get("default_branch")},
            "sra": "PRJNA993160 (raw reads; NOT downloaded)",
            "proteingym_policy": "ProteinGym code MIT; data license follows original paper (eLife CC BY 4.0).",
            "redistribution_note": "CC BY 4.0 / MIT permissive; attribution required; no ShareAlike constraint.",
        },
    }

    # ---- overlap audit ----
    fg_pos = {int(p) for p in splitman["surfaces"]["fgfr2_P21802_461_780"]["position_assignment"]}
    met_pos = {int(p) for p in splitman["surfaces"]["met_P08581_1059_1345"]["position_assignment"]}
    # exact variant overlap FGFR2 vs MET (different proteins => empty)
    def variants(tsv, wt, pos, alt):
        S = set()
        with open(os.path.join(ROOT, tsv), newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                S.add((r[wt], int(r[pos]), r[alt]))
        return S
    fg_var = variants(idman["fgfr2"]["per_set"]["00001329-a-3"]["identity_tsv"], "wt_aa", "uniprot_pos", "alt_aa")
    met_var = variants(idman["met"]["identity_tsv"], "wt_aa", "uniprot_pos", "alt_aa")
    overlap_audit = {
        "fgfr2_uniprot": "P21802", "met_uniprot": "P08581",
        "touched_protein_uniprots": TOUCHED_PROTEINS,
        "fgfr2_in_touched": "P21802" in TOUCHED_PROTEINS.values(),
        "met_in_touched": "P08581" in TOUCHED_PROTEINS.values(),
        "rna_surfaces_zero_protein_overlap": RNA_SURFACES,
        "fgfr2_met_exact_variant_overlap": len(fg_var & met_var),
        "fgfr2_met_position_overlap": len(fg_pos & met_pos),
        "fgfr2_met_family_note": "Both human receptor tyrosine kinase domains (distinct genes/families: FGFR2 vs MET); kinase-domain homology exists at family level but zero exact sequence/variant overlap; independent studies/labs. Not independent at RTK-family level; disclosed.",
        "fgfr2_cross_drug_non_independence": "All 10 urn:mavedb:00001329-a drug sets share the identical 2738-row / 2175-protein variant library; cross-drug surfaces are NOT independent (same variants, different drug labels).",
        "fgfr2_00001256_subset_of_00001329": idman["fgfr2"]["library_overlap_summary"]["00001256_subset_of_00001329"],
        "never_evaluated_confirmation": {
            "method": "local grep for 00001329|00001256|MET_HUMAN_Estevam|Estevam_2023|fraser-lab/MET across repo",
            "findings": "Matches only in NEW_DOUBLE_ARM_INVENTORY_SEARCH_20261204.md (search mention), prospective_double_arm_adrb2_staging build_adrb2_prospective_protocol.py (FGFR 00001329-a-3 listed as fallback candidate requiring its OWN separate frozen protocol), anonymous_release copies of that ADRB2 builder, and Cao raw RBP motif tables (coincidental substring). NO FGFR2/MET scores file, frozen protocol, derived table, or result summary exists.",
            "conclusion": "FGFR2 and MET are previously unevaluated fresh inventories (G5 satisfied).",
        },
    }

    # ---- identity integrity ----
    integrity = {"fgfr2": {}, "met": {}}
    for s, d in idman["fgfr2"]["per_set"].items():
        integrity["fgfr2"][s] = {"n_rows": d["n_rows"], "n_protein_unique": d["n_protein_unique"],
                                 "n_positions": d["n_positions"], "ref_allele_mismatches": d["ref_allele_mismatches"],
                                 "all_missense": d["class_counts"].get("missense") == d["n_rows"]}
    integrity["met"] = {k: idman["met"][k] for k in ["n_rows", "n_positions", "ref_allele_mismatches", "uniprot_range_1based"]}
    integrity["fgfr2_reference"] = {"uniprot": "P21802", "deposited_ref": "P21802 + C-terminal GSG tag (824 aa)",
                                    "kinase_window_461_780_identical_to_P21802": True, "offset": 0}
    integrity["met_reference"] = {"uniprot": "P08581", "construct": "P08581[1059:1345] (287 aa)", "offset0": 1058}

    # ---- split adequacy ----
    split_adequacy = {}
    for sid, s in splitman["surfaces"].items():
        split_adequacy[sid] = {"test_clusters": s["counts"]["test"]["positions"],
                               "dev_positions": s["counts"]["dev"]["positions"],
                               "test_rows": s["counts"]["test"]["rows"],
                               "ge_30_test_clusters": s["test_clusters_ge_30"]}

    audit = {
        "schema_version": "1.0",
        "audit_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat(),
        "discipline": "read-only metadata/identity audit; no label column parsed; no label statistic computed",
        "license_audit": license_audit,
        "overlap_audit": overlap_audit,
        "identity_integrity": integrity,
        "split_adequacy": split_adequacy,
        "excluded_fgfr2_set": idman["fgfr2"]["excluded_set"],
        "incidental_exposure_disclosure": {
            "event": "MaveDB /scores endpoint format probe (head -2) on urn:mavedb:00001329-a-3 displayed ONE data row including its score value incidentally.",
            "impact": "No label column was programmatically parsed; no label statistic computed; no selection/threshold/split decision used the exposed value. Identity manifests and splits were built exclusively from identity columns and reference sequences.",
            "mitigation": "All subsequent downloads read header only (head -1); the confirmatory candidate ranking does not depend on the exposed set's labels.",
        },
        "evidence_hashes": {k: hashman[k] for k in hashman if k.startswith(("crossref/", "elife/", "mavedb/exp", "mavedb/P"))},
    }
    json.dump(audit, open(os.path.join(MAN, "prefreeze_audit.json"), "w"), indent=1)
    print("license fgfr2:", fgfr2_licenses, "| natgenet:", license_audit["fgfr2"]["underlying_paper"]["license_urls"])
    print("license met elife:", license_audit["met"]["underlying_paper_elife"]["license_urls"], "| github:", license_audit["met"]["author_github"]["license_spdx"])
    print("overlap: fgfr2_in_touched", overlap_audit["fgfr2_in_touched"], "met_in_touched", overlap_audit["met_in_touched"],
          "fgfr2_met_variant_overlap", overlap_audit["fgfr2_met_exact_variant_overlap"])
    print("split adequacy:", json.dumps(split_adequacy))
    print("all FGFR2 ref mismatches zero:", all(v["ref_allele_mismatches"] == 0 for v in integrity["fgfr2"].values()))
    print("MET ref mismatches:", integrity["met"]["ref_allele_mismatches"])

if __name__ == "__main__":
    main()