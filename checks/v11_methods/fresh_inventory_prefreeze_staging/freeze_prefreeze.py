#!/usr/bin/env python3
"""Freeze the FGFR2/MET fresh-inventory PREFREEZE artifacts BEFORE any label
access: identity manifests, split manifests, hash manifest, prefreeze audit,
the pre-registration-ready confirmatory protocol, and all builder scripts.

Writes manifests/fresh_inventory_prefreeze_frozen.json + protocol sha256 txt.
This freeze locks identity/split/hash + protocol prior to the guarded postfreeze
derived build (first label access). No label is parsed here. Stdlib only.
"""
import json, hashlib, os, datetime

ROOT = os.path.dirname(os.path.abspath(__file__))
MAN = os.path.join(ROOT, "manifests")
STAGING = ".pool_staging/fresh_inventory_prefreeze_staging"

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()

BUILDERS = ["build_identity_manifests.py", "build_split_manifests.py", "audit_prefreeze.py",
            "build_fresh_inventory_protocol.py", "freeze_prefreeze.py",
            "launch_fresh_inventory_confirmatory.sh",
            "das_estimand.py", "build_fresh_inventory_derived_postfreeze.py",
            "run_das_v1_tier2b_fresh.py", "test_fresh_runner_dry.py"]
MANIFESTS = ["identity_manifest.json", "split_manifest.json", "hash_manifest.json",
             "prefreeze_audit.json", "fresh_inventory_confirmatory_protocol.json"]

def main():
    entries = {}
    for b in BUILDERS:
        p = os.path.join(ROOT, b)
        if os.path.exists(p):
            entries[f"builder/{b}"] = {"path": f"{STAGING}/{b}", "sha256": sha(p), "bytes": os.path.getsize(p)}
    for m in MANIFESTS:
        p = os.path.join(MAN, m)
        entries[f"manifest/{m}"] = {"path": f"{STAGING}/manifests/{m}", "sha256": sha(p), "bytes": os.path.getsize(p)}
    # per-set identity TSVs + split TSVs
    for f in sorted(os.listdir(MAN)):
        if f.startswith("identity_") and f.endswith(".tsv"):
            entries[f"identity_tsv/{f}"] = {"path": f"{STAGING}/manifests/{f}", "sha256": sha(os.path.join(MAN, f)), "bytes": os.path.getsize(os.path.join(MAN, f))}
        if f.startswith("split_") and f.endswith(".tsv"):
            entries[f"split_tsv/{f}"] = {"path": f"{STAGING}/manifests/{f}", "sha256": sha(os.path.join(MAN, f)), "bytes": os.path.getsize(os.path.join(MAN, f))}
    # protocol md (if present)
    md = os.path.join(ROOT, "FRESH_INVENTORY_PREFREEZE_PROTOCOL_20261206.md")
    if os.path.exists(md):
        entries["protocol_md"] = {"path": f"{STAGING}/FRESH_INVENTORY_PREFREEZE_PROTOCOL_20261206.md", "sha256": sha(md), "bytes": os.path.getsize(md)}

    idman = json.load(open(os.path.join(MAN, "identity_manifest.json")))
    splitman = json.load(open(os.path.join(MAN, "split_manifest.json")))
    frozen = {
        "analysis_id": "fresh_inventory_prefreeze_fgfr2_met_v1",
        "schema_version": "1.0",
        "frozen_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "frozen_before_any_label_access": True,
        "discipline": {
            "identity_only_parse": True,
            "no_label_column_parsed": True,
            "no_label_statistic_computed": True,
            "mavedb_scoreDistribution_scoreCalibrations_not_read": True,
            "no_gpu_job_launched": True,
            "no_tracked_file_modified": True,
            "incidental_exposure": "one -a-3 row score displayed during endpoint format probe; disclosed in prefreeze_audit.json; no statistic/decision used it",
        },
        "resource_constraints": "local CPU-only; identity/metadata downloads + parses; no training/inference/GPU/remote; no git; no credentials",
        "candidates": {
            "fgfr2": {"uniprot": "P21802", "n_sets": len(idman["fgfr2"]["per_set"]),
                      "primary_candidate_set": "urn:mavedb:00001329-a-3",
                      "library_protein_unique": idman["fgfr2"]["library_overlap_summary"]["lib_00001329_unique"],
                      "test_clusters": splitman["surfaces"]["fgfr2_P21802_461_780"]["counts"]["test"]["positions"]},
            "met": {"uniprot": "P08581", "assay": "MET_HUMAN_Estevam_2023",
                    "n_rows": idman["met"]["n_rows"],
                    "test_clusters": splitman["surfaces"]["met_P08581_1059_1345"]["counts"]["test"]["positions"]},
        },
        "confirmatory_run_status": "BLOCKED until GPU scoring authorized; protocol pre-registration-ready; runner + postfreeze builder implemented and synthetic-dry-tested (no real label/embedding/GPU/test executed)",
        "freeze_history": [
            {"event": "initial_prefreeze", "detail": "identity/split/hash manifests + confirmatory protocol frozen before any label access"},
            {"event": "runner_implementation_update", "detail": "added das_estimand.py (verbatim DAS-v1 estimand reuse), guarded postfreeze derived builder, confirmatory runner (prepare/extract/fit/dev_audit/deploy/summarize/combine), synthetic dry tests (13 groups pass); regime_criterion tau_sd=0.02 added; re-frozen still before any label access; no real label/embedding/GPU/test executed"}
        ],
        "input_manifest_sha256": None,
        "entries": entries,
    }
    # hash of the entry table (input manifest analogue)
    blob = json.dumps(entries, sort_keys=True).encode()
    frozen["input_manifest_sha256"] = hashlib.sha256(blob).hexdigest()
    out = os.path.join(MAN, "fresh_inventory_prefreeze_frozen.json")
    json.dump(frozen, open(out, "w"), indent=1)
    with open(os.path.join(ROOT, "prefreeze_frozen_sha256.txt"), "w") as f:
        f.write(sha(out) + "  manifests/fresh_inventory_prefreeze_frozen.json\n")
    print("FROZEN", out)
    print("entries:", len(entries), "input_manifest_sha256:", frozen["input_manifest_sha256"])
    print("frozen_json_sha256:", sha(out))
    print("candidates:", json.dumps(frozen["candidates"]))

if __name__ == "__main__":
    main()