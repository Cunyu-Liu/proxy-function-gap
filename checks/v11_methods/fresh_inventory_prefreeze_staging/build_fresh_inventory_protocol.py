#!/usr/bin/env python3
"""Build the pre-registration-ready DAS-v1 Tier-2b fresh-inventory confirmatory
protocol (FGFR2 / MET). Inherits the DAS-v1 estimand, thresholds, bootstrap and
stop rules verbatim; adds fresh-inventory surfaces, arms, splits and compute
commands. This protocol is READY to freeze; the confirmatory run itself is
BLOCKED until GPU scoring is authorized (shared GPU; no GPU jobs in this swarm).

Identity/split/hash manifests are frozen separately by freeze_prefreeze.py
BEFORE any label access. No label is parsed here. Standard library only.
"""
import json, hashlib, os, datetime

ROOT = os.path.dirname(os.path.abspath(__file__))
MAN = os.path.join(ROOT, "manifests")
STAGING = ".pool_staging/fresh_inventory_prefreeze_staging"
ADRB2 = os.path.join(ROOT, "..", "prospective_double_arm_adrb2_staging",
                     "prospective_double_arm_adrb2_frozen_protocol.json")
DAS_FROZEN = os.path.join(ROOT, "..", "das_v1_staging", "das_v1_frozen_protocol.json")

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

def main():
    idman = json.load(open(os.path.join(MAN, "identity_manifest.json")))
    splitman = json.load(open(os.path.join(MAN, "split_manifest.json")))
    audit = json.load(open(os.path.join(MAN, "prefreeze_audit.json")))
    das = json.load(open(DAS_FROZEN))
    adrb2 = json.load(open(ADRB2))

    # Candidate surfaces for the first confirmatory run. RANKING (protocol md §4):
    # MET #1 (direct published per-assay two-model prior ESM2-8M/35M Spearman
    # 0.452/0.515, top-recall 0.143/0.148; CC BY 4.0 + MIT; clean protein-level
    # pool; dense per-position coverage), FGFR2 #2 (fresher 2026-11-20, multi-drug
    # cross-context extension, but class-level prior only, CC BY-SA, nt-level pool).
    # Surface order => boot seed 20261206+i (DAS protocol §3.3).
    surfaces = {
        "met_estevam2023": {
            "gene": "MET", "uniprot": "P08581",
            "source": "ProteinGym v1.3 MET_HUMAN_Estevam_2023 (eLife 2024-09-13, DOI 10.7554/eLife.91619)",
            "endpoint": "human cell line growth linked to kinase activity (IL-3 withdrawal); single-aa substitutions, construct 1-287 = P08581 1059-1345",
            "license": "CC BY 4.0 (eLife); author GitHub MIT; ProteinGym data follows original paper",
            "identity_tsv": idman["met"]["identity_tsv"],
            "raw_scores_csv": idman["met"]["raw_csv"],
            "n_rows": idman["met"]["n_rows"],
            "n_protein_unique": idman["met"]["n_rows"],
            "split_surface_id": "met_P08581_1059_1345",
            "pool_unit": "protein substitution row",
            "public_date": "2023-08-03 (bioRxiv) / 2024-09-13 (eLife); analysis-prospective only",
            "published_two_model_prior": {"ESM2_8M_Spearman": 0.452, "ESM2_35M_Spearman": 0.515,
                                          "ESM2_8M_Top_recall": 0.143, "ESM2_35M_Top_recall": 0.148,
                                          "source": "ProteinGym official DMS_substitutions_{Spearman,Top_recall}_DMS_level.csv (published zero-shot aggregates; NOT computed from this inventory's labels)"},
            "boot_seed": 20261206,
            "rank": 1,
        },
        "fgfr2_erdafitinib": {
            "gene": "FGFR2", "uniprot": "P21802",
            "source": "MaveDB urn:mavedb:00001329-a-3 (Nat Genet 2025-12-08, DOI 10.1038/s41588-025-02431-8)",
            "endpoint": "NCI-H1581 overexpression positive-selection resistance to erdafitinib (fitness); missense-only deposited rows",
            "license": "CC BY-SA 4.0 (MaveDB deposit); underlying paper CC BY 4.0",
            "identity_tsv": idman["fgfr2"]["per_set"]["00001329-a-3"]["identity_tsv"],
            "raw_scores_csv": idman["fgfr2"]["per_set"]["00001329-a-3"]["raw_scores_csv"],
            "n_rows": idman["fgfr2"]["per_set"]["00001329-a-3"]["n_rows"],
            "n_protein_unique": idman["fgfr2"]["per_set"]["00001329-a-3"]["n_protein_unique"],
            "split_surface_id": "fgfr2_P21802_461_780",
            "pool_unit": "deposited nt-level row (protein proxy keyed by (wt,pos,alt); no label aggregation pre-registered)",
            "public_date": "2026-11-20 (MaveDB); analysis-prospective only",
            "published_two_model_prior": {"note": "FGFR2 absent from ProteinGym (0 benchmark rows); only class-level kinase prior (e.g. SRC_HUMAN_Ahler_2019 ESM2-8M/35M 0.447/0.486); no direct per-assay published two-model evidence"},
            "boot_seed": 20261207,
            "rank": 2,
        },
    }
    for sid, s in surfaces.items():
        sp = splitman["surfaces"][s["split_surface_id"]]
        s["split"] = {"test_clusters": sp["counts"]["test"]["positions"],
                      "dev_positions": sp["counts"]["dev"]["positions"],
                      "train_positions": sp["counts"]["train"]["positions"],
                      "test_rows": sp["counts"]["test"]["rows"],
                      "split_tsv": sp["split_tsv"], "split_tsv_sha256": sp["split_tsv_sha256"],
                      "ge_30_test_clusters": sp["test_clusters_ge_30"]}

    protocol = {
        "analysis_id": "das_v1_tier2b_fresh_inventory_v1",
        "schema_version": "1.0",
        "status": "pre-registration-ready; confirmatory run BLOCKED until GPU scoring authorized (shared GPU; no GPU jobs in prefreeze swarm)",
        "built_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "task_origin": "DAS-v1 frozen protocol §11 Tier-2b: C-METHOD aggregate significance requires fresh inventories (>=30 test clusters, dev gate pass); existing-asset method family M has only 2 surfaces (sign-test floor p=0.5). FGFR2/MET prepared as fresh candidate inventories.",
        "inherits_from": {
            "das_v1_frozen_protocol": ".pool_staging/das_v1_staging/das_v1_frozen_protocol.json",
            "das_v1_frozen_protocol_sha256": sha(DAS_FROZEN),
            "protocol_md": "deliverables/reports/docs/DEGENERACY_AWARE_SELECTION_PROTOCOL_20261206.md",
        },
        "estimand": das["estimand"],
        "thresholds": das["thresholds"],
        "bootstrap": {**das["bootstrap"], "seeds": {sid: s["boot_seed"] for sid, s in surfaces.items()},
                      "new_surface_seed_rule": "20261206+i by surface order (DAS protocol §3.3); met_estevam2023 rank1 i=0 -> 20261206, fgfr2_erdafitinib rank2 i=1 -> 20261207"},
        "surfaces": surfaces,
        "arms": {
            "primary": adrb2["arms"]["primary"],
            "secondary": adrb2["arms"]["fallback"],
            "role_note": "primary9 = round9(esm35_ridge proxy score) deployed arm; secondary9 = round9(esm8_ridge proxy score) DAS-sec secondary key. Both arms must pass dev non-degeneracy audit. Ridge readout train-only alpha (CPU numpy float64 closed form).",
            "inference": adrb2["arms"]["inference"],
            "checkpoint_reuse": "pinned HF revisions + weight sha256 reused read-only from prospective_double_arm_adrb2_frozen_protocol.json (same ESM2 t6_8M / t12_35M checkpoints)",
        },
        "dev_nondeg_audit": {
            "per_arm": ["round-9 unique values / max tie-group fraction / min positive gap (diagnostic, no adaptive re-round)",
                        "arm-level degeneracy: max tie-group fraction >= 0.5 -> degenerate (inherit v3.1)",
                        "boundary cut: dev descending score rank16 == rank17 (k=16); record boundary group size g and key-dependent slots m"],
            "secondary_gate_G1": "secondary dev non-degenerate (max_tie<0.5) AND min_pos_gap>2e-10",
            "secondary_gate_G2": "within dev boundary group Spearman(secondary,label) one-sided exact/permutation p<=0.05",
            "rejection_rule": "if deployed arm degenerate and no informative secondary -> candidate REJECTED for C-METHOD; stop after dev_audit.json + rejection summary; honest disclosure (correct abstention is a positive result, v3.2 discipline)",
        },
        "decision_rules": {
            "branch_A": "arm-level degeneracy >=0.5: arm decision inherits v3.1; DAS does not change arm selection; within-group tie-break DAS-uni; any gain flagged id-artifact candidate",
            "branch_B": "dev boundary cut AND arm non-degenerate: G1∧G2 pass -> DAS-sec (test boundary group ordered by secondary9 desc, round9/id/row; sub-ties -> frozen-seed uniform expectation); fail -> DAS-uni (uniform randomization, analytic expectation)",
            "branch_C": "no dev boundary cut: frozen (-score9, id, row) bitwise unchanged; test-side cut diagnostic only",
            "main_contrast": "Delta = U(DAS) - U(B1); B1 = frozen id-lex (-score9, Sequence ID, row); regret diff = -Delta",
            "success_M2": ">=1 power-adequate surface (>=30 test clusters, dev gate pass) with DAS-B1 paired cluster-bootstrap Holm-adjusted CI upper < 0 AND P6 zero-perturbation all pass -> C-METHOD confirmed",
            "failure_F2": "all passing surfaces DAS-B1 CI contains 0 or direction reversed -> C-METHOD falsified; C-EVAL unaffected",
            "multiplicity": "within-surface single contrast; cross-surface Holm alpha=0.05; Tier-2 reported separately from Tier-1, never merged; no heterogeneous mean-effect pooling",
        },
        "stop_rules": das["stop_rules"] + [
            "GPU/remote scoring forbidden until explicit authorization; prefreeze swarm launches no GPU job",
            "identity/split/hash manifest mismatch abort",
            "first label access only via guarded postfreeze derived build AFTER prefreeze freeze",
        ],
        "predictions": {
            "P1": "both arms non-degenerate on dev (max tie < 0.5); MET has direct published per-assay two-model prior (ESM2-8M/35M zero-shot Spearman 0.452/0.515, top-recall 0.143/0.148, official ProteinGym benchmark files re-read this run); FGFR2 has class-level kinase prior only (absent from ProteinGym)",
            "P6": "non-boundary-cut surfaces bitwise zero-perturbation under id relabel / row permutation",
            "P7": ">=1 NEW fresh surface shows DAS vs B1 decision shift or |caliber gap| CI excludes 0",
            "P8": "C-METHOD aggregate significance testable only on Tier-2 power-adequate surfaces (>=30 test clusters); both candidates satisfy cluster count pre-freeze",
            "falsification_discipline": "every prediction checked against frozen outputs; misses disclosed, never repaired by changing rules post-test",
        },
        "compute": {
            "env": adrb2["compute"]["env"],
            "gpu": adrb2["compute"]["gpu"],
            "ridge_and_bootstrap": adrb2["compute"]["ridge_and_bootstrap"],
            "read_only_reuse": adrb2["compute"]["read_only_reuse"],
            "no_modification": "no existing data/checkpoint/result deleted or overwritten; all outputs under paper1_das_v1_tier2b_fresh_inventory_v1/",
            "remote_results_dir": "/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_das_v1_tier2b_fresh_inventory_v1/",
        },
        "regime_criterion": {
            "tau_sd": 0.02,
            "competitive_regime": "abs(delta_dev) <= tau_sd; delta_dev = (U_tn(primary)-U_tn(fallback))/dev_label_sd (tie-neutral dev BoN-16 utility gap, SD-normalized)",
            "dominant_regime": "otherwise -> dominant; single-arm dominance; C-METHOD net-increment NOT confirmable (Parkin power-ceiling lesson); disclosed, not repaired",
            "inheritance": "tau_sd=0.02 inherited from prospective_double_arm_adrb2_frozen_protocol.json regime_criterion",
        },
        "runner": {
            "script": "checks/v11_methods/run_das_v1_tier2b_fresh.py",
            "estimand_module": "checks/v11_methods/das_estimand.py (verbatim DAS-v1 estimand reuse from run_das_v1.py)",
            "postfreeze_builder": "checks/v11_methods/build_fresh_inventory_derived_postfreeze.py (FIRST label access, guarded one-shot)",
            "dry_test": "checks/v11_methods/test_fresh_runner_dry.py (synthetic only; 13 groups pass)",
            "stages": ["prepare", "extract", "fit", "dev_audit", "deploy", "summarize", "combine"],
            "stage_notes": {
                "prepare": "prefreeze + protocol hash assertions; identity frame == frozen TSV; frozen split re-assertion; no label statistic",
                "extract": "ESM2-35M/8M frozen embeddings on real CUDA (require_cuda assert; OOM exit 75 wait-and-retry)",
                "fit": "train-only ridge alpha (esm_common.select_alpha 80/20 position-hash subval) + ridge_fit; raw float64 scores",
                "dev_audit": "DAS dev boundary-tie + secondary-key G1/G2 audit BOTH arms + non-dominance regime gate BEFORE any test; degeneracy rejection stops run",
                "deploy": "ONE-SHOT test: exact U_tn/U_id/U_DAS; caliber-matched cluster bootstrap B=5000; C-EVAL (caliber gap) and C-METHOD (DAS-B1) separate",
                "summarize": "per-surface C-EVAL/C-METHOD verdicts + predictions P1/P6/P7/P8 + regime; one-shot summary.json",
                "combine": "cross-surface Holm for C-METHOD; C-EVAL reported separately, never merged"
            },
            "framework_reuse": "esm_common.py (extract_embeddings/select_alpha/ridge_fit/spearman/dump_json) read-only; ADRB2/Parkin stage guards + one-shot + dev-before-test + regime gate; DAS-v1 estimand verbatim",
        },
        "commands": {
            "launcher": f"{STAGING}/launch_fresh_inventory_confirmatory.sh",
            "gpu_extract": "PY checks/v11_methods/run_das_v1_tier2b_fresh.py extract  (real CUDA, OOM rc=75 wait-and-retry <=6 attempts, occupancy logged; NOT launched in prefreeze swarm)",
            "cpu_stages": "PY checks/v11_methods/run_das_v1_tier2b_fresh.py {prepare,fit,dev_audit,deploy,summarize} <surface>; then combine (cross-surface Holm)",
            "first_label_access": "PY checks/v11_methods/build_fresh_inventory_derived_postfreeze.py (guarded one-shot, AFTER prefreeze freeze)",
            "prefreeze_local_cpu": [
                f"python3 {STAGING}/build_identity_manifests.py",
                f"python3 {STAGING}/build_split_manifests.py",
                f"python3 {STAGING}/audit_prefreeze.py",
                f"python3 {STAGING}/build_fresh_inventory_protocol.py",
                f"python3 {STAGING}/freeze_prefreeze.py",
            ],
        },
        "disclosures": [
            "analysis-prospective only (data already public); NOT publication-prospective blind test; protocol frozen before label access satisfies the executable prospective discipline but not blind wet-lab prospective.",
            "FGFR2 cross-drug surfaces share one variant library -> NOT independent; 00001256 FGFR2 library is a strict subset of 00001329; aggregate denominators must use independent-protein/independent-lab caliber.",
            "FGFR2 urn:mavedb:00001329-a-1 excluded (metadata inconsistency title/targetGene=FGFR3, n=2784).",
            "Incidental single-row score exposure on -a-3 during endpoint format probe disclosed in prefreeze_audit.json; no label statistic computed; no decision used it.",
            "Published ProteinGym zero-shot Spearman aggregates (MET 0.452/0.515) are external published priors, NOT computed from these inventories' labels; dev non-degeneracy audit is the actual first gate.",
            "FGFR2 deposited reference = P21802 + C-terminal GSG tag; kinase window 461-780 identical to P21802 (offset 0). MET construct = P08581[1059:1345].",
        ],
        "prefreeze_freeze_pointer": f"{STAGING}/manifests/fresh_inventory_prefreeze_frozen.json",
        "verification": {
            "round1": "builder syntax + identity-only discipline self-check (no score column index accessed)",
            "round2": "independent re-parse of identity columns + reference-allele re-assertion + split hash recompute",
            "round3": "hash manifest three-path (hashlib/shasum/openssl) + deterministic rebuild byte-identity",
        },
    }
    out = os.path.join(MAN, "fresh_inventory_confirmatory_protocol.json")
    json.dump(protocol, open(out, "w"), indent=1)
    print("WROTE", out)
    print("surfaces:", {k: (v["n_rows"], v["split"]["test_clusters"], v["split"]["ge_30_test_clusters"]) for k, v in surfaces.items()})
    print("estimand k/round:", protocol["estimand"]["k"], protocol["estimand"]["round"])
    print("boot seeds:", protocol["bootstrap"]["seeds"])

if __name__ == "__main__":
    main()