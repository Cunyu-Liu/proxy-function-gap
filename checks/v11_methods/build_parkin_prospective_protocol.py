#!/usr/bin/env python3
"""Build the frozen protocol for the prospective double-arm experiment (Parkin activity).

Consumes prefrozen_audit.json (identity-only structural audit, labels NOT read).
The protocol is frozen (SHA-256 recorded) BEFORE any functional-label access.
"""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
AUDIT = json.loads((HERE / "prefrozen_audit.json").read_text())

P = {
 "analysis_id": "paper1_prospective_double_arm_v1",
 "title": "Prospective double-information-arm net-increment switch on a previously unevaluated inventory (Parkin Edinburgh activity)",
 "frozen_date": "2026-12-05",
 "task_origin": "ICML_2027_READINESS P0-1 / R11 C: utility-only + degeneracy-protection gate vs two fixed strong arms on a NEW inventory with pilot/evaluation separation",
 "surface": {
  "name": "parkin_activity",
  "urn": "urn:mavedb:00001281-a-2",
  "gse": "GSE335967",
  "endpoint": "pSer65-ubiquitin accumulation (E3 ligase activity) after mitochondrial depolarization; HeLa BxB1 landing-pad single-copy integration; FACS 4-bin + barcode NGS; Edinburgh pipeline (same lab/pipeline as GBA1 LysoFix-GBA)",
  "license": "CC0 (MaveDB score set); preprint bioRxiv 10.64898/2026.02.09.704817 CC BY 4.0",
  "mavedb_creation_date": "2026-06-28",
  "mavedb_modification_date": "2026-06-29",
  "reference": {"uniprot": "O60260", "length": AUDIT["uniprot_reference_length"],
                "sequence_sha256": AUDIT["uniprot_reference_sha256"],
                "fasta_file_sha256": AUDIT["uniprot_fasta_file_sha256"],
                "offset": 0,
                "target_dna_translation_matches_uniprot": True},
  "raw_csv_sha256": AUDIT["raw_csv_sha256"],
  "raw_csv_bytes": AUDIT["raw_csv_bytes"],
  "variants_only_sha256": AUDIT["variants_only_sha256"],
  "eligibility": {
   "rules": ["hgvs_pro matches ^p\\.([A-Z][a-z]{2})(\\d+)([A-Z][a-z]{2}|Ter|=)$",
             "single amino-acid substitution, alt not Ter/=/ambiguous",
             "reference allele equals UniProt O60260[pos-1] (offset 0)",
             "identity columns wt_aa/position/variant_aa agree with HGVS",
             "unique hgvs_pro (keep first)",
             "post-freeze mechanical filter: drop rows with non-finite score; count disclosed; position-hash split assignment unchanged by row removal"],
   "expected": {"raw_rows": AUDIT["raw_rows"], "kept_missense": AUDIT["kept_missense"],
                "skipped": AUDIT["skipped"], "positions": AUDIT["positions"],
                "missing_positions": AUDIT["missing_positions"],
                "ref_mismatch": 0, "identity_col_mismatch": 0, "duplicate_hgvs": 0},
   "post_freeze_assertions": {"final_n_ge_1000": True, "dev_variants_ge_200": True,
                              "test_variants_ge_417": True,
                              "nonfinite_dropped_count": "recorded, no threshold pre-registered beyond feasibility"}},
  "split": {"method": "position-cluster hash split, identical to esm_common.make_split",
            "salt": AUDIT["salt"],
            "order": "positions sorted by sha256(f'{salt}:{pos}') hexdigest; n_train=round(0.7*n_pos), n_dev=round(0.15*n_pos), test=remainder",
            "expected": AUDIT["split"]},
  "sequence_reconstruction": "sequence = ref[:pos-1] + alt + ref[pos:]; per-row assertion at load; WT reconstruction from ref alleles must equal UniProt O60260 (sha pinned)"
 },
 "arms": {
  "primary": {"name": "esm35_ridge", "hf_id": "facebook/esm2_t12_35M_UR50D",
              "revision": "6fbf070e65b0b7291e7bbcd451118c216cff79d8",
              "num_layers": 12, "embedding_dim": 480, "features_dim": 960, "batch_size": 8,
              "weight_sha256": {
               "config.json": "ae07364efa51e0fa1d81da3fe608f6d948abdbbb69785ba6e1df379a458e58ee",
               "model.safetensors": "e35647818e0e064351d4531ed480d225a002567b4b2b93ad3a9246d753150fc0",
               "pytorch_model.bin": "4e62e632f8e625ec86d5f82925afdab71fdf9f1378666a953ad3ab22f5f51b3e",
               "tokenizer_config.json": "7e9161ecdb548ec45a41cbc6b24aa4476fdd418461f491c4207baa99419a29ad",
               "vocab.txt": "0b82cc0a7c7cf9e567b1e5892d793285b9fbae822c964ca48696f7db44598e03",
               "special_tokens_map.json": "3aedcd4211c0d43aec4e607ff60a63255f3174ead795e997350f09a5f8cd9ee1"}},
  "fallback": {"name": "esm8_ridge", "hf_id": "facebook/esm2_t6_8M_UR50D",
               "revision": "c731040fcd8d73dceaa04b0a8e6329b345b0f5df",
               "num_layers": 6, "embedding_dim": 320, "features_dim": 640, "batch_size": 16,
               "weight_sha256": {
                "config.json": "facb9355e8252149f6f99dff5fd1e32e890c3c655362b261d0c81cd6b5839c85",
                "model.safetensors": "24c5fa474c48f3b754b86efe752d5f189d2bcd88190fa2270fc92b2ef3034189",
                "pytorch_model.bin": "9edcf393212f3a26684cd68ca8095ec43c2c341ee0fcc3ba7a4d3a47c5dc138f",
                "tokenizer_config.json": "7e9161ecdb548ec45a41cbc6b24aa4476fdd418461f491c4207baa99419a29ad",
                "vocab.txt": "0b82cc0a7c7cf9e567b1e5892d793285b9fbae822c964ca48696f7db44598e03",
                "special_tokens_map.json": "3aedcd4211c0d43aec4e607ff60a63255f3174ead795e997350f09a5f8cd9ee1"}},
  "inference": "EsmModel fp32 on real CUDA (assert torch.cuda.is_available(); CPU silent downgrade aborts), eval, no_grad, torch.manual_seed(0), padding with attention mask; last_hidden_state; residue token index = pos (BOS at 0); assert token at pos equals alt amino-acid id; reuse esm_common.extract_embeddings unchanged; HF_HUB_OFFLINE=1 with pinned cached weights",
  "features": "X = concat[h_mut(pos), h_mut(pos) - h_wt(pos)]; h_wt from single WT forward pass; float32 storage, float64 ridge",
  "ridge": {"solver": "w = solve(X^T X + alpha I, X^T y), no intercept, float64",
            "alpha_grid": [0.1, 1.0, 10.0, 100.0, 1000.0],
            "alpha_selection": "train-internal subsplit identical to esm_common.select_alpha: order train rows by sha256(f'{salt}_sub:{pos}') stable argsort, cut=int(0.8*n_train_rows), minimize subval MSE, refit on full train; dev/test NEVER used for fitting or selection",
            "fit_scope": "train split only; both arms fitted independently with identical procedure"},
  "scores": "raw float64 predictions stored; tie-robust primary caliber rounds to 9 decimals (ROUND_DECIMALS=9)"
 },
 "dev_nondeg_audit": {
  "stage_order": "dev audit written to results/dev_audit.json BEFORE any test-split evaluation (replay or deploy); enforced in code",
  "degeneracy": "max tie-group fraction of round9 scores on dev >= 0.5 -> degenerate (threshold identical to rgs_v3_1 / R11 decide())",
  "rejection_rule": "if EITHER arm is degenerate on dev -> candidate REJECTED for the double-information-arm question; run stops after writing dev_audit.json + rejection summary; report honestly; ADRB2_HUMAN_Jones_2020 fallback requires its own separate frozen protocol (not automatic)",
  "descriptive": ["dev R2 per arm", "dev Spearman per arm", "dev tie-robust tail recall per arm (k=max(3,ceil(0.1*n)), tie-break (-score, hgvs, row index))", "dev BoN-16 exact-expectation utility per arm", "dev/test max tie fraction and distinct score counts"],
  "feasibility": "dev rows >= 200 and test rows >= 417 (200 pilot + >216 remaining), asserted post-freeze on final frame"
 },
 "replay": {
  "design": "R11 A/D frozen caliber on the NEW inventory: 200 seeds (0..199); per seed rng=np.random.default_rng(seed); FIRST source=dev.iloc[rng.choice(len(dev),200,replace=False)], THEN pilot_idx=rng.choice(len(test),200,replace=False); rest=test.drop(pilot_idx); pilot rows and rest pool are row-disjoint; train/dev/test are position-cluster-disjoint",
  "utility": "BoN-16 exact expectation over all 16-subsets of the rest pool (scripts/gate_cross_task/policy.py best_rank_weights/utility, read-only reuse): scores round9, descending stable order, tie groups share rank mass with group-mean label; budget=16",
  "loss": "loss = max(u_primary, u_fallback) - u_chosen; loss_sd = loss / std(rest labels, ddof=0); correct iff loss <= 1e-10; oracle_tie iff |u_p - u_f| <= 1e-10 (any choice correct)",
  "policies": {
   "always_primary": "fixed ESM2-35M",
   "always_fallback": "fixed ESM2-8M",
   "source_utility": "decide(source)['utility']: u_p > u_f + 1e-10 on the 200-label source dev sample",
   "source_dual": "decide(source)['dual']: utility strictly better AND tie-weighted top-decile recall strictly better (+1e-12)",
   "source_guarded_dual": "decide(source)['guarded_dual']: not degenerate_p and (degenerate_f or dual)",
   "source_ctc": "decide(source)['ctc']: rank cutoff t_p <= t_f (q=ceil(19*(k+1)/20), k=(n+9)//10, exact elites lexsort((ids,-y)), rank ties lexsort((ids,-scores)))",
   "target_utility": "decide(pilot)['utility'] on the 200 target pilot labels",
   "target_dual": "decide(pilot)['dual']",
   "target_guarded_dual": "decide(pilot)['guarded_dual']",
   "target_ctc": "decide(pilot)['ctc']",
   "target_utility_guarded": "PRIMARY GATE G: not degenerate_p and (degenerate_f or u_p > u_f + 1e-10), degeneracy = round9 max tie-group fraction >= 0.5 on the pilot panel; utility-only head + degeneracy protection",
   "oracle": "chooses argmax(u_p, u_f) on the rest pool; NON-DEPLOYABLE upper bound, loss 0 by construction"
  },
  "metrics": "per policy: accuracy (mean correct), mean loss_sd, pick_primary rate; per task oracle_primary fraction, mean gap_sd, wrong-direction counts; 200 replays of ONE fixed inventory (sampling variability, not new studies)",
  "composition_drift_diagnostic": "descriptive, pre-registered: per replay pilot arm-gap (u_p-u_f on pilot, SD-normalized by pilot labels) vs rest arm-gap; Spearman over 200 replays + winner-flip count (R11 concrete precedent: rho=-0.923, 105/200 flips)"
 },
 "deploy_evaluation": {
  "design": "ONE-SHOT deploy caliber on the seed-0 replay split: pilot0 = seed-0 pilot rows (200 labels, cost counted), eval pool = test minus pilot0; gate G decided on pilot0; source_gated comparator decided on the seed-0 source dev sample via source_guarded_dual",
  "regret_caliber": "esm_common selected_regrets: regret = pool-max label - label of chosen; choose = best score among first 16 of a seeded permutation, tie-break (-score, hgvs, row index); RandomN = first row of permutation (scores None); permutation seeds 20261205..20261404 (200)",
  "arms": ["random", "esm35", "esm8", "gated (G on pilot0)", "source_gated (source_guarded_dual on seed-0 source)"],
  "relative_reduction_pct": "100*(random_mean_regret - arm_mean_regret)/random_mean_regret",
  "cluster_bootstrap": {"unit": "eval-pool position clusters", "replicates": 5000, "seed": 20261206,
                        "procedure": "resample positions with replacement, concatenate rows, unique bootstrap ids f'{hgvs}#{r}', recompute all arms with the same 200 permutation seeds per replicate; percentile 95% CI; sign_p = min(1, 2*min((d>=0).sum()+1, (d<=0).sum()+1)/(B+1))"},
  "contrasts": ["gated_minus_random (weak-baseline sanity)", "gated_minus_esm35", "gated_minus_esm8", "esm35_minus_esm8", "source_gated_minus_random"],
  "significance": "CI95 excludes 0 AND sign-p < 0.05 (frozen caliber)",
  "tie_robust": "primary round9; raw-caliber perturbation table jitter {0, 1e-12, 1e-10} on gated-arm raw scores (rng seed 20261207, uniform +-jitter); min nonzero round9 gap per arm on eval pool; distinct raw/round9 counts",
  "diagnostics": "eval-pool R2 and Spearman per arm; dev diagnostics mirrored; no q4 coverage analysis in this run (out of scope)"
 },
 "decision_rules": {
  "primary_go_switch": {
   "gate": "G = target_utility_guarded",
   "dual_threshold_R11D": "for EACH fixed arm A in {always_primary, always_fallback}: accuracy(G)-accuracy(A) >= 0.05 AND mean_loss_sd(A)-mean_loss_sd(G) >= 0.01",
   "replay_significance": "seed-level cluster bootstrap over the 200 replays (resample replays with replacement, B=10000, seed 20261205, paired mean loss_sd difference G-A, percentile CI95 excludes 0 in the favorable direction)",
   "deploy_significance": "deploy contrasts gated_minus_esm35 AND gated_minus_esm8 both significant (CI excludes 0, negative direction, sign-p<0.05)",
   "GO": "dual threshold vs BOTH fixed arms AND replay significance vs BOTH AND deploy significance vs BOTH -> net increment established on this new inventory",
   "power_ceiling_branch": "if oracle_primary fraction is 0 or 1 (one arm oracle in ALL 200 replays), the dual threshold vs the dominant arm is STRUCTURALLY UNREACHABLE (accuracy ceiling 100%, loss floor 0); this is disclosed BEFORE computation as a live possibility (GBA1/RAD51D/GCK precedent: dominant arm identical in all 200 rest pools). In that case GO cannot be established as literally specified; evaluate the harm-avoidance branch instead and report honestly.",
   "harm_avoidance_branch": "G significantly beats the INFERIOR fixed arm (replay bootstrap CI excludes 0 AND deploy contrast vs inferior arm significant) -> claim = 'gate value = harm avoidance / abstention, not net increment over both strong arms'; loss gap to the dominant arm reported descriptively, no tolerance threshold invented",
   "otherwise": "no significant advantage -> report 'gate value limited on this inventory' honestly; no threshold tuning after results"
  },
  "secondary_ablations_R11D": {
   "head_effect": "G vs target_guarded_dual: same dual threshold (>=5pp AND >=0.01 SD) -> supports removing the tail-recall condition on new data",
   "label_source_effect": "G vs source_utility: same dual threshold -> supports target-pilot calibration on new data",
   "guard_effect_descriptive": "G vs target_utility (unguarded): accuracy/loss delta reported; degeneracy protection expected inactive if both arms non-degenerate",
   "ctc_descriptive": "target_ctc accuracy/loss reported (CTC targets elite coverage, not BoN decision; descriptive only)"
  },
  "one_shot": "test split evaluated exactly once by this protocol (replay battery + seed-0 deploy caliber are one frozen evaluation design); results/summary.json existence aborts re-run; no escalation, no post-hoc threshold changes",
  "substance_anchor": "the 10% internal substance anchor of the 17-surface harness is NOT used here; Go uses the R11 D dual threshold"
 },
 "predictions": {
  "P1": "both arms non-degenerate on dev (max tie fraction < 0.5) and dev Spearman > 0.2 for both (GBA1 same-pipeline precedent 0.503/0.630); if violated -> candidate rejected per dev_nondeg_audit",
  "P2": "35M is the dominant rest-pool arm (GBA1 precedent), oracle_primary fraction > 0.5; whether it is 1.0 (power ceiling) is unknown pre-computation",
  "P3": "G passes the dual threshold vs the INFERIOR fixed arm (R11 D: fixed-arm losses 0.0735/0.0775 SD vs gate 0.0150)",
  "P4": "head effect G vs target_guarded_dual passes >=5pp AND >=0.01 SD (R11 D replication: +22.67pp / -0.0311 SD)",
  "P5": "label-source effect G vs source_utility passes >=5pp AND >=0.01 SD (R11 D: +18.67pp / -0.0327 SD)",
  "P6": "deploy gated_minus_random significant (weak-baseline sanity; GBA1 precedent 29.78% p=0.0004)",
  "P7": "pilot/rest composition-drift Spearman >= 0 (no R11-concrete-style reversal; pilot fraction 200/1324=15.1% similar to GBA1 13.25% which did not reverse)",
  "falsification_discipline": "every prediction is checked against frozen outputs and reported hit/miss; misses are disclosed, never repaired by re-running with changed rules"
 },
 "four_question_audit": {
  "q1_specific_failure_point": "utility-only gating can pick the wrong arm when pilot composition drifts (R11 concrete rho=-0.923, 105/200 winner flips); Parkin FACS ordinal scores compress near WT (GBA1 same-pipeline risk), potentially making both arms near-equivalent (no increment room) or one arm uniformly dominant (power ceiling). Both failure modes are measurable here before any claim.",
  "q2_worth_studying_without_method": "yes: PRKN VUS interpretation is valuable on its own (preprint reclassifies 173/184 VUS); whether paying 200 target labels for arm selection beats fixing one strong model is a deployment-economics question independent of RGS.",
  "q3_mechanism": "sequence -> folding / autoinhibitory-interface integrity -> E3 ligase activity -> pSer65-Ub accumulation; ESM2 frozen embeddings capture evolutionary/structural constraint; 35M vs 8M differ in representation quality; gate value arises only when the better arm varies with inventory composition or when one arm is harmful/degenerate.",
  "q4_new_falsifiable_prediction": "P1-P7 above, frozen before label access; in particular the Go switch itself is a falsifiable prediction of net increment on a previously unevaluated inventory, with the power-ceiling and harm-avoidance branches pre-registered."
 },
 "disclosures": {
  "analysis_prospective": "data public since 2026-06-28 (MaveDB) / 2026-10-02 (GEO per inventory search report); project NEVER evaluated this inventory (three-path confirmation in NEW_DOUBLE_ARM_INVENTORY_SEARCH_20261204.md §2); protocol freeze precedes any functional-label access; NOT publication-prospective and NOT a blind test",
  "download_before_freeze": "raw scores CSV downloaded before freeze (R7 precedent); pre-freeze parsing used ONLY identity columns (accession/hgvs_pro/wt_aa/position/variant_aa); a 400-byte header preview incidentally exposed ONE score value of row p.Ala120Ter (a Ter variant excluded by eligibility); no label statistics computed before freeze; disclosed verbatim",
  "non_independence": "same Edinburgh lab / same FACS landing-pad pipeline as GBA1 (urn:mavedb:00001327-a-1, already evaluated); Parkin and GBA1 are NOT independent surfaces; any aggregate claim must declare this pair non-independent",
  "single_surface": "one inventory, one pre-registered protocol; no cross-surface FWER claim; replays are resampling of a fixed inventory, not 200 independent studies",
  "endpoint_caveats": "FACS 4-bin ordinal scores near-WT compression (GBA1 precedent); activity endpoint only (-a-2); abundance (-a-1) NOT used in this run",
  "cost": "target-pilot rules cost 200 new labels per replay; source rules reuse dev labels (0 new); deploy caliber counts pilot0's 200 labels; no label-to-currency conversion exists in the project",
  "prior_evidence_direction": "8M/35M relative direction on GBA1/RAD51D/GCK was public in project reports before this protocol (R11 D); the NEW element is the previously unevaluated inventory + pilot/eval separation, not blindness to model-scale priors"
 },
 "compute": {
  "env": "/root/miniconda3/envs/lucaone_cu128/bin/python; CUBLAS_WORKSPACE_CONFIG=:4096:8; PYTHONPATH=checks; HF_HUB_OFFLINE=1",
  "gpu": "real CUDA required (shared RTX 5090 32GB); OOM -> wait-and-retry wrapper logs nvidia-smi occupancy per attempt; no silent CPU downgrade",
  "ridge_and_bootstrap": "CPU numpy float64 closed form; bootstrap seeds pinned",
  "read_only_reuse": ["checks/v11_methods/esm_common.py (extract_embeddings/select_alpha/ridge_fit/tie_robust/tail_recall/selected_regrets/order_for_seed/sign_p/spearman)",
                       "scripts/gate_cross_task/policy.py (best_rank_weights/utility/decide)"],
  "no_modification": "no existing data/checkpoint/result file is deleted or overwritten; all outputs under paper1_prospective_double_arm_v1/"
 },
 "verification": {
  "rounds": ">=3 independent passes: R1 main run with protocol/input hash assertions + one-shot guard; R2 remote independent implementation (exact-fraction BoN weights via math.comb, independent decide/degeneracy, independent bootstrap stream, replay-seed bootstrap cross-check); R3 local macOS third path (scipy + pandas round_trip double_precision=15, tolerance 1e-9)",
  "report": "deliverables/reports/docs/PROSPECTIVE_DOUBLE_ARM_20261205.md (Chinese)"
 },
 "freeze_history": [
  {"date": "2026-12-05", "event": "identity-only structural audit completed (prefrozen_audit.json); protocol built and SHA-256 frozen BEFORE any functional-label column was parsed"}
 ]
}

out = HERE / "prospective_double_arm_frozen_protocol.json"
out.write_text(json.dumps(P, indent=1) + "\n")
digest = hashlib.sha256(out.read_bytes()).hexdigest()
(HERE / "protocol_sha256.txt").write_text(digest + "\n")
print("protocol_sha256:", digest)