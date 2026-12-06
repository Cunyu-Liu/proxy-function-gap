#!/usr/bin/env python3
"""Synthetic dry tests for the FGFR2/MET DAS-v1 Tier-2b confirmatory runner.

NO real labels, NO embeddings, NO GPU, NO test evaluation. All numbers synthetic.
Verifies the scientific core (verbatim DAS-v1 estimand), guards, regime gate,
caliber-matched bootstrap, C-EVAL / C-METHOD separation, and the guarded
postfreeze eligibility logic. Run: python3 test_fresh_runner_dry.py
"""
import hashlib
import json
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
TMP = tempfile.mkdtemp(prefix="fresh_dry_")
os.environ["FRESH_ROOT"] = TMP  # must be set before importing the runner (ROOT read at import)
sys.path.insert(0, str(HERE))
import das_estimand as D
import run_das_v1_tier2b_fresh as R
import build_fresh_inventory_derived_postfreeze as B

PASS = []


def ok(name):
    PASS.append(name)
    print("OK", name)


# ---------- 1. estimand self-tests ----------
def test_estimand():
    rng = np.random.default_rng(7)
    y = rng.normal(size=60)
    s = np.round(rng.integers(0, 5, 60) / 5.0, 9)  # heavy ties
    base = D.u_tie_neutral(y, s)
    for _ in range(30):
        p = rng.permutation(60)
        assert D.u_tie_neutral(y[p], s[p]) == base, "U_tn row-permutation not bitwise invariant"
    assert abs(D.u_tie_neutral(y, np.zeros(60)) - float(y.mean())) < 1e-12, "constant score != mean"
    # id-lex dual path: vectorized key-rank vs manual sorted choose expectation
    ids = np.array([f"id{rng.integers(0, 8)}" for _ in range(60)])
    rank = D.make_id_key_rank(s, ids)
    u_vec = D.u_key_order(y, rank)
    order = sorted(range(60), key=lambda i: (-round(float(s[i]), 9), ids[i], i))
    w = D.best_rank_weights(60)
    u_manual = float(np.sum(w[:60 - 16 + 1] * y[order][:60 - 16 + 1]))
    assert abs(u_vec - u_manual) < 1e-12, "id-lex dual path mismatch"
    # sec key rank ordering: primary desc, secondary desc, id, row
    sp = np.round(rng.integers(0, 3, 60) / 3.0, 9)
    sf = np.round(rng.integers(0, 3, 60) / 3.0, 9)
    sr = D.make_sec_key_rank(sp, sf, ids)
    so = sorted(range(60), key=lambda i: (-round(float(sp[i]), 9), -round(float(sf[i]), 9), ids[i], i))
    assert list(np.argsort(sr, kind="stable")) == so, "sec key rank order mismatch"
    ok("estimand: U_tn invariance / constant=mean / id-lex & sec dual-path")


# ---------- 2. dev_audit boundary cut ----------
def test_dev_audit():
    y = np.arange(40, dtype=float)
    s_cut = np.array([1.0] * 20 + [0.5] * 20)
    da = D.dev_audit(s_cut, y)
    assert da["degenerate"] is True and da["max_tie_frac"] == 0.5
    assert da["boundary_cut"] is True and da["boundary_group"] == 20 and da["slots_inside"] == 16
    s_distinct = np.arange(40, dtype=float) / 40.0
    da2 = D.dev_audit(s_distinct, y)
    assert da2["degenerate"] is False and da2["boundary_cut"] is False
    ok("dev_audit: boundary-cut + degeneracy detection")


# ---------- 3. secondary gate G1/G2 ----------
def test_secondary_gate():
    rng = np.random.default_rng(3)
    n = 40
    y = rng.normal(size=n)
    # deployed arm: boundary tie group covering rank 16/17 (indices 0..19 tied at 1.0)
    dep = np.array([1.0] * 20 + list(np.linspace(0.4, 0.0, 20)))
    d_dep = D.dev_audit(dep, y)
    # secondary informative within boundary group: correlates with label
    sec_good = np.round(y + rng.normal(0, 0.05, n), 9)
    da_sec_good = D.dev_audit(sec_good, y)
    g_good = D.secondary_gate(d_dep, da_sec_good, dep, sec_good, y, seed=11, nperm=2000)
    assert g_good["G1"] is True
    # secondary degenerate -> G1 False
    sec_deg = np.zeros(n)
    da_sec_deg = D.dev_audit(sec_deg, y)
    g_deg = D.secondary_gate(d_dep, da_sec_deg, dep, sec_deg, y, seed=11, nperm=200)
    assert g_deg["G1"] is False and g_deg["pass"] is False
    ok("secondary_gate: G1 degeneracy veto + G2 permutation path runs")


# ---------- 4. regime gate ----------
def test_regime():
    cases = [(0.01, True), (0.05, False), (0.02, True), (0.0200001, False), (-0.019, True), (0.0, True)]
    for dd, want in cases:
        got = R.regime_decision(dd)
        assert got["competitive_regime"] is want, (dd, got)
        assert got["regime"] == ("competitive" if want else "dominant")
    ok("regime_decision: competitive/dominant boundary (6 cases)")


# ---------- 5. das_branch + caliber-matched bootstrap ----------
def test_branch_boot():
    rng = np.random.default_rng(5)
    n_dev, n_test = 40, 60
    ydev = rng.normal(size=n_dev); ytest = rng.normal(size=n_test)
    ids_dev = np.array([f"d{i}" for i in range(n_dev)])
    ids_test = np.array([f"t{i}" for i in range(n_test)])
    cluster = np.array([str(i % 20) for i in range(n_test)])
    # branch C: distinct deployed scores, no boundary cut
    depC = np.linspace(1.0, 0.0, n_dev)
    devC = {"primary": depC, "fallback": rng.normal(size=n_dev), "label": ydev, "id": ids_dev}
    testC = {"primary": np.linspace(1.0, 0.0, n_test), "fallback": rng.normal(size=n_test),
             "label": ytest, "id": ids_test, "cluster": cluster}
    brC = R.das_branch(devC, testC, "primary", "fallback", seed=20261206)
    assert brC["branch"] == "C"
    assert brC["das_U"] == brC["U_id_dep"]
    statC = R.method_stat_factory(testC, "primary", "fallback", "C")
    ciC, valsC = D.boot_contrast(testC, statC, 20261206, b=200)
    assert np.allclose(valsC, 0.0), "branch C method delta must be bitwise 0"
    # branch A: deployed arm degenerate
    depA = np.array([1.0] * 20 + [0.5] * 20)
    devA = {"primary": depA, "fallback": rng.normal(size=n_dev), "label": ydev, "id": ids_dev}
    testA = {**testC, "primary": np.array([1.0] * 30 + [0.5] * 30)}
    brA = R.das_branch(devA, testA, "primary", "fallback", seed=20261206)
    assert brA["branch"] == "A"
    assert brA["das_U"] == D.u_tie_neutral(ytest, testA["primary"])
    # bootstrap determinism
    statA = R.method_stat_factory(testA, "primary", "fallback", "A")
    ci1, v1 = D.boot_contrast(testA, statA, 20261206, b=200)
    ci2, v2 = D.boot_contrast(testA, statA, 20261206, b=200)
    assert np.array_equal(v1, v2), "caliber-matched bootstrap not deterministic"
    # caliber stat = U_id - U_tn
    cstat = R.caliber_stat_factory(testA, "primary")
    rows = np.arange(n_test)
    assert abs(cstat(rows) - (D.u_key_order(ytest, D.make_id_key_rank(testA["primary"], ids_test))
                              - D.u_tie_neutral(ytest, testA["primary"]))) < 1e-12
    ok("das_branch A/C + caliber-matched bootstrap determinism + caliber stat")


# ---------- 6. holm ----------
def test_holm():
    adj = R.holm({"a": 0.01, "b": 0.04, "c": 0.03})
    assert abs(adj["a"] - 0.03) < 1e-12 and abs(adj["b"] - 0.06) < 1e-12 and abs(adj["c"] - 0.06) < 1e-12
    ok("holm step-down adjustment")


# ---------- 7. postfreeze eligibility (synthetic) ----------
def test_postfreeze_eligibility():
    ref = "ACDEFGHIKLMNPQRSTVWY" * 2  # 40 aa
    raw = pd.DataFrame({"mutant": ["A1C", "A1A", "C2D", "A1C", "X9Z", "A1;C2"],
                        "mutated_sequence": [ref[:0] + "C" + ref[1:], ref, ref[:1] + "D" + ref[2:],
                                             ref[:0] + "C" + ref[1:], "bad", "bad"],
                        "DMS_score": [1.0, 0.0, 2.0, 1.0, 0.0, 0.0]})
    frame, skipped = B.eligibility_met(raw, ref)
    assert skipped["synonymous"] == 1 and skipped["duplicate_mutant"] == 1
    assert skipped["mutant_unparseable"] == 1 and skipped["multi_mutant"] == 1
    assert len(frame) == 2 and frame["hgvs"].tolist() == ["A1C", "C2D"]
    assert frame["uniprot_pos"].tolist() == [1059, 1060]
    # FGFR2 eligibility
    refp = "ACDEFGHIKLMNPQRSTVWY" * 30  # 600 aa
    rawf = pd.DataFrame({"accession": ["u#1", "u#2", "u#3", "u#1"],
                         "hgvs_nt": ["c.1A>C", "c.4C>D", "c.7G>T", "c.1A>C"],
                         "hgvs_pro": ["p.Ala1Cys", "p.Cys2Asp", "p.Asp3Val", "p.Ala1Cys"],
                         "score": [1.0, 2.0, 3.0, 1.0]})
    ff, skf = B.eligibility_fgfr2(rawf, refp)
    assert skf["duplicate_accession"] == 1 and skf["ref_mismatch"] == 0 and len(ff) == 3
    assert ff["pos"].tolist() == [1, 2, 3] and ff["sequence"].iloc[0][0] == "C"
    ok("postfreeze eligibility MET/FGFR2 (synthetic, no real labels)")


# ---------- 8. guards + summarize separation (temp ROOT) ----------
def _setup_root():
    root = Path(TMP)
    (root / "protocol").mkdir(parents=True, exist_ok=True)
    (root / "prefreeze" / "manifests").mkdir(parents=True, exist_ok=True)
    P = {"analysis_id": "das_v1_tier2b_fresh_inventory_v1", "disclosures": ["synthetic"],
         "bootstrap": {"seeds": {"met_estevam2023": 20261206}},
         "surfaces": {"met_estevam2023": {"gene": "MET", "split_surface_id": "met_P08581_1059_1345",
                                          "identity_tsv": "identity_met_MET_HUMAN_Estevam_2023.tsv"}},
         "dev_nondeg_audit": {"rejection_rule": "synthetic"},
         "regime_criterion": {"tau_sd": 0.02}}
    pp = root / "protocol" / "fresh_inventory_confirmatory_protocol.json"
    pp.write_text(json.dumps(P))
    (root / "protocol" / "protocol_sha256.txt").write_text(hashlib.sha256(pp.read_bytes()).hexdigest() + "\n")
    frozen = {"entries": {}, "frozen_before_any_label_access": True,
              "input_manifest_sha256": hashlib.sha256(json.dumps({}, sort_keys=True).encode()).hexdigest()}
    (root / "prefreeze" / "manifests" / "fresh_inventory_prefreeze_frozen.json").write_text(json.dumps(frozen))
    return root, P


def test_guards_and_summarize():
    root, P = _setup_root()
    surface = "met_estevam2023"
    sr = root / "results" / surface
    sr.mkdir(parents=True, exist_ok=True)
    # dev-before-test: deploy refuses without dev_audit.json
    try:
        R.stage_deploy(surface)
        raise SystemExit("FAIL: deploy ran without dev_audit")
    except AssertionError as e:
        assert "dev audit must precede" in str(e)
    ok("guard: dev-audit-before-test")
    # synthetic dev_audit + deploy_summary + fit + input -> summarize separates C-EVAL / C-METHOD
    dev_audit = {"candidate_rejected": False, "both_non_degenerate": True,
                 "primary": {"boundary_cut": True}, "fallback": {"boundary_cut": False},
                 "regime": R.regime_decision(0.01)}
    deploy = {"n_test_clusters": 67, "das_branch": "B_uni", "secondary_gate": {"pass": False},
              "method_delta_U_DAS_minus_id": -0.05,
              "method_bootstrap": {"ci95": [-0.09, -0.01], "sign_p": 0.001},
              "caliber_gap_eval": {"primary": {"test_caliber_gap": 0.2, "dev_caliber_gap": 0.1,
                                               "ci95": [0.05, 0.35], "sign_p": 0.002, "ci_excludes_zero": True}},
              "P6_zero_perturbation": {"all_pass": True}, "regime": R.regime_decision(0.01)}
    (sr / "dev_audit.json").write_text(json.dumps(dev_audit))
    (sr / "deploy_summary.json").write_text(json.dumps(deploy))
    (sr / "fit_summary.json").write_text(json.dumps({"primary": {"alpha": 1.0}}))
    (sr / "input_manifest.json").write_text(json.dumps({"n": 100}))
    R.stage_summarize(surface)
    cm = json.loads((sr / "c_method.json").read_text())
    ce = json.loads((sr / "c_eval.json").read_text())
    summ = json.loads((sr / "summary.json").read_text())
    assert cm["confirmatory_success_M2"] is True, cm
    assert ce["caliber_gap_matters"] is True
    assert "c_eval" in summ and "c_method" in summ
    assert (sr / "c_eval.json").exists() and (sr / "c_method.json").exists()
    ok("summarize: C-EVAL and C-METHOD written separately; M2 success logic")
    # one-shot: second summarize aborts
    try:
        R.stage_summarize(surface)
        raise SystemExit("FAIL: one-shot guard did not abort")
    except AssertionError as e:
        assert "one-shot" in str(e)
    ok("guard: one-shot summary existence aborts re-evaluation")
    # dominant regime -> C-METHOD not confirmable
    deploy2 = {**deploy, "regime": R.regime_decision(0.05),
               "method_bootstrap": {"ci95": [-0.09, -0.01], "sign_p": 0.001}}
    (sr / "deploy_summary.json").write_text(json.dumps(deploy2))
    (sr / "summary.json").unlink()
    R.stage_summarize(surface)
    cm2 = json.loads((sr / "c_method.json").read_text())
    assert cm2["confirmatory_success_M2"] is False and cm2["regime"] == "dominant"
    assert cm2["power_ceiling_disclosure"] is not None
    ok("summarize: dominant regime gates C-METHOD (power-ceiling disclosure)")


# ---------- 9. combine Holm ----------
def test_combine():
    root, P = _setup_root()
    for surface, p, ci in [("met_estevam2023", 0.001, [-0.09, -0.01]),
                           ("fgfr2_erdafitinib", 0.04, [-0.08, -0.005])]:
        sr = root / "results" / surface
        sr.mkdir(parents=True, exist_ok=True)
        cm = {"bootstrap": {"sign_p": p, "ci95": ci}, "confirmatory_success_M2": True,
              "competitive_regime": True}
        (sr / "c_method.json").write_text(json.dumps(cm))
        (sr / "c_eval.json").write_text(json.dumps({"caliber_gap_matters": True}))
    R.stage_combine()
    comb = json.loads((root / "results" / "combined_summary.json").read_text())
    assert comb["C_METHOD"]["confirmed_any"] is True
    assert "C_EVAL" in comb and "C_METHOD" in comb
    assert comb["C_METHOD"]["per_surface"]["met_estevam2023"]["holm_adjusted_p"] <= \
           comb["C_METHOD"]["per_surface"]["fgfr2_erdafitinib"]["holm_adjusted_p"]
    ok("combine: cross-surface Holm C-METHOD; C-EVAL separate")


# ---------- 10. real-CUDA assert (host-independent via mock) ----------
def test_cuda_guard():
    import torch
    from unittest.mock import patch
    with patch.object(torch.cuda, "is_available", return_value=False):
        try:
            R.require_cuda()
            raise SystemExit("FAIL: require_cuda did not raise when CUDA unavailable")
        except RuntimeError as e:
            assert "CUDA required" in str(e)
    ok("guard: real-CUDA assert (CPU silent downgrade forbidden)")


if __name__ == "__main__":
    test_estimand()
    test_dev_audit()
    test_secondary_gate()
    test_regime()
    test_branch_boot()
    test_holm()
    test_postfreeze_eligibility()
    test_guards_and_summarize()
    test_combine()
    test_cuda_guard()
    print(f"\nALL {len(PASS)} DRY TEST GROUPS PASSED (synthetic only; no labels/embeddings/GPU/test)")