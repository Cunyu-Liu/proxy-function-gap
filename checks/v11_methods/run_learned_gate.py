#!/usr/bin/env python3
"""Learned-gate leave-one-surface-out ablation (Paper 1 novelty action).

Protocol: checks/v11_methods/learned_gate_frozen_protocol.json (SHA-256 frozen before compute).
Read-only reuse of frozen dev gate audits + frozen test better-arm labels.
Honest disclosure: cross-surface meta-learning, NOT a prospective blind test.
Commands:
  features   extract dev features + frozen labels/baselines, anchor-check rule v3.1
  loo        nested-LOO logistic gate + metrics (requires features)
  all        features -> loo
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_learned_gate_v1"
PROTOCOL_PATH = HERE / "learned_gate_frozen_protocol.json"

SURFACES = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
            "n50_hek293t_r1", "cao_pc3", "gse349290", "gse304851_gck",
            "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade",
            "gba1_esm", "rad51d_esm", "gck_missense_esm", "rbm20_splice_esm", "etis_tie"]
CONTINUOUS = [0, 1, 4]  # recall_diff, regret_diff, log10_dev_clusters
C_GRID = [0.01, 0.1, 1.0, 10.0]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def assert_protocol():
    recorded = ROOT / "protocol/protocol_sha256.txt"
    assert recorded.exists(), "protocol must be frozen before compute"
    assert recorded.read_text().strip() == sha256(PROTOCOL_PATH), "protocol changed after freeze"


def input_paths():
    v31 = TEAMS / "paper1_rgs_v3/v3_1"
    paths = [v31 / "audit/gate_audit.json", v31 / "results/summary.json"]
    paths += [v31 / f"results/{s}.json" for s in SURFACES if s != "etis_tie"]
    etis = TEAMS / "paper1_etis_quasiprospective_v1/results"
    paths += [etis / "gate_audit.json", etis / "summary.json"]
    paths += [TEAMS / "paper1_ctc_gate_v2/results/summary.json",
              TEAMS / "paper1_ctc_v2_extended/results/summary.json",
              ROOT / "cluster_structure.json"]
    return paths


def manifest(paths):
    return {str(p): sha256(p) for p in paths}


def load_sources():
    v31 = TEAMS / "paper1_rgs_v3/v3_1"
    audit = json.loads((v31 / "audit/gate_audit.json").read_text())["surfaces"]
    summary = json.loads((v31 / "results/summary.json").read_text())
    rows = {r["surface"]: r for r in summary["rows"]}
    surf_json = {s: json.loads((v31 / f"results/{s}.json").read_text())
                 for s in SURFACES if s != "etis_tie"}
    etis = TEAMS / "paper1_etis_quasiprospective_v1/results"
    etis_audit = json.loads((etis / "gate_audit.json").read_text())
    etis_summary = json.loads((etis / "summary.json").read_text())
    ctc7 = {r["surface"]: r for r in
            json.loads((TEAMS / "paper1_ctc_gate_v2/results/summary.json").read_text())["rows"]}
    ctc11 = {r["surface"]: r for r in
             json.loads((TEAMS / "paper1_ctc_v2_extended/results/summary.json").read_text())["rows"]}
    clusters = json.loads((ROOT / "cluster_structure.json").read_text())["surfaces"]
    return audit, rows, surf_json, etis_audit, etis_summary, ctc7, ctc11, clusters


def build_table():
    audit, rows, surf_json, etis_audit, etis_summary, ctc7, ctc11, clusters = load_sources()
    ctc_ext_map = {"gck_missense_esm": "gck_missense_A", "rbm20_splice_esm": "rbm20_splice"}
    table = []
    for s in SURFACES:
        if s == "etis_tie":
            g = etis_audit
            recall_diff = g["dev_tail_recall"]["cnn"] - g["dev_tail_recall"]["ridge"]
            regret_diff = g["dev_bon16_regret"]["ridge"] - g["dev_bon16_regret"]["cnn"]
            deg_p = bool(g["degeneracy"]["cnn"]["degenerate"])
            deg_f = bool(g["degeneracy"]["ridge"]["degenerate"])
            arms = etis_summary["arms"]
            rp, rf = arms["blind_frozen_bon"]["mean_regret"], arms["ridge_bon"]["mean_regret"]
            sig_p = bool(etis_summary["contrasts"]["blind_frozen_minus_random"]["significant"])
            sig_f = bool(etis_summary["contrasts"]["rgs_minus_random"]["significant"])
            rule_trusts = bool(g["gate_trusts_primary"])
            ctc_trusts = bool(etis_summary["ctc"]["trusts_primary"])
            artifact = False
        else:
            g = audit[s]
            recall_diff = g["frozen_recall_primary"] - g["frozen_recall_fallback"]
            regret_diff = g["dev_regret_fallback"] - g["dev_regret_primary"]
            deg_p = bool(g["degeneracy_primary"]["degenerate"])
            deg_f = bool(g["degeneracy_fallback"]["degenerate"])
            sj = surf_json[s]
            rp = sj["arms"]["blind_proxy"]["mean_regret"]
            rf = sj["arms"]["fallback"]["mean_regret"]
            sig_p = bool(sj["contrasts"]["blind_proxy_minus_random"]["significant"])
            sig_f = bool(sj["contrasts"]["fallback_minus_random"]["significant"])
            rule_trusts = bool(rows[s]["v31_trusts"])
            ctc_key = ctc_ext_map.get(s, s)
            ctc_trusts = bool(ctc7[ctc_key]["ctc_trusts"]) if ctc_key in ctc7 else bool(ctc11[ctc_key]["ctc_v2_trusts"])
            artifact = (s == "rbm20_splice_esm")
        assert rp != rf, f"exact tie in better-arm label on {s}"
        better_primary = bool(rp < rf)
        n_dev_clusters = clusters[s]["dev"]["n_clusters"]
        table.append({
            "surface": s,
            "features": [float(recall_diff), float(regret_diff), float(deg_p), float(deg_f),
                         float(np.log10(n_dev_clusters))],
            "n_dev_clusters": int(n_dev_clusters),
            "better_primary": better_primary,
            "sig_primary": sig_p, "sig_fallback": sig_f,
            "rule_v31_trusts": rule_trusts, "ctc_v2_trusts": ctc_trusts,
            "artifact_flag": artifact,
            "test_mean_regret_primary": float(rp), "test_mean_regret_fallback": float(rf),
        })
    return table


def decision_metrics(table, trusts_key):
    correct, sig_correct = 0, 0
    for r in table:
        trusts = r[trusts_key]
        ok = (trusts == r["better_primary"])
        sig = r["sig_primary"] if trusts else r["sig_fallback"]
        correct += int(ok)
        sig_correct += int(ok and sig)
    return correct, sig_correct


def features_stage():
    assert_protocol()
    ROOT.mkdir(parents=True, exist_ok=True)
    paths = input_paths()
    man = manifest(paths)
    dump_json(man, ROOT / "input_manifest.json")
    table = build_table()
    # anchors: frozen headline reproduction + per-surface consistency with summary fields
    c, sc = decision_metrics(table, "rule_v31_trusts")
    assert (c, sc) == (11, 10), f"rule v3.1 anchor mismatch: {c}/{sc}"
    _, rows, _, _, _, _, _, _ = load_sources()
    for r in table:
        if r["surface"] == "etis_tie":
            continue
        sr = rows[r["surface"]]
        assert sr["selected_better_arm"] == (r["rule_v31_trusts"] == r["better_primary"]), r["surface"]
        assert sr["significant_benefit"] == (
            (r["sig_primary"] if r["rule_v31_trusts"] else r["sig_fallback"])), r["surface"]
    ctc_c, ctc_sc = decision_metrics(table, "ctc_v2_trusts")
    dump_json({"table": table,
               "anchors": {"rule_v31_correct": c, "rule_v31_sig_correct": sc,
                           "ctc_v2_correct_17": ctc_c, "ctc_v2_sig_correct_17": ctc_sc},
               "feature_names": ["recall_diff", "regret_diff", "deg_primary", "deg_fallback",
                                 "log10_dev_clusters"]},
              ROOT / "results/features_labels.json")
    man_after = manifest(paths)
    assert man_after == man, "frozen input drift during features stage"
    dump_json(man_after, ROOT / "input_manifest_after_features.json")
    print("features OK; rule anchors 11/10; CTC v2 on 17:", ctc_c, ctc_sc)


def _standardize(X, mean, std):
    Z = X.copy()
    for j in CONTINUOUS:
        Z[:, j] = (X[:, j] - mean[j]) / std[j] if std[j] > 0 else 0.0
    return Z


def _fit_predict(Xtr, ytr, Xte, C):
    from sklearn.linear_model import LogisticRegression
    mean = Xtr.mean(axis=0)
    std = Xtr.std(axis=0)
    Ztr = _standardize(Xtr, mean, std)
    Zte = _standardize(Xte, mean, std)
    clf = LogisticRegression(penalty="l2", C=C, solver="lbfgs", fit_intercept=True,
                             max_iter=10000, tol=1e-10)
    clf.fit(Ztr, ytr)
    return float(clf.predict_proba(Zte)[0, 1])


def loo_stage():
    assert_protocol()
    summary_path = ROOT / "results/summary.json"
    assert not summary_path.exists(), "one-shot guard: summary.json exists, refuse re-evaluation"
    fl = json.loads((ROOT / "results/features_labels.json").read_text())
    table = fl["table"]
    X = np.asarray([r["features"] for r in table], dtype=float)
    y = np.asarray([int(r["better_primary"]) for r in table])
    n = len(table)
    folds = []
    for i in range(n):
        tr = np.asarray([j for j in range(n) if j != i])
        inner = []
        for C in C_GRID:
            ok = 0
            for k in range(len(tr)):
                tr2 = np.delete(tr, k)
                p = _fit_predict(X[tr2], y[tr2], X[tr[k]:tr[k] + 1], C)
                ok += int((p >= 0.5) == bool(y[tr[k]]))
            inner.append({"C": C, "inner_correct": ok})
        best = max(inner, key=lambda d: (d["inner_correct"], -d["C"]))
        p = _fit_predict(X[tr], y[tr], X[i:i + 1], best["C"])
        trusts = bool(p >= 0.5)
        r = table[i]
        ok = (trusts == r["better_primary"])
        sig = r["sig_primary"] if trusts else r["sig_fallback"]
        folds.append({"surface": r["surface"], "C_chosen": best["C"],
                      "inner_cv": inner, "p_trust_primary": p,
                      "margin": abs(p - 0.5), "learned_trusts": trusts,
                      "better_primary": r["better_primary"],
                      "correct": bool(ok), "significant_and_correct": bool(ok and sig),
                      "rule_v31_trusts": r["rule_v31_trusts"],
                      "ctc_v2_trusts": r["ctc_v2_trusts"],
                      "n_dev_clusters": r["n_dev_clusters"],
                      "artifact_flag": r["artifact_flag"]})
    learned_c = sum(f["correct"] for f in folds)
    learned_sc = sum(f["significant_and_correct"] for f in folds)
    rule_c, rule_sc = decision_metrics(table, "rule_v31_trusts")
    ctc_c, ctc_sc = decision_metrics(table, "ctc_v2_trusts")
    from scipy.stats import spearmanr
    margins = np.asarray([f["margin"] for f in folds])
    logcl = np.asarray([np.log10(f["n_dev_clusters"]) for f in folds])
    rho, pval = spearmanr(margins, logcl)
    med = float(np.median([f["n_dev_clusters"] for f in folds]))
    small = [f for f in folds if f["n_dev_clusters"] < med]
    small_learned = sum(f["correct"] for f in small)
    small_rule = sum(f["rule_v31_trusts"] == f["better_primary"] for f in small)
    no_art = [f for f in folds if not f["artifact_flag"]]
    no_art_learned = sum(f["correct"] for f in no_art)
    no_art_rule = sum(f["rule_v31_trusts"] == f["better_primary"] for f in no_art)
    no_art_ctc = sum(f["ctc_v2_trusts"] == f["better_primary"] for f in no_art)
    import sklearn
    summary = {
        "analysis_id": "paper1_learned_gate_v1",
        "protocol_sha256": sha256(PROTOCOL_PATH),
        "honest_disclosure": "cross-surface meta-learning on frozen test labels of the other 16 surfaces; NOT prospective; no new test evaluation; rule v3.1 itself post-hoc revised",
        "n_surfaces": n,
        "counts": {
            "learned_loo": {"correct": learned_c, "significant_and_correct": learned_sc},
            "rule_v31": {"correct": rule_c, "significant_and_correct": rule_sc},
            "ctc_v2": {"correct": ctc_c, "significant_and_correct": ctc_sc},
        },
        "secondary": {
            "spearman_margin_vs_log10_dev_clusters": {"rho": float(rho), "p": float(pval)},
            "small_dev_subset": {"threshold_clusters_below": med, "n": len(small),
                                 "surfaces": [f["surface"] for f in small],
                                 "learned_correct": small_learned, "rule_correct": small_rule},
            "excluding_rbm20": {"n": len(no_art), "learned_correct": no_art_learned,
                                "rule_correct": no_art_rule, "ctc_correct": no_art_ctc},
        },
        "predictions": {
            "P1_learned_le_11": {"predicted": "learned correct <= 11", "observed": learned_c,
                                 "confirmed": bool(learned_c <= 11)},
            "P2_small_dev_learned_le_rule": {"predicted": "learned <= rule on small-dev subset",
                                             "observed": [small_learned, small_rule],
                                             "confirmed": bool(small_learned <= small_rule)},
            "P3_learned_sig_correct_le_10": {"predicted": "learned sig+correct <= 10",
                                             "observed": learned_sc,
                                             "confirmed": bool(learned_sc <= 10)},
        },
        "versions": {"sklearn": sklearn.__version__, "numpy": np.__version__},
        "conclusion_rule": "if learned does not beat rules, rule simplicity is the conclusion; no post-hoc model changes",
    }
    dump_json(folds, ROOT / "results/per_fold.json")
    dump_json(summary, ROOT / "results/summary.json")
    man = json.loads((ROOT / "input_manifest.json").read_text())
    man_after = manifest(input_paths())
    assert man_after == man, "frozen input drift during loo stage"
    dump_json(man_after, ROOT / "input_manifest_after_loo.json")
    print(json.dumps(summary["counts"], indent=1))
    print("predictions:", {k: v["confirmed"] for k, v in summary["predictions"].items()})


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["features", "loo", "all"])
    args = ap.parse_args()
    if args.stage in ("features", "all"):
        features_stage()
    if args.stage in ("loo", "all"):
        loo_stage()