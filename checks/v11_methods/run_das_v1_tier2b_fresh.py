#!/usr/bin/env python3
"""DAS-v1 Tier-2b fresh-inventory confirmatory runner (FGFR2 / MET).

Reuses the frozen DAS-v1 estimand VERBATIM (das_estimand.py, copied from
run_das_v1.py) and the ADRB2/Parkin execution framework (esm_common.py:
real-CUDA ESM2 extraction, train-only ridge alpha, OOM exit-75; stage guards,
one-shot, dev-audit-before-test, competitive/dominant regime gate).

Stages (order enforced):
  prepare   -> prefreeze + protocol hash assertions; identity frame == frozen TSV;
               frozen split re-assertion; input manifest (NO label statistic)
  extract   -> ESM2-35M / 8M frozen embeddings on real CUDA (OOM exits 75)
  fit       -> train-only ridge alpha selection + fit; raw float64 scores
  dev_audit -> DAS dev boundary-tie / secondary-key G1/G2 audit + non-dominance
               regime gate, BOTH arms, BEFORE any test evaluation; rejection stops
  deploy    -> ONE-SHOT test: exact tie-neutral / id-lex / DAS utilities;
               caliber-matched cluster bootstrap; C-EVAL (caliber gap) and
               C-METHOD (DAS - B1 id-lex) computed separately
  summarize -> per-surface C-EVAL / C-METHOD verdicts + predictions + regime
  combine   -> cross-surface Holm for C-METHOD; C-EVAL reported separately

One-shot guard: results/<surface>/summary.json existence aborts deploy/summarize.
First label access is ONLY in build_fresh_inventory_derived_postfreeze.py.
This runner is NEVER executed on real data in the prefreeze swarm; only synthetic
dry tests run locally. No GPU job is launched here.
"""
import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import das_estimand as D
try:
    import esm_common as E
except ImportError:  # local dry-test fallback: read-only reference copy (remote uses checks/v11_methods/esm_common.py)
    sys.path.insert(0, str(HERE / "reference"))
    import esm_common as E

TEAMS = E.TEAMS
ROOT = Path(os.environ.get("FRESH_ROOT", str(TEAMS / "paper1_das_v1_tier2b_fresh_inventory_v1")))
PREFREEZE = ROOT / "prefreeze" / "manifests"
K = D.K
ROUND = D.ROUND
B = D.B
TAU_SD = 0.02
SURFACES = ["met_estevam2023", "fgfr2_erdafitinib"]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def protocol():
    return json.loads((ROOT / "protocol" / "fresh_inventory_confirmatory_protocol.json").read_text())


def assert_protocol():
    recorded = ROOT / "protocol" / "protocol_sha256.txt"
    assert recorded.exists(), "protocol must be frozen on remote before compute"
    assert recorded.read_text().strip() == sha(ROOT / "protocol" / "fresh_inventory_confirmatory_protocol.json"), \
        "protocol changed after freeze"
    frozen = json.loads((PREFREEZE / "fresh_inventory_prefreeze_frozen.json").read_text())
    blob = json.dumps(frozen["entries"], sort_keys=True).encode()
    assert hashlib.sha256(blob).hexdigest() == frozen["input_manifest_sha256"], "prefreeze manifest mismatch"
    assert frozen["frozen_before_any_label_access"] is True


def assert_env():
    assert os.environ.get("CUBLAS_WORKSPACE_CONFIG") == ":4096:8", "CUBLAS_WORKSPACE_CONFIG=:4096:8 required"


def require_cuda():
    import torch
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA required; CPU silent downgrade forbidden")


def one_shot_guard(surface):
    assert not (ROOT / "results" / surface / "summary.json").exists(), \
        "one-shot: summary exists, refusing re-evaluation"


def sres(surface):
    return ROOT / "results" / surface


def load_inputs(surface):
    P = protocol()
    cfg = P["surfaces"][surface]
    derived = ROOT / "derived" / f"{surface}_derived.tsv.gz"
    manifest = json.loads((ROOT / "derived" / f"postfreeze_manifest_{surface}.json").read_text())
    assert manifest["first_label_access"] is True
    assert manifest["protocol_sha256"] == sha(ROOT / "protocol" / "fresh_inventory_confirmatory_protocol.json")
    assert sha(derived) == manifest["derived_sha256"], "derived artifact changed"
    frame = pd.read_csv(derived, sep="\t")
    assert frame["hgvs"].is_unique
    assert np.isfinite(frame["score"].to_numpy()).all()
    # identity frame == frozen prefreeze identity TSV
    idman = json.loads((PREFREEZE / "identity_manifest.json").read_text())
    splitman = json.loads((PREFREEZE / "split_manifest.json").read_text())
    sp = splitman["surfaces"][cfg["split_surface_id"]]
    frozen_id = pd.read_csv(ROOT / "prefreeze" / cfg["identity_tsv"], sep="\t")
    if cfg["gene"] == "MET":
        assert frame["hgvs"].tolist() == frozen_id["mutant"].tolist()
        assert frame["pos"].tolist() == frozen_id["pos_construct"].tolist()
    else:
        assert frame["hgvs"].tolist() == frozen_id["accession"].tolist()
        assert frame["pos"].tolist() == frozen_id["pos_construct"].tolist()
    # frozen split re-assertion (identity-based, never recomputed from labels)
    pos_assign = sp["position_assignment"]
    lab = np.array([pos_assign[str(int(p))] for p in frame["uniprot_pos"].to_numpy()])
    tr = lab == "train"; dv = lab == "dev"; te = lab == "test"
    counts = {"train_positions": int(frame.loc[tr, "pos"].nunique()),
              "dev_positions": int(frame.loc[dv, "pos"].nunique()),
              "test_positions": int(frame.loc[te, "pos"].nunique()),
              "train_variants": int(tr.sum()), "dev_variants": int(dv.sum()),
              "test_variants": int(te.sum())}
    fc = sp["counts"]
    exp = {k: fc[k.split("_")[0]]["positions" if "positions" in k else "rows"] for k in counts}
    assert counts == exp == manifest["split_final"], f"split mismatch: {counts}"
    assert counts["test_positions"] >= 30, "power gate: <30 test clusters"
    frame = frame.sort_values("hgvs").reset_index(drop=True)
    lab = np.array([pos_assign[str(int(p))] for p in frame["uniprot_pos"].to_numpy()])
    tr = lab == "train"; dv = lab == "dev"; te = lab == "test"
    return P, frame, tr, dv, te, counts


def reference_for(surface):
    import build_fresh_inventory_derived_postfreeze as B
    cfg = B.SURFACES[surface]
    if cfg["kind"] == "met":
        return B.met_reference()
    return B.fgfr2_reference(cfg["urn"])


# ---------------- pure logic (synthetic-testable) ----------------
def regime_decision(delta_dev, tau=TAU_SD):
    """Pre-registered non-dominance / competitive regime gate (ADRB2 tau_sd=0.02).

    competitive iff |delta_dev| <= tau_sd (two arms comparable on dev);
    otherwise dominant (single-arm regime; C-METHOD net-increment not confirmable,
    Parkin power-ceiling lesson). delta_dev = (U_tn(primary)-U_tn(fallback))/dev_sd.
    """
    competitive = bool(abs(delta_dev) <= tau)
    return {"tau_sd": tau, "delta_dev": float(delta_dev),
            "dev_competitive": competitive,
            "regime": "competitive" if competitive else "dominant",
            "competitive_regime": competitive,
            "criterion": "abs(delta_dev) <= tau_sd (tau_sd=0.02, inherited ADRB2)",
            "dominant_branch_note": "dominant regime: single-arm dominance; C-METHOD net-increment NOT confirmable; power-ceiling disclosed"}


def das_branch(dev, test, dep, sec, seed):
    """DAS-v1 branch selection (dev-driven) + exact deployed-arm utility.

    dev/test dicts: primary, fallback, label, id (test also cluster).
    Returns branch, das_U, gate, dev_audit_both.
    """
    ydev = dev["label"]
    da = {a: D.dev_audit(dev[a], ydev) for a in ("primary", "fallback")}
    d_dep = da[dep]
    util_id = D.u_key_order(test["label"], D.make_id_key_rank(test[dep], test["id"]))
    branch = "C"; das_U = util_id; gate = None
    if d_dep["degenerate"]:
        branch = "A"
        das_U = D.u_tie_neutral(test["label"], test[dep])
    elif d_dep["boundary_cut"]:
        gate = D.secondary_gate(d_dep, da[sec], dev[dep], dev[sec], ydev, seed)
        if gate["pass"]:
            branch = "B_sec"
            das_U = D.u_key_order(test["label"], D.make_sec_key_rank(test[dep], test[sec], test["id"]))
        else:
            branch = "B_uni"
            das_U = D.u_tie_neutral(test["label"], test[dep])
    return {"branch": branch, "das_U": float(das_U), "gate": gate, "dev_audit": da,
            "U_id_dep": float(util_id)}


def method_stat_factory(test, dep, sec, branch):
    """Caliber-matched stat: U_DAS - U_id on resampled rows (SAME tie handling)."""
    y = test["label"]; sdep = test[dep]
    idrank = D.make_id_key_rank(test[dep], test["id"])
    dasrank = D.make_sec_key_rank(test[dep], test[sec], test["id"]) if branch == "B_sec" else None

    def stat(rows):
        uid = D.u_key_order(y[rows], idrank[rows])
        if branch == "B_sec":
            udas = D.u_key_order(y[rows], dasrank[rows])
        elif branch == "C":
            udas = D.u_key_order(y[rows], idrank[rows])  # DAS == id-lex -> delta 0 (P6)
        else:  # A or B_uni -> DAS-uni tie-neutral expectation
            udas = D.u_tie_neutral(y[rows], sdep[rows])
        return udas - uid
    return stat


def caliber_stat_factory(test, arm):
    y = test["label"]; s = test[arm]
    idrank = D.make_id_key_rank(test[arm], test["id"])

    def stat(rows):
        return D.u_key_order(y[rows], idrank[rows]) - D.u_tie_neutral(y[rows], s[rows])
    return stat


def holm(pvals):
    """Holm step-down adjusted p-values (input dict name->p)."""
    items = sorted(pvals.items(), key=lambda kv: kv[1])
    m = len(items); adj = {}; prev = 0.0
    for i, (name, p) in enumerate(items):
        val = max(prev, min(1.0, (m - i) * p))
        adj[name] = val; prev = val
    return adj


# ---------------- stages ----------------
def stage_prepare(surface):
    assert_protocol()
    P, frame, tr, dv, te, counts = load_inputs(surface)
    manifest = {
        "surface": surface, "protocol_sha256": sha(ROOT / "protocol" / "fresh_inventory_confirmatory_protocol.json"),
        "derived_sha256": sha(ROOT / "derived" / f"{surface}_derived.tsv.gz"),
        "n": len(frame), "positions": int(frame["pos"].nunique()), "split": counts,
        "split_frozen_unchanged": True, "test_clusters_ge_30": counts["test_positions"] >= 30,
        "identity_frame_matches_frozen": True,
    }
    E.dump_json(manifest, sres(surface) / "input_manifest.json")
    print(json.dumps(manifest, indent=1), flush=True)


def stage_extract(surface):
    assert_protocol(); assert_env()
    P, frame, tr, dv, te, counts = load_inputs(surface)
    require_cuda()
    from huggingface_hub import try_to_load_from_cache
    ref = reference_for(surface)
    for arm in ("primary", "secondary"):
        cfg = P["arms"][arm]
        out_npz = sres(surface) / f"embeddings_{cfg['name']}.npz"
        if out_npz.exists():
            z = np.load(out_npz, allow_pickle=False)
            assert np.array_equal(z["pos"], frame["pos"].to_numpy())
            assert np.array_equal(z["hgvs"], frame["hgvs"].to_numpy(dtype=str))
            print(f"reusing cached embeddings {out_npz}", flush=True)
            continue
        for name, want in cfg["weight_sha256"].items():
            cached = try_to_load_from_cache(cfg["hf_id"], name)
            assert cached and sha(cached) == want, f"model weight changed: {cfg['hf_id']} {name}"
        proto_arm = {"model": {"hf_id": cfg["hf_id"], "embedding_dim": cfg["embedding_dim"],
                               "num_layers": cfg["num_layers"], "batch_size": cfg["batch_size"]}}
        try:
            E.extract_embeddings(frame, ref, None, proto_arm, out_npz)
        except torch.cuda.OutOfMemoryError:
            print("CUDA OOM during extraction; exit 75 for wait-and-retry", flush=True)
            sys.exit(75)
        except RuntimeError as exc:
            if "out of memory" in str(exc).lower():
                print("CUDA OOM (RuntimeError); exit 75 for wait-and-retry", flush=True)
                sys.exit(75)
            raise
    print("extract done", flush=True)


def stage_fit(surface):
    assert_protocol()
    P, frame, tr, dv, te, counts = load_inputs(surface)
    y = frame["score"].to_numpy(dtype=float)
    salt = P["surfaces"][surface]["split_surface_id"]
    train_pos_list = frame.loc[tr, "pos"].tolist()
    scores, fit_info = {}, {}
    for arm in ("primary", "secondary"):
        cfg = P["arms"][arm]
        z = np.load(sres(surface) / f"embeddings_{cfg['name']}.npz", allow_pickle=False)
        assert np.array_equal(z["pos"], frame["pos"].to_numpy())
        X = z["X_esm"].astype(np.float64)
        assert X.shape[1] == cfg["features_dim"]
        alpha, mse = E.select_alpha(X[tr], y[tr], train_pos_list, salt)
        w = E.ridge_fit(X[tr], y[tr], alpha)
        scores[arm] = X @ w
        fit_info[arm] = {"name": cfg["name"], "alpha": alpha, "subval_mse": mse,
                         "n_train": int(tr.sum()), "features_dim": int(X.shape[1]),
                         "train_only_alpha": True}
    np.savez(sres(surface) / "scores_raw.npz",
             primary=scores["primary"], fallback=scores["secondary"],
             pos=frame["pos"].to_numpy(), hgvs=frame["hgvs"].to_numpy(dtype=str),
             uniprot_pos=frame["uniprot_pos"].to_numpy(),
             y=y, train_mask=tr, dev_mask=dv, test_mask=te)
    E.dump_json(fit_info, sres(surface) / "fit_summary.json")
    print(json.dumps(fit_info, indent=1), flush=True)


def panels(frame, z, mask):
    y = frame["score"].to_numpy(dtype=float)
    f = pd.DataFrame({"id": frame.loc[mask, "hgvs"].to_numpy(dtype=str),
                      "label": y[mask],
                      "primary": z["primary"][mask], "fallback": z["fallback"][mask],
                      "cluster": frame.loc[mask, "pos"].to_numpy()})
    return f.sort_values("id").reset_index(drop=True)


def stage_dev_audit(surface):
    assert_protocol()
    P, frame, tr, dv, te, counts = load_inputs(surface)
    z = np.load(sres(surface) / "scores_raw.npz", allow_pickle=False)
    assert np.array_equal(z["hgvs"], frame["hgvs"].to_numpy(dtype=str))
    dev = panels(frame, z, dv)
    ydev = dev["label"].to_numpy()
    seed = P["bootstrap"]["seeds"][surface]
    da = {a: D.dev_audit(dev[a].to_numpy(), ydev) for a in ("primary", "fallback")}
    audit = {"surface": surface, "n_dev": len(dev), "stage_order": "written BEFORE any test evaluation",
             "primary": da["primary"], "fallback": da["fallback"]}
    audit["both_non_degenerate"] = bool(not da["primary"]["degenerate"] and not da["fallback"]["degenerate"])
    # secondary-key gate on deployed (primary) arm dev boundary group
    dep, sec = "primary", "fallback"
    gate = None
    if da[dep]["boundary_cut"]:
        gate = D.secondary_gate(da[dep], da[sec], dev[dep].to_numpy(), dev[sec].to_numpy(), ydev, seed)
    audit["secondary_gate"] = gate
    # non-dominance / competitive regime gate (tie-neutral dev utility gap)
    up = D.u_tie_neutral(ydev, dev["primary"].to_numpy())
    uf = D.u_tie_neutral(ydev, dev["fallback"].to_numpy())
    dev_sd = float(ydev.std(ddof=0))
    delta_dev = (up - uf) / dev_sd if dev_sd > 0 else 0.0
    audit["regime_inputs"] = {"dev_label_sd": dev_sd, "U_tn_primary_dev": up, "U_tn_fallback_dev": uf,
                              "delta_dev": float(delta_dev)}
    audit["regime"] = regime_decision(delta_dev, float(P.get("regime_criterion", {}).get("tau_sd", TAU_SD)))
    audit["candidate_rejected"] = not audit["both_non_degenerate"]
    audit["rejection_rule"] = P["dev_nondeg_audit"]["rejection_rule"]
    E.dump_json(audit, sres(surface) / "dev_audit.json")
    print(json.dumps(audit, indent=1), flush=True)
    if audit["candidate_rejected"]:
        E.dump_json({"surface": surface, "analysis_id": P["analysis_id"],
                     "protocol_sha256": sha(ROOT / "protocol" / "fresh_inventory_confirmatory_protocol.json"),
                     "status": "candidate_rejected_dev_degeneracy",
                     "disclosure": "either arm degenerate on dev; two-information-arm C-METHOD not evaluable; honest rejection (correct abstention is a positive result)",
                     "dev_audit": audit}, sres(surface) / "rejection_summary.json")
        print("CANDIDATE REJECTED (dev degeneracy); stopping before test", flush=True)
        sys.exit(0)


def stage_deploy(surface):
    one_shot_guard(surface)
    assert_protocol()
    assert (sres(surface) / "dev_audit.json").exists(), "dev audit must precede test evaluation"
    dev_audit = json.loads((sres(surface) / "dev_audit.json").read_text())
    assert not dev_audit["candidate_rejected"]
    P, frame, tr, dv, te, counts = load_inputs(surface)
    z = np.load(sres(surface) / "scores_raw.npz", allow_pickle=False)
    test = panels(frame, z, te)
    seed = P["bootstrap"]["seeds"][surface]
    dep, sec = "primary", "fallback"
    ytest = test["label"].to_numpy()
    ids = test["id"].to_numpy(dtype=str)
    cluster = test["cluster"].to_numpy().astype(str)
    test_d = {"label": ytest, "id": ids, "cluster": cluster,
              "primary": test["primary"].to_numpy(), "fallback": test["fallback"].to_numpy()}
    dev = panels(frame, z, dv)
    dev_d = {"label": dev["label"].to_numpy(), "id": dev["id"].to_numpy(dtype=str),
             "primary": dev["primary"].to_numpy(), "fallback": dev["fallback"].to_numpy()}
    br = das_branch(dev_d, test_d, dep, sec, seed)
    branch = br["branch"]
    # exact utilities both arms
    util = {}
    for a in ("primary", "fallback"):
        idrank = D.make_id_key_rank(test_d[a], ids)
        utn = D.u_tie_neutral(ytest, test_d[a])
        uid = D.u_key_order(ytest, idrank)
        util[a] = {"U_tn": utn, "U_id": uid, "caliber_gap": uid - utn}
    method_delta = br["das_U"] - util[dep]["U_id"]
    oracle = float(ytest.max()); random_regret = oracle - float(ytest.mean())
    # caliber-matched bootstrap: C-METHOD (DAS - id) and C-EVAL (caliber gap, cut arms)
    mstat = method_stat_factory(test_d, dep, sec, branch)
    mci, mvals = D.boot_contrast(test_d, mstat, seed)
    np.savez(sres(surface) / "boot_method.npz", vals=mvals, seed=seed)
    cut_arms = [a for a in ("primary", "fallback") if dev_audit[a]["boundary_cut"]]
    ceval = {}
    for a in cut_arms:
        cstat = caliber_stat_factory(test_d, a)
        cci, cvals = D.boot_contrast(test_d, cstat, seed + (0 if a == "primary" else 1))
        np.savez(sres(surface) / f"boot_calibgap_{a}.npz", vals=cvals, seed=seed)
        # dev caliber gap for P4-style artifact non-transfer
        idrank_dev = D.make_id_key_rank(dev_d[a], dev_d["id"])
        dev_gap = D.u_key_order(dev_d["label"], idrank_dev) - D.u_tie_neutral(dev_d["label"], dev_d[a])
        ceval[a] = {"test_caliber_gap": util[a]["caliber_gap"], "dev_caliber_gap": float(dev_gap),
                    "ci95": cci["ci95"], "sign_p": cci["sign_p"],
                    "ci_excludes_zero": bool(cci["ci95"][0] > 0 or cci["ci95"][1] < 0)}
    # P6 zero-perturbation: branch C => DAS == id-lex bitwise; plus U_tn invariance self-test
    p6_branch_C = bool(branch == "C" and method_delta == 0.0)
    rng = np.random.default_rng(seed + 7)
    base_tn = D.u_tie_neutral(ytest, test_d[dep])
    perm_ok = all(D.u_tie_neutral(ytest[p], test_d[dep][p]) == base_tn
                  for p in (rng.permutation(len(ytest)) for _ in range(20)))
    const_ok = abs(D.u_tie_neutral(ytest, np.zeros(len(ytest))) - float(ytest.mean())) < 1e-12
    summary = {
        "surface": surface, "protocol_sha256": sha(ROOT / "protocol" / "fresh_inventory_confirmatory_protocol.json"),
        "caliber": "DAS-v1 exact tie-neutral / id-lex; round-9; k=16; caliber-matched cluster bootstrap B=5000",
        "n_test": len(ytest), "n_test_clusters": int(len(np.unique(cluster))),
        "deployed_arm": dep, "secondary_arm": sec, "das_branch": branch, "secondary_gate": br["gate"],
        "test_util": util, "U_DAS": br["das_U"],
        "method_delta_U_DAS_minus_id": float(method_delta),
        "method_bootstrap": mci,
        "oracle_test": oracle, "random_regret_test": random_regret,
        "caliber_gap_eval": ceval,
        "P6_zero_perturbation": {"branch_C_bitwise": p6_branch_C,
                                 "row_permutation_invariant": bool(perm_ok),
                                 "constant_score_equals_mean": bool(const_ok),
                                 "all_pass": bool(p6_branch_C and perm_ok and const_ok)},
        "regime": dev_audit["regime"],
        "test_evaluations": 1,
    }
    E.dump_json(summary, sres(surface) / "deploy_summary.json")
    print(json.dumps({"branch": branch, "method_delta": method_delta, "method_bootstrap": mci,
                      "P6": summary["P6_zero_perturbation"], "regime": summary["regime"]["regime"]}, indent=1), flush=True)


def stage_summarize(surface):
    one_shot_guard(surface)
    assert_protocol()
    P = protocol()
    dev_audit = json.loads((sres(surface) / "dev_audit.json").read_text())
    assert not dev_audit["candidate_rejected"]
    dep = json.loads((sres(surface) / "deploy_summary.json").read_text())
    fit = json.loads((sres(surface) / "fit_summary.json").read_text())
    inp = json.loads((sres(surface) / "input_manifest.json").read_text())
    regime = dep["regime"]
    power_adequate = bool(dep["n_test_clusters"] >= 30)
    dev_gate_pass = bool(dev_audit["both_non_degenerate"])
    mci = dep["method_bootstrap"]
    method_sig_favorable = bool(mci["ci95"][1] < 0 and mci["sign_p"] < 0.05)
    p6 = dep["P6_zero_perturbation"]["all_pass"]
    # C-METHOD per-surface confirmatory success (S-METHOD / M2), gated on competitive regime
    c_method_success = bool(regime["competitive_regime"] and power_adequate and dev_gate_pass
                            and method_sig_favorable and p6)
    c_method = {
        "surface": surface, "claim": "C-METHOD: DAS beats frozen id-lex B1 in tie-neutral caliber",
        "contrast": "U_DAS - U_id(B1)", "branch": dep["das_branch"],
        "delta": dep["method_delta_U_DAS_minus_id"], "bootstrap": mci,
        "regime": regime["regime"], "competitive_regime": regime["competitive_regime"],
        "power_adequate_ge30_clusters": power_adequate, "dev_gate_pass": dev_gate_pass,
        "P6_zero_perturbation": p6,
        "significant_favorable": method_sig_favorable,
        "confirmatory_success_M2": c_method_success,
        "power_ceiling_disclosure": (None if regime["competitive_regime"] else
                                     "dominant regime: single-arm dominance; C-METHOD net-increment NOT confirmable (Parkin lesson)"),
        "n_test_clusters": dep["n_test_clusters"],
    }
    # C-EVAL: evaluation caliber matters (caliber gap CI excludes 0 on >=1 cut arm)
    ceval = dep["caliber_gap_eval"]
    any_gap_sig = any(v["ci_excludes_zero"] for v in ceval.values())
    c_eval = {
        "surface": surface, "claim": "C-EVAL: tie-neutral vs id-lex caliber gap is non-zero (evaluation must use tie-neutral)",
        "cut_arms": ceval, "any_caliber_gap_ci_excludes_zero": bool(any_gap_sig),
        "caliber_gap_matters": bool(any_gap_sig),
        "note": "C-EVAL成立不蕴含C-METHOD成立; caliber gap大只说明评价须换估计量, 不说明新选择规则更好",
    }
    preds = {
        "P1": {"claim": "both arms dev non-degenerate", "hit": dev_gate_pass},
        "P6": {"claim": "non-cut surface bitwise zero-perturbation + U_tn invariance", "hit": p6},
        "P7": {"claim": ">=1 cut arm caliber-gap CI excludes 0 (decision/caliber shift)", "hit": bool(any_gap_sig)},
        "P8": {"claim": "C-METHOD testable only on power-adequate competitive surface",
               "hit": bool(power_adequate and regime["competitive_regime"])},
    }
    summary = {
        "analysis_id": P["analysis_id"], "surface": surface,
        "protocol_sha256": sha(ROOT / "protocol" / "fresh_inventory_confirmatory_protocol.json"),
        "input_manifest": inp, "fit": fit, "dev_audit": dev_audit, "deploy": dep,
        "c_eval": c_eval, "c_method": c_method, "predictions": preds,
        "disclosures": P["disclosures"], "test_evaluations": 1,
    }
    E.dump_json(c_eval, sres(surface) / "c_eval.json")
    E.dump_json(c_method, sres(surface) / "c_method.json")
    E.dump_json(summary, sres(surface) / "summary.json")
    print(json.dumps({"c_method_success": c_method_success, "c_eval_matters": c_eval["caliber_gap_matters"],
                      "regime": regime["regime"], "predictions": {k: v["hit"] for k, v in preds.items()}}, indent=1), flush=True)


def stage_combine():
    """Cross-surface Holm for C-METHOD; C-EVAL reported separately (never merged)."""
    P = protocol()
    cms, ces, available = {}, {}, []
    for surface in SURFACES:
        cm_path = sres(surface) / "c_method.json"
        ce_path = sres(surface) / "c_eval.json"
        if cm_path.exists():
            cm = json.loads(cm_path.read_text())
            cms[surface] = cm["bootstrap"]["sign_p"]
            available.append(surface)
        if ce_path.exists():
            ces[surface] = json.loads(ce_path.read_text())
    adj = holm(cms) if cms else {}
    combined_method = {}
    any_confirmed = False
    for surface in available:
        cm = json.loads((sres(surface) / "c_method.json").read_text())
        holm_p = adj.get(surface)
        holm_sig = bool(holm_p is not None and holm_p < 0.05 and cm["bootstrap"]["ci95"][1] < 0)
        confirmed = bool(cm["confirmatory_success_M2"] and holm_sig)
        any_confirmed = any_confirmed or confirmed
        combined_method[surface] = {**cm, "holm_adjusted_p": holm_p,
                                    "holm_significant_favorable": holm_sig,
                                    "C_METHOD_confirmed": confirmed}
    out = {
        "analysis_id": P["analysis_id"], "n_surfaces": len(available), "surfaces": available,
        "C_METHOD": {"confirmed_any": bool(any_confirmed), "per_surface": combined_method,
                     "multiplicity": "cross-surface Holm alpha=0.05; Tier-2 separate from Tier-1; no heterogeneous mean pooling",
                     "success_rule": ">=1 power-adequate competitive surface, dev gate pass, DAS-B1 Holm CI upper<0, P6 pass",
                     "falsification_F2": "all passing surfaces CI contains 0 or reversed -> C-METHOD falsified; C-EVAL unaffected"},
        "C_EVAL": {"per_surface": ces,
                   "note": "C-EVAL reported separately; never merged with C-METHOD; caliber gap != method superiority"},
        "disclosures": P["disclosures"],
    }
    E.dump_json(out, ROOT / "results" / "combined_summary.json")
    print(json.dumps({"C_METHOD_confirmed_any": any_confirmed, "surfaces": available}, indent=1), flush=True)


STAGES = {"prepare": stage_prepare, "extract": stage_extract, "fit": stage_fit,
          "dev_audit": stage_dev_audit, "deploy": stage_deploy, "summarize": stage_summarize}

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage", choices=list(STAGES) + ["combine"])
    ap.add_argument("surface", nargs="?", choices=SURFACES)
    args = ap.parse_args()
    if args.stage == "combine":
        stage_combine()
    else:
        assert args.surface, "surface required for this stage"
        (ROOT / "results" / args.surface).mkdir(parents=True, exist_ok=True)
        STAGES[args.stage](args.surface)