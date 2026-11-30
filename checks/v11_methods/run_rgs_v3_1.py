#!/usr/bin/env python3
"""RGS v3.1: degeneracy-aware gate, degenerate arm untrusted in BOTH conditions.

Revision of v3.0 (freeze_history in rgs_v3_1_frozen_protocol.json): RBM20 splice
evidence shows the degenerate arm's dev regret is also an id artifact, so the
tie-neutral-recall-only repair is insufficient. Rule: exactly one dev-degenerate
arm -> trust the non-degenerate arm; both degenerate -> reject; neither -> frozen
origin dual-condition gate.

16 surfaces: the 14 v3.0 surfaces (reusing v3.0 frozen frames + bootstrap arrays,
hash-verified, identical estimator caliber) + gck_missense_esm (A_primary) +
rbm20_splice_esm (fresh bootstrap from frozen scores).

Commands: frames / gates / test --name NAME / summarize / all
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
TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_rgs_v3"
ROOT31 = ROOT / "v3_1"
PROTOCOL_PATH = HERE / "rgs_v3_1_frozen_protocol.json"

import run_rgs_v3 as V30
import esm_common as E

OLD14 = V30.SURFACES
NEW2 = ["gck_missense_esm", "rbm20_splice_esm"]
SURFACES = OLD14 + NEW2
ESM_SEEDS = list(range(20261130, 20261330))
BOOT_SEEDS_NEW = {"gck_missense_esm": 20261283, "rbm20_splice_esm": 20261135}
REPLICATES = 5000
THRESHOLD = 0.5


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def protocol_digest():
    return sha256(PROTOCOL_PATH)


def assert_protocol():
    recorded = ROOT31 / "protocol/protocol_sha256.txt"
    assert recorded.exists(), "v3.1 protocol must be frozen before compute"
    assert recorded.read_text().strip() == protocol_digest(), "v3.1 protocol changed after freeze"
    hist = json.loads(PROTOCOL_PATH.read_text())["freeze_history"]
    assert hist[0]["sha256"] == sha256(HERE / "rgs_v3_frozen_protocol.json"), "v3.0 control protocol hash mismatch"


# ---------------------------------------------------------------------------
# Frames
# ---------------------------------------------------------------------------

def build_new(name):
    if name == "gck_missense_esm":
        base = TEAMS / "paper1_gse304851_missense_v1/results"
        dev = pd.read_csv(base / "dev_frame_A_primary.tsv.gz", sep="\t", float_precision="round_trip")
        test = pd.read_csv(base / "test_frame_A_primary.tsv.gz", sep="\t", float_precision="round_trip")
        fr = V30.frame_from_arrays("esm", dev["id"], dev["label"], dev["s_esm_r9"], dev["s_onehot_r9"],
                                   test["id"], test["label"], test["pos"].to_numpy(),
                                   test["s_esm_r9"], test["s_onehot_r9"])
    else:
        z = np.load(TEAMS / "paper1_rbm20_esm_v1/results/splice_test_scores.npz", allow_pickle=True)
        fr = V30.frame_from_arrays("esm", z["dev_ids"], z["dev_labels"], z["s_esm_dev"], z["s_onehot_dev"],
                                   z["test_ids"], z["test_labels"], z["test_pos"], z["s_esm"], z["s_onehot"])
    return fr


def frozen_gate_reference(name):
    if name in OLD14:
        return V30.frozen_gate_reference(name)
    if name == "gck_missense_esm":
        d = json.loads((TEAMS / "paper1_gse304851_missense_v1/results/summary.json").read_text())
        d = d["calibers"]["A_primary"]["dev_diagnostics"]
        return {"proxy_recall": d["esm"]["tail_recall_tie_robust"],
                "ridge_recall": d["onehot"]["tail_recall_tie_robust"],
                "proxy_dev_regret": d["esm"]["dev_bon16_mean_regret"],
                "ridge_dev_regret": d["onehot"]["dev_bon16_mean_regret"],
                "gate_trusts": bool(d["esm"]["tail_recall_tie_robust"] > d["onehot"]["tail_recall_tie_robust"]
                                    and d["esm"]["dev_bon16_mean_regret"] < d["onehot"]["dev_bon16_mean_regret"]),
                "source": "missense_A_dev_diagnostics"}
    g = json.loads((TEAMS / "paper1_rbm20_esm_v1/results/splice_summary.json").read_text())["gate_v1"]
    return {"proxy_recall": g["esm_tail_recall"], "ridge_recall": g["onehot_tail_recall"],
            "proxy_dev_regret": g["esm_dev_regret"], "ridge_dev_regret": g["onehot_dev_regret"],
            "gate_trusts": g["trusts_esm"], "source": "rbm20_splice_gate_v1"}


def gate_v31(name, fr):
    deg_p = V30.degeneracy(fr["dev_primary"])
    deg_f = V30.degeneracy(fr["dev_fallback"])
    frozen = V30.origin_dev_gate(name, fr)
    if deg_p["degenerate"] and deg_f["degenerate"]:
        trusts, rule = False, "both_degenerate_reject"
    elif deg_p["degenerate"]:
        trusts, rule = False, "primary_degenerate_trust_fallback"
    elif deg_f["degenerate"]:
        trusts, rule = True, "fallback_degenerate_trust_primary"
    else:
        trusts, rule = frozen["gate_trusts"], "both_non_degenerate_frozen"
    return {"surface": name, "origin": fr["origin"],
            "degeneracy_primary": deg_p, "degeneracy_fallback": deg_f,
            "frozen_recall_primary": frozen["proxy_recall"], "frozen_recall_fallback": frozen["ridge_recall"],
            "dev_regret_primary": frozen["proxy_dev_regret"], "dev_regret_fallback": frozen["ridge_dev_regret"],
            "frozen_gate_trusts": frozen["gate_trusts"], "gate_v31_trusts": bool(trusts),
            "rule_applied": rule, "decision_changed": bool(trusts != frozen["gate_trusts"])}


# ---------------------------------------------------------------------------
# Test evaluation
# ---------------------------------------------------------------------------

def summarize_arms(regs, boots, random_mean):
    def arm(a):
        m = float(regs[a].mean())
        return {"mean_regret": m, "relative_regret_reduction_pct": 100.0 * (random_mean - m) / random_mean,
                "regret_ci95": [float(x) for x in np.percentile(boots[a], [2.5, 97.5])]}
    return arm


def contrast(regs, boots, a, b):
    point = float(regs[b].mean() - regs[a].mean())
    dist = boots[b] - boots[a]
    ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
    p = float(V30.V1.sign_p(dist, REPLICATES))
    return {"delta": point, "ci95": ci, "p": p,
            "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}


def perturbation(name, fr, trusts, regs, boots, random_mean):
    sel_raw = fr["test_primary"] if trusts else fr["test_fallback"]
    uniq = np.unique(sel_raw)
    gaps = np.diff(uniq)
    min_gap = float(gaps[gaps > 0].min()) if np.any(gaps > 0) else 0.0
    if min_gap > 2e-10:
        return {"mode": "selection_invariance_certificate", "min_nonzero_raw_gap": min_gap}
    tids = fr["test_id"].tolist()
    tl = fr["test_label"]
    u = np.asarray([int(hashlib.sha256(f"rgsv3-perturb:{i}".encode()).hexdigest()[:16], 16) / 2**64 - 0.5 for i in tids])
    sel_j = sel_raw + 1e-10 * u
    irank = V30.id_ranks(tids)
    seeds = ESM_SEEDS if fr["origin"] == "esm" else V30.V1_SEEDS
    perms = V30.perms_matrix(len(tl), seeds)
    ov = V30.oracle_value(tl, irank)
    reg_j = ov - tl[V30.select_batch(sel_j, irank, perms)]
    cl_list, sizes, offsets, flat = V30.cluster_index(fr["test_cluster"])
    rng = np.random.default_rng(V30.BOOT_SEEDS[name] if name in OLD14 else BOOT_SEEDS_NEW[name])
    boot_j = np.empty(REPLICATES)
    for b in range(REPLICATES):
        idx = V30.resample_indices(rng, sizes, offsets, flat)
        bl = tl[idx]
        birank = V30.boot_id_ranks(tids, idx)
        bperms = V30.perms_matrix(len(bl), seeds)
        bov = V30.oracle_value(bl, birank)
        boot_j[b] = float((bov - bl[V30.select_batch(sel_j[idx], birank, bperms)]).mean())
    cj = contrast({"random": regs["random"], "j": reg_j}, {"random": boots["random"], "j": boot_j}, "random", "j")
    return {"mode": "full_bootstrap", "min_nonzero_raw_gap": min_gap,
            "rgs_v31_perturbed_minus_random": cj,
            "relative_regret_reduction_pct": 100.0 * (random_mean - float(reg_j.mean())) / random_mean,
            "_boot_j": boot_j, "_reg_j": reg_j}


def test_old(name, gate):
    fr = V30.load_frame(name)
    z = np.load(ROOT / f"results/boot/{name}.npz")
    regs = {"blind_proxy": z["reg_proxy"], "fallback": z["reg_fallback"], "random": z["reg_random"]}
    boots = {"blind_proxy": z["boot_proxy"], "fallback": z["boot_fallback"], "random": z["boot_random"]}
    v30 = json.loads((ROOT / f"results/{name}.json").read_text())
    g30 = json.loads((ROOT / "audit/gate_audit.json").read_text())["surfaces"][name]
    a30 = "blind_proxy" if g30["gate_v3_trusts"] else "fallback"
    c30 = contrast(regs, boots, "random", a30)
    ref = v30["contrasts"]["rgs_v3_minus_random"]
    anchor = {"v30_delta_diff": abs(c30["delta"] - ref["delta"]),
              "v30_ci_diff": max(abs(x - y) for x, y in zip(c30["ci95"], ref["ci95"])),
              "v30_p_diff": abs(c30["p"] - ref["p"])}
    assert anchor["v30_delta_diff"] < 1e-9 and anchor["v30_ci_diff"] < 1e-9 and anchor["v30_p_diff"] == 0.0, \
        f"{name}: reused v3.0 boot arrays do not reproduce v3.0 contrast {anchor}"
    return finish(name, fr, gate, regs, boots, {"v30_reuse_anchor": anchor,
                                               "boot_source": "v3_0_reuse",
                                               "boot_sha256": sha256(ROOT / f"results/boot/{name}.npz")})


def test_new(name, gate):
    fr = load_frame31(name)
    tl = fr["test_label"]
    tids = fr["test_id"].tolist()
    n = len(tl)
    p9 = np.round(fr["test_primary"], 9)
    f9 = np.round(fr["test_fallback"], 9)
    perms_list = [E.order_for_seed(n, s) for s in ESM_SEEDS]
    reg_p = E.selected_regrets(tl, p9, tids, perms_list)[0]
    reg_f = E.selected_regrets(tl, f9, tids, perms_list)[0]
    reg_r = E.selected_regrets(tl, None, tids, perms_list)[0]
    anchor = new_test_anchor(name, reg_p, reg_f, reg_r)
    irank = V30.id_ranks(tids)
    perms = V30.perms_matrix(n, ESM_SEEDS)
    ov = V30.oracle_value(tl, irank)
    regs = {"blind_proxy": ov - tl[V30.select_batch(p9, irank, perms)],
            "fallback": ov - tl[V30.select_batch(f9, irank, perms)],
            "random": ov - tl[perms[:, 0]]}
    assert np.array_equal(regs["blind_proxy"], reg_p) and np.array_equal(regs["fallback"], reg_f) \
        and np.array_equal(regs["random"], reg_r), f"{name}: vectorized vs sorted-key selection mismatch"
    cl_list, sizes, offsets, flat = V30.cluster_index(fr["test_cluster"])
    rng = np.random.default_rng(BOOT_SEEDS_NEW[name])
    boots = {a: np.empty(REPLICATES) for a in regs}
    for b in range(REPLICATES):
        idx = V30.resample_indices(rng, sizes, offsets, flat)
        bl = tl[idx]
        birank = V30.boot_id_ranks(tids, idx)
        bperms = V30.perms_matrix(len(bl), ESM_SEEDS)
        bov = V30.oracle_value(bl, birank)
        boots["blind_proxy"][b] = float((bov - bl[V30.select_batch(p9[idx], birank, bperms)]).mean())
        boots["fallback"][b] = float((bov - bl[V30.select_batch(f9[idx], birank, bperms)]).mean())
        boots["random"][b] = float((bov - bl[bperms[:, 0]]).mean())
        if (b + 1) % 1000 == 0:
            print(f"[{name}] bootstrap {b + 1}/{REPLICATES}", flush=True)
    bd = ROOT31 / "results/boot"
    bd.mkdir(parents=True, exist_ok=True)
    np.savez(bd / f"{name}.npz", boot_proxy=boots["blind_proxy"], boot_fallback=boots["fallback"],
             boot_random=boots["random"], reg_proxy=regs["blind_proxy"], reg_fallback=regs["fallback"],
             reg_random=regs["random"])
    return finish(name, fr, gate, regs, boots, {"frozen_test_point_anchor": anchor,
                                               "boot_source": "fresh", "test_clusters": len(cl_list)})


def new_test_anchor(name, reg_p, reg_f, reg_r):
    if name == "gck_missense_esm":
        m = json.loads((TEAMS / "paper1_gse304851_missense_v1/results/summary.json").read_text())["calibers"]["A_primary"]
        checks = {"esm_mean_diff": abs(float(reg_p.mean()) - m["arms"]["esm"]["mean_regret_baseline"]),
                  "esm_delta_diff": abs(float(reg_p.mean() - reg_r.mean()) - m["arms"]["esm"]["baseline_tie_robust"]["delta"]),
                  "random_diff": abs(float(reg_r.mean()) - m["random_regret_mean"]),
                  "onehot_delta_diff": abs(float(reg_f.mean() - reg_r.mean()) - m["arms"]["onehot"]["baseline_tie_robust"]["delta"])}
        assert checks["esm_mean_diff"] < 1e-9 and checks["esm_delta_diff"] < 1e-9, checks
        assert checks["random_diff"] < 1e-6 and checks["onehot_delta_diff"] < 1e-6, checks
    else:
        s = json.loads((TEAMS / "paper1_rbm20_esm_v1/results/splice_summary.json").read_text())
        checks = {"esm_mean_diff": abs(float(reg_p.mean()) - s["arms"]["esm"]["mean_regret"]),
                  "onehot_mean_diff": abs(float(reg_f.mean()) - s["arms"]["onehot"]["mean_regret"]),
                  "random_diff": abs(float(reg_r.mean()) - s["arms"]["random"]["mean_regret"]),
                  "esm_delta_diff": abs(float(reg_p.mean() - reg_r.mean()) - s["contrasts"]["esm_minus_random"]["delta"])}
        assert checks["esm_delta_diff"] < 1e-9, checks
        assert max(checks["esm_mean_diff"], checks["onehot_mean_diff"], checks["random_diff"]) < 1e-4, checks
    return checks


def finish(name, fr, gate, regs, boots, extra):
    random_mean = float(regs["random"].mean())
    arm = summarize_arms(regs, boots, random_mean)
    trusts = gate["gate_v31_trusts"]
    frozen_trusts = gate["frozen_gate_trusts"]
    rgs_a = "blind_proxy" if trusts else "fallback"
    frz_a = "blind_proxy" if frozen_trusts else "fallback"
    other_a = "fallback" if trusts else "blind_proxy"
    c_rgs = contrast(regs, boots, "random", rgs_a)
    pert = perturbation(name, fr, trusts, regs, boots, random_mean)
    boot_j = pert.pop("_boot_j", None)
    reg_j = pert.pop("_reg_j", None)
    result = {"surface": name, "origin": fr["origin"], "version": "v3.1",
              "protocol_sha256": protocol_digest(),
              "test_constructs": int(len(fr["test_label"])),
              "gate": gate,
              "test_degeneracy": {"primary": V30.degeneracy(fr["test_primary"]),
                                  "fallback": V30.degeneracy(fr["test_fallback"])},
              "arms": {a: arm(a) for a in regs} | {"rgs_v31": arm(rgs_a), "rgs_frozen": arm(frz_a)},
              "contrasts": {"rgs_v31_minus_random": c_rgs,
                            "rgs_frozen_minus_random": contrast(regs, boots, "random", frz_a),
                            "rgs_v31_minus_other_arm": contrast(regs, boots, other_a, rgs_a),
                            "blind_proxy_minus_random": contrast(regs, boots, "random", "blind_proxy"),
                            "fallback_minus_random": contrast(regs, boots, "random", "fallback")},
              "gate_v31_selected_better_arm": bool(float(regs[rgs_a].mean()) <= float(regs[other_a].mean())),
              "significant_benefit_v31": bool(c_rgs["ci95"][1] < 0 and c_rgs["p"] < 0.05),
              "material_benefit_v31": bool(arm(rgs_a)["relative_regret_reduction_pct"] >= 10.0
                                           and c_rgs["ci95"][1] < 0 and c_rgs["p"] < 0.05
                                           and not name.startswith("cao")),
              "perturbation_1e-10": pert,
              "bootstrap_replicates": REPLICATES,
              "bootstrap_seed": V30.BOOT_SEEDS[name] if name in OLD14 else BOOT_SEEDS_NEW[name],
              "algorithm_seeds": len(ESM_SEEDS if fr["origin"] == "esm" else V30.V1_SEEDS)}
    result.update(extra)
    if name == "rbm20_splice_esm":
        result["better_arm_artifact_disclosure"] = (
            "mechanical better-arm flag compares test mean regrets; the one-hot fallback's lower mean "
            "(4.17661 vs ESM 4.39614) is an id artifact: frozen source perturbation table collapses it to "
            "-2.41% at jitter 1e-12 (one-hot test Spearman -0.131, round9 test unique=1). Surface is an "
            "underpowered null (ESM p=0.171) and enters no benefit count.")
    if boot_j is not None:
        np.savez(ROOT31 / f"results/boot/{name}_perturb.npz", boot_j=boot_j, reg_j=reg_j)
    return result


def save_frame31(name, fr):
    d = ROOT31 / "results/frames"
    d.mkdir(parents=True, exist_ok=True)
    np.savez(d / f"{name}.npz", **{k: v for k, v in fr.items() if isinstance(v, np.ndarray)}, origin=fr["origin"])


def load_frame31(name):
    if name in OLD14:
        return V30.load_frame(name)
    z = np.load(ROOT31 / f"results/frames/{name}.npz", allow_pickle=True)
    fr = {k: z[k] for k in z.files}
    fr["origin"] = str(fr["origin"])
    return fr


def input_paths():
    paths = [HERE / "rgs_v3_frozen_protocol.json", ROOT / "audit/gate_audit.json", ROOT / "audit/frame_anchors.json"]
    for n in OLD14:
        paths += [ROOT / f"results/frames/{n}.npz", ROOT / f"results/boot/{n}.npz", ROOT / f"results/{n}.json"]
    paths += [TEAMS / "paper1_gse304851_missense_v1/results/dev_frame_A_primary.tsv.gz",
              TEAMS / "paper1_gse304851_missense_v1/results/test_frame_A_primary.tsv.gz",
              TEAMS / "paper1_gse304851_missense_v1/results/summary.json",
              TEAMS / "paper1_gse304851_missense_v1/results/caliber_A_primary_boot.npz",
              TEAMS / "paper1_rbm20_esm_v1/results/splice_test_scores.npz",
              TEAMS / "paper1_rbm20_esm_v1/results/splice_summary.json"]
    return paths


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------

def cmd_frames():
    assert_protocol()
    manifest = {str(p): sha256(p) for p in input_paths()}
    dump_json(manifest, ROOT31 / "results/input_manifest.json")
    anchors = {}
    for name in SURFACES:
        if name in OLD14:
            fr = V30.load_frame(name)
        else:
            fr = build_new(name)
            save_frame31(name, fr)
        got = V30.origin_dev_gate(name, fr)
        want = frozen_gate_reference(name)
        diffs = {k: abs(got[k] - want[k]) for k in ("proxy_recall", "ridge_recall", "proxy_dev_regret", "ridge_dev_regret")}
        ok = all(v == 0.0 for v in diffs.values()) and got["gate_trusts"] == want["gate_trusts"]
        anchors[name] = {"bitwise": ok, "diffs": diffs, "source": want["source"],
                         "n_dev": int(len(fr["dev_label"])), "n_test": int(len(fr["test_label"]))}
        assert ok, f"{name}: dev anchor mismatch {anchors[name]}"
        print(f"[frames] {name}: dev anchor PASS (n_dev={anchors[name]['n_dev']}, n_test={anchors[name]['n_test']})", flush=True)
    dump_json(anchors, ROOT31 / "audit/frame_anchors.json")
    after = {str(p): sha256(p) for p in input_paths()}
    assert after == manifest, "inputs modified during frames stage"
    dump_json(after, ROOT31 / "results/input_manifest_after_frames.json")
    print("v3.1 frames complete; inputs unchanged", flush=True)


def cmd_gates():
    assert_protocol()
    audit = {"analysis_id": "paper1_rgs_v3", "version": "v3.1",
             "stage": "degeneracy_aware_gate_before_test", "protocol_sha256": protocol_digest(),
             "degeneracy_threshold": THRESHOLD, "selftest": V30.selection_selftest(), "surfaces": {}}
    for name in SURFACES:
        fr = load_frame31(name)
        g = gate_v31(name, fr)
        audit["surfaces"][name] = g
        print(json.dumps({name: {"deg_p": g["degeneracy_primary"]["degenerate"],
                                 "deg_f": g["degeneracy_fallback"]["degenerate"],
                                 "frozen": g["frozen_gate_trusts"], "v31": g["gate_v31_trusts"],
                                 "rule": g["rule_applied"]}}, indent=1), flush=True)
    dump_json(audit, ROOT31 / "audit/gate_audit.json")
    print("v3.1 gate audit written before any test derivation", flush=True)


def cmd_test(name):
    assert_protocol()
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    gate = json.loads((ROOT31 / "audit/gate_audit.json").read_text())["surfaces"][name]
    result = test_old(name, gate) if name in OLD14 else test_new(name, gate)
    dump_json(result, ROOT31 / f"results/{name}.json")
    print(json.dumps({name: {"v31_trusts": gate["gate_v31_trusts"],
                             "better": result["gate_v31_selected_better_arm"],
                             "rel_pct": round(result["arms"]["rgs_v31"]["relative_regret_reduction_pct"], 3),
                             "rgs_v31_minus_random": result["contrasts"]["rgs_v31_minus_random"],
                             "perturb_mode": result["perturbation_1e-10"]["mode"]}}, indent=1), flush=True)


def cmd_summarize():
    assert_protocol()
    audit = json.loads((ROOT31 / "audit/gate_audit.json").read_text())["surfaces"]
    v30sum = json.loads((ROOT / "results/summary.json").read_text())
    v30dec = {r["surface"]: r["v3_trusts"] for r in v30sum["rows"]}
    rows = []
    for name in SURFACES:
        r = json.loads((ROOT31 / f"results/{name}.json").read_text())
        g = audit[name]
        c = r["contrasts"]["rgs_v31_minus_random"]
        rows.append({"surface": name, "origin": r["origin"],
                     "deg_primary": g["degeneracy_primary"]["degenerate"],
                     "deg_fallback": g["degeneracy_fallback"]["degenerate"],
                     "max_tie_frac_primary": g["degeneracy_primary"]["max_tie_frac9"],
                     "max_tie_frac_fallback": g["degeneracy_fallback"]["max_tie_frac9"],
                     "frozen_trusts": g["frozen_gate_trusts"], "v30_trusts": v30dec.get(name),
                     "v31_trusts": g["gate_v31_trusts"],
                     "changed_vs_frozen": g["decision_changed"],
                     "changed_vs_v30": bool(g["gate_v31_trusts"] != v30dec[name]) if name in v30dec else None,
                     "rgs_v31_rel_pct": r["arms"]["rgs_v31"]["relative_regret_reduction_pct"],
                     "rgs_v31_delta": c["delta"], "rgs_v31_ci95": c["ci95"], "rgs_v31_p": c["p"],
                     "significant_benefit": r["significant_benefit_v31"],
                     "selected_better_arm": r["gate_v31_selected_better_arm"],
                     "material_benefit": r["material_benefit_v31"]})
    pd.DataFrame(rows).to_csv(ROOT31 / "results/summary_table.tsv", sep="\t", index=False)
    by = {r["surface"]: r for r in rows}
    nondeg = [r for r in rows if not r["deg_primary"] and not r["deg_fallback"]]
    s1 = bool(by["rad51d_esm"]["v31_trusts"] and by["rad51d_esm"]["significant_benefit"])
    s2c = sum(r["frozen_trusts"] == r["v31_trusts"] for r in nondeg)
    s3c = sum(r["significant_benefit"] and r["selected_better_arm"] for r in rows)
    preds = {"P1_rad51d_trust_significant": s1 and by["rad51d_esm"]["changed_vs_frozen"],
             "P2_gba1_trust_significant": bool(by["gba1_esm"]["v31_trusts"] and by["gba1_esm"]["significant_benefit"]),
             "P3_gck_missense_trust_significant": bool(by["gck_missense_esm"]["v31_trusts"] and by["gck_missense_esm"]["significant_benefit"]),
             "P4_rbm20_trust_nonsignificant": bool(by["rbm20_splice_esm"]["v31_trusts"] and by["rbm20_splice_esm"]["changed_vs_frozen"]
                                                   and not by["rbm20_splice_esm"]["significant_benefit"]),
             "P5_nondeg_unchanged": all(r["frozen_trusts"] == r["v31_trusts"] for r in nondeg),
             "P6_gfp_trust_restored": bool(by["scenario_gfp"]["v31_trusts"]),
             "P7_gse304851_fallback": bool(not by["gse304851_gck"]["v31_trusts"] and by["gse304851_gck"]["changed_vs_frozen"])}
    summary = {"analysis_id": "paper1_rgs_v3", "version": "v3.1", "protocol_sha256": protocol_digest(),
               "freeze_history": json.loads(PROTOCOL_PATH.read_text())["freeze_history"],
               "rows": rows, "n_surfaces": len(rows),
               "n_degenerate_surfaces": sum(r["deg_primary"] or r["deg_fallback"] for r in rows),
               "S1_rad51d_flip_and_significant": s1,
               "S2_nondeg_consistent_count": s2c, "S2_nondeg_total": len(nondeg), "S2_met": bool(s2c >= 6),
               "S3_significant_and_better_count": s3c, "S3_target": 7, "S3_met": bool(s3c >= 7),
               "predictions": preds,
               "all_success_rules_met": bool(s1 and s2c >= 6 and s3c >= 7),
               "all_predictions_met": all(preds.values()),
               "negative_results_retained": True}
    dump_json(summary, ROOT31 / "results/summary.json")
    print(pd.DataFrame(rows).to_string(index=False))
    print(json.dumps({k: summary[k] for k in ("S1_rad51d_flip_and_significant", "S2_nondeg_consistent_count",
                                              "S3_significant_and_better_count", "all_success_rules_met",
                                              "all_predictions_met", "predictions")}, indent=1))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=["frames", "gates", "test", "summarize", "all"])
    parser.add_argument("--name", choices=SURFACES)
    args = parser.parse_args()
    if args.command == "frames":
        cmd_frames()
    elif args.command == "gates":
        cmd_gates()
    elif args.command == "test":
        if not args.name:
            raise SystemExit("--name required")
        cmd_test(args.name)
    elif args.command == "summarize":
        cmd_summarize()
    elif args.command == "all":
        cmd_frames()
        cmd_gates()
        for name in SURFACES:
            cmd_test(name)
        cmd_summarize()


if __name__ == "__main__":
    sys.exit(main())