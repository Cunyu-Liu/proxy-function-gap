#!/usr/bin/env python3
"""Round-2 independent verification of RGS v3.1 (remote Linux).

- degeneracy via pandas value_counts; gate rule re-applied independently
- old 14 surfaces: contrasts re-derived from reused v3.0 boot arrays via an
  independent manual linear-interpolation quantile; v3.0 reproduction anchor
  and boot SHA-256 re-checked
- new 2 surfaces: full independent sorted-key bootstrap (same frozen RNG protocol)
- perturbation certificates / full bootstraps recomputed independently
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_rgs_v3"
ROOT31 = ROOT / "v3_1"
V1_SEEDS = list(range(20261129, 20261329))
ESM_SEEDS = list(range(20261130, 20261330))
REPLICATES = 5000
THRESHOLD = 0.5
OLD14 = ["defined_tcell_r1", "defined_tcell_r2", "n50_hek293t_r1", "defined_hepg2_r1",
         "cao_pc3", "gse349290", "ogden", "gse304851_gck", "scenario_gb1", "scenario_gfp",
         "scenario_aav9", "cao_pc3_upgrade", "gba1_esm", "rad51d_esm"]
NEW2 = ["gck_missense_esm", "rbm20_splice_esm"]
BOOT_SEEDS_NEW = {"gck_missense_esm": 20261283, "rbm20_splice_esm": 20261135}
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": detail})
    if not ok:
        print(f"FAIL {name}: {detail}", flush=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pct_linear(sv, q):
    n = len(sv)
    pos = q * (n - 1)
    lo = int(np.floor(pos))
    hi = min(lo + 1, n - 1)
    f = pos - lo
    return float(sv[lo] * (1 - f) + sv[hi] * f)


def ci_p(boot_a, boot_b, reg_a, reg_b):
    dist = np.sort(boot_b - boot_a)
    ci = [pct_linear(dist, 0.025), pct_linear(dist, 0.975)]
    delta = float(np.mean(reg_b) - np.mean(reg_a))
    p = min(1.0, 2 * min(((dist >= 0).sum() + 1) / (REPLICATES + 1), ((dist <= 0).sum() + 1) / (REPLICATES + 1)))
    return delta, ci, p


def deg_independent(scores):
    vc = pd.Series(np.round(scores, 9)).value_counts()
    n = len(scores)
    return {"n_unique9": int(len(vc)), "max_tie_group9": int(vc.max()),
            "max_tie_frac9": float(vc.max() / n), "degenerate": bool(vc.max() / n >= THRESHOLD)}


def load_frame(name):
    p = ROOT31 / f"results/frames/{name}.npz" if name in NEW2 else ROOT / f"results/frames/{name}.npz"
    z = np.load(p, allow_pickle=True)
    fr = {k: z[k] for k in z.files}
    fr["origin"] = str(fr["origin"])
    return fr


def choose_sorted(order, scores, ids, cap=16):
    if scores is None:
        return int(order[0])
    return sorted(order[:cap].tolist(), key=lambda i: (-scores[i], ids[i], int(i)))[0]


def verify_old(name, fr, g, r1):
    z = np.load(ROOT / f"results/boot/{name}.npz")
    check(f"{name}:boot_sha", sha256(ROOT / f"results/boot/{name}.npz") == r1["boot_sha256"])
    regs = {"blind_proxy": z["reg_proxy"], "fallback": z["reg_fallback"], "random": z["reg_random"]}
    boots = {"blind_proxy": z["boot_proxy"], "fallback": z["boot_fallback"], "random": z["boot_random"]}
    trusts = g["gate_v31_trusts"]
    a = "blind_proxy" if trusts else "fallback"
    other = "fallback" if trusts else "blind_proxy"
    delta, ci, p = ci_p(boots["random"], boots[a], regs["random"], regs[a])
    c = r1["contrasts"]["rgs_v31_minus_random"]
    check(f"{name}:delta", abs(delta - c["delta"]) < 1e-9, f"{delta} vs {c['delta']}")
    check(f"{name}:ci", max(abs(x - y) for x, y in zip(ci, c["ci95"])) < 1e-9)
    check(f"{name}:p", p == c["p"], f"{p} vs {c['p']}")
    sig = bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)
    check(f"{name}:sig", sig == c["significant"] == r1["significant_benefit_v31"])
    check(f"{name}:better", bool(regs[a].mean() <= regs[other].mean()) == r1["gate_v31_selected_better_arm"])
    for arm in regs:
        check(f"{name}:arm_mean:{arm}", abs(float(regs[arm].mean()) - r1["arms"][arm]["mean_regret"]) < 1e-12)
    # v3.0 reproduction anchor independent
    v30 = json.loads((ROOT / f"results/{name}.json").read_text())
    g30 = json.loads((ROOT / "audit/gate_audit.json").read_text())["surfaces"][name]
    a30 = "blind_proxy" if g30["gate_v3_trusts"] else "fallback"
    d30, ci30, p30 = ci_p(boots["random"], boots[a30], regs["random"], regs[a30])
    ref = v30["contrasts"]["rgs_v3_minus_random"]
    check(f"{name}:v30_anchor", abs(d30 - ref["delta"]) < 1e-9 and p30 == ref["p"]
          and max(abs(x - y) for x, y in zip(ci30, ref["ci95"])) < 1e-9)
    verify_perturbation(name, fr, trusts, r1, regs, boots)


def verify_perturbation(name, fr, trusts, r1, regs, boots):
    pert = r1["perturbation_1e-10"]
    sel = fr["test_primary"] if trusts else fr["test_fallback"]
    uniq = np.unique(sel)
    gaps = np.diff(uniq)
    min_gap = float(gaps[gaps > 0].min()) if np.any(gaps > 0) else 0.0
    check(f"{name}:perturb_mingap", abs(min_gap - pert["min_nonzero_raw_gap"]) < 1e-15)
    if pert["mode"] == "selection_invariance_certificate":
        check(f"{name}:perturb_cert", min_gap > 2e-10)
        return
    tids = fr["test_id"].tolist()
    tl = fr["test_label"]
    u = np.asarray([int(hashlib.sha256(f"rgsv3-perturb:{i}".encode()).hexdigest()[:16], 16) / 2**64 - 0.5 for i in tids])
    sel_j = sel + 1e-10 * u
    seeds = ESM_SEEDS if fr["origin"] == "esm" else V1_SEEDS
    perms = [np.random.default_rng(s).permutation(len(tl)) for s in seeds]
    ov = tl[sorted(range(len(tl)), key=lambda i: (-tl[i], tids[i], i))[0]]
    reg_j = np.asarray([ov - tl[choose_sorted(o, sel_j, tids)] for o in perms])
    clusters = fr["test_cluster"]
    cl_list = sorted(set(clusters.tolist())) if np.issubdtype(clusters.dtype, np.integer) else sorted(set(clusters.astype(str).tolist()))
    rows = {c: [] for c in cl_list}
    for i, c in enumerate(clusters):
        rows[c].append(i)
    rows = [np.asarray(rows[c], dtype=int) for c in cl_list]
    seed = r1["bootstrap_seed"]
    rng = np.random.default_rng(seed)
    boot_j = np.empty(REPLICATES)
    for b in range(REPLICATES):
        sampled = rng.integers(0, len(cl_list), size=len(cl_list))
        idx = np.concatenate([rows[i] for i in sampled])
        bl = tl[idx]
        bids = [f"{tids[i]}#{r}" for r, i in enumerate(idx)]
        bov = bl[sorted(range(len(bl)), key=lambda i: (-bl[i], bids[i], i))[0]]
        bperms = [np.random.default_rng(s).permutation(len(bl)) for s in seeds]
        boot_j[b] = np.mean([bov - bl[choose_sorted(o, sel_j[idx], bids)] for o in bperms])
    dj, cij, pj = ci_p(boots["random"], boot_j, regs["random"], reg_j)
    cj = pert["rgs_v31_perturbed_minus_random"]
    check(f"{name}:perturb_delta", abs(dj - cj["delta"]) < 1e-9)
    check(f"{name}:perturb_p", pj == cj["p"])


def verify_new(name, fr, g, r1):
    tl = fr["test_label"]
    tids = fr["test_id"].tolist()
    p9 = np.round(fr["test_primary"], 9)
    f9 = np.round(fr["test_fallback"], 9)
    perms = [np.random.default_rng(s).permutation(len(tl)) for s in ESM_SEEDS]
    ov = tl[sorted(range(len(tl)), key=lambda i: (-tl[i], tids[i], i))[0]]
    regs = {}
    for arm, sc in (("blind_proxy", p9), ("fallback", f9), ("random", None)):
        regs[arm] = np.asarray([ov - tl[choose_sorted(o, sc, tids)] for o in perms])
    clusters = fr["test_cluster"]
    cl_list = sorted(set(clusters.tolist()))
    rows = {c: [] for c in cl_list}
    for i, c in enumerate(clusters):
        rows[c].append(i)
    rows = [np.asarray(rows[c], dtype=int) for c in cl_list]
    rng = np.random.default_rng(BOOT_SEEDS_NEW[name])
    boots = {a: np.empty(REPLICATES) for a in regs}
    for b in range(REPLICATES):
        sampled = rng.integers(0, len(cl_list), size=len(cl_list))
        idx = np.concatenate([rows[i] for i in sampled])
        bl = tl[idx]
        bids = [f"{tids[i]}#{r}" for r, i in enumerate(idx)]
        bov = bl[sorted(range(len(bl)), key=lambda i: (-bl[i], bids[i], i))[0]]
        bperms = [np.random.default_rng(s).permutation(len(bl)) for s in ESM_SEEDS]
        for arm, sc_full in (("blind_proxy", p9), ("fallback", f9), ("random", None)):
            sc = None if sc_full is None else sc_full[idx]
            boots[arm][b] = np.mean([bov - bl[choose_sorted(o, sc, bids)] for o in bperms])
        if (b + 1) % 1000 == 0:
            print(f"[round2 {name}] {b + 1}/{REPLICATES}", flush=True)
    z = np.load(ROOT31 / f"results/boot/{name}.npz")
    for arm, rk, bk in (("blind_proxy", "reg_proxy", "boot_proxy"), ("fallback", "reg_fallback", "boot_fallback"),
                        ("random", "reg_random", "boot_random")):
        check(f"{name}:reg_array:{arm}", float(np.abs(regs[arm] - z[rk]).max()) == 0.0)
        check(f"{name}:boot_array:{arm}", float(np.abs(boots[arm] - z[bk]).max()) < 1e-9)
    trusts = g["gate_v31_trusts"]
    a = "blind_proxy" if trusts else "fallback"
    other = "fallback" if trusts else "blind_proxy"
    delta, ci, p = ci_p(boots["random"], boots[a], regs["random"], regs[a])
    c = r1["contrasts"]["rgs_v31_minus_random"]
    check(f"{name}:delta", abs(delta - c["delta"]) < 1e-9)
    check(f"{name}:ci", max(abs(x - y) for x, y in zip(ci, c["ci95"])) < 1e-9)
    check(f"{name}:p", p == c["p"])
    check(f"{name}:better", bool(regs[a].mean() <= regs[other].mean()) == r1["gate_v31_selected_better_arm"])
    verify_perturbation(name, fr, trusts, r1, regs, boots)


def main():
    digest = sha256(HERE / "rgs_v3_1_frozen_protocol.json")
    check("protocol_hash", digest == (ROOT31 / "protocol/protocol_sha256.txt").read_text().strip())
    check("v30_control_hash", sha256(HERE / "rgs_v3_frozen_protocol.json")
          == json.loads((HERE / "rgs_v3_1_frozen_protocol.json").read_text())["freeze_history"][0]["sha256"])
    audit = json.loads((ROOT31 / "audit/gate_audit.json").read_text())["surfaces"]
    summary = json.loads((ROOT31 / "results/summary.json").read_text())
    for row in summary["rows"]:
        name = row["surface"]
        fr = load_frame(name)
        g = audit[name]
        dp, df = deg_independent(fr["dev_primary"]), deg_independent(fr["dev_fallback"])
        for side, d in (("primary", dp), ("fallback", df)):
            d1 = g[f"degeneracy_{side}"]
            check(f"{name}:deg:{side}", d["degenerate"] == d1["degenerate"]
                  and d["max_tie_group9"] == d1["max_tie_group9"] and d["n_unique9"] == d1["n_unique9"])
        if dp["degenerate"] and df["degenerate"]:
            t = False
        elif dp["degenerate"]:
            t = False
        elif df["degenerate"]:
            t = True
        else:
            t = g["frozen_gate_trusts"]
        check(f"{name}:gate_reapply", t == g["gate_v31_trusts"])
        r1 = json.loads((ROOT31 / f"results/{name}.json").read_text())
        if name in OLD14:
            verify_old(name, fr, g, r1)
        else:
            verify_new(name, fr, g, r1)
        print(f"[round2] {name} done", flush=True)
    man = json.loads((ROOT31 / "results/input_manifest.json").read_text())
    after = {p: sha256(p) for p in man}
    check("manifest_invariant", after == man)
    n_fail = sum(not c["passed"] for c in CHECKS)
    out = {"round": 2, "version": "v3.1", "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "checks": CHECKS}
    (ROOT31 / "verification").mkdir(parents=True, exist_ok=True)
    (ROOT31 / "verification/round2_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"n_checks": len(CHECKS), "n_failed": n_fail, "passed": n_fail == 0}, indent=1))
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())