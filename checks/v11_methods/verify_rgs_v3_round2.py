#!/usr/bin/env python3
"""Round-2 independent verification of RGS v3 (remote Linux).

Independent implementations:
- degeneracy via pandas value_counts on rounded dev scores
- tie-neutral expectation via a second analytic implementation (np.unique group bounds)
  plus a 200000-draw Monte Carlo cross-check (uniform within-group tie-breaking)
- gate rule re-applied from independently computed quantities
- test selection via Python sorted-key on round9 scores (not lexsort)
- bootstrap via explicit cluster-row concatenation + f-string ids (not vectorized gather)
Compares decisions / deltas / CIs (tol 1e-9) / p (exact) against round-1 outputs.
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
V1_SEEDS = list(range(20261129, 20261329))
ESM_SEEDS = list(range(20261130, 20261330))
REPLICATES = 5000
THRESHOLD = 0.5

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "passed": bool(ok), "detail": detail})
    if not ok:
        print(f"FAIL {name}: {detail}", flush=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_frame(name):
    z = np.load(ROOT / f"results/frames/{name}.npz", allow_pickle=True)
    return {k: z[k] for k in z.files}


def deg_independent(scores):
    vc = pd.Series(np.round(scores, 9)).value_counts()
    n = len(scores)
    return {"n_unique9": int(len(vc)), "unique_ratio9": len(vc) / n,
            "max_tie_group9": int(vc.max()), "max_tie_frac9": float(vc.max() / n),
            "degenerate": bool(vc.max() / n >= THRESHOLD)}


def true_top(labels, ids, origin):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    if origin == "esm":
        return k, set(sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[:k])
    return k, set(np.argsort(-labels, kind="stable")[:k].tolist())


def tn_analytic2(labels, scores, ids, origin):
    """Second analytic implementation: unique-value group bounds via searchsorted."""
    k, tt = true_top(labels, ids, origin)
    s9 = np.round(scores, 9)
    vals, inv, counts = np.unique(s9, return_inverse=True, return_counts=True)
    order_desc = np.argsort(-vals)
    tt_mask = np.zeros(len(labels), dtype=bool)
    tt_mask[list(tt)] = True
    tt_per_group = np.bincount(inv[tt_mask], minlength=len(vals))
    rem = k
    acc = 0.0
    for gi in order_desc:
        if rem <= 0:
            break
        g = int(counts[gi])
        t = int(tt_per_group[gi])
        if g <= rem:
            acc += t
            rem -= g
        else:
            acc += rem * t / g
            rem = 0
    return acc / k


def tn_monte_carlo(labels, scores, ids, origin, draws=200000, seed=20261135):
    k, tt = true_top(labels, ids, origin)
    s9 = np.round(scores, 9)
    vals, inv = np.unique(s9, return_inverse=True)
    groups = [np.flatnonzero(inv == g) for g in range(len(vals))]
    order = np.argsort(-vals)
    rng = np.random.default_rng(seed)
    tt_mask = np.zeros(len(labels), dtype=bool)
    tt_mask[list(tt)] = True
    total = 0.0
    for _ in range(draws):
        chosen = []
        rem = k
        for gi in order:
            g = groups[gi]
            if len(g) <= rem:
                chosen.extend(g.tolist())
                rem -= len(g)
            else:
                chosen.extend(rng.choice(g, size=rem, replace=False).tolist())
                rem = 0
                break
        total += len(set(chosen) & tt) / k
    return total / draws


def gate_independent(name, fr):
    origin = str(fr["origin"])
    dl, dp, df = fr["dev_label"], fr["dev_primary"], fr["dev_fallback"]
    dids = fr["dev_id"].tolist()
    deg_p, deg_f = deg_independent(dp), deg_independent(df)
    tn_p = tn_analytic2(dl, dp, dids, origin)
    tn_f = tn_analytic2(dl, df, dids, origin)
    # frozen-convention recalls (independent recompute)
    k, _ = true_top(dl, dl, origin)
    if origin == "esm":
        s_p, s_f = np.round(dp, 9), np.round(df, 9)
        rec_p = len(set(sorted(range(len(dl)), key=lambda i: (-s_p[i], dids[i], i))[:k])
                    & true_top(dl, dids, origin)[1]) / k
        rec_f = len(set(sorted(range(len(dl)), key=lambda i: (-s_f[i], dids[i], i))[:k])
                    & true_top(dl, dids, origin)[1]) / k
    else:
        rec_p = len(set(np.argsort(-dp, kind="stable")[:k].tolist()) & true_top(dl, dids, origin)[1]) / k
        rec_f = len(set(np.argsort(-df, kind="stable")[:k].tolist()) & true_top(dl, dids, origin)[1]) / k
    # dev regrets via sorted-key (origin caliber)
    seeds = ESM_SEEDS if origin == "esm" else V1_SEEDS
    perms = [np.random.default_rng(s).permutation(len(dl)) for s in seeds]
    if origin == "esm":
        sp, sf = np.round(dp, 9), np.round(df, 9)
    else:
        sp, sf = dp, df
    ov = dl[sorted(range(len(dl)), key=lambda i: (-dl[i], dids[i], i))[0]]

    def dev_regret(sc):
        tot = 0.0
        for order in perms:
            if sc is None:
                idx = int(order[0])
            else:
                idx = sorted(order[:16].tolist(), key=lambda i: (-sc[i], dids[i], int(i)))[0]
            tot += ov - dl[idx]
        return tot / len(perms)

    p_dev, f_dev = dev_regret(sp), dev_regret(sf)
    if deg_p["degenerate"] and deg_f["degenerate"]:
        trusts = False
    else:
        rp = tn_p if deg_p["degenerate"] else rec_p
        rf = tn_f if deg_f["degenerate"] else rec_f
        trusts = bool(rp > rf and p_dev < f_dev)
    return {"deg_p": deg_p, "deg_f": deg_f, "tn_p": tn_p, "tn_f": tn_f,
            "rec_p": rec_p, "rec_f": rec_f, "p_dev": p_dev, "f_dev": f_dev, "trusts": trusts}


def choose_sorted(order, scores, ids, cap=16):
    if scores is None:
        return int(order[0])
    return sorted(order[:cap].tolist(), key=lambda i: (-scores[i], ids[i], int(i)))[0]


def verify_test(name, fr, r1):
    origin = str(fr["origin"])
    seeds = ESM_SEEDS if origin == "esm" else V1_SEEDS
    tl = fr["test_label"]
    tids = fr["test_id"].tolist()
    n = len(tl)
    p9 = np.round(fr["test_primary"], 9)
    f9 = np.round(fr["test_fallback"], 9)
    perms = [np.random.default_rng(s).permutation(n) for s in seeds]
    ov = tl[sorted(range(n), key=lambda i: (-tl[i], tids[i], i))[0]]
    regs = {}
    for arm, sc in (("blind_proxy", p9), ("fallback", f9), ("random", None)):
        regs[arm] = np.asarray([ov - tl[choose_sorted(o, sc, tids)] for o in perms])
    for arm in regs:
        d = abs(float(regs[arm].mean()) - r1["arms"][arm]["mean_regret"])
        check(f"{name}:arm_mean:{arm}", d < 1e-9, f"diff={d}")
    clusters = fr["test_cluster"]
    if np.issubdtype(clusters.dtype, np.integer):
        cl_list = sorted(set(clusters.tolist()))
    else:
        cl_list = sorted(set(clusters.astype(str).tolist()))
    rows = {c: [] for c in cl_list}
    for i, c in enumerate(clusters):
        rows[c].append(i)
    rows = [np.asarray(rows[c], dtype=int) for c in cl_list]
    rng = np.random.default_rng(r1["bootstrap_seed"])
    boot = {a: np.empty(REPLICATES) for a in regs}
    for b in range(REPLICATES):
        sampled = rng.integers(0, len(cl_list), size=len(cl_list))
        idx = np.concatenate([rows[i] for i in sampled])
        bl = tl[idx]
        bids = [f"{tids[i]}#{r}" for r, i in enumerate(idx)]
        bov = bl[sorted(range(len(bl)), key=lambda i: (-bl[i], bids[i], i))[0]]
        bperms = [np.random.default_rng(s).permutation(len(bl)) for s in seeds]
        for arm, sc_full in (("blind_proxy", p9), ("fallback", f9), ("random", None)):
            sc = None if sc_full is None else sc_full[idx]
            boot[arm][b] = np.mean([bov - bl[choose_sorted(o, sc, bids)] for o in bperms])
        if (b + 1) % 1000 == 0:
            print(f"[round2 {name}] {b + 1}/{REPLICATES}", flush=True)
    trusts = r1["gate"]["gate_v3_trusts"]
    rgs_arm = "blind_proxy" if trusts else "fallback"
    dist = boot[rgs_arm] - boot["random"]
    delta = float(regs[rgs_arm].mean() - regs["random"].mean())
    ci = [float(x) for x in np.percentile(dist, [2.5, 97.5])]
    p = min(1.0, 2 * min(((dist >= 0).sum() + 1) / (REPLICATES + 1), ((dist <= 0).sum() + 1) / (REPLICATES + 1)))
    c1 = r1["contrasts"]["rgs_v3_minus_random"]
    check(f"{name}:rgs_delta", abs(delta - c1["delta"]) < 1e-9, f"{delta} vs {c1['delta']}")
    check(f"{name}:rgs_ci", max(abs(a - b) for a, b in zip(ci, c1["ci95"])) < 1e-9, f"{ci} vs {c1['ci95']}")
    check(f"{name}:rgs_p", p == c1["p"], f"{p} vs {c1['p']}")
    sig = bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)
    check(f"{name}:rgs_significant", sig == c1["significant"])
    other = "fallback" if trusts else "blind_proxy"
    better = bool(regs[rgs_arm].mean() <= regs[other].mean())
    check(f"{name}:better_arm", better == r1["gate_v3_selected_better_arm"])
    # frozen-caliber point anchor independent
    if origin == "esm":
        sp, sf = p9, f9
    else:
        sp, sf = fr["test_primary"], fr["test_fallback"]
    z = np.load(ROOT / f"results/boot/{name}.npz")
    for arm, key in (("primary", "reg_proxy_frozen_caliber"), ("fallback", "reg_fallback_frozen_caliber"),
                     ("random", "reg_random_frozen_caliber")):
        sc = {"primary": sp, "fallback": sf, "random": None}[arm]
        reg = np.asarray([ov - tl[choose_sorted(o, sc, tids)] for o in perms])
        d = float(np.abs(reg - z[key]).max())
        check(f"{name}:frozen_caliber_regrets:{arm}", d == 0.0, f"maxdiff={d}")
    return boot


def main():
    audit = json.loads((ROOT / "audit/gate_audit.json").read_text())
    protocol_hash = sha256(HERE / "rgs_v3_frozen_protocol.json")
    check("protocol_hash", protocol_hash == (ROOT / "protocol/protocol_sha256.txt").read_text().strip())
    summary = json.loads((ROOT / "results/summary.json").read_text())
    names = [r["surface"] for r in summary["rows"]]
    mc_report = {}
    for name in names:
        fr = load_frame(name)
        g1 = audit["surfaces"][name]
        gi = gate_independent(name, fr)
        for side, key in (("primary", "deg_p"), ("fallback", "deg_f")):
            d1 = g1[f"degeneracy_{side}"]
            d2 = gi[key]
            for m in ("n_unique9", "max_tie_group9"):
                check(f"{name}:deg:{side}:{m}", d1[m] == d2[m], f"{d1[m]} vs {d2[m]}")
            check(f"{name}:deg:{side}:flag", d1["degenerate"] == d2["degenerate"])
            check(f"{name}:deg:{side}:frac", abs(d1["max_tie_frac9"] - d2["max_tie_frac9"]) < 1e-12)
        check(f"{name}:tn_primary", abs(g1["tie_neutral_recall_primary"] - gi["tn_p"]) < 1e-12,
              f"{g1['tie_neutral_recall_primary']} vs {gi['tn_p']}")
        check(f"{name}:tn_fallback", abs(g1["tie_neutral_recall_fallback"] - gi["tn_f"]) < 1e-12)
        check(f"{name}:frozen_recall_p", abs(g1["frozen_recall_primary"] - gi["rec_p"]) < 1e-12)
        check(f"{name}:frozen_recall_f", abs(g1["frozen_recall_fallback"] - gi["rec_f"]) < 1e-12)
        check(f"{name}:dev_regret_p", abs(g1["dev_regret_primary"] - gi["p_dev"]) < 1e-9)
        check(f"{name}:dev_regret_f", abs(g1["dev_regret_fallback"] - gi["f_dev"]) < 1e-9)
        check(f"{name}:gate_v3", g1["gate_v3_trusts"] == gi["trusts"])
        # Monte Carlo cross-check of the analytic tie-neutral expectation (degenerate arms + gse primary)
        for side, scores in (("primary", fr["dev_primary"]), ("fallback", fr["dev_fallback"])):
            if g1[f"degeneracy_{side}"]["degenerate"]:
                mc = tn_monte_carlo(fr["dev_label"], scores, fr["dev_id"].tolist(), str(fr["origin"]))
                an = g1[f"tie_neutral_recall_{side}"]
                se = np.sqrt(max(an * (1 - an), 1e-6) / 200000)
                ok = abs(mc - an) < 5 * se + 1e-4
                mc_report[f"{name}:{side}"] = {"analytic": an, "monte_carlo": mc, "within_5se": bool(ok)}
                check(f"{name}:tn_mc:{side}", ok, f"analytic={an} mc={mc}")
        r1 = json.loads((ROOT / f"results/{name}.json").read_text())
        verify_test(name, fr, r1)
        print(f"[round2] {name} done", flush=True)
    # input manifest invariance
    man = json.loads((ROOT / "results/input_manifest.json").read_text())
    after = {p: sha256(p) for p in man}
    check("input_manifest_invariant", after == man)
    n_fail = sum(not c["passed"] for c in CHECKS)
    out = {"round": 2, "n_checks": len(CHECKS), "n_failed": n_fail,
           "passed": n_fail == 0, "monte_carlo": mc_report, "checks": CHECKS}
    (ROOT / "verification").mkdir(parents=True, exist_ok=True)
    (ROOT / "verification/round2_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"n_checks": len(CHECKS), "n_failed": n_fail, "passed": n_fail == 0}, indent=1))
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())