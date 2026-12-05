#!/usr/bin/env python3
"""R3 local third-path verification of gate_aggregate_sign_v1 (macOS, scipy/pandas).

Independent statistical paths: scipy.stats.binomtest (sign test), scipy.stats.wilcoxon
(method='exact'), pandas round_trip of the sign table, independent bootstrap mean
computation (tensordot) on the pinned stream. Reads local staging copies whose SHA-256
were verified identical to the remote frozen artifacts.
"""
import hashlib, json, os
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
GI_LOCAL = os.path.join(HERE, "..", "gate_increment_staging")
ZERO_EPS = 1e-12
checks = []


def ck(name, cond):
    checks.append((name, bool(cond)))
    if not cond:
        print("FAIL:", name)


def sha256(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


proto = json.load(open(os.path.join(HERE, "gate_aggregate_sign_frozen_protocol.json")))
ck("protocol_sha", sha256(os.path.join(HERE, "gate_aggregate_sign_frozen_protocol.json"))
   == open(os.path.join(HERE, "protocol_sha256.txt")).read().strip())
# local frozen copies must match the remote hashes pinned in the protocol
for p, h in proto["inputs_sha256"].items():
    if p.endswith("per_surface.json"):
        lp = os.path.join(GI_LOCAL, "results", "per_surface.json")
    elif p.endswith("summary.json"):
        lp = os.path.join(GI_LOCAL, "results", "summary.json")
    else:
        lp = os.path.join(GI_LOCAL, "gate_increment_frozen_protocol.json")
    ck("local_copy_hash:" + os.path.basename(p), sha256(lp) == h)

per = json.load(open(os.path.join(GI_LOCAL, "results", "per_surface.json")))
summ = json.load(open(os.path.join(HERE, "results", "summary.json")))
table = json.load(open(os.path.join(HERE, "results", "per_surface_sign_table.json")))
SURF = proto["population"]["surfaces"]

# pandas round_trip of the sign table (both contrasts)
for key in ("gated_minus_always_proxy", "gated_minus_always_fallback"):
    df = pd.DataFrame(table[key])
    rt = json.loads(df.to_json(orient="records", double_precision=15))
    for a, b in zip(table[key], rt):
        for f in ("surface", "sign", "gated_arm"):
            ck(f"roundtrip:{key}:{a['surface']}:{f}", a[f] == b[f])
        for f in ("delta", "d_norm", "d_norm_pp", "p_frozen", "random_mean_regret"):
            ck(f"roundtrip:{key}:{a['surface']}:{f}", abs(a[f] - b[f]) < 1e-9)
        ck(f"roundtrip:{key}:{a['surface']}:ci",
           max(abs(x - y) for x, y in zip(a["ci95_frozen"], b["ci95_frozen"])) < 1e-9)


def boot_means_tensordot(values, norm, seed, B):
    n = len(values)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(B, n))
    onehot = np.eye(n)[idx]                      # (B, n, n) independent mean path
    raw = np.tensordot(onehot, np.asarray(values), axes=([2], [0])).sum(axis=1) / n
    nrm = np.tensordot(onehot, np.asarray(norm), axes=([2], [0])).sum(axis=1) / n
    return (float(np.mean(values)),
            [float(x) for x in np.percentile(raw, [2.5, 97.5])],
            float(np.mean(norm) * 100),
            [float(x * 100) for x in np.percentile(nrm, [2.5, 97.5])])


def verify(key, res, surfaces):
    ds, norms = [], []
    for s in surfaces:
        d = float(per[s]["contrasts"][key]["delta"])
        ds.append(d)
        norms.append(d / float(per[s]["random_mean_regret"]))
    nz = np.array([d for d in ds if abs(d) > ZERO_EPS])
    nneg = int((nz < 0).sum())
    npos = int((nz > 0).sum())
    n = nneg + npos
    if n > 0:
        bt = stats.binomtest(nneg, n, 0.5, alternative="two-sided")
        p2 = float(bt.pvalue)
        p1 = float(stats.binomtest(nneg, n, 0.5, alternative="greater").pvalue)
    else:
        p2 = p1 = 1.0
    ck(f"{key}:scipy_sign_p_two", abs(res["sign_test"]["p_two_sided"] - p2) < 1e-12)
    ck(f"{key}:scipy_sign_p_one", abs(res["sign_test"]["p_one_sided_gated_better"] - p1) < 1e-12)
    if n > 0:
        wx = stats.wilcoxon(nz, alternative="two-sided", method="exact", zero_method="wilcox")
        ck(f"{key}:scipy_wilcoxon_p", abs(res["wilcoxon"]["p_two_sided"] - float(wx.pvalue)) < 1e-12)
        # scipy statistic = min(W+, W-) for two-sided; cross-check via our W values
        ck(f"{key}:scipy_wilcoxon_stat",
           abs(float(wx.statistic) - min(res["wilcoxon"]["W_plus"], res["wilcoxon"]["W_minus"])) < 1e-9)
    mr, cir, mn, cin = boot_means_tensordot(ds, norms, 20261204, 10000)
    mc = res["mean_cluster_bootstrap"]
    ck(f"{key}:mean_raw", abs(mc["mean_raw"] - mr) < 1e-9)
    ck(f"{key}:mean_norm", abs(mc["mean_norm_pp"] - mn) < 1e-9)
    ck(f"{key}:ci_raw", max(abs(a - b) for a, b in zip(mc["ci95_raw"], cir)) < 1e-9)
    ck(f"{key}:ci_norm", max(abs(a - b) for a, b in zip(mc["ci95_norm_pp"], cin)) < 1e-9)
    ck(f"{key}:counts", (res["n_zero"], res["n_eff"], res["n_neg_gated_better"],
                         res["n_pos_gated_worse"]) == (len(ds) - n, n, nneg, npos))


verify("gated_minus_always_proxy", summ["gated_minus_always_proxy"], SURF)
verify("gated_minus_always_fallback", summ["gated_minus_always_fallback"], SURF)
verify("gated_minus_always_proxy", summ["sensitivity_loo_gb1_proxy"],
       [s for s in SURF if s != "scenario_gb1"])
verify("gated_minus_always_proxy", summ["sensitivity_loo_etis_proxy"],
       [s for s in SURF if s != "etis_tie"])

ck("verdict_proxy", summ["verdict_proxy"] == "no_aggregate_net_gain_claim_narrowed")
ck("verdict_fallback", summ["verdict_fallback"] == "net_gain")
ck("P1_unmet", summ["predictions"]["P1_proxy_aggregate_net_gain"]["met"] is False)
ck("P2_met", summ["predictions"]["P2_fallback_aggregate_net_gain"]["met"] is True)

n_fail = sum(1 for _, ok in checks if not ok)
res = {"round": "R3_local_scipy_pandas", "n_checks": len(checks), "n_fail": n_fail,
       "all_pass": n_fail == 0, "scipy_version": stats.__name__ and __import__("scipy").__version__,
       "checks": [{"name": n, "pass": ok} for n, ok in checks]}
with open(os.path.join(HERE, "results", "round3_results.json"), "w") as f:
    json.dump(res, f, indent=1, ensure_ascii=False, sort_keys=True)
    f.write("\n")
print(f"R3: {len(checks)} checks, {n_fail} failures")