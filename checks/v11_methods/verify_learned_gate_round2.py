#!/usr/bin/env python3
"""Round-2 independent verification of the learned-gate ablation.

Independent code path: features re-parsed from frozen JSONs, dev cluster counts
re-extracted from raw frozen sources (no import of cluster_structure_v1 /
run_learned_gate), logistic fit via scipy L-BFGS on the penalized NLL
(sklearn-compatible convention: NLL + ||w||^2/(2C), unpenalized intercept).
"""
import hashlib
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_learned_gate_v1"
SURFACES = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
            "n50_hek293t_r1", "cao_pc3", "gse349290", "gse304851_gck",
            "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade",
            "gba1_esm", "rad51d_esm", "gck_missense_esm", "rbm20_splice_esm", "etis_tie"]
C_GRID = [0.01, 0.1, 1.0, 10.0]
CONT = [0, 1, 4]
checks, failures = [], []


def check(name, ok, detail=""):
    checks.append(name)
    if not ok:
        failures.append({"check": name, "detail": str(detail)})


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def dev_cluster_count(name):
    if name in ("defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden"):
        import run_rgs_multisurface as V1
        seed = {"defined_tcell_r1": 20261250, "defined_tcell_r2": 20261251,
                "defined_hepg2_r1": 20261253, "ogden": 20261256}[name]
        frame = V1.load_ogden() if name == "ogden" else V1.load_mrna(name)
        cl = frame["cluster"].astype(str).tolist()
        order = sorted(set(cl), key=lambda c: hashlib.sha256(f"{seed}:{c}".encode()).hexdigest())
        n = len(order)
        dev_set = set(order[int(round(n * 0.5)):int(round(n * 0.5)) + int(round(n * 0.25))])
        return len({c for c in cl if c in dev_set})
    if name in ("n50_hek293t_r1", "cao_pc3", "gse349290"):
        import run_rgs_multisurface as V1
        seed = {"n50_hek293t_r1": 20261252, "cao_pc3": 20261254, "gse349290": 20261255}[name]
        if name == "n50_hek293t_r1":
            frame = V1.load_mrna(name)
        elif name == "cao_pc3":
            frame = V1.load_cao()
        else:
            frame = V1.load_gse()
        cl = frame["cluster"].astype(str).tolist()
        order = sorted(set(cl), key=lambda c: hashlib.sha256(f"{seed}:{c}".encode()).hexdigest())
        n = len(order)
        dev_set = set(order[int(round(n * 0.5)):int(round(n * 0.5)) + int(round(n * 0.25))])
        return len({c for c in cl if c in dev_set})
    if name in ("gse304851_gck", "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade"):
        z = np.load(TEAMS / f"paper1_rgs_multisurface_v2/results/cache/{name}.npz", allow_pickle=True)
        return int(pd.Series(z["cluster"][z["split"] == "dev"]).nunique())
    if name in ("gba1_esm", "rad51d_esm"):
        key = {"gba1_esm": "gba1", "rad51d_esm": "rad51d"}[name]
        z = np.load(TEAMS / f"paper1_{key}_esm_v1/results/test_scores.npz", allow_pickle=True)
        pos = [int(re.match(r"p\.[A-Za-z]+(\d+)", str(i)).group(1)) for i in z["dev_ids"]]
        return len(set(pos))
    if name in ("gck_missense_esm", "rbm20_splice_esm"):
        z = np.load(TEAMS / f"paper1_rgs_v3/v3_1/results/frames/{name}.npz", allow_pickle=True)
        pos = [int(re.match(r"p\.[A-Za-z]+(\d+)", str(i)).group(1)) for i in z["dev_id"]]
        return len(set(pos))
    if name == "etis_tie":
        z = np.load(TEAMS / "paper1_etis_quasiprospective_v1/results/scores_all.npz", allow_pickle=True)
        return int(pd.Series(z["cluster"][z["split"] == "dev"]).nunique())
    raise KeyError(name)


def fit_prob(Xtr, ytr, xte, C):
    mean, std = Xtr.mean(0), Xtr.std(0)
    def z(X):
        Z = X.copy()
        for j in CONT:
            Z[:, j] = (X[:, j] - mean[j]) / std[j] if std[j] > 0 else 0.0
        return Z
    Ztr, zte = z(Xtr), z(xte)
    d = Ztr.shape[1]
    def obj(theta):
        w, b = theta[:d], theta[d]
        logits = Ztr @ w + b
        nll = np.logaddexp(0, logits).sum() - (ytr * logits).sum()
        grad_w = Ztr.T @ (1 / (1 + np.exp(-logits)) - ytr) + w / C
        grad_b = float((1 / (1 + np.exp(-logits)) - ytr).sum())
        return nll + 0.5 * (w @ w) / C, np.concatenate([grad_w, [grad_b]])
    res = minimize(obj, np.zeros(d + 1), jac=True, method="L-BFGS-B",
                   options={"maxiter": 10000, "ftol": 1e-14, "gtol": 1e-10})
    w, b = res.x[:d], res.x[d]
    return float(1 / (1 + np.exp(-(zte @ w + b))))


def main():
    v31 = TEAMS / "paper1_rgs_v3/v3_1"
    audit = json.loads((v31 / "audit/gate_audit.json").read_text())["surfaces"]
    rows = {r["surface"]: r for r in json.loads((v31 / "results/summary.json").read_text())["rows"]}
    etis_dir = TEAMS / "paper1_etis_quasiprospective_v1/results"
    ea = json.loads((etis_dir / "gate_audit.json").read_text())
    es = json.loads((etis_dir / "summary.json").read_text())
    delivered = json.loads((ROOT / "results/features_labels.json").read_text())["table"]
    perfold = {f["surface"]: f for f in json.loads((ROOT / "results/per_fold.json").read_text())}
    summ = json.loads((ROOT / "results/summary.json").read_text())
    X, y = [], []
    for s in SURFACES:
        if s == "etis_tie":
            rd = ea["dev_tail_recall"]["cnn"] - ea["dev_tail_recall"]["ridge"]
            gd = ea["dev_bon16_regret"]["ridge"] - ea["dev_bon16_regret"]["cnn"]
            dp, df = float(ea["degeneracy"]["cnn"]["degenerate"]), float(ea["degeneracy"]["ridge"]["degenerate"])
            rp, rf = es["arms"]["blind_frozen_bon"]["mean_regret"], es["arms"]["ridge_bon"]["mean_regret"]
        else:
            g = audit[s]
            rd = g["frozen_recall_primary"] - g["frozen_recall_fallback"]
            gd = g["dev_regret_fallback"] - g["dev_regret_primary"]
            dp, df = float(g["degeneracy_primary"]["degenerate"]), float(g["degeneracy_fallback"]["degenerate"])
            sj = json.loads((v31 / f"results/{s}.json").read_text())
            rp, rf = sj["arms"]["blind_proxy"]["mean_regret"], sj["arms"]["fallback"]["mean_regret"]
        ncl = dev_cluster_count(s)
        feat = [rd, gd, dp, df, math.log10(ncl)]
        d = next(r for r in delivered if r["surface"] == s)
        check(f"features[{s}]", np.allclose(feat, d["features"], rtol=0, atol=1e-12), (feat, d["features"]))
        check(f"devclusters[{s}]", ncl == d["n_dev_clusters"], (ncl, d["n_dev_clusters"]))
        check(f"label[{s}]", (rp < rf) == d["better_primary"])
        X.append(feat); y.append(int(rp < rf))
    X, y = np.asarray(X), np.asarray(y)
    n = len(SURFACES)
    learned_c = learned_sc = 0
    for i in range(n):
        tr = np.array([j for j in range(n) if j != i])
        best_C, best_ok = None, -1
        for C in C_GRID:
            ok = 0
            for k in range(len(tr)):
                tr2 = np.delete(tr, k)
                p = fit_prob(X[tr2], y[tr2], X[tr[k]:tr[k] + 1], C)
                ok += int((p >= 0.5) == bool(y[tr[k]]))
            if ok > best_ok:
                best_ok, best_C = ok, C
        p = fit_prob(X[tr], y[tr], X[i:i + 1], best_C)
        f = perfold[SURFACES[i]]
        check(f"C[{SURFACES[i]}]", best_C == f["C_chosen"], (best_C, f["C_chosen"]))
        check(f"p[{SURFACES[i]}]", abs(p - f["p_trust_primary"]) < 1e-4, (p, f["p_trust_primary"]))
        check(f"decision[{SURFACES[i]}]", (p >= 0.5) == f["learned_trusts"])
        ok = (p >= 0.5) == bool(y[i])
        learned_c += ok
        d = next(r for r in delivered if r["surface"] == SURFACES[i])
        sig = d["sig_primary"] if (p >= 0.5) else d["sig_fallback"]
        learned_sc += int(ok and sig)
    check("learned_correct", learned_c == summ["counts"]["learned_loo"]["correct"], learned_c)
    check("learned_sig_correct", learned_sc == summ["counts"]["learned_loo"]["significant_and_correct"], learned_sc)
    check("rule_anchor_11_10", (summ["counts"]["rule_v31"]["correct"], summ["counts"]["rule_v31"]["significant_and_correct"]) == (11, 10))
    at = sum(int(bool(y[i])) for i in range(n))
    check("always_trust_baserate", at == 12, at)
    check("always_fallback_baserate", n - at == 5, n - at)
    man = json.loads((ROOT / "input_manifest.json").read_text())
    drift = [p for p, h in man.items() if sha256(p) != h]
    check("input_manifest_no_drift", not drift, drift)
    check("protocol_hash", summ["protocol_sha256"] == sha256(HERE / "learned_gate_frozen_protocol.json"))
    out = {"round": 2, "n_checks": len(checks), "n_fail": len(failures), "failures": failures,
           "independent_solver": "scipy L-BFGS-B penalized NLL", "baserates": {"always_trust": at, "always_fallback": n - at}}
    (ROOT / "results/round2_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("n_checks", "n_fail", "baserates")}))
    if failures:
        print(json.dumps(failures[:10], indent=1))


if __name__ == "__main__":
    main()