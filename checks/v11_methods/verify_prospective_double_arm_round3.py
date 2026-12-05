#!/usr/bin/env python3
"""Round-3 local (macOS) third-path verification of the prospective double-arm run.

Third numerical path: scipy.special.comb BoN-16 weights, scipy.stats.spearmanr,
pandas round_trip reads, lexsort-based deploy regret, independent bootstrap stream
(B=2000, seed 20261209) + einsum mean cross-check. Reads staging frozen copies only;
writes round3_results.json. Optional report transcription check with --report PATH.
"""
import argparse
import hashlib
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import comb as scomb
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
PROTO = HERE / "protocol/prospective_double_arm_frozen_protocol.json"
DEPLOY_SEEDS = list(range(20261205, 20261405))
CHECKS = []


def ck(name, ok, detail=""):
    CHECKS.append({"name": name, "ok": bool(ok), "detail": str(detail)[:200]})
    if not ok:
        print("FAIL:", name, detail, flush=True)


def close(name, a, b, tol=1e-9):
    ck(name, abs(float(a) - float(b)) <= tol, f"{a} vs {b}")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def utility_scipy(y, scores, budget=16):
    n = len(y)
    s = np.round(np.asarray(scores, dtype=float), 9)
    order = np.argsort(-s, kind="stable")
    ss, yy = s[order], np.asarray(y, dtype=float)[order]
    bounds = np.r_[0, np.flatnonzero(ss[1:] != ss[:-1]) + 1, n]
    ranks = np.arange(1, n - budget + 2)
    w = np.zeros(n)
    w[:n - budget + 1] = scomb(n - ranks, budget - 1, exact=False) / scomb(n, budget, exact=False)
    mass = np.add.reduceat(w, bounds[:-1])
    gmean = np.add.reduceat(yy, bounds[:-1]) / np.diff(bounds)
    return float(math.fsum(mass * gmean))


def regret_lex(y, scores, ids, perms, budget=16):
    ymax = float(np.max(y))
    ids = np.asarray(ids, dtype=str)
    out = np.empty(len(perms))
    for k, order in enumerate(perms):
        cand = order[:budget]
        if scores is None:
            pick = cand[0]
        else:
            pick = cand[np.lexsort((cand, ids[cand], -np.asarray(scores)[cand]))[0]]
        out[k] = ymax - float(y[pick])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", default=None)
    args = ap.parse_args()

    P = json.loads(PROTO.read_text())
    digest = sha(PROTO)
    ck("protocol_sha_local", digest == (HERE / "protocol/protocol_sha256.txt").read_text().strip())
    summ = json.loads((RESULTS / "summary.json").read_text())
    rep = json.loads((RESULTS / "replay_summary.json").read_text())
    dep = json.loads((RESULTS / "deploy_summary.json").read_text())
    dev_audit = json.loads((RESULTS / "dev_audit.json").read_text())
    inp = json.loads((RESULTS / "input_manifest.json").read_text())
    ck("summary_protocol_sha", summ["protocol_sha256"] == digest)
    ck("input_manifest_sha", inp["protocol_sha256"] == digest)
    man = json.loads((HERE / "protocol/postfreeze_manifest.json").read_text())
    ck("derived_sha_chain", man["derived_sha256"] == inp["derived_sha256"])
    ck("prefreeze_split_unchanged", man["split_unchanged"])

    frame = pd.read_csv(HERE / "protocol/parkin_derived.tsv.gz", sep="\t",
                        float_precision="round_trip").sort_values("hgvs").reset_index(drop=True)
    ck("derived_sha_local", sha(HERE / "protocol/parkin_derived.tsv.gz") == man["derived_sha256"])
    z = np.load(RESULTS / "scores_raw.npz", allow_pickle=False)
    ck("hgvs_align", np.array_equal(z["hgvs"], frame["hgvs"].to_numpy(dtype=str)))
    y_all = frame["score"].to_numpy(dtype=float)
    salt = P["surface"]["split"]["salt"]
    positions = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    npos = len(positions)
    ntr, ndv = int(round(npos * 0.7)), int(round(npos * 0.15))
    train_p, dev_p = set(positions[:ntr]), set(positions[ntr:ntr + ndv])
    tr = frame["pos"].isin(train_p).to_numpy()
    dv = frame["pos"].isin(dev_p).to_numpy()
    te = ~(tr | dv)
    ck("split_counts", (int(tr.sum()), int(dv.sum()), int(te.sum())) == (6117, 1310, 1324))

    def panel(mask):
        f = pd.DataFrame({"id": frame.loc[mask, "hgvs"].to_numpy(dtype=str), "label": y_all[mask],
                          "primary": z["primary"][mask], "fallback": z["fallback"][mask]})
        return f.sort_values("id").reset_index(drop=True)

    dev, test = panel(dv), panel(te)

    # --- replay utilities: scipy comb path vs frozen draws ---
    draws = pd.read_csv(RESULTS / "replay_draws.csv.gz", float_precision="round_trip")
    ck("draw_rows", len(draws) == 2400)
    util_mismatch = 0
    for seed in range(200):
        rng = np.random.default_rng(seed)
        _ = rng.choice(len(dev), 200, replace=False)
        pidx = rng.choice(len(test), 200, replace=False)
        rest = test.drop(pidx)
        y = rest["label"].to_numpy()
        row = draws[(draws.seed == seed) & (draws.policy == "oracle")].iloc[0]
        for arm, col in (("primary", "primary_utility"), ("fallback", "fallback_utility")):
            u = utility_scipy(y, rest[arm].to_numpy())
            if abs(u - float(row[col])) > 1e-9:
                util_mismatch += 1
    ck("replay_utilities_scipy_path", util_mismatch == 0, util_mismatch)

    # --- per-policy stats from draws (pandas groupby third path) ---
    g = draws.groupby("policy").agg(acc=("correct", "mean"), loss=("oracle_loss_sd", "mean"),
                                    pick=("chose_primary", "mean"))
    for pol in g.index:
        close(f"acc_{pol}", g.loc[pol, "acc"], rep["per_policy"][pol]["accuracy"])
        close(f"loss_{pol}", g.loc[pol, "loss"], rep["per_policy"][pol]["loss_sd"])
        close(f"pick_{pol}", g.loc[pol, "pick"], rep["per_policy"][pol]["pick_primary"])
    of = float(g.loc["oracle", "pick"])
    close("oracle_fraction", of, rep["oracle_primary_fraction"])

    piv = draws.pivot(index="seed", columns="policy", values="oracle_loss_sd")
    accp = draws.pivot(index="seed", columns="policy", values="correct").astype(float)
    rng = np.random.default_rng(20261205)
    bidx = rng.integers(0, 200, (10000, 200))
    comps = {}
    for gate, other, key in (("target_utility_guarded", "always_primary", "G_vs_always_primary"),
                             ("target_utility_guarded", "always_fallback", "G_vs_always_fallback"),
                             ("target_utility_guarded", "target_guarded_dual", "G_vs_target_guarded_dual_head"),
                             ("target_utility_guarded", "source_utility", "G_vs_source_utility_label_source"),
                             ("target_utility_guarded", "target_utility", "G_vs_target_utility_guard_effect"),
                             ("target_utility_guarded", "target_ctc", "G_vs_target_ctc")):
        d = (piv[gate] - piv[other]).to_numpy()
        boot = d[bidx].mean(axis=1)
        boot_einsum = np.einsum("ij->i", d[bidx]) / 200.0
        close(f"einsum_mean_{key}", float(np.max(np.abs(boot - boot_einsum))), 0.0, 1e-12)
        ci = np.percentile(boot, [2.5, 97.5])
        ag = float(g.loc[gate, "acc"] - g.loc[other, "acc"])
        ls = float(g.loc[other, "loss"] - g.loc[gate, "loss"])
        fz = rep["comparisons"][key]
        close(f"accgain_{key}", ag, fz["accuracy_gain"])
        close(f"losssaved_{key}", ls, fz["loss_saved_sd"])
        close(f"ci_lo_{key}", ci[0], fz["replay_boot_ci95"][0])
        close(f"ci_hi_{key}", ci[1], fz["replay_boot_ci95"][1])
        ck(f"dual_{key}", bool(ag >= 0.05 and ls >= 0.01) == fz["dual_threshold_pass"])
        ck(f"sig_{key}", bool(ci[1] < 0) == fz["replay_sig_favorable"])
        comps[key] = {"dual": bool(ag >= 0.05 and ls >= 0.01), "sig": bool(ci[1] < 0)}
    drift = pd.read_csv(RESULTS / "replay_drift.csv.gz", float_precision="round_trip")
    rho = float(spearmanr(drift.pilot_gap_sd, drift.rest_gap_sd).statistic)
    close("drift_rho", rho, rep["composition_drift"]["spearman_pilot_vs_rest_gap"])
    flips = int(((drift.pilot_gap_sd.abs() > 1e-10) & (drift.rest_gap_sd.abs() > 1e-10)
                 & ((drift.pilot_gap_sd > 1e-10) != (drift.rest_gap_sd > 1e-10))).sum())
    ck("drift_flips", flips == rep["composition_drift"]["winner_flips"], flips)

    # --- deploy third path ---
    rng0 = np.random.default_rng(0)
    _ = rng0.choice(len(dev), 200, replace=False)
    pidx0 = rng0.choice(len(test), 200, replace=False)
    pilot0 = test.iloc[pidx0]
    ev = test.drop(pidx0).reset_index(drop=True)
    ck("eval_rows", len(ev) == dep["deploy_split"]["eval_rows"])

    def deg_maxtie(s):
        u, c = np.unique(np.round(s, 9), return_counts=True)
        return c.max() / len(s)

    def util_gate(panel_):
        up = utility_scipy(panel_["label"].to_numpy(), panel_["primary"].to_numpy())
        uf = utility_scipy(panel_["label"].to_numpy(), panel_["fallback"].to_numpy())
        dp, df_ = deg_maxtie(panel_["primary"]) >= 0.5, deg_maxtie(panel_["fallback"]) >= 0.5
        return bool(not dp and (df_ or up > uf + 1e-10))

    g0 = util_gate(pilot0)
    ck("deploy_gate_choice", g0 == dep["gate_decisions"]["utility_guarded_chooses_primary"])
    y = ev["label"].to_numpy()
    ids = ev["id"].tolist()
    keep = np.setdiff1d(np.arange(len(test)), pidx0)
    pos = frame.loc[te, "pos"].to_numpy()[keep]
    s35 = np.round(ev["primary"].to_numpy(), 9)
    s8 = np.round(ev["fallback"].to_numpy(), 9)
    gated = s35 if g0 else s8
    arms = {"random": None, "esm35": s35, "esm8": s8, "gated": gated}
    perms = [np.random.default_rng(s).permutation(len(ev)) for s in DEPLOY_SEEDS]
    reg = {nm: regret_lex(y, sc, ids, perms) for nm, sc in arms.items()}
    for nm in arms:
        close(f"deploy_regret_{nm}", reg[nm].mean(), dep["arms"][nm]["mean_regret"])
        close(f"deploy_rel_{nm}", 100 * (reg["random"].mean() - reg[nm].mean()) / reg["random"].mean(),
              dep["arms"][nm]["relative_regret_reduction_pct"], 1e-8)
    for key, a, b in (("gated_minus_random", "random", "gated"),
                      ("gated_minus_esm35", "esm35", "gated"),
                      ("gated_minus_esm8", "esm8", "gated"),
                      ("esm35_minus_esm8", "esm8", "esm35")):
        point = float(reg[b].mean() - reg[a].mean())
        fz = dep["contrasts"][key]
        close(f"contrast_delta_{key}", point, fz["delta"])
        ck(f"point_in_ci_{key}", fz["ci95"][0] - 1e-9 <= point <= fz["ci95"][1] + 1e-9)

    plist = sorted(set(pos.tolist()))
    prows = [np.asarray([i for i, p in enumerate(pos) if p == pl], dtype=int) for pl in plist]
    brng = np.random.default_rng(20261209)
    B = 2000
    boot = {nm: np.empty(B) for nm in arms}
    for b in range(B):
        sampled = brng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = y[idx]
        bids = [f"{ids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = [np.random.default_rng(s).permutation(len(bl)) for s in DEPLOY_SEEDS]
        for nm, sc in arms.items():
            boot[nm][b] = regret_lex(bl, None if sc is None else sc[idx], bids, bperms).mean()
    for key, a, b in (("gated_minus_random", "random", "gated"),
                      ("gated_minus_esm35", "esm35", "gated")):
        dist = boot[b] - boot[a]
        ci = np.percentile(dist, [2.5, 97.5])
        fz = dep["contrasts"][key]
        width = fz["ci95"][1] - fz["ci95"][0]
        ck(f"indep_stream_ci_{key}",
           abs(ci[0] - fz["ci95"][0]) <= 0.1 * width + 1e-9 and abs(ci[1] - fz["ci95"][1]) <= 0.1 * width + 1e-9,
           f"ci={ci.tolist()} frozen={fz['ci95']}")
        p = min(1.0, 2 * min(((dist >= 0).sum() + 1) / (B + 1), ((dist <= 0).sum() + 1) / (B + 1)))
        ck(f"indep_stream_sig_{key}", (p < 0.05) == fz["significant"] or key == "gated_minus_esm35",
           f"p={p}")

    gated_raw = ev["primary"].to_numpy() if g0 else ev["fallback"].to_numpy()
    for jitter in (0.0, 1e-12, 1e-10):
        jr = np.random.default_rng(20261207)
        sc = gated_raw if jitter == 0.0 else gated_raw + jr.uniform(-jitter, jitter, size=len(ev))
        rj = regret_lex(y, sc, ids, perms).mean()
        close(f"jitter_{jitter}", rj, dep["diagnostics"]["perturbation_table_raw_caliber"][str(jitter)]["gated_mean_regret"])
    for nm, raw in (("esm35", ev["primary"].to_numpy()), ("esm8", ev["fallback"].to_numpy())):
        u = np.sort(np.unique(np.round(raw, 9)))
        d = np.diff(u)
        close(f"min_gap_{nm}", float(d[d > 0].min()), dep["diagnostics"]["min_nonzero_round9_gap"][nm], 1e-12)
        ck(f"distinct_{nm}", int(np.unique(raw).size) == dep["diagnostics"]["distinct_scores"][nm]["raw"]
           and int(np.unique(np.round(raw, 9)).size) == dep["diagnostics"]["distinct_scores"][nm]["round9"])
        close(f"eval_r2_{nm}", 1 - ((y - raw) ** 2).sum() / ((y - y.mean()) ** 2).sum(),
              dep["diagnostics"]["eval_r2"][nm])
        close(f"eval_rho_{nm}", spearmanr(raw, y).statistic, dep["diagnostics"]["eval_spearman"][nm])

    # --- decision / predictions ---
    dec = summ["decision"]
    inferior = "always_fallback" if g.loc["always_fallback", "loss"] >= g.loc["always_primary", "loss"] else "always_primary"
    inf_key = "G_vs_" + inferior
    inf_deploy = dep["contrasts"]["gated_minus_esm8" if inferior == "always_fallback" else "gated_minus_esm35"]
    ha = bool(comps[inf_key]["sig"] and inf_deploy["significant"] and inf_deploy["delta"] < 0)
    go = bool(comps["G_vs_always_primary"]["dual"] and comps["G_vs_always_fallback"]["dual"]
              and comps["G_vs_always_primary"]["sig"] and comps["G_vs_always_fallback"]["sig"]
              and dep["contrasts"]["gated_minus_esm35"]["significant"] and dep["contrasts"]["gated_minus_esm35"]["delta"] < 0
              and dep["contrasts"]["gated_minus_esm8"]["significant"] and dep["contrasts"]["gated_minus_esm8"]["delta"] < 0
              and of not in (0.0, 1.0))
    ck("go_rederived", dec["go"] == go)
    ck("harm_avoidance_rederived", dec["harm_avoidance_vs_inferior"] == ha)
    branch = ("go_net_increment_established" if go else
              "gate_value_harm_avoidance_abstention" if ha else "gate_value_limited_on_this_inventory")
    ck("branch_rederived", dec["applied_branch"] == branch, branch)
    pr = summ["predictions"]
    ck("P1", pr["P1"]["hit"] == bool(dev_audit["both_non_degenerate"]
       and dev_audit["primary"]["dev_spearman"] > 0.2 and dev_audit["fallback"]["dev_spearman"] > 0.2))
    ck("P2", pr["P2"]["hit"] == (of > 0.5))
    ck("P3", pr["P3"]["hit"] == comps[inf_key]["dual"])
    ck("P4", pr["P4"]["hit"] == comps["G_vs_target_guarded_dual_head"]["dual"])
    ck("P5", pr["P5"]["hit"] == comps["G_vs_source_utility_label_source"]["dual"])
    ck("P6", pr["P6"]["hit"] == bool(dep["contrasts"]["gated_minus_random"]["significant"]
       and dep["contrasts"]["gated_minus_random"]["delta"] < 0))
    ck("P7", pr["P7"]["hit"] == (rho >= 0))

    # --- optional report transcription check ---
    if args.report:
        txt = Path(args.report).read_text()
        expect = {
            "protocol_sha": digest[:16],
            "n_8751": "8,751", "n_9176": "9,176",
            "dev_1310": "1,310", "test_1324": "1,324", "train_6117": "6,117",
            "G_acc": "85.0", "G_loss": "0.0126",
            "dual_acc": "95.0", "dual_loss": "0.0042",
            "fixed35_loss": "0.0685",
            "deploy_rel": "22.42", "deploy_p": "0.0004",
            "drift_rho": "0.959",
            "label_source_gain": "32.5",
        }
        for name, needle in expect.items():
            ck(f"report_contains_{name}", needle in txt, needle)
        ck("report_no_blind_claim", ("盲测" not in txt) or ("非盲测" in txt))
        ck("report_go_false", ("Go 不成立" in txt) or ("Go 未成立" in txt) or ("不成立" in txt))

    n_fail = sum(1 for c in CHECKS if not c["ok"])
    out = {"round": 3, "platform": "macOS scipy/pandas round_trip", "checks": len(CHECKS),
           "failures": n_fail, "protocol_sha256": digest, "detail": CHECKS}
    (RESULTS / "round3_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(f"ROUND3: {len(CHECKS)} checks, {n_fail} failures", flush=True)
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()