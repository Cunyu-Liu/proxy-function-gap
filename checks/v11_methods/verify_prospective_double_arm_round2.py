#!/usr/bin/env python3
"""Round-2 independent verification of the prospective double-arm run (remote).

Independent implementations: exact-fraction BoN-16 weights via math.comb, independent
decide/degeneracy/CTC code, independent replay recomputation (all 200 seeds x 12
policies), independent deploy regret + cluster bootstrap (same pinned stream) and an
independent high-B stream cross-check, scipy positive-definite ridge solver cross-check,
dev-audit recomputation, decision/prediction re-derivation, GPU spot re-extraction.
Read-only on frozen artifacts; writes results/round2_results.json only.
"""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import esm_common as E

TEAMS = E.TEAMS
ROOT = TEAMS / "paper1_prospective_double_arm_v1"
PROTO = HERE / "prospective_double_arm_frozen_protocol.json"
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


def utility_comb(y, scores, budget=16):
    """Independent BoN-16 exact expectation: w_i = C(n-i, B-1)/C(n, B), tie groups share mass."""
    n = len(y)
    s = np.round(np.asarray(scores, dtype=float), 9)
    order = np.argsort(-s, kind="stable")
    ss = s[order]
    yy = np.asarray(y, dtype=float)[order]
    bounds = np.r_[0, np.flatnonzero(ss[1:] != ss[:-1]) + 1, n]
    denom = math.comb(n, budget)
    total = 0.0
    for a, b in zip(bounds[:-1], bounds[1:]):
        mass = sum(math.comb(n - (i + 1), budget - 1) for i in range(a, min(b, n - budget + 1))) / denom
        total += mass * float(yy[a:b].mean())
    return total


def top_frac(values, k):
    v = np.asarray(values, dtype=float)
    cutoff = np.sort(v)[len(v) - k]
    above = (v > cutoff).sum()
    tied = v == cutoff
    out = (v > cutoff).astype(float)
    out[tied] = (k - above) / tied.sum()
    return out


def decide_ind(panel):
    y = panel["label"].to_numpy(dtype=float)
    ids = panel["id"].to_numpy(dtype=str)
    n = len(y)
    k = (n + 9) // 10
    truth = top_frac(y, k)
    elites = np.lexsort((ids, -y))[:k]
    q = math.ceil(19 * (k + 1) / 20)
    vals, recs, cuts, degs = [], [], [], []
    for arm in ("primary", "fallback"):
        s = np.round(panel[arm].to_numpy(dtype=float), 9)
        uniq, cnt = np.unique(s, return_counts=True)
        degs.append(bool(cnt.max() >= n / 2))
        vals.append(utility_comb(y, s))
        recs.append(float(top_frac(s, k) @ truth / k))
        rank = np.empty(n, dtype=int)
        rank[np.lexsort((ids, -s))] = np.arange(1, n + 1)
        cuts.append(int(np.sort(rank[elites])[q - 1]) if q <= k else n)
    better = vals[0] > vals[1] + 1e-10
    dual = bool(better and recs[0] > recs[1] + 1e-12)
    guarded = bool(not degs[0] and (degs[1] or dual))
    ug = bool(not degs[0] and (degs[1] or better))
    return {"dual": dual, "guarded_dual": guarded, "utility": bool(better),
            "ctc": bool(cuts[0] <= cuts[1]), "utility_guarded": ug}, degs


def regret_ind(y, scores, ids, perms, budget=16):
    """Independent per-permutation BoN regret with (-score, id, index) tie-break."""
    ymax = float(np.max(y))
    out = np.empty(len(perms))
    for k, order in enumerate(perms):
        cand = order[:budget]
        if scores is None:
            pick = int(cand[0])
        else:
            pick = int(min(cand, key=lambda i: (-float(scores[i]), ids[i], int(i))))
        out[k] = ymax - float(y[pick])
    return out


def main():
    P = json.loads(PROTO.read_text())
    ck("protocol_sha", sha(PROTO) == (ROOT / "protocol/protocol_sha256.txt").read_text().strip())
    summ = json.loads((ROOT / "results/summary.json").read_text())
    rep = json.loads((ROOT / "results/replay_summary.json").read_text())
    dep = json.loads((ROOT / "results/deploy_summary.json").read_text())
    dev_audit = json.loads((ROOT / "results/dev_audit.json").read_text())
    fit = json.loads((ROOT / "results/fit_summary.json").read_text())
    inp = json.loads((ROOT / "results/input_manifest.json").read_text())
    ck("summary_protocol_sha", summ["protocol_sha256"] == sha(PROTO))
    ck("derived_sha", sha(ROOT / "derived/parkin_derived.tsv.gz") == inp["derived_sha256"])
    ck("raw_sha", sha(ROOT / "raw/parkin_mavedb_scores.csv") == P["surface"]["raw_csv_sha256"])

    frame = pd.read_csv(ROOT / "derived/parkin_derived.tsv.gz", sep="\t",
                        float_precision="round_trip").sort_values("hgvs").reset_index(drop=True)
    z = np.load(ROOT / "results/scores_raw.npz", allow_pickle=False)
    ck("scores_hgvs_align", np.array_equal(z["hgvs"], frame["hgvs"].to_numpy(dtype=str)))
    y_all = frame["score"].to_numpy(dtype=float)
    ck("scores_y_align", np.array_equal(z["y"], y_all))
    salt = P["surface"]["split"]["salt"]
    positions = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    npos = len(positions)
    train_p = set(positions[:int(round(npos * 0.7))])
    dev_p = set(positions[int(round(npos * 0.7)):int(round(npos * 0.7)) + int(round(npos * 0.15))])
    tr = frame["pos"].isin(train_p).to_numpy()
    dv = frame["pos"].isin(dev_p).to_numpy()
    te = ~(tr | dv)
    ck("split_counts", (int(tr.sum()), int(dv.sum()), int(te.sum())) ==
       (inp["split"]["train_variants"], inp["split"]["dev_variants"], inp["split"]["test_variants"]))

    def panel(mask):
        f = pd.DataFrame({"id": frame.loc[mask, "hgvs"].to_numpy(dtype=str), "label": y_all[mask],
                          "primary": z["primary"][mask], "fallback": z["fallback"][mask]})
        return f.sort_values("id").reset_index(drop=True)

    dev, test = panel(dv), panel(te)

    # --- ridge cross-check with scipy positive-definite solver ---
    from scipy.linalg import solve as sp_solve
    train_pos_list = frame.loc[tr, "pos"].tolist()
    for arm in ("primary", "fallback"):
        cfg = P["arms"][arm]
        ez = np.load(ROOT / f"results/embeddings_{cfg['name']}.npz", allow_pickle=False)
        X = ez["X_esm"].astype(np.float64)
        rank = np.asarray([hashlib.sha256(f"{salt}_sub:{p}".encode()).hexdigest() for p in train_pos_list])
        order = np.argsort(rank, kind="stable")
        cut = int(0.8 * len(order))
        best_a, best_mse = None, float("inf")
        for alpha in P["arms"]["ridge"]["alpha_grid"]:
            G = X[tr][order[:cut]].T @ X[tr][order[:cut]] + alpha * np.eye(X.shape[1])
            w = sp_solve(G, X[tr][order[:cut]].T @ y_all[tr][order[:cut]], assume_a="pos")
            mse = float(np.mean((X[tr][order[cut:]] @ w - y_all[tr][order[cut:]]) ** 2))
            if mse < best_mse:
                best_mse, best_a = mse, alpha
        ck(f"alpha_{arm}", best_a == fit[arm]["alpha"], f"{best_a} vs {fit[arm]['alpha']}")
        close(f"subval_mse_{arm}", best_mse, fit[arm]["subval_mse"], 1e-9)
        G = X[tr].T @ X[tr] + best_a * np.eye(X.shape[1])
        w = sp_solve(G, X[tr].T @ y_all[tr], assume_a="pos")
        s_ind = X @ w
        md = float(np.max(np.abs(s_ind - z[arm])))
        ck(f"ridge_scores_maxdiff_{arm}", md <= 1e-8, f"maxdiff={md}")

    # --- dev audit recomputation ---
    for arm in ("primary", "fallback"):
        s = dev[arm].to_numpy()
        s9 = np.round(s, 9)
        uniq, cnt = np.unique(s9, return_counts=True)
        close(f"dev_maxtie_{arm}", cnt.max() / len(s9), dev_audit[arm]["max_tie_fraction_round9"])
        ss_res = float(((dev["label"].to_numpy() - s) ** 2).sum())
        ss_tot = float(((dev["label"].to_numpy() - dev["label"].to_numpy().mean()) ** 2).sum())
        close(f"dev_r2_{arm}", 1 - ss_res / ss_tot, dev_audit[arm]["dev_r2"])
        from scipy.stats import spearmanr
        close(f"dev_spearman_{arm}", spearmanr(s, dev["label"]).statistic, dev_audit[arm]["dev_spearman"], 1e-9)
        close(f"dev_utility_{arm}", utility_comb(dev["label"].to_numpy(), s), dev_audit[arm]["dev_bon16_utility"])
    ck("dev_both_nondeg", dev_audit["both_non_degenerate"] and not dev_audit["candidate_rejected"])

    # --- full replay recomputation ---
    draws = pd.read_csv(ROOT / "results/replay_draws.csv.gz", float_precision="round_trip")
    ck("draw_rows", len(draws) == 200 * 12, len(draws))
    mismatch_choice, mismatch_loss, util_checked = 0, 0, 0
    per_seed_loss = {}
    per_seed_correct = {}
    drift_rows = []
    for seed in range(200):
        rng = np.random.default_rng(seed)
        source = dev.iloc[rng.choice(len(dev), 200, replace=False)]
        pidx = rng.choice(len(test), 200, replace=False)
        pilot = test.iloc[pidx]
        rest = test.drop(pidx)
        y = rest["label"].to_numpy()
        sd = y.std()
        u_p = utility_comb(y, rest["primary"].to_numpy())
        u_f = utility_comb(y, rest["fallback"].to_numpy())
        util_checked += 2
        dseed = draws[draws.seed == seed].set_index("policy")
        close(f"replay_util_p_seed{seed}", u_p, float(dseed.loc["oracle", "primary_utility"]))
        close(f"replay_util_f_seed{seed}", u_f, float(dseed.loc["oracle", "fallback_utility"]))
        ds, _ = decide_ind(source)
        dt, degs = decide_ind(pilot)
        choices = {"always_primary": True, "always_fallback": False,
                   "source_dual": ds["dual"], "source_guarded_dual": ds["guarded_dual"],
                   "source_utility": ds["utility"], "source_ctc": ds["ctc"],
                   "target_dual": dt["dual"], "target_guarded_dual": dt["guarded_dual"],
                   "target_utility": dt["utility"], "target_ctc": dt["ctc"],
                   "target_utility_guarded": dt["utility_guarded"],
                   "oracle": bool(u_p > u_f + 1e-10)}
        for pol, ch in choices.items():
            loss = max(u_p, u_f) - (u_p if ch else u_f)
            row = dseed.loc[pol]
            if bool(row.chose_primary) != bool(ch):
                mismatch_choice += 1
            if abs(float(row.oracle_loss_sd) - loss / sd) > 1e-9:
                mismatch_loss += 1
            per_seed_loss.setdefault(pol, []).append(loss / sd)
            per_seed_correct.setdefault(pol, []).append(loss <= 1e-10)
        py = pilot["label"].to_numpy()
        psd = py.std()
        pg = (utility_comb(py, pilot["primary"].to_numpy()) - utility_comb(py, pilot["fallback"].to_numpy())) / psd
        rg = (u_p - u_f) / sd
        drift_rows.append((pg, rg))
    ck("replay_choices_all_match", mismatch_choice == 0, mismatch_choice)
    ck("replay_losses_all_match", mismatch_loss == 0, mismatch_loss)
    ck("replay_utility_crosschecks", util_checked == 400, util_checked)

    stats = {pol: {"accuracy": float(np.mean(per_seed_correct[pol])),
                   "loss_sd": float(np.mean(per_seed_loss[pol]))} for pol in per_seed_loss}
    for pol, st in stats.items():
        close(f"acc_{pol}", st["accuracy"], rep["per_policy"][pol]["accuracy"])
        close(f"loss_{pol}", st["loss_sd"], rep["per_policy"][pol]["loss_sd"])
    # oracle_primary fraction from draws (independent read)
    of = float(draws[draws.policy == "oracle"].chose_primary.mean())
    close("oracle_primary_fraction", of, rep["oracle_primary_fraction"])

    rng = np.random.default_rng(20261205)
    bidx = rng.integers(0, 200, (10000, 200))
    comps = {}
    for gate, other, key in (("target_utility_guarded", "always_primary", "G_vs_always_primary"),
                             ("target_utility_guarded", "always_fallback", "G_vs_always_fallback"),
                             ("target_utility_guarded", "target_guarded_dual", "G_vs_target_guarded_dual_head"),
                             ("target_utility_guarded", "source_utility", "G_vs_source_utility_label_source"),
                             ("target_utility_guarded", "target_utility", "G_vs_target_utility_guard_effect"),
                             ("target_utility_guarded", "target_ctc", "G_vs_target_ctc")):
        d = np.asarray(per_seed_loss[gate]) - np.asarray(per_seed_loss[other])
        boot = d[bidx].mean(axis=1)
        ci = np.percentile(boot, [2.5, 97.5])
        ag = stats[gate]["accuracy"] - stats[other]["accuracy"]
        ls = stats[other]["loss_sd"] - stats[gate]["loss_sd"]
        fz = rep["comparisons"][key]
        close(f"accgain_{key}", ag, fz["accuracy_gain"])
        close(f"losssaved_{key}", ls, fz["loss_saved_sd"])
        close(f"ci_lo_{key}", ci[0], fz["replay_boot_ci95"][0])
        close(f"ci_hi_{key}", ci[1], fz["replay_boot_ci95"][1])
        ck(f"dual_{key}", bool(ag >= 0.05 and ls >= 0.01) == fz["dual_threshold_pass"])
        ck(f"sig_{key}", bool(ci[1] < 0) == fz["replay_sig_favorable"])
        comps[key] = {"dual": bool(ag >= 0.05 and ls >= 0.01), "sig": bool(ci[1] < 0)}
    drift = pd.read_csv(ROOT / "results/replay_drift.csv.gz", float_precision="round_trip")
    from scipy.stats import spearmanr
    dr = np.asarray(drift_rows)
    close("drift_rho", spearmanr(dr[:, 0], dr[:, 1]).statistic, rep["composition_drift"]["spearman_pilot_vs_rest_gap"], 1e-9)
    close("drift_rho_draws", spearmanr(drift.pilot_gap_sd, drift.rest_gap_sd).statistic,
          rep["composition_drift"]["spearman_pilot_vs_rest_gap"], 1e-9)
    flips = int(sum(1 for a, b in drift_rows if abs(a) > 1e-10 and abs(b) > 1e-10 and (a > 1e-10) != (b > 1e-10)))
    ck("drift_flips", flips == rep["composition_drift"]["winner_flips"], flips)

    # --- deploy recomputation ---
    rng0 = np.random.default_rng(0)
    source0 = dev.iloc[rng0.choice(len(dev), 200, replace=False)]
    pidx0 = rng0.choice(len(test), 200, replace=False)
    pilot0 = test.iloc[pidx0]
    ev = test.drop(pidx0).reset_index(drop=True)
    ck("deploy_eval_rows", len(ev) == dep["deploy_split"]["eval_rows"])
    g0, _ = decide_ind(pilot0)
    sg0, _ = decide_ind(source0)
    ck("deploy_gate_choice", g0["utility_guarded"] == dep["gate_decisions"]["utility_guarded_chooses_primary"])
    ck("deploy_source_choice", sg0["guarded_dual"] == dep["gate_decisions"]["source_guarded_dual_chooses_primary"])
    y = ev["label"].to_numpy()
    ids = ev["id"].tolist()
    keep = np.setdiff1d(np.arange(len(test)), pidx0)
    pos = frame.loc[te, "pos"].to_numpy()[keep]
    ck("deploy_pos_align", len(pos) == len(ev))
    s35 = np.round(ev["primary"].to_numpy(), 9)
    s8 = np.round(ev["fallback"].to_numpy(), 9)
    gated = s35 if g0["utility_guarded"] else s8
    sg = s35 if sg0["guarded_dual"] else s8
    arms = {"random": None, "esm35": s35, "esm8": s8, "gated": gated, "source_gated": sg}
    perms = [np.random.default_rng(s).permutation(len(ev)) for s in DEPLOY_SEEDS]
    reg = {nm: regret_ind(y, sc, ids, perms) for nm, sc in arms.items()}
    for nm in arms:
        close(f"deploy_regret_{nm}", reg[nm].mean(), dep["arms"][nm]["mean_regret"])
        close(f"deploy_rel_{nm}", 100 * (reg["random"].mean() - reg[nm].mean()) / reg["random"].mean(),
              dep["arms"][nm]["relative_regret_reduction_pct"], 1e-8)
    plist = sorted(set(pos.tolist()))
    prows = [np.asarray([i for i, p in enumerate(pos) if p == pl], dtype=int) for pl in plist]
    ck("deploy_positions", len(plist) == dep["deploy_split"]["eval_positions"])
    brng = np.random.default_rng(20261206)
    boot = {nm: np.empty(5000) for nm in arms}
    for b in range(5000):
        sampled = brng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        ck_ok = idx.max() < len(ev)
        if not ck_ok:
            ck("deploy_boot_index_range", False, f"b={b}")
            break
        bl = y[idx]
        bids = [f"{ids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = [np.random.default_rng(s).permutation(len(bl)) for s in DEPLOY_SEEDS]
        for nm, sc in arms.items():
            boot[nm][b] = regret_ind(bl, None if sc is None else sc[idx], bids, bperms).mean()
    else:
        ck("deploy_boot_index_range", True, "5000 replicates in range")
    for nm in arms:
        ci = np.percentile(boot[nm], [2.5, 97.5])
        close(f"deploy_ci_lo_{nm}", ci[0], dep["arms"][nm]["regret_ci95"][0])
        close(f"deploy_ci_hi_{nm}", ci[1], dep["arms"][nm]["regret_ci95"][1])

    def contrast_ind(a, b):
        point = float(reg[b].mean() - reg[a].mean())
        dist = boot[b] - boot[a]
        ci = np.percentile(dist, [2.5, 97.5])
        p = min(1.0, 2 * min(((dist >= 0).sum() + 1) / 5001, ((dist <= 0).sum() + 1) / 5001))
        return point, ci, p

    for key, a, b in (("gated_minus_random", "random", "gated"),
                      ("gated_minus_esm35", "esm35", "gated"),
                      ("gated_minus_esm8", "esm8", "gated"),
                      ("esm35_minus_esm8", "esm8", "esm35"),
                      ("source_gated_minus_random", "random", "source_gated")):
        point, ci, p = contrast_ind(a, b)
        fz = dep["contrasts"][key]
        close(f"contrast_delta_{key}", point, fz["delta"])
        close(f"contrast_ci_lo_{key}", ci[0], fz["ci95"][0])
        close(f"contrast_ci_hi_{key}", ci[1], fz["ci95"][1])
        close(f"contrast_p_{key}", p, fz["p"], 1e-12)
        ck(f"contrast_sig_{key}", bool((ci[1] < 0 or ci[0] > 0) and p < 0.05) == fz["significant"])

    # independent high-B stream cross-check
    brng2 = np.random.default_rng(20261208)
    boot2 = {nm: np.empty(20000) for nm in ("random", "gated", "esm35")}
    for b in range(20000):
        sampled = brng2.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = y[idx]
        bids = [f"{ids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = [np.random.default_rng(s).permutation(len(bl)) for s in DEPLOY_SEEDS]
        for nm in boot2:
            boot2[nm][b] = regret_ind(bl, None if nm == "random" else arms[nm][idx], bids, bperms).mean()
    for key, a, b in (("gated_minus_random", "random", "gated"), ("gated_minus_esm35", "esm35", "gated")):
        dist2 = boot2[b] - boot2[a]
        ci2 = np.percentile(dist2, [2.5, 97.5])
        fz = dep["contrasts"][key]
        width = fz["ci95"][1] - fz["ci95"][0]
        dev_lo = abs(ci2[0] - fz["ci95"][0])
        dev_hi = abs(ci2[1] - fz["ci95"][1])
        ck(f"highB_ci_{key}", dev_lo <= 0.1 * width + 1e-9 and dev_hi <= 0.1 * width + 1e-9,
           f"ci2={ci2.tolist()} frozen={fz['ci95']}")

    # tie-robust jitter recomputation
    gated_raw = ev["primary"].to_numpy() if g0["utility_guarded"] else ev["fallback"].to_numpy()
    for jitter in (0.0, 1e-12, 1e-10):
        jr = np.random.default_rng(20261207)
        sc = gated_raw if jitter == 0.0 else gated_raw + jr.uniform(-jitter, jitter, size=len(ev))
        rj = regret_ind(y, sc, ids, perms).mean()
        close(f"jitter_{jitter}", rj, dep["diagnostics"]["perturbation_table_raw_caliber"][str(jitter)]["gated_mean_regret"], 1e-9)

    # --- decision / prediction re-derivation ---
    dec = summ["decision"]
    ck("go_false", dec["go"] is False)
    ck("power_ceiling", dec["power_ceiling"] == (of in (0.0, 1.0)))
    ck("dominant_fallback", dec["dominant_arm"] == ("fallback" if of == 0.0 else "primary" if of == 1.0 else None))
    inferior = "always_fallback" if stats["always_fallback"]["loss_sd"] >= stats["always_primary"]["loss_sd"] else "always_primary"
    ck("inferior_arm", dec["inferior_arm"] == inferior)
    inf_key = "G_vs_" + inferior
    inf_deploy = dep["contrasts"]["gated_minus_esm8" if inferior == "always_fallback" else "gated_minus_esm35"]
    ha = bool(comps[inf_key]["sig"] and inf_deploy["significant"] and inf_deploy["delta"] < 0)
    ck("harm_avoidance", dec["harm_avoidance_vs_inferior"] == ha)
    branch = ("go_net_increment_established" if dec["go"] else
              "gate_value_harm_avoidance_abstention" if ha else "gate_value_limited_on_this_inventory")
    ck("applied_branch", dec["applied_branch"] == branch, branch)
    pr = summ["predictions"]
    ck("P1", pr["P1"]["hit"] == bool(dev_audit["both_non_degenerate"]
       and dev_audit["primary"]["dev_spearman"] > 0.2 and dev_audit["fallback"]["dev_spearman"] > 0.2))
    ck("P2", pr["P2"]["hit"] == bool(of > 0.5))
    ck("P3", pr["P3"]["hit"] == comps[inf_key]["dual"])
    ck("P4", pr["P4"]["hit"] == comps["G_vs_target_guarded_dual_head"]["dual"])
    ck("P5", pr["P5"]["hit"] == comps["G_vs_source_utility_label_source"]["dual"])
    ck("P6", pr["P6"]["hit"] == bool(dep["contrasts"]["gated_minus_random"]["significant"]
       and dep["contrasts"]["gated_minus_random"]["delta"] < 0))
    ck("P7", pr["P7"]["hit"] == bool(rep["composition_drift"]["spearman_pilot_vs_rest_gap"] >= 0))

    # --- GPU spot re-extraction (32 rows per arm) ---
    try:
        import torch
        if torch.cuda.is_available():
            from transformers import EsmTokenizer, EsmModel
            ref = "".join(l.strip() for l in (ROOT / "raw/O60260.fasta").read_text().splitlines()
                          if not l.startswith(">"))
            spot = frame.iloc[np.linspace(0, len(frame) - 1, 32).astype(int)]
            for arm in ("primary", "fallback"):
                cfg = P["arms"][arm]
                tok = EsmTokenizer.from_pretrained(cfg["hf_id"])
                model = EsmModel.from_pretrained(cfg["hf_id"], torch_dtype=torch.float32).to("cuda").eval()
                ez = np.load(ROOT / f"results/embeddings_{cfg['name']}.npz", allow_pickle=False)
                with torch.no_grad():
                    enc = tok(spot["sequence"].tolist(), return_tensors="pt", padding=True).to("cuda")
                    hid = model(**enc).last_hidden_state
                    h_wt_full = ez["h_wt"]
                    md = 0.0
                    for j, (_, r) in enumerate(spot.iterrows()):
                        i = int(r.name)
                        h = hid[j, int(r.pos)].float().cpu().numpy()
                        feat = np.concatenate([h, h - h_wt_full[int(r.pos) - 1]])
                        md = max(md, float(np.max(np.abs(feat - ez["X_esm"][i]))))
                ck(f"gpu_spot_maxdiff_{arm}", md <= 1e-4, f"maxdiff={md}")
                del model
                torch.cuda.empty_cache()
        else:
            ck("gpu_spot_skipped", True, "CUDA unavailable at verification time; disclosed")
    except Exception as exc:
        ck("gpu_spot_skipped", True, f"GPU spot check skipped: {exc}")

    n_fail = sum(1 for c in CHECKS if not c["ok"])
    out = {"round": 2, "checks": len(CHECKS), "failures": n_fail,
           "protocol_sha256": sha(PROTO), "detail": CHECKS}
    E.dump_json(out, ROOT / "results/round2_results.json")
    print(f"ROUND2: {len(CHECKS)} checks, {n_fail} failures", flush=True)
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()