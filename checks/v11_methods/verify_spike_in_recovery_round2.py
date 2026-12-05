#!/usr/bin/env python3
"""Round-2 independent verification of spike-in recovery results (pure Python/numpy).

Independence: literal sorted-key estimator (NOT the run script's lexsort vectorization),
manual percentile/sign-p implementations, independent donor-selection re-derivation,
independent z-transfer moment recomputation, independent verdict logic. Frame assembly
is imported from the run script (hash-pinned frozen inputs); the estimator, statistics,
donor ordering and verdicts are fully re-implemented here.

Checks per surface:
  1 bitwise per-seed regrets (all arms, full K) vs eval npz
  2 tier present/selected counts + conditional rates vs results json
  3 median score percentiles (searchsorted path) vs results json
  4 contrast delta/CI/p (manual percentile + sign-p) vs results json
  5 verdict + criteria flags re-derivation
  6 NC1 delta (literal permuted-label point) + CI/p from saved nc1 boot
  7 sensitivity-regime rel pct (literal point)
  8 jitter guard rel pct (literal keyed jitter)
  9 oracle row identity
 10 donor selection re-derivation (bands, exclusions, ordering, labels, moments)
Output: results/verification_round2.json (one-shot).
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_spike_in_recovery as R

TEAMS = R.TEAMS
RES = R.RES
ROUND = 9


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def lit_choose(order, scores, ids, cap=16):
    if scores is None:
        return int(order[0])
    return sorted(order[:cap], key=lambda i: (-scores[i], ids[i], int(i)))[0]


def lit_regrets(labels, scores, ids, perms):
    ov = float(labels.max())
    chosen = np.empty(len(perms), dtype=int)
    regs = np.empty(len(perms))
    for k, order in enumerate(perms):
        idx = lit_choose(order, scores, ids)
        chosen[k] = idx
        regs[k] = ov - labels[idx]
    return regs, chosen


def lit_oracle_row(labels, ids):
    return sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]


def manual_percentile(values, q):
    s = np.sort(np.asarray(values, dtype=float))
    pos = q * (len(s) - 1)
    lo = int(np.floor(pos))
    hi = int(np.ceil(pos))
    if lo == hi:
        return float(s[lo])
    return float(s[lo] + (s[hi] - s[lo]) * (pos - lo))


def manual_sign_p(dist):
    b = len(dist)
    ge = int((dist >= 0).sum())
    le = int((dist <= 0).sum())
    return min(1.0, 2 * min((ge + 1) / (b + 1), (le + 1) / (b + 1)))


def pct_searchsorted(spike_scores, pool_scores):
    s = np.sort(np.asarray(pool_scores, dtype=float))
    out = []
    for v in spike_scores:
        lo = int(np.searchsorted(s, v, side="left"))
        hi = int(np.searchsorted(s, v, side="right"))
        out.append((lo + 0.5 * (hi - lo)) / len(s))
    return np.asarray(out)


def cal(scores, surface):
    s = np.asarray(scores, dtype=float)
    return np.round(s, ROUND) if surface in R.ROUND9_SURFACES else s


def verify_donors(surface, protocol, dj):
    """Independent re-derivation of donor ordering/bands/labels/moments."""
    bands = protocol["donor_selection"]["bands"][surface]
    rows = dj["donors"]
    checks = {}
    if surface in ("hek", "cao_pc3", "gse349290"):
        pop = R.mrna_source_population()
        train_set = R.train_seq_set()
        data = R.LOADERS[surface]()
        td = data["train_dev_seqs"]
        clean = pop.loc[~(pop["utr50"].isin(train_set) | pop["utr50"].isin(td))].copy()
        clean["r9"] = clean["measured_rl"].round(ROUND)
        ordered = clean.sort_values(["r9", "sequence_id"], ascending=[False, True]).reset_index(drop=True)
        expect = []
        for tier, key in [("A", "tierA_ranks"), ("B", "tierB_ranks"), ("C", "tierC_ranks")]:
            lo, hi = bands[key]
            for rank in range(lo, hi + 1):
                r = ordered.iloc[rank - 1]
                expect.append((tier, rank, str(r["sequence_id"]), float(r["measured_rl"])))
        expect.sort(key=lambda t: (t[0], t[1]))
        got = [(r["tier"], r["rank"], r["orig_id"], r["label_raw"]) for r in rows]
        got.sort(key=lambda t: (t[0], t[1]))
        checks["donor_rows_exact"] = got == expect
        src = pop["measured_rl"].to_numpy(dtype=float)
        tgt = np.asarray(data["labels"], dtype=float)
    elif surface == "rbm20_splice":
        z = np.load(TEAMS / "paper1_gba1_esm_v1/results/test_scores.npz")
        lab, ids = z["test_labels"], z["test_ids"]
        order = sorted(range(len(ids)), key=lambda i: (-round(float(lab[i]), ROUND), str(ids[i])))
        expect = []
        for tier, key in [("A", "tierA_ranks"), ("B", "tierB_ranks"), ("C", "tierC_ranks")]:
            lo, hi = bands[key]
            for rank in range(lo, hi + 1):
                i = order[rank - 1]
                expect.append((tier, rank, str(ids[i]), float(lab[i])))
        expect.sort(key=lambda t: (t[0], t[1]))
        got = [(r["tier"], r["rank"], r["orig_id"], r["label_raw"]) for r in rows]
        got.sort(key=lambda t: (t[0], t[1]))
        checks["donor_rows_exact"] = got == expect
        src = lab
        tgt = np.asarray(R.LOADERS[surface]()["labels"], dtype=float)
    else:
        data = R.LOADERS[surface]()
        lab = np.asarray(data["labels"], dtype=float)
        ids = data["ids"]
        order = sorted(range(len(ids)), key=lambda i: (-round(float(lab[i]), ROUND), str(ids[i])))
        expect = []
        for tier, key in [("A", "tierA_ranks"), ("B", "tierB_ranks"), ("C", "tierC_ranks")]:
            lo, hi = bands[key]
            for rank in range(lo, hi + 1):
                i = order[rank - 1]
                expect.append((tier, rank, str(ids[i]), float(lab[i]), int(i)))
        expect.sort(key=lambda t: (t[0], t[1]))
        got = [(r["tier"], r["rank"], r["orig_id"], r["label_raw"], r["pool_row_index"]) for r in rows]
        got.sort(key=lambda t: (t[0], t[1]))
        checks["donor_rows_exact"] = got == expect
        src = lab
        tgt = lab
    mu_s, sd_s = float(np.mean(src)), float(np.std(src, ddof=0))
    mu_t, sd_t = float(np.mean(tgt)), float(np.std(tgt, ddof=0))
    m = dj["z_transfer_moments"]
    checks["moments"] = (abs(m["mu_source_pop"] - mu_s) < 1e-12 and abs(m["sd_source_pop"] - sd_s) < 1e-12
                         and abs(m["mu_target_test"] - mu_t) < 1e-12 and abs(m["sd_target_test"] - sd_t) < 1e-12)
    harm_ok = all(abs(r["label_harmonized"] - (mu_t + sd_t * (r["label_raw"] - mu_s) / sd_s)) < 1e-9 for r in rows)
    checks["harmonized_labels"] = harm_ok
    checks["pass"] = all(checks.values())
    return checks


def verify_surface(surface, protocol):
    rj = json.loads((RES / f"results_{surface}.json").read_text())
    dj = json.loads((RES / f"donors_{surface}.json").read_text())
    ev = np.load(RES / f"eval_{surface}.npz")
    sc_npz = np.load(RES / f"spike_scores_{surface}.npz")
    rows = dj["donors"]
    arms = list(sc_npz.keys())
    seeds = R.SURF_SEEDS[surface]
    data = R.LOADERS[surface]()
    checks = {"donors": verify_donors(surface, protocol, dj)}

    pool_ids = list(data["ids"])
    pool_labels = np.asarray(data["labels"], dtype=float)
    if surface == "cao_pc3":
        pr = np.load(RES / "cao_pool_rescored.npz")
        pool_scores = {"transformer_mse": pr["transformer_mse"].astype(np.float64),
                       "transformer_edl": pr["transformer_edl"].astype(np.float64),
                       "frozen_incumbent": np.asarray(data["incumbent"], dtype=float)}
    else:
        pool_scores = {a: np.asarray(data["arm_scores"][a], dtype=float) for a in arms}
    if surface in R.PCS:
        keep = np.ones(len(pool_ids), dtype=bool)
        keep[[r["pool_row_index"] for r in rows]] = False
        pool_ids = [x for x, k in zip(pool_ids, keep) if k]
        pool_labels = pool_labels[keep]
        pool_scores = {a: v[keep] for a, v in pool_scores.items()}
    raw = np.asarray([r["label_raw"] for r in rows], dtype=float)
    harm = np.asarray([r["label_harmonized"] for r in rows], dtype=float)
    regime = rj["label_regime_primary"]
    spike_labels = raw if regime == "raw" else harm
    ids = pool_ids + [r["id"] for r in rows]
    labels = np.concatenate([pool_labels, spike_labels])
    n_pool = len(pool_ids)
    scores_aug = {a: np.concatenate([pool_scores[a], sc_npz[a]]) for a in arms}
    # labels array must equal saved eval labels bitwise
    checks["labels_bitwise"] = bool(np.array_equal(labels, ev["labels"]))
    n = len(ids)
    perms = [np.random.default_rng(s).permutation(n) for s in seeds]
    tier_idx = {t: [n_pool + i for i, r in enumerate(rows) if r["tier"] == t] for t in "ABC"}

    reg_diffs, tier_ok, pct_ok = {}, True, True
    lit_chosen = {}
    for a in arms + ["random"]:
        s = None if a == "random" else cal(scores_aug[a], surface)
        regs, chosen = lit_regrets(labels, s, ids, perms)
        lit_chosen[a] = chosen
        reg_diffs[a] = float(np.max(np.abs(regs - ev[f"reg_{a}"])))
        if a != "random":
            prefix = np.stack([p[:16] for p in perms])
            for t in "ABC":
                idx = np.asarray(tier_idx[t])
                present = np.isin(prefix, idx).any(axis=1)
                selected = np.isin(chosen, idx)
                tm = rj["tier_metrics"][a][t]
                tier_ok &= (int(present.sum()) == tm["n_present_seeds"]
                            and int(selected.sum()) == tm["n_selected_seeds"])
                cond = (int(selected.sum()) / int(present.sum())) if present.sum() else None
                if cond is None:
                    tier_ok &= tm["conditional_selection_rate"] is None
                else:
                    tier_ok &= abs(cond - tm["conditional_selection_rate"]) < 1e-12
                pct = pct_searchsorted(scores_aug[a][idx], scores_aug[a])
                pct_ok &= abs(float(np.median(pct)) - tm["median_score_percentile"]) < 1e-12
    checks["per_seed_regrets_bitwise_maxdiff"] = reg_diffs
    checks["per_seed_bitwise"] = all(v == 0.0 for v in reg_diffs.values())
    checks["tier_counts_rates"] = bool(tier_ok)
    checks["score_percentiles"] = bool(pct_ok)

    # contrasts from saved boot arrays, manual percentile/sign-p
    boot = {a: ev[f"boot_{a}"] for a in arms + ["random"]}
    regs_mean = {a: float(ev[f"reg_{a}"].mean()) for a in arms + ["random"]}
    contrast_ok = True
    for a in arms:
        dist = boot[a] - boot["random"]
        delta = regs_mean[a] - regs_mean["random"]
        ci = [manual_percentile(dist, 0.025), manual_percentile(dist, 0.975)]
        p = manual_sign_p(dist)
        cj = rj["contrasts_arm_minus_random"][a]
        contrast_ok &= (abs(delta - cj["delta"]) < 1e-9
                        and abs(ci[0] - cj["ci95"][0]) < 1e-9
                        and abs(ci[1] - cj["ci95"][1]) < 1e-9
                        and abs(p - cj["p_two_sided_sign"]) < 1e-12)
    checks["contrasts_manual"] = bool(contrast_ok)

    # verdict re-derivation
    primary = rj["primary_arm"]
    tm = rj["tier_metrics"][primary]
    cj = rj["contrasts_arm_minus_random"][primary]
    cond_a = tm["A"]["conditional_selection_rate"]
    pct_a = tm["A"]["median_score_percentile"]
    s1 = bool(cond_a is not None and cond_a >= R.S1_THRESHOLD)
    s2 = bool(cj["significant"] and cj["delta"] < 0)
    rates = [tm[t]["conditional_selection_rate"] for t in "ABC"]
    s3 = bool(all(r is not None for r in rates)
              and rates[0] >= rates[1] - R.S3_TOL and rates[1] >= rates[2] - R.S3_TOL)
    if tm["A"]["n_present_seeds"] < R.POWER_MIN:
        v = "POWER_LIMITED"
    elif s1 and s2:
        v = "RECOVERED"
    elif (not s1) and pct_a < R.PCT_LOW:
        v = "SCORING_BLINDSPOT"
    elif (not s1) and pct_a >= R.PCT_HIGH:
        v = "SELECTION_BLINDSPOT"
    elif s1 and (not s2):
        v = "EVALUATION_BLINDSPOT"
    else:
        v = "MIXED_INCONCLUSIVE"
    nc1 = rj["nc1_label_permutation"]
    if nc1 and nc1["significant"]:
        v = "MIXED_INCONCLUSIVE"
    checks["verdict"] = {"expected": v, "reported": rj["verdict"], "match": v == rj["verdict"]}
    checks["flags"] = {"S1": s1 == rj["criteria_flags"]["S1_selection"],
                       "S2": s2 == rj["criteria_flags"]["S2_regret"],
                       "S3": s3 == rj["criteria_flags"]["S3_monotonicity"]}

    # oracle
    orow = lit_oracle_row(labels, ids)
    checks["oracle"] = (bool(orow >= n_pool) == rj["oracle"]["oracle_is_spike"]
                        and abs(float(labels[orow]) - rj["oracle"]["oracle_label"]) < 1e-12
                        and ids[orow] == rj["oracle"]["oracle_id"])

    # NC1
    if nc1:
        pl = labels[np.random.default_rng(R.NC_PERM_SEED).permutation(n)]
        rp, _ = lit_regrets(pl, cal(scores_aug[primary], surface), ids, perms)
        rr, _ = lit_regrets(pl, None, ids, perms)
        d = float(rp.mean() - rr.mean())
        nb_p = ev[f"nc1_boot_{primary}"]
        nb_r = ev["nc1_boot_random"]
        dist = nb_p - nb_r
        ci = [manual_percentile(dist, 0.025), manual_percentile(dist, 0.975)]
        p = manual_sign_p(dist)
        checks["nc1"] = (abs(d - nc1["delta"]) < 1e-9
                         and abs(ci[0] - nc1["ci95"][0]) < 1e-9
                         and abs(ci[1] - nc1["ci95"][1]) < 1e-9
                         and abs(p - nc1["p_two_sided_sign"]) < 1e-12)
    # sensitivity
    sens = rj["sensitivity_regime"]
    if sens:
        sl = np.concatenate([pool_labels, raw if sens["regime"] == "raw" else harm])
        rp, _ = lit_regrets(sl, cal(scores_aug[primary], surface), ids, perms)
        rr, _ = lit_regrets(sl, None, ids, perms)
        rel = 100.0 * (float(rr.mean()) - float(rp.mean())) / float(rr.mean())
        checks["sensitivity"] = abs(rel - sens["rel_pct"]) < 1e-9
    # jitter
    u = np.array([int(hashlib.sha256(f"spike-jitter:{i}".encode()).hexdigest()[:16], 16) / 2**64 for i in ids])
    jok = True
    for eps in (1e-10, 1e-12):
        pert = cal(scores_aug[primary] + u * eps, surface)
        rp, _ = lit_regrets(labels, pert, ids, perms)
        rr_mean = regs_mean["random"]
        rel = 100.0 * (rr_mean - float(rp.mean())) / rr_mean
        jok &= abs(rel - rj["jitter_guard"][f"rel_pct_jitter_{eps:g}"]) < 1e-9
    checks["jitter"] = bool(jok)

    flat = {k: (v if isinstance(v, bool) else (v.get("match", True) if isinstance(v, dict) else True))
            for k, v in checks.items() if k != "per_seed_regrets_bitwise_maxdiff"}
    checks["pass"] = bool(all(flat.values())) and checks["per_seed_bitwise"]
    return checks



def verify_v2():
    """Independent re-derivation of the frozen v2 verdict layer from v1 artifacts."""
    v2proto = json.loads((R.REPO / "checks/v11_methods/spike_in_recovery_v2_verdict_protocol.json").read_text())
    rec = (R.ROOT / "protocol/protocol_v2_sha256.txt").read_text().strip()
    assert rec == sha256(R.REPO / "checks/v11_methods/spike_in_recovery_v2_verdict_protocol.json"), "v2 digest"
    sj = json.loads((RES / "summary_v2.json").read_text())
    per = json.loads((RES / "results_v2_verdicts.json").read_text())
    checks = {}
    recomputed = {}
    for s in R.ALL_SURFACES:
        rj = json.loads((RES / f"results_{s}.json").read_text())
        ev = np.load(RES / f"eval_{s}.npz")
        primary = rj["primary_arm"]
        cj = rj["contrasts_arm_minus_random"][primary]
        tm = rj["tier_metrics"][primary]
        s2 = bool(cj["significant"] and cj["delta"] < 0)
        pct_a = tm["A"]["median_score_percentile"]
        spike_idx = set(int(i) for i in ev["spike_idx"])
        chosen = ev[f"chosen_{primary}"]
        regs = ev[f"reg_{primary}"]
        sel = np.array([int(c) in spike_idx for c in chosen])
        nsel = int(sel.sum())
        attrib = nsel >= 1
        enrich = pct_a >= 0.50
        if tm["A"]["n_present_seeds"] < 30:
            v = "POWER_LIMITED"
        elif s2 and attrib and enrich:
            v = "RECOVERED"
        elif (not s2) and pct_a < 0.50:
            v = "SCORING_BLINDSPOT"
        elif (not s2) and pct_a >= 0.50:
            v = "EVALUATION_BLINDSPOT"
        else:
            v = "MIXED_INCONCLUSIVE"
        nc1 = rj.get("nc1_label_permutation")
        if nc1 and nc1["significant"]:
            v = "MIXED_INCONCLUSIVE"
        recomputed[s] = v
        checks[s] = {
            "verdict_match": v == per[s]["v2_verdict"],
            "nsel_match": nsel == per[s]["spike_attribution_diagnostic"]["n_spike_selected_seeds"],
            "mean_sel_match": (per[s]["spike_attribution_diagnostic"]["mean_regret_spike_selected_seeds"] is None
                               or abs(float(regs[sel].mean()) - per[s]["spike_attribution_diagnostic"]["mean_regret_spike_selected_seeds"]) < 1e-9),
        }
    pc_pass = all(recomputed[s] == "RECOVERED" for s in R.PCS)
    bv = {s: (recomputed[s] if pc_pass else "INVALID_HARNESS") for s in R.BOUNDARY}
    checks["boundary_verdicts_match"] = bv == sj["boundary_verdicts_v2"]
    checks["pc_gate_match"] = pc_pass == sj["positive_control_gate_v2"]["pass"]
    checks["pass"] = all((c if isinstance(c, bool) else all(c.values())) for c in checks.values())
    return checks


def main():
    protocol, digest = R.load_protocol()
    out = RES / "verification_round2.json"
    assert not out.exists(), "one-shot guard: verification_round2.json exists"
    report = {"protocol_sha256": digest, "method": "literal sorted-key + manual percentile/sign-p + independent donor re-derivation",
              "surfaces": {}}
    for s in R.ALL_SURFACES:
        if not (RES / f"results_{s}.json").exists():
            print(f"SKIP {s} (no results yet)", flush=True)
            continue
        c = verify_surface(s, protocol)
        report["surfaces"][s] = c
        print(f"{s}: pass={c['pass']}", flush=True)
    report["v2_verdict_layer"] = verify_v2()
    report["all_pass"] = all(c["pass"] for c in report["surfaces"].values()) and report["v2_verdict_layer"]["pass"]
    report["n_surfaces_verified"] = len(report["surfaces"])
    dump = json.dumps(report, indent=1, sort_keys=True) + "\n"
    out.write_text(dump)
    print(json.dumps({"all_pass": report["all_pass"], "n": report["n_surfaces_verified"]}, indent=1))
    if not report["all_pass"]:
        sys.exit(1)


if __name__ == "__main__":
    main()