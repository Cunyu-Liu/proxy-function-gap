#!/usr/bin/env python3
"""Round-3 independent local verifier (macOS) for the GSE304851 missense-only frozen surface.

Recomputes from downloaded artifacts only: per-replicate bootstrap arrays, per-seed
regrets, test/dev frames (float_precision='round_trip'), embeddings npz (coverage),
protocol + manifests. Independent API paths: np.quantile(method='linear'),
scipy.stats.spearmanr, lexsort selection re-coded from frames. No ridge refit
(heavy linear algebra stays remote; round 2 verified weights independently).
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
DATA = HERE / "round3_data"
SEEDS = list(range(20261130, 20261330))
TCS = ["baseline_tie_robust", "perturb_1e-10", "idhash"]
ARMS = ["onehot", "kmer", "esm"]
FAILURES = []
NCHECK = 0


def check(name, ok, detail=""):
    global NCHECK
    NCHECK += 1
    print(f"{'PASS' if ok else 'FAIL'} {name} {detail}", flush=True)
    if not ok:
        FAILURES.append(name)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jitter(ids):
    return np.array([1e-10 * ((int(hashlib.sha256(("gckmissense-perturb:" + str(i)).encode()).hexdigest()[:16], 16)
                               / 2 ** 64) - 0.5) for i in ids], dtype=np.float64)


def idhash(ids):
    return np.asarray([hashlib.sha256(("gckmissense-idhash:" + str(i)).encode()).hexdigest() for i in ids])


def per_seed(y, s, ids, perms, tc, jt=None):
    oi = np.lexsort((np.arange(len(y)), ids, -y))[0]
    ov = y[oi]
    if s is not None and tc == "perturb_1e-10":
        s = s + jt
    hh = idhash(ids) if (s is not None and tc == "idhash") else None
    out = np.empty(len(perms))
    for k, perm in enumerate(perms):
        head = perm[:16]
        if s is None:
            sel = int(head[0])
        elif tc == "idhash":
            sel = int(head[np.lexsort((head, hh[head], -s[head]))[0]])
        else:
            sel = int(head[np.lexsort((head, ids[head], -s[head]))[0]])
        out[k] = ov - y[sel]
    return out


def sign_p(dist):
    n = len(dist)
    return float(min(1.0, 2 * min((int((dist >= 0).sum()) + 1) / (n + 1), (int((dist <= 0).sum()) + 1) / (n + 1))))


def main():
    protocol = json.loads((DATA / "gse304851_missense_frozen_protocol.json").read_text())
    summary = json.loads((DATA / "summary.json").read_text())
    frozen = (DATA / "protocol_sha256.txt").read_text().strip()
    check("protocol_hash", sha(DATA / "gse304851_missense_frozen_protocol.json") == frozen
          and summary["protocol_sha256"] == frozen)
    man = json.loads((DATA / "input_manifest.json").read_text())
    man_after = json.loads((DATA / "input_manifest_after.json").read_text())
    check("input_manifest_unchanged", man == man_after)
    check("v1_derived_hash", man["v1_derived"] == protocol["read_only_inputs"]["v1_derived_sha256"])

    emb = np.load(DATA / "embeddings.npz", allow_pickle=False)
    wt_logprob = emb["wt_masked_logprob"]

    for cname in ["A_primary", "B_secondary"]:
        res = summary["calibers"][cname]
        z = np.load(DATA / f"caliber_{cname}_boot.npz", allow_pickle=False)
        tf = pd.read_csv(DATA / f"test_frame_{cname}.tsv.gz", sep="\t", float_precision="round_trip")
        df = pd.read_csv(DATA / f"dev_frame_{cname}.tsv.gz", sep="\t", float_precision="round_trip")
        cfg = protocol["split_calibers"][cname]
        check(f"{cname}:test_n", len(tf) == cfg["expected_split"]["test_variants"]
              and tf["pos"].nunique() == cfg["expected_split"]["test_positions"])
        check(f"{cname}:dev_n", len(df) == cfg["expected_split"]["dev_variants"])
        y = tf["label"].to_numpy()
        ids = tf["id"].to_numpy()
        check(f"{cname}:labels_match_npz", bool((y == z["test_labels"]).all()))
        jt = jitter(ids)
        check(f"{cname}:jitter_column", bool((jt == tf["jitter_1e-10"].to_numpy()).all()))
        perms = [np.random.default_rng(sd).permutation(len(y)) for sd in SEEDS]
        ps_rand = per_seed(y, None, ids, perms, "baseline_tie_robust")
        check(f"{cname}:per_seed_random", bool((ps_rand == z["per_seed_random"]).all()))
        rr = float(ps_rand.mean())
        check(f"{cname}:random_regret", rr == res["random_regret_mean"])

        for nm in ARMS:
            s9 = tf[f"s_{nm}_r9"].to_numpy()
            raw = tf[f"s_{nm}_raw"].to_numpy()
            for tc in TCS:
                ps = per_seed(y, s9, ids, perms, tc, jt)
                check(f"{cname}:per_seed_{nm}_{tc}", bool((ps == z[f"per_seed_{nm}_{tc}"]).all()))
                point = float(ps.mean() - ps_rand.mean())
                dist = z[f"boot_{nm}_{tc}"] - z["boot_random"]
                ci = [float(v) for v in np.quantile(dist, [0.025, 0.975], method="linear")]
                p = sign_p(dist)
                rel = 100.0 * (-point) / rr
                got = res["arms"][nm][tc]
                check(f"{cname}:stats_{nm}_{tc}", point == got["delta"] and ci[0] == got["ci95"][0]
                      and ci[1] == got["ci95"][1] and p == got["p"]
                      and abs(rel - got["relative_regret_reduction_pct"]) < 1e-9,
                      f"delta={point:.6f} rel={rel:.4f}% CI=[{ci[0]:.4f},{ci[1]:.4f}] p={p:.4f}")
            rob = [res["arms"][nm][tc] for tc in ["perturb_1e-10", "idhash"]]
            ben = all(r["delta"] < 0 and r["ci95"][1] < 0 and r["p"] < 0.05 for r in rob)
            harm = all(r["delta"] > 0 and r["ci95"][0] > 0 and r["p"] < 0.05 for r in rob)
            base = res["arms"][nm]["baseline_tie_robust"]
            base_sig = bool((base["ci95"][1] < 0 or base["ci95"][0] > 0) and base["p"] < 0.05)
            vd = "CONFIRMED_BENEFIT" if ben else "CONFIRMED_HARM" if harm else "TIE_FRAGILE" if base_sig else "NULL_BOUNDARY"
            check(f"{cname}:verdict_{nm}", vd == res["verdicts"][nm], vd)
            # degeneracy from frame
            u, c = np.unique(s9, return_counts=True)
            dg = res["degeneracy"][nm]
            span = float(raw.max() - raw.min())
            gaps = np.diff(u)
            nz = gaps[gaps > 0]
            ss_res = float(((y - raw) ** 2).sum())
            ss_tot = float(((y - y.mean()) ** 2).sum())
            rho = float(spearmanr(raw, y).statistic)
            check(f"{cname}:degeneracy_{nm}",
                  int(np.unique(raw).size) == dg["distinct_raw"] and int(u.size) == dg["distinct_round9"]
                  and int(c.max()) == dg["largest_tie_group_round9"]
                  and abs(float(c[c > 1].sum() / len(y)) - dg["frac_rows_in_tie_groups_round9"]) < 1e-12
                  and (dg["min_nonzero_gap_round9"] is None if not nz.size else
                       abs(float(nz.min()) - dg["min_nonzero_gap_round9"]) < 1e-15)
                  and abs(1 - ss_res / ss_tot - dg["test_r2_raw"]) < 1e-8
                  and abs(rho - dg["test_spearman_raw"]) < 1e-9
                  and abs(span - dg["test_span_raw"]) < 1e-12
                  and dg["snapped_to_constant"] == (span < 1e-7))
        for cn, (a, bnm) in {"esm_minus_onehot": ("onehot", "esm"), "esm_minus_kmer": ("kmer", "esm")}.items():
            for tc in TCS:
                dist = z[f"boot_{bnm}_{tc}"] - z[f"boot_{a}_{tc}"]
                point = float(z[f"per_seed_{bnm}_{tc}"].mean() - z[f"per_seed_{a}_{tc}"].mean())
                ci = [float(v) for v in np.quantile(dist, [0.025, 0.975], method="linear")]
                p = sign_p(dist)
                got = res["contrasts_extra"][cn][tc]
                check(f"{cname}:contrast_{cn}_{tc}", point == got["delta"] and ci[0] == got["ci95"][0]
                      and ci[1] == got["ci95"][1] and p == got["p"])
        # dev diagnostics from dev frame
        dy = df["label"].to_numpy()
        dids = df["id"].to_numpy()
        dperms = [np.random.default_rng(sd).permutation(len(dy)) for sd in SEEDS]
        k = max(3, int(np.ceil(0.1 * len(dy))))
        tx = np.lexsort((np.arange(len(dy)), dids, -dy))[:k]
        for nm in ARMS:
            ds9 = df[f"s_{nm}_r9"].to_numpy()
            px = np.lexsort((np.arange(len(dy)), dids, -ds9))[:k]
            rec = len(set(px.tolist()) & set(tx.tolist())) / k
            dreg = float(per_seed(dy, ds9, dids, dperms, "baseline_tie_robust").mean())
            check(f"{cname}:dev_{nm}", abs(rec - res["dev_diagnostics"][nm]["tail_recall_tie_robust"]) < 1e-12
                  and abs(dreg - res["dev_diagnostics"][nm]["dev_bon16_mean_regret"]) < 1e-9)
        # mechanism recorded values
        mech = res["mechanism_onehot"]
        check(f"{cname}:mechanism", mech["alt_weight_max_abs_test_positions"] == 0.0
              and mech["ref_weight_spread_across_test_positions"] < 1e-8
              and mech["test_score_range_raw"] < 1e-7)

    # q4
    pred = json.loads((DATA / "predictability.json").read_text())
    pp = pred["per_position"]
    reduction = np.asarray([r["regret_reduction"] for r in pp])
    coverage = np.asarray([wt_logprob[r["pos"] - 1] for r in pp], dtype=float)
    check("q4_coverage_matches", bool((coverage == np.asarray([r["wt_masked_logprob"] for r in pp])).all()))
    rho = float(spearmanr(reduction, coverage).statistic)
    check("q4_rho", abs(rho - pred["spearman_rho"]) < 1e-9)
    prng = np.random.default_rng(20261285)
    cnt = sum(1 for t in range(10000)
              if abs(float(spearmanr(reduction, prng.permutation(coverage)).statistic)) >= abs(rho))
    perm_p = (cnt + 1) / 10001
    check("q4_perm_p", abs(perm_p - pred["permutation_p_two_sided"]) < 1e-12, f"{perm_p:.6f}")
    check("q4_direction", bool(rho > 0 and perm_p < 0.05) == pred["direction_confirmed"])
    check("q4_summary_consistent", summary["predictability_q4"]["spearman_rho"] == pred["spearman_rho"])

    # artifact hash manifest
    art = json.loads((DATA / "artifact_manifest.json").read_text())
    for rel, want in art.items():
        p = DATA / rel
        check(f"artifact:{rel}", p.exists() and sha(p) == want)

    out = {"round": 3, "n_checks": NCHECK, "failures": FAILURES,
           "verdicts": {c: summary["calibers"][c]["verdicts"] for c in summary["calibers"]},
           "headline": summary["headline"]}
    (HERE / "round3_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(f"ROUND3 {'PASS' if not FAILURES else 'FAIL'} checks={NCHECK} failures={FAILURES}", flush=True)
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()