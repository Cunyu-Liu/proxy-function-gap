#!/usr/bin/env python3
"""Round-3 local (macOS) third-implementation verification of the MBO incomparability audit.

No GPU: inference correctness is anchored by R1/R2 (bitwise frozen anchors). Here:
  - third join method: sorted-key numpy searchsorted exact match (R1 dict, R2 pandas merge)
  - trajectories re-derived WITHOUT any model, purely from frozen exported score tables
  - all summary counts / predictions / extrapolation recomputed from exports + local raw copies
  - hash chain + disclosure semantic guards + report-number verification
"""
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW_OGDEN = HERE / "data/GSE139657_LiverTropism.csv.gz"
RAW_COM = HERE / "data/GSE232927_processed_defined_end_tcell_r1.csv.gz"
AA = set("ACDEFGHIKLMNPQRSTVWY")
CHECKS = []


def check(name, ok, detail=None):
    CHECKS.append({"name": name, "pass": bool(ok), "detail": detail})
    if not ok:
        print(f"FAIL {name}: {detail}", flush=True)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def searchsorted_join(cand_seqs, full_keys_sorted):
    idx = np.searchsorted(full_keys_sorted, np.array(cand_seqs))
    idx_clipped = np.clip(idx, 0, len(full_keys_sorted) - 1)
    return full_keys_sorted[idx_clipped] == np.array(cand_seqs)


def main():
    summary = json.loads((HERE / "results/summary.json").read_text())
    proto = json.loads((HERE / "protocol/mbo_incomparability_frozen_protocol.json").read_text())
    digest = sha(HERE / "protocol/mbo_incomparability_frozen_protocol.json")
    check("protocol_sha_record", (HERE / "protocol/protocol_sha256.txt").read_text().strip() == digest)
    check("summary_protocol_sha", summary["protocol_sha256"] == digest)
    man = json.loads((HERE / "results/input_manifest.json").read_text())
    man_after = json.loads((HERE / "results/input_manifest_after.json").read_text())
    check("manifest_before_after", man == man_after)
    check("ogden_raw_sha_local", sha(RAW_OGDEN) == man["ogden_raw"] == proto["surfaces"]["ogden_canonical"]["raw_sha256"])
    check("com_raw_sha_local", sha(RAW_COM) == man["com_full"] == proto["surfaces"]["com_tcell_r1"]["raw_sha256"])
    check("one_shot", summary["test_evaluations"] == 1)

    # ---------------- full measurement tables from local raw copies
    raw = pd.read_csv(RAW_OGDEN)
    ep = pd.to_numeric(raw["log2_mean_sel_m1m2"], errors="coerce")
    up = raw["aa_seq"].str.upper()
    ok = ep.notna() & up.map(lambda s: set(s) <= AA)
    check("ogden_finite_rows", int(ok.sum()) == 11896)
    og_full = ep[ok].groupby(up[ok]).mean()
    og_keys = np.array(sorted(og_full.index))
    check("ogden_unique", len(og_keys) == 10347)
    check("ogden_canonical", sum(1 for s in og_keys if len(s) == 28) == 5305)
    com_df = pd.read_csv(RAW_COM)
    check("com_full_rows", len(com_df) == 349633 and com_df["utr"].nunique() == 349633)
    com_keys = np.array(sorted(com_df["utr"]))
    com_vals = dict(zip(com_df["utr"], com_df["rl"].astype(float)))

    # ---------------- exported frames
    og_pool = pd.read_csv(HERE / "derived/ogden_pool_scores.tsv.gz", sep="\t", float_precision="round_trip")
    com_pool = pd.read_csv(HERE / "derived/com_pool_scores.tsv.gz", sep="\t", float_precision="round_trip")
    trajs = json.loads((HERE / "derived/trajectories.json").read_text())
    check("ogden_pool_rows", len(og_pool) == 5305 and og_pool["sequence"].str.len().eq(28).all())
    check("com_pool_rows", len(com_pool) == 1024 and com_pool["utr50"].str.len().eq(50).all())

    # ---------------- re-derive trajectories from frozen score tables only (no model)
    def rederive(pool_seqs, pool_scores, nbr_table, alphabet, n_nbrs):
        order = sorted(range(len(pool_seqs)), key=lambda i: (-float(pool_scores[i]), pool_seqs[i]))
        seeds = [pool_seqs[i] for i in order[:8]]
        smap = {s: float(v) for s, v in zip(pool_seqs, pool_scores)}
        out = []
        generated = {}
        for seed in seeds:
            cur, cur_s = seed, smap[seed]
            steps = []
            reason = "max_steps"
            for step in range(1, 6):
                nbrs = [cur[:p] + a + cur[p + 1:] for p in range(len(cur)) for a in alphabet if a != cur[p]]
                assert len(nbrs) == n_nbrs
                assert all(s in nbr_table for s in nbrs), "neighbor missing from frozen export"
                best = min(nbrs, key=lambda s: (-nbr_table[s], s))
                if nbr_table[best] > cur_s:
                    steps.append({"step": step, "sequence": best, "score": nbr_table[best]})
                    cur, cur_s = best, nbr_table[best]
                else:
                    reason = "local_optimum"
                    break
            out.append({"seed": seed, "seed_score": smap[seed], "steps": steps, "stop_reason": reason,
                        "final_sequence": cur, "final_score": cur_s})
            for st in steps:
                generated[st["sequence"]] = st["score"]
        return out, generated

    og_nbr = pd.read_csv(HERE / "derived/ogden_neighbors.tsv.gz", sep="\t", float_precision="round_trip")
    com_nbr = pd.read_csv(HERE / "derived/com_neighbors.tsv.gz", sep="\t", float_precision="round_trip")
    og_nbr_map = dict(zip(og_nbr["sequence"], og_nbr["proxy_score"]))
    com_nbr_map = dict(zip(com_nbr["sequence"], com_nbr["proxy_score"]))
    og_trajs, og_gen = rederive(og_pool["sequence"].tolist(), og_pool["proxy_score"].to_numpy(), og_nbr_map, "ACDEFGHIKLMNPQRSTVWY", 532)
    com_trajs, com_gen = rederive(com_pool["utr50"].tolist(), com_pool["proxy_score"].to_numpy(), com_nbr_map, "ACGT", 150)
    check("ogden_trajectories_rederived", json.dumps(og_trajs, sort_keys=True) == json.dumps(trajs["ogden_canonical"], sort_keys=True))
    check("com_trajectories_rederived", json.dumps(com_trajs, sort_keys=True) == json.dumps(trajs["com_tcell_r1"], sort_keys=True))

    # ---------------- candidate exports vs searchsorted join
    for key, gen, cand_path, nbr_frame, full_keys, pool_set, trajs_ in (
            ("ogden_canonical", og_gen, HERE / "derived/ogden_candidates.tsv.gz", og_nbr, og_keys, set(og_pool["sequence"]), og_trajs),
            ("com_tcell_r1", com_gen, HERE / "derived/com_candidates.tsv.gz", com_nbr, com_keys, set(com_pool["utr50"]), com_trajs)):
        cand = pd.read_csv(cand_path, sep="\t", float_precision="round_trip")
        seqs = sorted(gen)
        check(f"{key}_cand_seqs", cand["sequence"].tolist() == seqs)
        check(f"{key}_cand_scores", np.array_equal(cand["proxy_score"].to_numpy(), np.array([gen[s] for s in seqs])))
        hit = searchsorted_join(seqs, full_keys)
        check(f"{key}_cand_infull_flags", cand["in_full_measurement_table"].tolist() == hit.tolist())
        inpool = np.array([s in pool_set for s in seqs])
        check(f"{key}_cand_inpool_flags", cand["in_seed_source_pool"].tolist() == inpool.tolist())
        s = summary["surfaces"][key]["primary_generated"]
        n_full = int(hit.sum())
        check(f"{key}_n_unique", s["n_unique"] == len(seqs))
        check(f"{key}_n_in_full", s["n_in_full_measurement_table"] == n_full)
        check(f"{key}_n_in_pool", s["n_in_seed_source_pool"] == int(inpool.sum()))
        cov = n_full / len(seqs) if len(seqs) else None
        check(f"{key}_coverage", s["measured_coverage_fraction"] == cov)
        # secondary
        nbr_seqs = nbr_frame["sequence"].tolist()
        nhit = searchsorted_join(nbr_seqs, full_keys)
        ns = summary["surfaces"][key]["secondary_evaluated_neighbors"]
        check(f"{key}_nbr_rows", ns["n_unique"] == len(nbr_seqs))
        check(f"{key}_nbr_infull", ns["n_in_full_measurement_table"] == int(nhit.sum()))
        check(f"{key}_nbr_infull_flags", nbr_frame["in_full_measurement_table"].tolist() == nhit.tolist())
        check(f"{key}_nbr_coverage", ns["measured_coverage_fraction"] == (int(nhit.sum()) / len(nbr_seqs)))
        check(f"{key}_nbr_inpool", ns["n_in_seed_source_pool"] == int(nbr_frame["in_seed_source_pool"].sum())
              == sum(1 for x in nbr_seqs if x in pool_set))
        # finals / steps / extrapolation
        fs = summary["surfaces"][key]["final_candidates"]
        check(f"{key}_finals_n", len(fs) == 8)
        for f, t in zip(fs, trajs_):
            check(f"{key}_final_{t['seed'][:12]}", f["final_sequence"] == t["final_sequence"] and f["final_score"] == t["final_score"]
                  and f["steps_taken"] == len(t["steps"]) and f["stop_reason"] == t["stop_reason"]
                  and f["final_in_full_measurement_table"] == (t["final_sequence"] in set(full_keys)))
            fu = next((st["step"] for st in t["steps"] if st["sequence"] not in set(full_keys)), None)
            check(f"{key}_first_unmeasured_{t['seed'][:12]}", f["first_unmeasured_step"] == fu)
        check(f"{key}_total_steps", summary["surfaces"][key]["total_steps"] == sum(len(t["steps"]) for t in trajs_))
        check(f"{key}_stop_reasons", summary["surfaces"][key]["stop_reasons"] ==
              {r: sum(1 for t in trajs_ if t["stop_reason"] == r) for r in ("max_steps", "local_optimum")})
        check(f"{key}_n_final_measured", summary["surfaces"][key]["n_final_in_full_measurement_table"] ==
              sum(1 for t in trajs_ if t["final_sequence"] in set(full_keys)))
        ex = summary["surfaces"][key]["extrapolation"]
        mg = max(gen.values()) if gen else None
        pm = float(max(og_pool["proxy_score"] if key == "ogden_canonical" else com_pool["proxy_score"]))
        check(f"{key}_extrapolation", ex["max_generated_proxy_score"] == mg and ex["max_in_pool_proxy_score"] == pm
              and ex["strict_extrapolation"] == (mg is not None and mg > pm)
              and ex["n_generated_above_pool_max"] == sum(1 for v in gen.values() if v > pm))
        check(f"{key}_measured_list", len(summary["surfaces"][key]["measured_generated_candidates"]) == n_full)

    # ---------------- predictions
    og_cov = summary["surfaces"]["ogden_canonical"]["primary_generated"]["measured_coverage_fraction"]
    com_cov = summary["surfaces"]["com_tcell_r1"]["primary_generated"]["measured_coverage_fraction"]
    check("P1", summary["predictions"]["P1_ogden_coverage_le_0.05"] == {"value": og_cov, "confirmed": bool(og_cov is not None and og_cov <= 0.05)})
    check("P2", summary["predictions"]["P2_com_coverage_le_0.05"] == {"value": com_cov, "confirmed": bool(com_cov is not None and com_cov <= 0.05)})
    check("P3", summary["predictions"]["P3_ogden_strict_extrapolation"]["confirmed"] ==
          summary["surfaces"]["ogden_canonical"]["extrapolation"]["strict_extrapolation"])

    # ---------------- anchors as recorded (re-derived remotely in R1/R2)
    a3 = summary["anchors"]["A3_p1b_bon"]
    check("A3_values", a3["bon_minus_random_regret"] == -3.684572577619548 and a3["relative_regret_reduction_pct"] == 39.512360407150595
          and a3["abs_deviation_delta"] == 0.0 and a3["abs_deviation_rel"] == 0.0)
    a4 = summary["anchors"]["A4_com_regret"]
    check("A4_values", a4["com_mean_regret"] == 3.607582552294141 and a4["abs_deviation"] == 0.0)

    # ---------------- disclosure guards
    check("non_blind_disclosure", "No blind test" in summary["non_blind_disclosure"] and "Retrospective" in summary["non_blind_disclosure"])
    check("positioning", "NOT a negative-result headline" in summary["positioning"])

    # ---------------- report-number verification
    report = HERE.parent.parent / "deliverables/reports/docs/MBO_INCOMPARABILITY_20261201.md"
    if report.exists():
        text = report.read_text()
        expect = {
            "ogden_gen_n": str(summary["surfaces"]["ogden_canonical"]["primary_generated"]["n_unique"]),
            "com_gen_n": str(summary["surfaces"]["com_tcell_r1"]["primary_generated"]["n_unique"]),
            "ogden_nbr_n": f"{summary['surfaces']['ogden_canonical']['secondary_evaluated_neighbors']['n_unique']:,}",
            "com_nbr_n": f"{summary['surfaces']['com_tcell_r1']['secondary_evaluated_neighbors']['n_unique']:,}",
            "ogden_nbr_measured": str(summary["surfaces"]["ogden_canonical"]["secondary_evaluated_neighbors"]["n_in_full_measurement_table"]),
            "com_nbr_measured": str(summary["surfaces"]["com_tcell_r1"]["secondary_evaluated_neighbors"]["n_in_full_measurement_table"]),
            "p1b_anchor": "39.512360407150595",
            "com_anchor": "3.607582552294141",
            "ogden_max_gen": f"{summary['surfaces']['ogden_canonical']['extrapolation']['max_generated_proxy_score']:.6f}",
            "ogden_max_pool": f"{summary['surfaces']['ogden_canonical']['extrapolation']['max_in_pool_proxy_score']:.6f}",
        }
        for name, val in expect.items():
            check(f"report_contains_{name}", val in text, val)
        check("report_non_blind", ("非盲测" in text) and ("回顾性" in text))
        check("report_no_blind_claim", "本审计是盲测" not in text and "盲测验证通过" not in text)
        check("report_english_paragraph", "apples-to-oranges" in text and "Limitations" in text)
    else:
        check("report_exists", False, str(report))

    n_fail = sum(1 for c in CHECKS if not c["pass"])
    out = {"round": 3, "n_checks": len(CHECKS), "n_fail": n_fail, "checks": CHECKS}
    (HERE / "verification").mkdir(parents=True, exist_ok=True)
    (HERE / "verification/round3_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"round": 3, "n_checks": len(CHECKS), "n_fail": n_fail}))
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())