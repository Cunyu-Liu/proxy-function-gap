#!/usr/bin/env python3
"""Round-2 independent verification of the MBO incomparability audit (remote, GPU).

Does NOT import the runner. Independent implementations:
  - csv-module raw parsing + manual aggregation (no pandas groupby)
  - pure-Python sorted-key selection (no numpy lexsort) for hill climbing and anchors
  - pandas merge(indicator) joins (runner used dict membership)
  - fresh GPU model loads reproducing the frozen batch shapes for bitwise score checks
"""
import bisect
import csv
import gzip
import hashlib
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
OGDEN = TEAMS / "paper1_independent_ogden_v1"
COM = TEAMS / "paper2_baselines_v1/com_training"
COM_EVAL = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1/defined_tcell_r1/evaluator/labels.tsv.gz"
COM_FULL = TEAMS / "data/raw/castillo_hair_gse232927/GSE232927_processed_defined_end_tcell_r1.csv.gz"
COM_POOLS = TEAMS / "paper1_v3_strict_h1_retry1/defined_tcell_r1/cnn_scores"
ROOT = TEAMS / "paper1_mbo_incomparability_v1"
REPO_PROTOCOL = Path("/home/proxy-function-gap/checks/v11_methods/mbo_incomparability_frozen_protocol.json")
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {a: i for i, a in enumerate(AA)}
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
P1B_SEEDS = list(range(20261129, 20261329))
CHECKS = []


def check(name, ok, detail=None):
    CHECKS.append({"name": name, "pass": bool(ok), "detail": detail})
    if not ok:
        print(f"FAIL {name}: {detail}", flush=True)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    proto = json.loads(REPO_PROTOCOL.read_text())
    digest = sha(REPO_PROTOCOL)
    check("protocol_sha_record", (ROOT / "protocol/protocol_sha256.txt").read_text().strip() == digest)
    check("protocol_sha_copy", sha(ROOT / "protocol/mbo_incomparability_frozen_protocol.json") == digest)
    summary = json.loads((ROOT / "results/summary.json").read_text())
    check("summary_protocol_sha", summary["protocol_sha256"] == digest)
    man = json.loads((ROOT / "results/input_manifest.json").read_text())
    man_after = json.loads((ROOT / "results/input_manifest_after.json").read_text())
    check("manifest_before_after", man == man_after)
    check("one_shot", summary["test_evaluations"] == 1)

    # ---------------- independent raw parsing (csv module)
    ogden_vals = {}
    n_finite = 0
    with gzip.open(OGDEN / "raw/GSE139657_LiverTropism.csv.gz", "rt") as h:
        for row in csv.DictReader(h):
            try:
                ep = float(row["log2_mean_sel_m1m2"])
            except (TypeError, ValueError):
                continue
            if not math.isfinite(ep):
                continue
            up = row["aa_seq"].upper()
            if not set(up) <= set(AA):
                continue
            n_finite += 1
            ogden_vals.setdefault(up, []).append(ep)
    ogden_full = {s: sum(v) / len(v) for s, v in ogden_vals.items()}
    check("ogden_finite_rows", n_finite == 11896, n_finite)
    check("ogden_unique", len(ogden_full) == 10347, len(ogden_full))
    check("ogden_canonical", sum(1 for s in ogden_full if len(s) == 28) == 5305)
    com_full = {}
    with gzip.open(COM_FULL, "rt") as h:
        for row in csv.DictReader(h):
            u = row["utr"]
            check_once = u not in com_full
            if not check_once:
                check("com_unique", False, f"duplicate {u}")
                break
            com_full[u] = float(row["rl"])
    check("com_full_size", len(com_full) == 349633, len(com_full))

    # ---------------- exported frames (round_trip)
    og_pool = pd.read_csv(ROOT / "derived/ogden_pool_scores.tsv.gz", sep="\t", float_precision="round_trip")
    com_pool = pd.read_csv(ROOT / "derived/com_pool_scores.tsv.gz", sep="\t", float_precision="round_trip")
    trajs = json.loads((ROOT / "derived/trajectories.json").read_text())
    check("ogden_pool_rows", len(og_pool) == 5305)
    check("com_pool_rows", len(com_pool) == 1024)

    # ---------------- fresh GPU scoring, frozen batch shapes
    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    from torch import nn
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA required")
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")

    class CNN(nn.Module):
        def __init__(self):
            super().__init__()
            self.conv1 = nn.Conv1d(20, 64, kernel_size=3, padding=1)
            self.conv2 = nn.Conv1d(64, 64, kernel_size=3, padding=1)
            self.activation = nn.GELU()
            self.dropout = nn.Dropout(0.1)
            self.fc1 = nn.Linear(64 * 28, 128)
            self.fc2 = nn.Linear(128, 1)

        def forward(self, tokens):
            x = nn.functional.one_hot(tokens, num_classes=20).float().transpose(1, 2)
            x = self.activation(self.conv1(x))
            x = self.activation(self.conv2(x))
            x = torch.flatten(x, start_dim=1)
            x = self.activation(self.fc1(x))
            return self.fc2(self.dropout(x)).squeeze(-1)

    class FreshSampleCNN(nn.Module):
        def __init__(self):
            super().__init__()
            self.features = nn.Sequential(nn.Conv1d(4, 32, kernel_size=5), nn.ReLU(),
                                          nn.MaxPool1d(kernel_size=2),
                                          nn.Conv1d(32, 64, kernel_size=5), nn.ReLU())
            self.regressor = nn.Sequential(nn.Flatten(), nn.Linear(64, 32), nn.ReLU(), nn.Linear(32, 1))

        def forward(self, inputs):
            return self.regressor(self.features(inputs).mean(dim=2)).squeeze(1)

    og_models = []
    for seed in (11, 23, 37):
        ck_path = OGDEN / f"training/seed_{seed}/best.pt"
        check(f"ogden_ckpt_sha_{seed}", sha(ck_path) == proto["surfaces"]["ogden_canonical"]["proxy_checkpoint_sha256"][str(seed)])
        ck = torch.load(ck_path, map_location="cpu", weights_only=False)
        m = CNN().to(device).eval()
        m.load_state_dict(ck["state_dict"])
        og_models.append((m, ck["y_std"], ck["y_mean"]))
    com_models = []
    for seed in (11, 23, 37):
        ck_path = COM / f"seed_{seed}/best.pt"
        check(f"com_ckpt_sha_{seed}", sha(ck_path) == proto["surfaces"]["com_tcell_r1"]["proxy_checkpoint_sha256"][str(seed)])
        ck = torch.load(ck_path, map_location="cpu", weights_only=False)
        m = FreshSampleCNN().to(device).eval()
        m.load_state_dict(ck["best_model_state"])
        com_models.append((m, ck["scaler"]["scale"], ck["scaler"]["mean"]))

    def og_score(seqs, chunk):
        tokens = np.array([[AA_TO_INT[a] for a in s] for s in seqs], dtype=np.int64)
        outs = []
        with torch.inference_mode():
            for start in range(0, len(tokens), chunk):
                x = torch.from_numpy(tokens[start:start + chunk]).to(device)
                parts = [m(x).detach().cpu().numpy() * ys + ym for m, ys, ym in og_models]
                outs.append(np.stack(parts).mean(axis=0))
                torch.cuda.synchronize(device)
        return np.concatenate(outs)

    def com_score(seqs, chunk):
        inputs = np.zeros((len(seqs), 4, 50), dtype=np.float32)
        for i, seq in enumerate(seqs):
            for j, b in enumerate(seq):
                inputs[i, BASES[b], j] = 1.0
        outs = []
        with torch.inference_mode():
            for start in range(0, len(inputs), chunk):
                x = torch.from_numpy(inputs[start:start + chunk]).to(device)
                parts = [m(x).detach().cpu().numpy() * sc + mn for m, sc, mn in com_models]
                outs.append(np.stack(parts).mean(axis=0))
                torch.cuda.synchronize(device)
        return np.concatenate(outs)

    og_seqs = og_pool["sequence"].tolist()
    og_scores = og_score(og_seqs, 2048)
    check("ogden_pool_scores_bitwise", np.array_equal(og_scores, og_pool["proxy_score"].to_numpy()),
          float(np.max(np.abs(og_scores - og_pool["proxy_score"].to_numpy()))))
    com_seqs = com_pool["utr50"].tolist()
    com_scores = com_score(com_seqs, 2048)
    check("com_pool_scores_bitwise", np.array_equal(com_scores, com_pool["proxy_score"].to_numpy()),
          float(np.max(np.abs(com_scores - com_pool["proxy_score"].to_numpy()))))

    # ---------------- independent hill climbing (pure Python sorted keys)
    def climb(seeds, score_map, score_fn, alphabet, n_neighbors):
        trajs = []
        generated = {}
        evaluated = {}
        for seed in seeds:
            cur, cur_s = seed, score_map[seed]
            steps = []
            reason = "max_steps"
            for step in range(1, 6):
                nbrs = [cur[:p] + a + cur[p + 1:] for p in range(len(cur)) for a in alphabet if a != cur[p]]
                assert len(nbrs) == n_neighbors
                sc = score_fn(nbrs, n_neighbors)
                ranked = sorted(zip(nbrs, [float(v) for v in sc]), key=lambda t: (-t[1], t[0]))
                for s, v in ranked:
                    if s in evaluated:
                        assert evaluated[s] == v
                    else:
                        evaluated[s] = v
                best_seq, best_s = ranked[0]
                if best_s > cur_s:
                    steps.append({"step": step, "sequence": best_seq, "score": best_s})
                    cur, cur_s = best_seq, best_s
                else:
                    reason = "local_optimum"
                    break
            trajs.append({"seed": seed, "seed_score": score_map[seed], "steps": steps,
                          "stop_reason": reason, "final_sequence": cur, "final_score": cur_s})
            for st in steps:
                generated[st["sequence"]] = st["score"]
        return trajs, generated, evaluated

    og_seed_order = sorted(zip(og_seqs, [float(v) for v in og_scores]), key=lambda t: (-t[1], t[0]))
    og_seeds = [s for s, _ in og_seed_order[:8]]
    og_map = {s: float(v) for s, v in zip(og_seqs, og_scores)}
    og_trajs, og_gen, og_eval = climb(og_seeds, og_map, og_score, AA, 532)
    check("ogden_trajectories_match", json.dumps(og_trajs, sort_keys=True) == json.dumps(trajs["ogden_canonical"], sort_keys=True))
    com_seed_order = sorted(zip(com_seqs, [float(v) for v in com_scores]), key=lambda t: (-t[1], t[0]))
    com_seeds = [s for s, _ in com_seed_order[:8]]
    com_map = {s: float(v) for s, v in zip(com_seqs, com_scores)}
    com_trajs, com_gen, com_eval = climb(com_seeds, com_map, com_score, "ACGT", 150)
    check("com_trajectories_match", json.dumps(com_trajs, sort_keys=True) == json.dumps(trajs["com_tcell_r1"], sort_keys=True))

    # ---------------- independent joins: pandas merge indicator
    def join_audit(gen, full_dict, pool_set, exported_path, surface_sum):
        frame = pd.DataFrame({"sequence": sorted(gen), "proxy_score": [gen[s] for s in sorted(gen)]})
        full_frame = pd.DataFrame({"sequence": list(full_dict), "measured_endpoint": list(full_dict.values())})
        merged = frame.merge(full_frame, on="sequence", how="left", indicator=True, validate="one_to_one")
        n_full = int((merged["_merge"] == "both").sum())
        n_pool = int(merged["sequence"].isin(pool_set).sum())
        exp = pd.read_csv(exported_path, sep="\t", float_precision="round_trip")
        check(f"{surface_sum}_export_rows", len(exp) == len(frame), (len(exp), len(frame)))
        check(f"{surface_sum}_export_seqs", exp["sequence"].tolist() == frame["sequence"].tolist())
        check(f"{surface_sum}_export_scores", np.array_equal(exp["proxy_score"].to_numpy(), frame["proxy_score"].to_numpy()))
        check(f"{surface_sum}_export_infull", exp["in_full_measurement_table"].tolist() == (merged["_merge"] == "both").tolist())
        check(f"{surface_sum}_export_inpool", exp["in_seed_source_pool"].tolist() == merged["sequence"].isin(pool_set).tolist())
        s = summary["surfaces"][surface_sum]["primary_generated"]
        check(f"{surface_sum}_n_unique", s["n_unique"] == len(frame), (s["n_unique"], len(frame)))
        check(f"{surface_sum}_n_in_full", s["n_in_full_measurement_table"] == n_full, (s["n_in_full_measurement_table"], n_full))
        check(f"{surface_sum}_n_in_pool", s["n_in_seed_source_pool"] == n_pool)
        cov = n_full / len(frame) if len(frame) else None
        check(f"{surface_sum}_coverage", s["measured_coverage_fraction"] == cov, (s["measured_coverage_fraction"], cov))
        return merged

    og_pool_set = set(og_seqs)
    com_pool_set = set(com_seqs)
    og_merged = join_audit(og_gen, ogden_full, og_pool_set, ROOT / "derived/ogden_candidates.tsv.gz", "ogden_canonical")
    com_merged = join_audit(com_gen, com_full, com_pool_set, ROOT / "derived/com_candidates.tsv.gz", "com_tcell_r1")
    # secondary neighbor sets
    for gen, path, key in ((og_eval, ROOT / "derived/ogden_neighbors.tsv.gz", "ogden_canonical"),
                           (com_eval, ROOT / "derived/com_neighbors.tsv.gz", "com_tcell_r1")):
        exp = pd.read_csv(path, sep="\t", float_precision="round_trip")
        check(f"{key}_nbr_rows", len(exp) == len(gen), (len(exp), len(gen)))
        check(f"{key}_nbr_seqs", exp["sequence"].tolist() == sorted(gen))
        check(f"{key}_nbr_scores", np.array_equal(exp["proxy_score"].to_numpy(), np.array([gen[s] for s in sorted(gen)])))
        s = summary["surfaces"][key]["secondary_evaluated_neighbors"]
        full_dict = ogden_full if key == "ogden_canonical" else com_full
        n_full = sum(1 for x in gen if x in full_dict)
        check(f"{key}_nbr_n_full", s["n_in_full_measurement_table"] == n_full)
        check(f"{key}_nbr_coverage", s["measured_coverage_fraction"] == (n_full / len(gen) if len(gen) else None))

    # ---------------- finals / first-unmeasured / extrapolation / predictions
    for key, trajs_, full_dict, gen, pool_scores in (
            ("ogden_canonical", og_trajs, ogden_full, og_gen, og_scores),
            ("com_tcell_r1", com_trajs, com_full, com_gen, com_scores)):
        s = summary["surfaces"][key]
        finals = s["final_candidates"]
        check(f"{key}_finals_n", len(finals) == 8)
        for f, t in zip(finals, trajs_):
            check(f"{key}_final_{t['seed'][:12]}", f["final_sequence"] == t["final_sequence"] and f["final_score"] == t["final_score"]
                  and f["steps_taken"] == len(t["steps"]) and f["stop_reason"] == t["stop_reason"]
                  and f["final_in_full_measurement_table"] == (t["final_sequence"] in full_dict))
            fu = next((st["step"] for st in t["steps"] if st["sequence"] not in full_dict), None)
            check(f"{key}_first_unmeasured_{t['seed'][:12]}", f["first_unmeasured_step"] == fu)
        check(f"{key}_total_steps", s["total_steps"] == sum(len(t["steps"]) for t in trajs_))
        check(f"{key}_stop_reasons", s["stop_reasons"] == {r: sum(1 for t in trajs_ if t["stop_reason"] == r) for r in ("max_steps", "local_optimum")})
        check(f"{key}_n_final_measured", s["n_final_in_full_measurement_table"] == sum(1 for t in trajs_ if t["final_sequence"] in full_dict))
        ex = s["extrapolation"]
        mg = max(gen.values()) if gen else None
        pm = float(max(pool_scores))
        check(f"{key}_extrapolation", ex["max_generated_proxy_score"] == mg and ex["max_in_pool_proxy_score"] == pm
              and ex["strict_extrapolation"] == (mg is not None and mg > pm)
              and ex["n_generated_above_pool_max"] == sum(1 for v in gen.values() if v > pm))
    p1 = summary["predictions"]["P1_ogden_coverage_le_0.05"]
    p2 = summary["predictions"]["P2_com_coverage_le_0.05"]
    p3 = summary["predictions"]["P3_ogden_strict_extrapolation"]
    og_cov = summary["surfaces"]["ogden_canonical"]["primary_generated"]["measured_coverage_fraction"]
    com_cov = summary["surfaces"]["com_tcell_r1"]["primary_generated"]["measured_coverage_fraction"]
    check("P1_recompute", p1["value"] == og_cov and p1["confirmed"] == (og_cov is not None and og_cov <= 0.05))
    check("P2_recompute", p2["value"] == com_cov and p2["confirmed"] == (com_cov is not None and com_cov <= 0.05))
    check("P3_recompute", p3["confirmed"] == summary["surfaces"]["ogden_canonical"]["extrapolation"]["strict_extrapolation"])

    # ---------------- anchors re-derived with pure-Python selection
    test = og_pool.loc[og_pool["split"] == "test"].reset_index(drop=True)
    t_seqs = test["sequence"].tolist()
    t_scores = og_score(t_seqs, len(t_seqs))
    t_lab = test["endpoint_log2_tropism"].to_numpy(dtype=float)
    oracle = sorted(range(len(t_lab)), key=lambda i: (-t_lab[i], t_seqs[i], i))[0]
    ov = t_lab[oracle]
    regs_b, regs_r = [], []
    for seed in P1B_SEEDS:
        perm = np.random.default_rng(seed).permutation(len(t_lab))
        prefix = list(perm[:16])
        sel = sorted(prefix, key=lambda i: (-float(t_scores[i]), t_seqs[i], int(i)))[0]
        regs_b.append(ov - t_lab[sel])
        regs_r.append(ov - t_lab[perm[0]])
    eff = float(np.mean(np.array(regs_b) - np.array(regs_r)))
    rel = 100.0 * (np.mean(regs_r) - np.mean(regs_b)) / np.mean(regs_r)
    a3 = summary["anchors"]["A3_p1b_bon"]
    check("A3_delta", abs(eff - (-3.684572577619548)) < 1e-6 and abs(eff - a3["bon_minus_random_regret"]) < 1e-12, eff)
    check("A3_rel", abs(rel - 39.512360407150595) < 1e-6 and abs(rel - a3["relative_regret_reduction_pct"]) < 1e-9, rel)

    seq_to_pool = {}
    for path in sorted(COM_POOLS.glob("castillo_*.json")):
        for record in json.loads(path.read_text())["records"]:
            seq_to_pool[record["sequence_id"]] = path.stem
    ids_all = com_pool["sequence_id"].astype(str).tolist()
    labels_all = com_pool["measured_rl"].to_numpy(dtype=float)
    pool_ids = [seq_to_pool[s] for s in ids_all]
    pools = sorted(set(pool_ids))
    per_seed = []
    for q in pools:
        rows = [i for i, p in enumerate(pool_ids) if p == q]
        pl = labels_all[rows]
        pids = [ids_all[i] for i in rows]
        sc = com_scores[rows]
        ovv = pl[sorted(range(len(pl)), key=lambda i: (-pl[i], pids[i], i))[0]]
        regs = []
        for seed in P1B_SEEDS:
            perm = np.random.default_rng(seed).permutation(len(rows))
            sel = sorted(list(perm[:16]), key=lambda i: (-float(sc[i]), pids[i], int(i)))[0]
            regs.append(ovv - pl[sel])
        per_seed.append(regs)
    com_mean = float(np.mean(np.array(per_seed), axis=0).mean())
    a4 = summary["anchors"]["A4_com_regret"]
    check("A4_com_regret", abs(com_mean - 3.607582552294141) < 1e-6 and abs(com_mean - a4["com_mean_regret"]) < 1e-12, com_mean)

    # ---------------- disclosure guards
    check("non_blind_disclosure", "No blind test" in summary["non_blind_disclosure"] and "Retrospective" in summary["non_blind_disclosure"])
    check("positioning", "NOT a negative-result headline" in summary["positioning"])

    n_fail = sum(1 for c in CHECKS if not c["pass"])
    out = {"round": 2, "n_checks": len(CHECKS), "n_fail": n_fail, "checks": CHECKS}
    (ROOT / "verification").mkdir(parents=True, exist_ok=True)
    (ROOT / "verification/round2_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"round": 2, "n_checks": len(CHECKS), "n_fail": n_fail}))
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())