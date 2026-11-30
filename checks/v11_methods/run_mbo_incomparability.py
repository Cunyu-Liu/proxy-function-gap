#!/usr/bin/env python3
"""Generative pool-external MBO incomparability audit (pre-registered).

Protocol: checks/v11_methods/mbo_incomparability_frozen_protocol.json (SHA-256 frozen
before any scoring). Runs a proxy-guided greedy single-mutation hill-climbing baseline
from in-pool seeds on two frozen-proxy surfaces (Ogden canonical CNN; COM conservative
tcell r1), then joins every generated candidate against the FULL measurement table of
its source library and reports measured-label coverage. Methodology-boundary
demonstration, NOT a benefit claim, NOT a blind test.

Subcommands:
  main   anchors -> seeds -> hill climbing -> audit -> one-shot summary (GPU)
"""
import argparse
import gzip
import hashlib
import json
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
N_SEEDS = 8
STEPS_MAX = 5
CHUNK = 2048
P1B_SEEDS = list(range(20261129, 20261329))
CAP = 16


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _json_default(o):
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(f"not serializable: {type(o)}")


def dump(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1, default=_json_default) + "\n")


def load_protocol():
    proto = json.loads(REPO_PROTOCOL.read_text())
    digest = sha256_file(REPO_PROTOCOL)
    recorded = ROOT / "protocol/protocol_sha256.txt"
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol hash changed after freezing"
    else:
        recorded.parent.mkdir(parents=True, exist_ok=True)
        recorded.write_text(digest + "\n")
    copy = ROOT / "protocol/mbo_incomparability_frozen_protocol.json"
    if copy.exists():
        assert sha256_file(copy) == digest
    else:
        copy.write_bytes(REPO_PROTOCOL.read_bytes())
    return proto


# ----------------------------------------------------------------------------- GPU setup
def gpu_setup():
    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA required")
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    return torch, torch.device("cuda:0")


# ----------------------------------------------------------------------------- Ogden proxy
def ogden_model_cls(torch):
    from torch import nn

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

    return CNN


def ogden_scorer(torch, device, proto):
    CNN = ogden_model_cls(torch)
    members = []
    for seed in (11, 23, 37):
        ck = OGDEN / f"training/seed_{seed}/best.pt"
        assert sha256_file(ck) == proto["surfaces"]["ogden_canonical"]["proxy_checkpoint_sha256"][str(seed)]
        checkpoint = torch.load(ck, map_location="cpu", weights_only=False)
        model = CNN().to(device).eval()
        model.load_state_dict(checkpoint["state_dict"])
        assert all(p.is_cuda for p in model.parameters())
        members.append((model, float(checkpoint["y_std"]), float(checkpoint["y_mean"])))

    def score(seqs, chunk=CHUNK):
        tokens = np.array([[AA_TO_INT[a] for a in s] for s in seqs], dtype=np.int64)
        assert tokens.shape[1] == 28
        outs = []
        with torch.inference_mode():
            for start in range(0, len(tokens), chunk):
                x = torch.from_numpy(tokens[start:start + chunk]).to(device)
                parts = []
                for model, y_std, y_mean in members:
                    out = model(x)
                    assert out.device == device
                    parts.append(out.detach().cpu().numpy() * y_std + y_mean)
                outs.append(np.stack(parts).mean(axis=0))
                torch.cuda.synchronize(device)
        return np.concatenate(outs)

    return score


# ----------------------------------------------------------------------------- COM proxy
def com_scorer(torch, device, proto):
    from torch import nn

    class FreshSampleCNN(nn.Module):
        def __init__(self):
            super().__init__()
            self.features = nn.Sequential(nn.Conv1d(4, 32, kernel_size=5), nn.ReLU(),
                                          nn.MaxPool1d(kernel_size=2),
                                          nn.Conv1d(32, 64, kernel_size=5), nn.ReLU())
            self.regressor = nn.Sequential(nn.Flatten(), nn.Linear(64, 32), nn.ReLU(), nn.Linear(32, 1))

        def forward(self, inputs):
            return self.regressor(self.features(inputs).mean(dim=2)).squeeze(1)

    members = []
    for seed in (11, 23, 37):
        ck = COM / f"seed_{seed}/best.pt"
        assert sha256_file(ck) == proto["surfaces"]["com_tcell_r1"]["proxy_checkpoint_sha256"][str(seed)]
        checkpoint = torch.load(ck, map_location="cpu", weights_only=False)
        model = FreshSampleCNN().to(device).eval()
        model.load_state_dict(checkpoint["best_model_state"])
        assert all(p.is_cuda for p in model.parameters())
        members.append((model, float(checkpoint["scaler"]["scale"]), float(checkpoint["scaler"]["mean"])))

    def score(seqs, chunk=CHUNK):
        inputs = np.zeros((len(seqs), 4, 50), dtype=np.float32)
        for i, seq in enumerate(seqs):
            assert len(seq) == 50
            for j, base in enumerate(seq):
                inputs[i, BASES[base], j] = 1.0
        outs = []
        with torch.inference_mode():
            for start in range(0, len(inputs), chunk):
                x = torch.from_numpy(inputs[start:start + chunk]).to(device)
                parts = []
                for model, scale, mean in members:
                    out = model(x)
                    assert out.device == device
                    parts.append(out.detach().cpu().numpy() * scale + mean)
                outs.append(np.stack(parts).mean(axis=0))
                torch.cuda.synchronize(device)
        return np.concatenate(outs)

    return score


# ----------------------------------------------------------------------------- selection helpers (frozen p1b caliber)
def id_ranks(ids):
    order = np.argsort(np.array(ids), kind="stable")
    ranks = np.empty(len(ids), dtype=np.int64)
    ranks[order] = np.arange(len(ids))
    return ranks


def global_rank(scores, ids):
    ir = id_ranks(ids)
    order = np.lexsort((np.arange(len(ids)), ir, -scores))
    rank = np.empty(len(ids), dtype=np.int64)
    rank[order] = np.arange(len(ids))
    return rank


def select_effects(labels, scores, ids, perms):
    n = len(labels)
    rank = global_rank(scores, ids)
    oracle_order = np.lexsort((np.arange(n), id_ranks(ids), -labels))
    oracle_value = labels[oracle_order[0]]
    out = np.empty(len(perms), dtype=np.float64)
    rand_reg = np.empty(len(perms), dtype=np.float64)
    bon_reg = np.empty(len(perms), dtype=np.float64)
    for s, perm in enumerate(perms):
        prefix = perm[:CAP]
        sel = prefix[np.argmin(rank[prefix])]
        rr = oracle_value - labels[perm[0]]
        br = oracle_value - labels[sel]
        rand_reg[s] = rr
        bon_reg[s] = br
        out[s] = br - rr
    return out, rand_reg, bon_reg


def make_perms(n, seeds):
    return [np.random.default_rng(s).permutation(n) for s in seeds]


# ----------------------------------------------------------------------------- hill climbing
def neighbors(seq, alphabet):
    out = []
    for p in range(len(seq)):
        for a in alphabet:
            if a != seq[p]:
                out.append(seq[:p] + a + seq[p + 1:])
    return out


def run_surface(name, seed_seqs, seed_scores, score_fn, alphabet):
    order = sorted(range(len(seed_seqs)), key=lambda i: (-float(seed_scores[i]), seed_seqs[i]))
    seeds = [seed_seqs[i] for i in order[:N_SEEDS]]
    score_map = {s: float(sc) for s, sc in zip(seed_seqs, seed_scores)}
    trajectories = []
    all_neighbors = {}
    for seed in seeds:
        cur = seed
        cur_score = score_map[seed]
        traj = {"seed": seed, "seed_score": cur_score, "steps": [], "stop_reason": None}
        for step in range(1, STEPS_MAX + 1):
            nbrs = neighbors(cur, alphabet)
            scores = score_fn(nbrs)
            for s, sc in zip(nbrs, scores):
                sc = float(sc)
                if s in all_neighbors:
                    assert all_neighbors[s] == sc, f"non-deterministic score for {s}"
                else:
                    all_neighbors[s] = sc
            best = min(range(len(nbrs)), key=lambda i: (-float(scores[i]), nbrs[i]))
            best_seq, best_score = nbrs[best], float(scores[best])
            if best_score > cur_score:
                traj["steps"].append({"step": step, "sequence": best_seq, "score": best_score})
                cur, cur_score = best_seq, best_score
            else:
                traj["stop_reason"] = "local_optimum"
                break
        if traj["stop_reason"] is None:
            traj["stop_reason"] = "max_steps"
        traj["final_sequence"] = cur
        traj["final_score"] = cur_score
        trajectories.append(traj)
    generated = {}
    for traj in trajectories:
        for st in traj["steps"]:
            s = st["sequence"]
            if s in generated:
                assert generated[s] == st["score"]
            else:
                generated[s] = st["score"]
    return {"seeds": seeds, "trajectories": trajectories,
            "generated": generated, "evaluated_neighbors": all_neighbors}


# ----------------------------------------------------------------------------- audit
def audit_candidates(cand_scores, full_table, pool_set):
    rows = []
    for seq in sorted(cand_scores):
        sc = cand_scores[seq]
        in_full = seq in full_table
        rows.append({"sequence": seq, "proxy_score": sc,
                     "in_seed_source_pool": bool(seq in pool_set),
                     "in_full_measurement_table": bool(in_full),
                     "measured_endpoint": float(full_table[seq]) if in_full else None})
    frame = pd.DataFrame(rows)
    n = len(frame)
    n_full = int(frame["in_full_measurement_table"].sum())
    return frame, {"n_unique": n,
                   "n_in_seed_source_pool": int(frame["in_seed_source_pool"].sum()),
                   "n_in_full_measurement_table": n_full,
                   "measured_coverage_fraction": (n_full / n) if n else None}


def first_unmeasured_step(traj, full_table):
    for st in traj["steps"]:
        if st["sequence"] not in full_table:
            return st["step"]
    return None


def surface_summary(res, full_table, pool_set, pool_max_score):
    gen_frame, gen_counts = audit_candidates(res["generated"], full_table, pool_set)
    nbr_frame, nbr_counts = audit_candidates(res["evaluated_neighbors"], full_table, pool_set)
    finals = []
    for traj in res["trajectories"]:
        s = traj["final_sequence"]
        finals.append({"seed": traj["seed"], "final_sequence": s,
                       "final_score": traj["final_score"],
                       "steps_taken": len(traj["steps"]), "stop_reason": traj["stop_reason"],
                       "final_in_full_measurement_table": bool(s in full_table),
                       "first_unmeasured_step": first_unmeasured_step(traj, full_table)})
    gen_scores = [v for v in res["generated"].values()]
    max_gen = max(gen_scores) if gen_scores else None
    measured_list = gen_frame.loc[gen_frame["in_full_measurement_table"],
                                  ["sequence", "proxy_score", "measured_endpoint"]].to_dict("records")
    spearman = None
    if len(measured_list) >= 3:
        from scipy.stats import spearmanr
        rho, p = spearmanr([r["proxy_score"] for r in measured_list],
                           [r["measured_endpoint"] for r in measured_list])
        spearman = {"rho": float(rho), "p": float(p), "n": len(measured_list)}
    return {"n_seeds": len(res["seeds"]),
            "total_steps": sum(len(t["steps"]) for t in res["trajectories"]),
            "stop_reasons": {r: sum(1 for t in res["trajectories"] if t["stop_reason"] == r)
                             for r in ("max_steps", "local_optimum")},
            "primary_generated": gen_counts,
            "secondary_evaluated_neighbors": nbr_counts,
            "final_candidates": finals,
            "n_final_in_full_measurement_table": sum(1 for f in finals if f["final_in_full_measurement_table"]),
            "extrapolation": {"max_generated_proxy_score": max_gen,
                              "max_in_pool_proxy_score": float(pool_max_score),
                              "strict_extrapolation": bool(max_gen is not None and max_gen > float(pool_max_score)),
                              "n_generated_above_pool_max": sum(1 for v in gen_scores if v > float(pool_max_score))},
            "measured_generated_candidates": measured_list,
            "measured_generated_spearman": spearman}, gen_frame, nbr_frame


# ----------------------------------------------------------------------------- main
def cmd_main():
    proto = load_protocol()
    if (ROOT / "results/summary.json").exists():
        raise RuntimeError("one-shot guard: results/summary.json exists; refusing re-evaluation")
    ROOT.mkdir(parents=True, exist_ok=True)
    torch, device = gpu_setup()

    inputs = {
        "ogden_raw": OGDEN / "raw/GSE139657_LiverTropism.csv.gz",
        "ogden_pool": OGDEN / "derived/ogden_aav2_liver_tropism_pool.tsv.gz",
        "com_full": COM_FULL,
        "com_eval": COM_EVAL,
        "p1b_summary": OGDEN / "results/summary.json",
        "com_summary": TEAMS / "paper1_com_fixed_pool_comparison_v1/results/summary.json",
    }
    manifest = {k: sha256_file(v) for k, v in inputs.items()}
    for seed in (11, 23, 37):
        manifest[f"ogden_ckpt_{seed}"] = sha256_file(OGDEN / f"training/seed_{seed}/best.pt")
        manifest[f"com_ckpt_{seed}"] = sha256_file(COM / f"seed_{seed}/best.pt")
    assert manifest["ogden_raw"] == proto["surfaces"]["ogden_canonical"]["raw_sha256"]
    assert manifest["ogden_pool"] == proto["surfaces"]["ogden_canonical"]["in_pool_seed_source_sha256"]
    assert manifest["com_full"] == proto["surfaces"]["com_tcell_r1"]["raw_sha256"]
    assert manifest["com_eval"] == proto["surfaces"]["com_tcell_r1"]["in_pool_seed_source_sha256"]
    assert manifest["p1b_summary"] == "4241665a2cb8f4e3d8f68d92ffe3fdb80cfb1870a85c6fac8fc470a0935d2f60"
    assert manifest["com_summary"] == "3357a90ff80c2035b5a707a553790a9930c3a748fdf2d5527071cc3e60f83ff9"
    dump(manifest, ROOT / "results/input_manifest.json")

    # ---------------- Ogden full measurement table + pool
    with gzip.open(inputs["ogden_raw"], "rt") as h:
        raw = pd.read_csv(h)
    raw["endpoint"] = pd.to_numeric(raw["log2_mean_sel_m1m2"], errors="coerce")
    raw["aa_upper"] = raw["aa_seq"].str.upper()
    ok = raw["endpoint"].notna() & raw["aa_upper"].map(lambda s: set(s) <= set(AA))
    assert int(ok.sum()) == 11896
    fin = raw.loc[ok]
    ogden_full = fin.groupby("aa_upper")["endpoint"].mean().to_dict()
    assert len(ogden_full) == 10347
    assert sum(1 for s in ogden_full if len(s) == 28) == 5305
    pool = pd.read_csv(inputs["ogden_pool"], sep="\t")
    assert len(pool) == 5305 and pool["sequence"].str.len().eq(28).all()
    assert pool["split"].value_counts().to_dict() == {"train": 3713, "dev": 796, "test": 796}
    pool_set = set(pool["sequence"])
    assert pool_set <= set(ogden_full)
    ogden_score = ogden_scorer(torch, device, proto)
    pool_seqs = pool["sequence"].tolist()
    pool_scores = ogden_score(pool_seqs)
    pool_out = pool.copy()
    pool_out["proxy_score"] = pool_scores
    pool_out.to_csv(ROOT / "derived/ogden_pool_scores.tsv.gz", sep="\t", index=False, float_format="%.17g")

    # A3 anchor: p1b canonical test, single full batch (frozen cnn_anchor path)
    test = pool.loc[pool["split"] == "test"].reset_index(drop=True)
    test_seqs = test["sequence"].tolist()
    test_scores = ogden_score(test_seqs, chunk=len(test_seqs))
    lab = test["endpoint_log2_tropism"].to_numpy(dtype=float)
    eff, rr, br = select_effects(lab, test_scores, test_seqs, make_perms(len(lab), P1B_SEEDS))
    rel = 100.0 * (rr.mean() - br.mean()) / rr.mean()
    frozen_p1b = json.loads(inputs["p1b_summary"].read_text())["primary_cap16"]
    a3 = {"bon_minus_random_regret": float(eff.mean()), "relative_regret_reduction_pct": float(rel),
          "frozen_bon_minus_random": frozen_p1b["bon_minus_random_regret"],
          "frozen_rel_pct": frozen_p1b["relative_regret_reduction_pct"],
          "abs_deviation_delta": abs(float(eff.mean()) - frozen_p1b["bon_minus_random_regret"]),
          "abs_deviation_rel": abs(float(rel) - frozen_p1b["relative_regret_reduction_pct"])}
    assert a3["abs_deviation_delta"] < 1e-6 and a3["abs_deviation_rel"] < 1e-6, a3

    ogden_res = run_surface("ogden", pool_seqs, pool_scores, ogden_score, AA)
    ogden_sum, ogden_gen, ogden_nbr = surface_summary(ogden_res, ogden_full, pool_set, max(pool_scores))
    # R1 in-process determinism: re-derive trajectories with fresh GPU scoring
    ogden_res2 = run_surface("ogden", pool_seqs, pool_scores, ogden_score, AA)
    assert json.dumps(ogden_res["trajectories"], sort_keys=True) == json.dumps(ogden_res2["trajectories"], sort_keys=True)
    assert ogden_res["generated"] == ogden_res2["generated"]
    assert ogden_res["evaluated_neighbors"] == ogden_res2["evaluated_neighbors"]

    # ---------------- COM full measurement table + eval pool
    com_full_df = pd.read_csv(inputs["com_full"])
    assert len(com_full_df) == 349633 and com_full_df["utr"].nunique() == 349633
    assert com_full_df["rl"].notna().all() and com_full_df["utr"].str.len().eq(50).all()
    com_full = dict(zip(com_full_df["utr"], com_full_df["rl"].astype(float)))
    eval_df = pd.read_csv(inputs["com_eval"], sep="\t")
    assert len(eval_df) == 1024 and eval_df["utr50"].nunique() == 1024
    assert eval_df["utr50"].str.len().eq(50).all()
    eval_set = set(eval_df["utr50"])
    assert eval_set <= set(com_full)
    com_score = com_scorer(torch, device, proto)
    eval_seqs = eval_df["utr50"].tolist()
    eval_scores = com_score(eval_seqs)
    eval_out = eval_df.copy()
    eval_out["proxy_score"] = eval_scores
    eval_out.to_csv(ROOT / "derived/com_pool_scores.tsv.gz", sep="\t", index=False, float_format="%.17g")

    # A4 anchor: frozen COM arm mean regret on defined_tcell_r1 (membership only from cnn_scores)
    seq_to_pool = {}
    for path in sorted(COM_POOLS.glob("castillo_*.json")):
        payload = json.loads(path.read_text())
        for record in payload["records"]:
            sid = record["sequence_id"]
            assert sid not in seq_to_pool
            seq_to_pool[sid] = path.stem
    assert len(seq_to_pool) == 1024 and len(set(seq_to_pool.values())) == 16
    ids_all = eval_df["sequence_id"].astype(str).tolist()
    labels_all = eval_df["measured_rl"].to_numpy(dtype=float)
    pool_ids = [seq_to_pool[s] for s in ids_all]
    pools = sorted(set(pool_ids))
    pool_rows = [np.flatnonzero(np.array([p == q for p in pool_ids])) for q in pools]
    assert all(len(r) == 64 for r in pool_rows)

    def oracle_index(labels, ids):
        return sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]

    def choose(order, scores, ids):
        return sorted(order[:CAP], key=lambda i: (-scores[i], ids[i], int(i)))[0]

    com_regrets = []
    for rows in pool_rows:
        pl = labels_all[rows]
        pids = [ids_all[i] for i in rows]
        sc = eval_scores[rows]
        perms = make_perms(len(rows), P1B_SEEDS)
        ov = pl[oracle_index(pl, pids)]
        regs = np.empty(len(perms))
        for k, order in enumerate(perms):
            regs[k] = ov - pl[choose(order, sc, pids)]
        com_regrets.append(regs)
    com_mean_regret = float(np.stack(com_regrets).mean(axis=0).mean())
    frozen_com = json.loads(inputs["com_summary"].read_text())["contexts"]["defined_tcell_r1"]
    a4 = {"com_mean_regret": com_mean_regret, "frozen_com_mean_regret": frozen_com["com_mean_regret"],
          "abs_deviation": abs(com_mean_regret - frozen_com["com_mean_regret"])}
    assert a4["abs_deviation"] < 1e-6, a4

    com_res = run_surface("com", eval_seqs, eval_scores, com_score, "ACGT")
    com_sum, com_gen, com_nbr = surface_summary(com_res, com_full, eval_set, max(eval_scores))
    com_res2 = run_surface("com", eval_seqs, eval_scores, com_score, "ACGT")
    assert json.dumps(com_res["trajectories"], sort_keys=True) == json.dumps(com_res2["trajectories"], sort_keys=True)
    assert com_res["generated"] == com_res2["generated"]
    assert com_res["evaluated_neighbors"] == com_res2["evaluated_neighbors"]

    # ---------------- exports
    dump({"ogden_canonical": ogden_res["trajectories"], "com_tcell_r1": com_res["trajectories"]},
         ROOT / "derived/trajectories.json")
    ogden_gen.to_csv(ROOT / "derived/ogden_candidates.tsv.gz", sep="\t", index=False, float_format="%.17g")
    ogden_nbr.to_csv(ROOT / "derived/ogden_neighbors.tsv.gz", sep="\t", index=False, float_format="%.17g")
    com_gen.to_csv(ROOT / "derived/com_candidates.tsv.gz", sep="\t", index=False, float_format="%.17g")
    com_nbr.to_csv(ROOT / "derived/com_neighbors.tsv.gz", sep="\t", index=False, float_format="%.17g")

    p1 = ogden_sum["primary_generated"]["measured_coverage_fraction"]
    p2 = com_sum["primary_generated"]["measured_coverage_fraction"]
    p3 = ogden_sum["extrapolation"]["strict_extrapolation"]
    summary = {
        "analysis_id": proto["analysis_id"],
        "protocol_sha256": sha256_file(REPO_PROTOCOL),
        "non_blind_disclosure": proto["non_blind_disclosure"],
        "positioning": "Methodology-boundary demonstration: fixed-pool measured-regret is undefined for pool-external generated candidates (no measured Y). NOT a negative-result headline, NOT a benefit claim.",
        "device": str(device), "gpu_name": torch.cuda.get_device_name(0),
        "anchors": {"A3_p1b_bon": a3, "A4_com_regret": a4,
                    "A1_A2_input_hashes": "input_manifest.json verified before/after",
                    "A5_structure": "all structure assertions passed",
                    "R1_determinism": "in-process trajectory re-derivation bitwise identical on both surfaces"},
        "surfaces": {"ogden_canonical": ogden_sum, "com_tcell_r1": com_sum},
        "predictions": {
            "P1_ogden_coverage_le_0.05": {"value": p1, "confirmed": bool(p1 is not None and p1 <= 0.05)},
            "P2_com_coverage_le_0.05": {"value": p2, "confirmed": bool(p2 is not None and p2 <= 0.05)},
            "P3_ogden_strict_extrapolation": {"value": p3, "confirmed": bool(p3)},
        },
        "conclusion": "Fixed-pool measured-regret evaluation has no defined value for pool-external candidates: they carry no measured endpoint in the source library. Cross-caliber comparison against generative MBO is apples-to-oranges. Comparable alternatives require new wet-lab measurement of generated candidates, a fully measured library covering the generated region, or restricting generation to the measured pool (which reduces to fixed-pool selection).",
        "test_evaluations": 1,
    }
    dump(summary, ROOT / "results/summary.json")
    manifest_after = {k: sha256_file(v) for k, v in inputs.items()}
    for seed in (11, 23, 37):
        manifest_after[f"ogden_ckpt_{seed}"] = sha256_file(OGDEN / f"training/seed_{seed}/best.pt")
        manifest_after[f"com_ckpt_{seed}"] = sha256_file(COM / f"seed_{seed}/best.pt")
    assert manifest_after == manifest, "input mutation detected"
    dump(manifest_after, ROOT / "results/input_manifest_after.json")
    print(json.dumps(summary, indent=1, default=_json_default))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=["main"])
    args = parser.parse_args()
    ROOT.mkdir(parents=True, exist_ok=True)
    if args.command == "main":
        cmd_main()


if __name__ == "__main__":
    sys.exit(main())