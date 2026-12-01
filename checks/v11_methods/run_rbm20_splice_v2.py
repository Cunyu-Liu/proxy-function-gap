#!/usr/bin/env python3
"""RBM20 splice surface v2: power repair via 60/20/20 position-cluster split (frozen protocol).

Re-evaluation of an ALREADY-EVALUATED surface (v1 70/15/15, protocol 52dac222...):
new split / new estimator, NOT blind. Preregistered evaluation-protocol change for power;
prior evaluation disclosed in the protocol. Frozen v1 embeddings reused READ-ONLY
(hash-asserted); CPU-only ridge; RGS v3.1 degeneracy-aware headline gate; success rule
= ESM single-arm esm_minus_random CI95 upper < 0 AND p < 0.05.

Protocol rbm20_splice_v2_frozen_protocol.json must be frozen (SHA-256 record at
paper1_rbm20_splice_v2/protocol/protocol_sha256.txt) BEFORE this script runs.
One-shot guard: refuses to run if results/splice_summary.json already exists.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
V1 = TEAMS / "paper1_rbm20_esm_v1"
ROOT = TEAMS / "paper1_rbm20_splice_v2"
SEEDS = list(range(20261400, 20261600))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {a: i for i, a in enumerate(AA)}
ROUND_DECIMALS = 9
SALT = "20261201rbm20v2"
OFFSET = 838
DOMAIN_LEN = 107
JITTER_SEED = 20261202
PERM_SEED = 20261203
DEGEN_THRESHOLD = 0.5


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def read_fasta(path):
    lines = Path(path).read_text().splitlines()
    return "".join(l.strip() for l in lines if l and not l.startswith(">"))


def load_protocol():
    protocol_path = Path(__file__).resolve().parent / "rbm20_splice_v2_frozen_protocol.json"
    protocol = json.loads(protocol_path.read_text())
    assert protocol["analysis_id"] == "paper1_rbm20_splice_v2"
    recorded = ROOT / "protocol/protocol_sha256.txt"
    digest = sha256(protocol_path)
    assert recorded.exists(), "protocol freeze record missing; freeze BEFORE compute"
    assert recorded.read_text().strip() == digest, "protocol changed after freeze"
    inp = protocol["inputs_readonly"]
    assert sha256(V1 / inp["embeddings_union_npz"]["path"]) == inp["embeddings_union_npz"]["sha256"], "frozen embeddings changed"
    assert sha256(V1 / "derived" / inp["union_sequences"]["file"]) == inp["union_sequences"]["sha256"], "union sequences changed"
    assert sha256(V1 / inp["reference_fasta"]["file"]) == inp["reference_fasta"]["sha256"], "reference fasta changed"
    cfg = protocol["surface"]
    assert sha256(V1 / "derived" / cfg["derived_file"]) == cfg["derived_sha256"], "derived artifact changed"
    v1_recorded = (V1 / "protocol/protocol_sha256.txt").read_text().strip()
    assert v1_recorded == protocol["freeze_history"][0]["sha256"], "v1 freeze record mismatch"
    return protocol, digest


def load_ref(protocol):
    ref = read_fasta(V1 / protocol["inputs_readonly"]["reference_fasta"]["file"])
    assert len(ref) == protocol["inputs_readonly"]["reference_fasta"]["length"]
    assert hashlib.sha256(ref.encode()).hexdigest() == protocol["inputs_readonly"]["reference_fasta"]["sequence_sha256"]
    assert ref[OFFSET:OFFSET + DOMAIN_LEN] == protocol["inputs_readonly"]["reference_fasta"]["domain_sequence"]
    return ref


def load_surface(protocol, ref):
    cfg = protocol["surface"]
    frame = pd.read_csv(V1 / "derived" / cfg["derived_file"], sep="\t", float_precision="round_trip")
    assert len(frame) == cfg["n"]
    assert frame["pos"].nunique() == cfg["positions"]
    for r in frame.itertuples():
        assert int(r.pos_local) + OFFSET == int(r.pos)
        assert ref[int(r.pos) - 1] == r.ref, f"ref mismatch {r.hgvs}"
        assert r.sequence == ref[:int(r.pos) - 1] + r.alt + ref[int(r.pos):], f"sequence inconsistency {r.hgvs}"
    return frame


def make_split(frame, cfg):
    positions = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{SALT}:{p}".encode()).hexdigest())
    n = len(positions)
    n_train = int(round(n * 0.6))
    n_dev = int(round(n * 0.2))
    train_p = set(positions[:n_train])
    dev_p = set(positions[n_train:n_train + n_dev])
    train_mask = frame["pos"].isin(train_p).to_numpy()
    dev_mask = frame["pos"].isin(dev_p).to_numpy()
    test_mask = ~(train_mask | dev_mask)
    got = {"train_positions": len(train_p), "dev_positions": len(dev_p),
           "test_positions": int(frame.loc[test_mask, "pos"].nunique()),
           "train_variants": int(train_mask.sum()), "dev_variants": int(dev_mask.sum()),
           "test_variants": int(test_mask.sum())}
    assert got == cfg["expected_split"], f"split mismatch: {got}"
    return train_mask, dev_mask, test_mask


def load_union_embeddings(protocol):
    inp = protocol["inputs_readonly"]
    union = pd.read_csv(V1 / "derived" / inp["union_sequences"]["file"], sep="\t")
    assert len(union) == inp["union_sequences"]["n"]
    emb = np.load(V1 / inp["embeddings_union_npz"]["path"], allow_pickle=False)
    assert np.array_equal(emb["pos"], union["pos"].to_numpy())
    assert np.array_equal(emb["hgvs"], union["hgvs"].to_numpy(dtype=str))
    assert emb["X_esm"].shape == (1882, 640)
    return emb


def onehot_domain(frame, ref):
    dom_wt = ref[OFFSET:OFFSET + DOMAIN_LEN]
    x = np.zeros((len(frame), DOMAIN_LEN * 20), dtype=np.float64)
    for i, r in enumerate(frame.itertuples()):
        lp = int(r.pos_local)
        s = dom_wt[:lp - 1] + r.alt + dom_wt[lp:]
        for j, ch in enumerate(s):
            x[i, j * 20 + AA_TO_INT[ch]] = 1.0
    return x


def ridge_fit(features, labels, alpha):
    gram = features.T @ features + alpha * np.eye(features.shape[1])
    return np.linalg.solve(gram, features.T @ labels)


def select_alpha(features, labels, train_positions):
    rank = np.asarray([hashlib.sha256(f"{SALT}_sub:{p}".encode()).hexdigest() for p in train_positions])
    order = np.argsort(rank, kind="stable")
    cut = int(0.8 * len(order))
    best_alpha, best_mse = None, float("inf")
    for alpha in ALPHAS:
        w = ridge_fit(features[order[:cut]], labels[order[:cut]], alpha)
        mse = float(np.mean((features[order[cut:]] @ w - labels[order[cut:]]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    return best_alpha, best_mse


def tie_robust(scores):
    return np.round(scores, ROUND_DECIMALS)


def tail_recall(labels, scores, ids):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    proxy_top = set(sorted(range(n), key=lambda i: (-scores[i], ids[i], i))[:k])
    true_top = set(sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[:k])
    return len(proxy_top & true_top) / k


def oracle_index(labels, ids):
    return sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]


def choose(order, scores, ids, cap=16):
    if scores is None:
        return int(order[0])
    return sorted(order[:cap], key=lambda i: (-scores[i], ids[i], int(i)))[0]


def selected_regrets(labels, scores, ids, perms):
    oracle_value = labels[oracle_index(labels, ids)]
    regrets = np.empty(len(perms))
    chosen = np.empty(len(perms), dtype=int)
    for k, order in enumerate(perms):
        idx = choose(order, scores, ids, 16)
        chosen[k] = idx
        regrets[k] = oracle_value - labels[idx]
    return regrets, chosen


def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def sign_p(values, replicates):
    return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                            ((values <= 0).sum() + 1) / (replicates + 1)))


def spearman(a, b):
    ra = pd.Series(a).rank().to_numpy()
    rb = pd.Series(b).rank().to_numpy()
    ra = ra - ra.mean()
    rb = rb - rb.mean()
    denom = float(np.sqrt((ra ** 2).sum() * (rb ** 2).sum()))
    return float((ra * rb).sum() / denom) if denom > 0 else 0.0


def degeneracy(scores):
    s9 = np.round(scores, 9)
    vals, counts = np.unique(s9, return_counts=True)
    n = len(scores)
    max_frac = float(counts.max() / n)
    return {"n_dev": int(n), "n_unique9": int(len(vals)), "unique_ratio9": float(len(vals) / n),
            "max_tie_group9": int(counts.max()), "max_tie_frac9": max_frac,
            "degenerate": bool(max_frac >= DEGEN_THRESHOLD)}


def main():
    if (ROOT / "results/splice_summary.json").exists():
        print("ONE_SHOT_GUARD: splice_summary.json exists; second test evaluation forbidden", flush=True)
        sys.exit(2)
    protocol, digest = load_protocol()
    print(f"protocol frozen sha256={digest}", flush=True)
    cfg = protocol["surface"]
    ref = load_ref(protocol)
    frame = load_surface(protocol, ref)
    train_mask, dev_mask, test_mask = make_split(frame, cfg)
    emb = load_union_embeddings(protocol)
    umap = {h: i for i, h in enumerate(emb["hgvs"].tolist())}
    assert set(frame["hgvs"]) <= set(umap), "surface variants missing from union embeddings"
    uidx = np.asarray([umap[h] for h in frame["hgvs"]], dtype=int)
    X_esm64 = emb["X_esm"][uidx].astype(np.float64)
    wt_logprob = emb["wt_masked_logprob"]
    X_oh = onehot_domain(frame, ref)
    y = frame["score"].to_numpy(dtype=float)
    ids_all = frame["hgvs"].astype(str).tolist()
    pos_all = frame["pos"].tolist()

    train_pos_list = frame.loc[train_mask, "pos"].tolist()
    alpha_esm, mse_esm = select_alpha(X_esm64[train_mask], y[train_mask], train_pos_list)
    alpha_oh, mse_oh = select_alpha(X_oh[train_mask], y[train_mask], train_pos_list)
    w_esm = ridge_fit(X_esm64[train_mask], y[train_mask], alpha_esm)
    w_oh = ridge_fit(X_oh[train_mask], y[train_mask], alpha_oh)
    s_esm_raw = X_esm64 @ w_esm
    s_oh_raw = X_oh @ w_oh
    s_esm = tie_robust(s_esm_raw)
    s_oh = tie_robust(s_oh_raw)
    print(f"alpha esm={alpha_esm} onehot={alpha_oh}; subval mse {mse_esm:.5f}/{mse_oh:.5f}", flush=True)

    dev_labels = y[dev_mask]
    dev_ids = [ids_all[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [order_for_seed(len(dev_labels), s) for s in SEEDS]
    esm_recall = tail_recall(dev_labels, s_esm[dev_mask], dev_ids)
    oh_recall = tail_recall(dev_labels, s_oh[dev_mask], dev_ids)
    esm_dev = float(selected_regrets(dev_labels, s_esm[dev_mask], dev_ids, dev_perms)[0].mean())
    oh_dev = float(selected_regrets(dev_labels, s_oh[dev_mask], dev_ids, dev_perms)[0].mean())
    gate_v1 = bool(esm_recall > oh_recall and esm_dev < oh_dev)
    deg_esm = degeneracy(s_esm_raw[dev_mask])
    deg_oh = degeneracy(s_oh_raw[dev_mask])
    if deg_esm["degenerate"] and deg_oh["degenerate"]:
        trusts, rule = False, "both_degenerate_reject"
    elif deg_esm["degenerate"]:
        trusts, rule = False, "primary_degenerate_trust_fallback"
    elif deg_oh["degenerate"]:
        trusts, rule = True, "fallback_degenerate_trust_primary"
    else:
        trusts, rule = gate_v1, "both_non_degenerate_frozen_v1_dual"
    print(f"gate v3.1: trusts_esm={trusts} rule={rule} (v1 dual on new dev={gate_v1})", flush=True)

    test_labels = y[test_mask]
    test_ids = [ids_all[i] for i in np.flatnonzero(test_mask)]
    test_pos = [pos_all[i] for i in np.flatnonzero(test_mask)]
    test_perms = [order_for_seed(len(test_labels), s) for s in SEEDS]
    rgs_scores = s_esm[test_mask] if trusts else s_oh[test_mask]
    arms = {"esm": s_esm[test_mask], "onehot": s_oh[test_mask], "random": None, "rgs": rgs_scores}
    arm_regrets, arm_chosen = {}, {}
    for nm_arm, sc in arms.items():
        arm_regrets[nm_arm], arm_chosen[nm_arm] = selected_regrets(test_labels, sc, test_ids, test_perms)

    plist = sorted(set(test_pos))
    prows = [np.asarray([i for i, p in enumerate(test_pos) if p == pl], dtype=int) for pl in plist]
    rng = np.random.default_rng(cfg["bootstrap_seed"])
    replicates = protocol["evaluation"]["bootstrap"]["replicates"]
    boot = {a: np.empty(replicates) for a in arms}
    for b in range(replicates):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = test_labels[idx]
        bids = [f"{test_ids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = [order_for_seed(len(bl), s) for s in SEEDS]
        for a, sc_full in arms.items():
            sc = None if sc_full is None else sc_full[idx]
            boot[a][b] = selected_regrets(bl, sc, bids, bperms)[0].mean()
        if b % 500 == 0:
            print(f"bootstrap {b}/{replicates}", flush=True)

    random_regret = float(arm_regrets["random"].mean())

    def arm_summary(a):
        reg = float(arm_regrets[a].mean())
        return {"mean_regret": reg,
                "relative_regret_reduction_pct": 100.0 * (random_regret - reg) / random_regret,
                "regret_ci95": [float(v) for v in np.percentile(boot[a], [2.5, 97.5])]}

    def contrast(a, b):
        point = float(arm_regrets[b].mean() - arm_regrets[a].mean())
        dist = boot[b] - boot[a]
        ci = [float(v) for v in np.percentile(dist, [2.5, 97.5])]
        p = sign_p(dist, replicates)
        return {"delta": point, "ci95": ci, "p": float(p),
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    def r2(scores, labels):
        ss_res = float(((labels - scores) ** 2).sum())
        ss_tot = float(((labels - labels.mean()) ** 2).sum())
        return 1.0 - ss_res / ss_tot

    diag = {
        "distinct_dev_scores": {
            a: {"raw": int(np.unique(sc).size), "round9": int(np.unique(np.round(sc, 9)).size)}
            for a, sc in [("esm", s_esm_raw[dev_mask]), ("onehot", s_oh_raw[dev_mask])]},
        "distinct_test_scores": {
            a: {"raw": int(np.unique(sc).size), "round9": int(np.unique(np.round(sc, 9)).size)}
            for a, sc in [("esm", s_esm_raw[test_mask]), ("onehot", s_oh_raw[test_mask])]},
        "dev_degeneracy_audit_v3_1": {"esm": deg_esm, "onehot": deg_oh, "threshold": DEGEN_THRESHOLD},
        "test_r2": {"esm": r2(s_esm_raw[test_mask], test_labels),
                    "onehot": r2(s_oh_raw[test_mask], test_labels)},
        "test_spearman": {"esm": spearman(s_esm_raw[test_mask], test_labels),
                          "onehot": spearman(s_oh_raw[test_mask], test_labels)},
        "dev_tail_recall_tie_robust": {"esm": esm_recall, "onehot": oh_recall},
    }
    perturb = {"esm_arm": {}, "rgs_arm": {}}
    for jitter in [0.0, 1e-12, 1e-10]:
        jr = np.random.default_rng(JITTER_SEED)
        if jitter == 0.0:
            sc_esm_j, sc_oh_j = s_esm_raw[test_mask], s_oh_raw[test_mask]
        else:
            sc_esm_j = s_esm_raw[test_mask] + jr.uniform(-jitter, jitter, size=int(test_mask.sum()))
            sc_oh_j = s_oh_raw[test_mask] + jr.uniform(-jitter, jitter, size=int(test_mask.sum()))
        rgs_j = sc_esm_j if trusts else sc_oh_j
        for key, sc_j in [("esm_arm", sc_esm_j), ("rgs_arm", rgs_j)]:
            reg_j = float(selected_regrets(test_labels, sc_j, test_ids, test_perms)[0].mean())
            perturb[key][str(jitter)] = {"mean_regret": reg_j,
                                         "relative_regret_reduction_pct": 100.0 * (random_regret - reg_j) / random_regret}
    diag["perturbation_table_raw_caliber"] = perturb

    pos_regret = {a: np.zeros(len(plist)) for a in ["random", "esm"]}
    pos_count = np.zeros(len(plist))
    pindex = {p: k for k, p in enumerate(plist)}
    for k in range(len(SEEDS)):
        for a in ["random", "esm"]:
            idx = arm_chosen[a][k]
            pos_regret[a][pindex[test_pos[idx]]] += arm_regrets[a][k]
    for p in test_pos:
        pos_count[pindex[p]] += 1
    per_pos_random = pos_regret["random"] / len(SEEDS)
    per_pos_esm = pos_regret["esm"] / len(SEEDS)
    per_pos_reduction = per_pos_random - per_pos_esm
    coverage = np.asarray([wt_logprob[p - 1] for p in plist], dtype=float)
    rho = spearman(per_pos_reduction, coverage)
    prng = np.random.default_rng(PERM_SEED)
    nperm = 10000
    perm_rhos = np.empty(nperm)
    for t in range(nperm):
        perm_rhos[t] = spearman(per_pos_reduction, prng.permutation(coverage))
    perm_p = float((np.abs(perm_rhos) >= abs(rho)).sum() + 1) / (nperm + 1)
    predictability = {
        "proxy": "ESM2 WT masked-marginal log-probability per position, full-length context (frozen v1 npz)",
        "outcome": "per-test-position mean regret reduction (random - esm) over 200 seeds",
        "n_positions": len(plist),
        "spearman_rho": rho, "permutation_p_two_sided": perm_p, "n_permutations": nperm,
        "preregistered_direction": "positive (better evolutionary coverage -> larger benefit)",
        "direction_confirmed": bool(rho > 0 and perm_p < 0.05),
        "per_position": [{"pos": int(p), "n_variants": int(pos_count[k]),
                          "wt_masked_logprob": float(coverage[k]),
                          "mean_random_regret": float(per_pos_random[k]),
                          "mean_esm_regret": float(per_pos_esm[k]),
                          "regret_reduction": float(per_pos_reduction[k])} for k, p in enumerate(plist)],
    }

    esm_contrast = contrast("random", "esm")
    rgs_contrast = contrast("random", "rgs")
    esm_sig = bool(esm_contrast["ci95"][1] < 0 and esm_contrast["p"] < 0.05)
    rgs_sig = bool(rgs_contrast["ci95"][1] < 0 and rgs_contrast["p"] < 0.05)
    summary = {
        "analysis_id": "paper1_rbm20_splice_v2", "surface": "splice", "role": cfg["role"],
        "mavedb_urn": cfg["mavedb_urn"], "endpoint": cfg["endpoint"],
        "protocol_sha256": digest,
        "caliber": "tie-robust primary: scores rounded to 1e-9; tail recall and BoN tie-break by (hgvs, row index)",
        "prior_evaluation_disclosure": "PREVIOUSLY EVALUATED under v1 70/15/15 (protocol 52dac222...): ESM 8.3590% p=0.17077 ns (16 test clusters, underpowered); RGS-v1 apparent 12.9353% p=0.04999 = degenerate one-hot id artifact. v2 = new 60/20/20 split / new estimator, NOT blind; preregistered power-motivated evaluation-protocol change.",
        "v1_reference": {"protocol_sha256": protocol["freeze_history"][0]["sha256"],
                         "esm_reduction_pct": 8.359008638801855, "esm_p": 0.17076584683063387,
                         "test_positions": 16, "test_variants": 294},
        "variants": len(frame), "train_variants": int(train_mask.sum()),
        "dev_variants": int(dev_mask.sum()), "test_variants": int(test_mask.sum()),
        "positions": {"train": cfg["expected_split"]["train_positions"],
                      "dev": cfg["expected_split"]["dev_positions"], "test": len(plist)},
        "alpha": {"esm": alpha_esm, "onehot": alpha_oh},
        "subval_mse": {"esm": mse_esm, "onehot": mse_oh},
        "gate_v3_1": {"degeneracy_esm": deg_esm, "degeneracy_onehot": deg_oh,
                      "rule_applied": rule, "trusts_esm": bool(trusts),
                      "frozen_v1_dual_on_new_dev": gate_v1},
        "gate_v1_diagnostic": {"esm_tail_recall": esm_recall, "onehot_tail_recall": oh_recall,
                               "esm_dev_regret": esm_dev, "onehot_dev_regret": oh_dev,
                               "trusts_esm": gate_v1},
        "arms": {a: arm_summary(a) for a in arms},
        "contrasts": {
            "rgs_minus_random": rgs_contrast,
            "esm_minus_random": esm_contrast,
            "onehot_minus_random": contrast("random", "onehot"),
            "rgs_minus_onehot": contrast("onehot", "rgs"),
            "rgs_minus_esm": contrast("esm", "rgs"),
        },
        "gate_selected_better_arm": bool(
            (trusts and arm_regrets["esm"].mean() <= arm_regrets["onehot"].mean())
            or (not trusts and arm_regrets["onehot"].mean() <= arm_regrets["esm"].mean())),
        "significant_benefit_esm": esm_sig,
        "significant_benefit_rgs": rgs_sig,
        "success_rule": "ESM arm esm_minus_random CI95 upper < 0 AND p < 0.05 (preregistered task rule)",
        "random_regret_mean": random_regret,
        "test_evaluations": 1,
        "diagnostics": diag,
        "predictability_q4": {k: v for k, v in predictability.items() if k != "per_position"},
        "compute": "CPU-only: frozen v1 embeddings reused read-only (hash-asserted); ridge closed form numpy float64",
    }
    res = ROOT / "results"
    dump_json(summary, res / "splice_summary.json")
    dump_json(predictability, res / "splice_predictability.json")
    np.savez(res / "splice_test_scores.npz",
             test_labels=test_labels, test_ids=np.asarray(test_ids), test_pos=np.asarray(test_pos),
             s_esm=s_esm_raw[test_mask], s_onehot=s_oh_raw[test_mask],
             dev_labels=dev_labels, dev_ids=np.asarray(dev_ids),
             s_esm_dev=s_esm_raw[dev_mask], s_onehot_dev=s_oh_raw[dev_mask])
    headline = {
        "surface": "splice",
        "esm_reduction_pct": summary["arms"]["esm"]["relative_regret_reduction_pct"],
        "esm_minus_random": esm_contrast,
        "significant_benefit_esm": esm_sig,
        "rgs_v3_1_trusts_esm": bool(trusts),
        "rgs_reduction_pct": summary["arms"]["rgs"]["relative_regret_reduction_pct"],
        "significant_benefit_rgs": rgs_sig,
        "promotion": "RBM20 splice upgraded from underpowered-null boundary to benefit surface (with non-blind disclosure)" if esm_sig
                     else "RBM20 splice remains a boundary; honest null recorded",
        "mandatory_disclosure": "previously evaluated under 70/15/15 (v1); v2 new split / new estimator; NOT a blind test",
    }
    dump_json(headline, res / "headline.json")
    print(json.dumps(summary, indent=1), flush=True)
    print(json.dumps(headline, indent=1), flush=True)
    print("RBM20_SPLICE_V2_RUN_COMPLETE", flush=True)


if __name__ == "__main__":
    main()