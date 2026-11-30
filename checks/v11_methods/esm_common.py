#!/usr/bin/env python3
"""Shared execution library for the ESM2 frozen-embedding external-benefit surfaces.

New model family (ESM2 pretrained protein LM embeddings + ridge head) on the SAME
read-only position-cluster splits as the ridge v1 surfaces. Primary evaluation caliber
is tie-robust (scores rounded to 1e-9, deterministic (hgvs, row index) tie-breaks in
both tail recall and BoN). Protocol frozen (SHA-256) before any compute.

Honest disclosure: the test split was already evaluated once by ridge v1
(GBA1_RAD51D_EXTERNAL_20261130.md). This is a new model family / new estimator,
NOT a blind test. All design choices are fixed a priori in the frozen protocol.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
SEEDS = list(range(20261130, 20261330))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {a: i for i, a in enumerate(AA)}
ROUND_DECIMALS = 9

CONFIGS = {
    "gba1": {
        "analysis_id": "paper1_gba1_esm_v1",
        "protocol_name": "gba1_esm_frozen_protocol.json",
        "derived_rel": "paper1_gba1_external_v1/derived/gba1_derived.tsv.gz",
        "derived_sha256": "e9fc9e8e757fb5cf09775323e76197e7072e4e4f7035e21b19a9d12b10adbb4b",
        "ref_sha256": "38e97d50880fc5ed6f0b961be3eff31062d9e7c8ddaa271c5384bb59ca0ce846",
        "salt": "20261130gba1",
        "expected_n": 9886,
        "expected_positions": 536,
        "expected_split": {"train_positions": 375, "dev_positions": 80, "test_positions": 81,
                           "train_variants": 6908, "dev_variants": 1469, "test_variants": 1509},
        "bootstrap_seed": 20261131,
    },
    "rad51d": {
        "analysis_id": "paper1_rad51d_esm_v1",
        "protocol_name": "rad51d_esm_frozen_protocol.json",
        "derived_rel": "paper1_rad51d_external_v1/derived/rad51d_derived.tsv.gz",
        "derived_sha256": "b6baeb8e0d6587df5b1e2e9d3f747d83ea9fe80cff055653b61e893905e49c3a",
        "ref_sha256": "f2939789a24de9a38805f84db91e7d8e992ea7f3bc620c68d361ac25eaa3c537",
        "salt": "20261130rad51d",
        "expected_n": 6205,
        "expected_positions": 328,
        "expected_split": {"train_positions": 230, "dev_positions": 49, "test_positions": 49,
                           "train_variants": 4350, "dev_variants": 927, "test_variants": 928},
        "bootstrap_seed": 20261132,
    },
}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def load_surface(cfg):
    derived = TEAMS / cfg["derived_rel"]
    assert sha256(derived) == cfg["derived_sha256"], "derived artifact changed (must be read-only reuse)"
    frame = pd.read_csv(derived, sep="\t")
    assert len(frame) == cfg["expected_n"]
    assert frame["pos"].nunique() == cfg["expected_positions"]
    wt = {}
    for r in frame.itertuples():
        p = int(r.pos)
        if p in wt:
            assert wt[p] == r.ref, f"inconsistent ref at {p}"
        else:
            wt[p] = r.ref
        assert r.sequence[p - 1] == r.alt
    assert sorted(wt) == list(range(1, cfg["expected_positions"] + 1))
    ref = "".join(wt[p] for p in range(1, cfg["expected_positions"] + 1))
    assert hashlib.sha256(ref.encode()).hexdigest() == cfg["ref_sha256"], "WT reconstruction mismatch"
    for r in frame.itertuples():
        assert r.sequence == ref[:r.pos - 1] + r.alt + ref[r.pos:], f"sequence inconsistency {r.hgvs}"
    return frame, ref


def make_split(frame, cfg):
    salt = cfg["salt"]
    positions = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    n = len(positions)
    n_train = int(round(n * 0.7))
    n_dev = int(round(n * 0.15))
    train_p = set(positions[:n_train])
    dev_p = set(positions[n_train:n_train + n_dev])
    train_mask = frame["pos"].isin(train_p).to_numpy()
    dev_mask = frame["pos"].isin(dev_p).to_numpy()
    test_mask = ~(train_mask | dev_mask)
    got = {"train_positions": len(train_p), "dev_positions": len(dev_p),
           "test_positions": int(frame.loc[test_mask, "pos"].nunique()),
           "train_variants": int(train_mask.sum()), "dev_variants": int(dev_mask.sum()),
           "test_variants": int(test_mask.sum())}
    assert got == cfg["expected_split"], f"split mismatch vs ridge v1: {got}"
    return train_mask, dev_mask, test_mask


def extract_embeddings(frame, ref, cfg, protocol, out_npz):
    import torch
    from transformers import EsmTokenizer, EsmModel, EsmForMaskedLM
    assert torch.cuda.is_available(), "CUDA required; CPU silent downgrade is forbidden"
    torch.manual_seed(0)
    model_id = protocol["model"]["hf_id"]
    tok = EsmTokenizer.from_pretrained(model_id)
    model = EsmModel.from_pretrained(model_id, torch_dtype=torch.float32).to("cuda").eval()
    lm_model = EsmForMaskedLM.from_pretrained(model_id, torch_dtype=torch.float32).to("cuda").eval()
    dim = model.config.hidden_size
    assert dim == protocol["model"]["embedding_dim"]
    assert model.config.num_hidden_layers == protocol["model"]["num_layers"]
    device = "cuda"
    batch = protocol["model"]["batch_size"]
    seqs = frame["sequence"].tolist()
    poss = frame["pos"].to_numpy(dtype=int)
    n = len(seqs)
    h_mut = np.zeros((n, dim), dtype=np.float32)
    with torch.no_grad():
        for start in range(0, n, batch):
            chunk = seqs[start:start + batch]
            enc = tok(chunk, return_tensors="pt", padding=True).to(device)
            hidden = model(**enc).last_hidden_state
            for j in range(len(chunk)):
                p = int(poss[start + j])
                assert int(enc["input_ids"][j, p]) == tok.convert_tokens_to_ids(frame.iloc[start + j]["alt"])
                h_mut[start + j] = hidden[j, p].float().cpu().numpy()
            if (start // batch) % 50 == 0:
                print(f"embed {start + len(chunk)}/{n}", flush=True)
        enc = tok([ref], return_tensors="pt").to(device)
        h_wt = model(**enc).last_hidden_state[0, 1:len(ref) + 1].float().cpu().numpy()
        masked_seqs = [ref[:p] + tok.mask_token + ref[p + 1:] for p in range(len(ref))]
        wt_logprob = np.zeros(len(ref), dtype=np.float32)
        for start in range(0, len(ref), batch):
            chunk = masked_seqs[start:start + batch]
            enc = tok(chunk, return_tensors="pt", padding=True).to(device)
            logits = lm_model(**enc).logits
            lp = torch.log_softmax(logits.float(), dim=-1)
            for j in range(len(chunk)):
                p = start + j
                aa_id = tok.convert_tokens_to_ids(ref[p])
                wt_logprob[p] = lp[j, p + 1, aa_id].cpu().item()
    X = np.concatenate([h_mut, h_mut - h_wt[poss - 1]], axis=1).astype(np.float32)
    np.savez(out_npz, X_esm=X, h_wt=h_wt, wt_masked_logprob=wt_logprob,
             pos=poss, hgvs=frame["hgvs"].to_numpy(dtype=str))
    print(f"embeddings saved {out_npz} X{X.shape}", flush=True)
    return X, wt_logprob


def onehot(seqs, maxlen):
    x = np.zeros((len(seqs), maxlen * 20), dtype=np.float64)
    for i, s in enumerate(seqs):
        for j, ch in enumerate(s):
            x[i, j * 20 + AA_TO_INT[ch]] = 1.0
    return x


def ridge_fit(features, labels, alpha):
    gram = features.T @ features + alpha * np.eye(features.shape[1])
    return np.linalg.solve(gram, features.T @ labels)


def select_alpha(features, labels, train_positions, salt):
    rank = np.asarray([hashlib.sha256(f"{salt}_sub:{p}".encode()).hexdigest() for p in train_positions])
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


def run_surface(surface):
    cfg = CONFIGS[surface]
    root = TEAMS / cfg["analysis_id"]
    protocol_path = Path(__file__).resolve().parent / cfg["protocol_name"]
    protocol = json.loads(protocol_path.read_text())
    assert protocol["analysis_id"] == cfg["analysis_id"]
    recorded = root / "protocol/protocol_sha256.txt"
    digest = sha256(protocol_path)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol changed after freeze"
    else:
        recorded.parent.mkdir(parents=True, exist_ok=True)
        recorded.write_text(digest + "\n")
    for name, want in protocol["model"]["weight_sha256"].items():
        from huggingface_hub import try_to_load_from_cache
        cached = try_to_load_from_cache(protocol["model"]["hf_id"], name)
        assert cached and sha256(cached) == want, f"model weight changed: {name}"

    frame, ref = load_surface(cfg)
    train_mask, dev_mask, test_mask = make_split(frame, cfg)
    y = frame["score"].to_numpy(dtype=float)
    ids_all = frame["hgvs"].astype(str).tolist()
    pos_all = frame["pos"].tolist()

    emb_npz = root / "results/embeddings.npz"
    if emb_npz.exists():
        cached = np.load(emb_npz, allow_pickle=False)
        X_esm = cached["X_esm"]
        wt_logprob = cached["wt_masked_logprob"]
        assert np.array_equal(cached["pos"], frame["pos"].to_numpy())
        print("reusing cached embeddings", flush=True)
    else:
        X_esm, wt_logprob = extract_embeddings(frame, ref, cfg, protocol, emb_npz)
    X_esm64 = X_esm.astype(np.float64)
    X_oh = onehot(frame["sequence"].tolist(), len(ref))

    salt = cfg["salt"]
    train_pos_list = frame.loc[train_mask, "pos"].tolist()
    alpha_esm, mse_esm = select_alpha(X_esm64[train_mask], y[train_mask], train_pos_list, salt)
    alpha_oh, mse_oh = select_alpha(X_oh[train_mask], y[train_mask], train_pos_list, salt)
    w_esm = ridge_fit(X_esm64[train_mask], y[train_mask], alpha_esm)
    w_oh = ridge_fit(X_oh[train_mask], y[train_mask], alpha_oh)
    s_esm_raw = X_esm64 @ w_esm
    s_oh_raw = X_oh @ w_oh
    s_esm = tie_robust(s_esm_raw)
    s_oh = tie_robust(s_oh_raw)

    dev_labels = y[dev_mask]
    dev_ids = [ids_all[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [order_for_seed(len(dev_labels), s) for s in SEEDS]
    esm_recall = tail_recall(dev_labels, s_esm[dev_mask], dev_ids)
    oh_recall = tail_recall(dev_labels, s_oh[dev_mask], dev_ids)
    esm_dev = float(selected_regrets(dev_labels, s_esm[dev_mask], dev_ids, dev_perms)[0].mean())
    oh_dev = float(selected_regrets(dev_labels, s_oh[dev_mask], dev_ids, dev_perms)[0].mean())
    gate_trusts = bool(esm_recall > oh_recall and esm_dev < oh_dev)

    test_labels = y[test_mask]
    test_ids = [ids_all[i] for i in np.flatnonzero(test_mask)]
    test_pos = [pos_all[i] for i in np.flatnonzero(test_mask)]
    test_perms = [order_for_seed(len(test_labels), s) for s in SEEDS]
    rgs_scores = s_esm[test_mask] if gate_trusts else s_oh[test_mask]
    arms = {"esm": s_esm[test_mask], "onehot": s_oh[test_mask], "random": None, "rgs": rgs_scores}
    arm_regrets, arm_chosen = {}, {}
    for nm, sc in arms.items():
        arm_regrets[nm], arm_chosen[nm] = selected_regrets(test_labels, sc, test_ids, test_perms)

    plist = sorted(set(test_pos))
    prows = [np.asarray([i for i, p in enumerate(test_pos) if p == pl], dtype=int) for pl in plist]
    rng = np.random.default_rng(cfg["bootstrap_seed"])
    replicates = protocol["evaluation"]["bootstrap"]["replicates"]
    boot = {nm: np.empty(replicates) for nm in arms}
    for b in range(replicates):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = test_labels[idx]
        bids = [f"{test_ids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = [order_for_seed(len(bl), s) for s in SEEDS]
        for nm, sc_full in arms.items():
            sc = None if sc_full is None else sc_full[idx]
            boot[nm][b] = selected_regrets(bl, sc, bids, bperms)[0].mean()
        if b % 500 == 0:
            print(f"bootstrap {b}/{replicates}", flush=True)

    random_regret = float(arm_regrets["random"].mean())

    def arm_summary(nm):
        reg = float(arm_regrets[nm].mean())
        return {"mean_regret": reg,
                "relative_regret_reduction_pct": 100.0 * (random_regret - reg) / random_regret,
                "regret_ci95": [float(v) for v in np.percentile(boot[nm], [2.5, 97.5])]}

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
        "distinct_test_scores": {
            nm: {"raw": int(np.unique(sc).size) if sc is not None else None,
                 "round9": int(np.unique(np.round(sc, 9)).size) if sc is not None else None}
            for nm, sc in [("esm", s_esm_raw[test_mask]), ("onehot", s_oh_raw[test_mask])]},
        "test_r2": {"esm": r2(s_esm_raw[test_mask], test_labels),
                    "onehot": r2(s_oh_raw[test_mask], test_labels)},
        "test_spearman": {"esm": spearman(s_esm_raw[test_mask], test_labels),
                          "onehot": spearman(s_oh_raw[test_mask], test_labels)},
        "dev_tail_recall_tie_robust": {"esm": esm_recall, "onehot": oh_recall},
    }
    perturb = {}
    for jitter in [0.0, 1e-12, 1e-10]:
        jr = np.random.default_rng(20261134)
        if jitter == 0.0:
            sc_esm_j, sc_oh_j = s_esm_raw[test_mask], s_oh_raw[test_mask]
        else:
            sc_esm_j = s_esm_raw[test_mask] + jr.uniform(-jitter, jitter, size=int(test_mask.sum()))
            sc_oh_j = s_oh_raw[test_mask] + jr.uniform(-jitter, jitter, size=int(test_mask.sum()))
        rgs_j = sc_esm_j if gate_trusts else sc_oh_j
        reg_j = float(selected_regrets(test_labels, rgs_j, test_ids, test_perms)[0].mean())
        perturb[str(jitter)] = {"rgs_mean_regret": reg_j,
                                "relative_regret_reduction_pct": 100.0 * (random_regret - reg_j) / random_regret}
    diag["perturbation_table_raw_caliber"] = perturb

    pos_regret = {nm: np.zeros(len(plist)) for nm in ["random", "rgs"]}
    pos_count = np.zeros(len(plist))
    pindex = {p: k for k, p in enumerate(plist)}
    for k in range(len(SEEDS)):
        for nm in ["random", "rgs"]:
            idx = arm_chosen[nm][k]
            pos_regret[nm][pindex[test_pos[idx]]] += arm_regrets[nm][k]
    for i, p in enumerate(test_pos):
        pos_count[pindex[p]] += 1
    per_pos_random = pos_regret["random"] / len(SEEDS)
    per_pos_rgs = pos_regret["rgs"] / len(SEEDS)
    per_pos_reduction = per_pos_random - per_pos_rgs
    coverage = np.asarray([wt_logprob[p - 1] for p in plist], dtype=float)
    rho = spearman(per_pos_reduction, coverage)
    prng = np.random.default_rng(20261133)
    nperm = 10000
    perm_rhos = np.empty(nperm)
    for t in range(nperm):
        perm_rhos[t] = spearman(per_pos_reduction, prng.permutation(coverage))
    perm_p = float((np.abs(perm_rhos) >= abs(rho)).sum() + 1) / (nperm + 1)
    predictability = {
        "proxy": "ESM2 WT masked-marginal log-probability per position (evolutionary coverage proxy)",
        "outcome": "per-test-position mean regret reduction (random - rgs) over 200 seeds",
        "n_positions": len(plist),
        "spearman_rho": rho, "permutation_p_two_sided": perm_p, "n_permutations": nperm,
        "preregistered_direction": "positive (better evolutionary coverage -> larger benefit)",
        "direction_confirmed": bool(rho > 0 and perm_p < 0.05),
        "per_position": [{"pos": int(p), "n_variants": int(pos_count[k]),
                          "wt_masked_logprob": float(coverage[k]),
                          "mean_random_regret": float(per_pos_random[k]),
                          "mean_rgs_regret": float(per_pos_rgs[k]),
                          "regret_reduction": float(per_pos_reduction[k])} for k, p in enumerate(plist)],
    }

    rgs_contrast = contrast("random", "rgs")
    summary = {
        "analysis_id": cfg["analysis_id"],
        "protocol_sha256": digest,
        "caliber": "tie-robust primary: scores rounded to 1e-9; tail recall and BoN tie-break by (hgvs, row index)",
        "prior_test_exposure": "test split already evaluated by ridge v1 (honest null); new model family / new estimator, NOT a blind test",
        "model": protocol["model"],
        "variants": len(frame), "train_variants": int(train_mask.sum()),
        "dev_variants": int(dev_mask.sum()), "test_variants": int(test_mask.sum()),
        "positions": {"train": cfg["expected_split"]["train_positions"],
                      "dev": cfg["expected_split"]["dev_positions"], "test": len(plist)},
        "alpha": {"esm": alpha_esm, "onehot": alpha_oh},
        "subval_mse": {"esm": mse_esm, "onehot": mse_oh},
        "gate": {"esm_tail_recall": esm_recall, "onehot_tail_recall": oh_recall,
                 "esm_dev_regret": esm_dev, "onehot_dev_regret": oh_dev,
                 "trusts_esm": gate_trusts},
        "arms": {nm: arm_summary(nm) for nm in arms},
        "contrasts": {
            "rgs_minus_random": rgs_contrast,
            "esm_minus_random": contrast("random", "esm"),
            "onehot_minus_random": contrast("random", "onehot"),
            "rgs_minus_onehot": contrast("onehot", "rgs"),
            "rgs_minus_esm": contrast("esm", "rgs"),
        },
        "gate_selected_better_arm": bool(
            (gate_trusts and arm_regrets["esm"].mean() <= arm_regrets["onehot"].mean())
            or (not gate_trusts and arm_regrets["onehot"].mean() <= arm_regrets["esm"].mean())),
        "significant_benefit": bool(rgs_contrast["ci95"][1] < 0 and rgs_contrast["p"] < 0.05),
        "random_regret_mean": random_regret,
        "test_evaluations": 1,
        "diagnostics": diag,
        "predictability_q4": {k: v for k, v in predictability.items() if k != "per_position"},
        "compute": "ESM2 embeddings on real CUDA (fp32); ridge closed form CPU numpy float64",
    }
    dump_json(summary, root / "results/summary.json")
    dump_json(predictability, root / "results/predictability.json")
    np.savez(root / "results/test_scores.npz",
             test_labels=test_labels, test_ids=np.asarray(test_ids), test_pos=np.asarray(test_pos),
             s_esm=s_esm_raw[test_mask], s_onehot=s_oh_raw[test_mask],
             dev_labels=dev_labels, dev_ids=np.asarray(dev_ids),
             s_esm_dev=s_esm_raw[dev_mask], s_onehot_dev=s_oh_raw[dev_mask])
    print(json.dumps(summary, indent=1), flush=True)
    return summary


if __name__ == "__main__":
    run_surface(sys.argv[1])