#!/usr/bin/env python3
"""RBM20 E-rich domain ESM2 pretrained-proxy external benefit surfaces (frozen protocol).

PRIMARY: splicing assay HeLa Kyoto (urn:mavedb:00001332-a-2, n=1867).
SECONDARY: localization assay HeLa Kyoto (urn:mavedb:00001332-a-1, n=1865).

FIRST evaluation of RBM20 in this project (no prior test exposure; quasi-prospective).
Protocol rbm20_esm_frozen_protocol.json frozen (SHA-256) before any compute; the freeze
record must already exist at paper1_rbm20_esm_v1/protocol/protocol_sha256.txt.

Self-contained: does NOT import esm_common (shared GBA1/RAD51D task file, left untouched);
pure estimators reimplemented with identical formulas (tie-robust caliber, BoN-16,
position-cluster bootstrap, RGS v1 dual-condition gate + preregistered degeneracy-aware
secondary gate). ESM2 embeddings extracted once for the 1882-variant union on real CUDA.
"""
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_rbm20_esm_v1"
SEEDS = list(range(20261130, 20261330))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {a: i for i, a in enumerate(AA)}
ROUND_DECIMALS = 9
SALT = "20261130rbm20"
OFFSET = 838
DOMAIN_LEN = 107
JITTER_SEED = 20261137
PERM_SEED = 20261138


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
    protocol_path = Path(__file__).resolve().parent / "rbm20_esm_frozen_protocol.json"
    protocol = json.loads(protocol_path.read_text())
    assert protocol["analysis_id"] == "paper1_rbm20_esm_v1"
    recorded = ROOT / "protocol/protocol_sha256.txt"
    digest = sha256(protocol_path)
    assert recorded.exists(), "protocol freeze record missing; freeze BEFORE compute"
    assert recorded.read_text().strip() == digest, "protocol changed after freeze"
    for name, want in protocol["source"]["raw_sha256"].items():
        p = ROOT / "derived/raw" / name
        assert p.exists() and sha256(p) == want, f"raw artifact changed: {name}"
    from huggingface_hub import try_to_load_from_cache
    for name, want in protocol["model"]["weight_sha256"].items():
        cached = try_to_load_from_cache(protocol["model"]["hf_id"], name)
        assert cached and sha256(cached) == want, f"model weight changed: {name}"
    return protocol, digest


def load_ref(protocol):
    ref = read_fasta(ROOT / "derived/raw/Q5T481.fasta")
    assert len(ref) == 1227
    assert hashlib.sha256(ref.encode()).hexdigest() == protocol["source"]["reference"]["sequence_sha256"]
    assert ref[OFFSET:OFFSET + DOMAIN_LEN] == protocol["source"]["reference"]["domain_sequence"]
    return ref


def load_surface(protocol, nm, ref):
    cfg = protocol["surfaces"][nm]
    derived = ROOT / "derived" / cfg["derived_file"]
    assert sha256(derived) == cfg["derived_sha256"], "derived artifact changed"
    frame = pd.read_csv(derived, sep="\t", float_precision="round_trip")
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
    assert got == cfg["expected_split"], f"split mismatch: {got}"
    return train_mask, dev_mask, test_mask


def extract_union_embeddings(protocol, ref, out_npz):
    import torch
    from transformers import EsmTokenizer, EsmModel, EsmForMaskedLM
    assert torch.cuda.is_available(), "CUDA required; CPU silent downgrade is forbidden"
    torch.manual_seed(0)
    upath = ROOT / "derived" / protocol["source"]["union_sequences"]["file"]
    assert sha256(upath) == protocol["source"]["union_sequences"]["sha256"]
    union = pd.read_csv(upath, sep="\t")
    assert len(union) == protocol["source"]["union_sequences"]["n"]
    model_id = protocol["model"]["hf_id"]
    tok = EsmTokenizer.from_pretrained(model_id)
    model = EsmModel.from_pretrained(model_id, torch_dtype=torch.float32).to("cuda").eval()
    lm_model = EsmForMaskedLM.from_pretrained(model_id, torch_dtype=torch.float32).to("cuda").eval()
    dim = model.config.hidden_size
    assert dim == protocol["model"]["embedding_dim"]
    assert model.config.num_hidden_layers == protocol["model"]["num_layers"]
    batch = protocol["model"]["batch_size"]
    seqs = union["sequence"].tolist()
    poss = union["pos"].to_numpy(dtype=int)
    n = len(seqs)
    h_mut = np.zeros((n, dim), dtype=np.float32)
    with torch.no_grad():
        for start in range(0, n, batch):
            chunk = seqs[start:start + batch]
            enc = tok(chunk, return_tensors="pt", padding=True).to("cuda")
            hidden = model(**enc).last_hidden_state
            for j in range(len(chunk)):
                p = int(poss[start + j])
                assert int(enc["input_ids"][j, p]) == tok.convert_tokens_to_ids(union.iloc[start + j]["alt"])
                h_mut[start + j] = hidden[j, p].float().cpu().numpy()
            if (start // batch) % 50 == 0:
                print(f"embed {start + len(chunk)}/{n}", flush=True)
        enc = tok([ref], return_tensors="pt").to("cuda")
        h_wt = model(**enc).last_hidden_state[0, 1:len(ref) + 1].float().cpu().numpy()
        masked_seqs = [ref[:p] + tok.mask_token + ref[p + 1:] for p in range(len(ref))]
        wt_logprob = np.zeros(len(ref), dtype=np.float32)
        for start in range(0, len(ref), batch):
            chunk = masked_seqs[start:start + batch]
            enc = tok(chunk, return_tensors="pt", padding=True).to("cuda")
            logits = lm_model(**enc).logits
            lp = torch.log_softmax(logits.float(), dim=-1)
            for j in range(len(chunk)):
                p = start + j
                aa_id = tok.convert_tokens_to_ids(ref[p])
                wt_logprob[p] = lp[j, p + 1, aa_id].cpu().item()
            if (start // batch) % 50 == 0:
                print(f"masked {start + len(chunk)}/{len(ref)}", flush=True)
    X = np.concatenate([h_mut, h_mut - h_wt[poss - 1]], axis=1).astype(np.float32)
    np.savez(out_npz, X_esm=X, h_wt=h_wt, wt_masked_logprob=wt_logprob,
             pos=poss, hgvs=union["hgvs"].to_numpy(dtype=str))
    print(f"union embeddings saved {out_npz} X{X.shape}", flush=True)


def load_union_embeddings(protocol):
    upath = ROOT / "derived" / protocol["source"]["union_sequences"]["file"]
    union = pd.read_csv(upath, sep="\t")
    emb_npz = ROOT / "results/embeddings_union.npz"
    if emb_npz.exists():
        cached = np.load(emb_npz, allow_pickle=False)
        assert np.array_equal(cached["pos"], union["pos"].to_numpy())
        assert np.array_equal(cached["hgvs"], union["hgvs"].to_numpy(dtype=str))
        print("reusing cached union embeddings", flush=True)
        return cached
    ref = load_ref(protocol)
    extract_union_embeddings(protocol, ref, emb_npz)
    return np.load(emb_npz, allow_pickle=False)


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


def run_surface(protocol, nm, digest, emb, ref):
    cfg = protocol["surfaces"][nm]
    frame = load_surface(protocol, nm, ref)
    train_mask, dev_mask, test_mask = make_split(frame, cfg)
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

    dev_labels = y[dev_mask]
    dev_ids = [ids_all[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [order_for_seed(len(dev_labels), s) for s in SEEDS]
    esm_recall = tail_recall(dev_labels, s_esm[dev_mask], dev_ids)
    oh_recall = tail_recall(dev_labels, s_oh[dev_mask], dev_ids)
    esm_dev = float(selected_regrets(dev_labels, s_esm[dev_mask], dev_ids, dev_perms)[0].mean())
    oh_dev = float(selected_regrets(dev_labels, s_oh[dev_mask], dev_ids, dev_perms)[0].mean())
    gate_v1 = bool(esm_recall > oh_recall and esm_dev < oh_dev)
    oh_dev_distinct_round9 = int(np.unique(np.round(s_oh_raw[dev_mask], 9)).size)
    esm_dev_distinct_round9 = int(np.unique(np.round(s_esm_raw[dev_mask], 9)).size)
    oh_degenerate_dev = oh_dev_distinct_round9 <= 1
    gate_da = bool(esm_dev < oh_dev) if oh_degenerate_dev else gate_v1

    test_labels = y[test_mask]
    test_ids = [ids_all[i] for i in np.flatnonzero(test_mask)]
    test_pos = [pos_all[i] for i in np.flatnonzero(test_mask)]
    test_perms = [order_for_seed(len(test_labels), s) for s in SEEDS]
    rgs_scores = s_esm[test_mask] if gate_v1 else s_oh[test_mask]
    rgs_da_scores = s_esm[test_mask] if gate_da else s_oh[test_mask]
    arms = {"esm": s_esm[test_mask], "onehot": s_oh[test_mask], "random": None,
            "rgs": rgs_scores, "rgs_da": rgs_da_scores}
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
            print(f"[{nm}] bootstrap {b}/{replicates}", flush=True)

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
        "onehot_degenerate_dev": oh_degenerate_dev,
        "test_r2": {"esm": r2(s_esm_raw[test_mask], test_labels),
                    "onehot": r2(s_oh_raw[test_mask], test_labels)},
        "test_spearman": {"esm": spearman(s_esm_raw[test_mask], test_labels),
                          "onehot": spearman(s_oh_raw[test_mask], test_labels)},
        "dev_tail_recall_tie_robust": {"esm": esm_recall, "onehot": oh_recall},
    }
    perturb = {}
    for jitter in [0.0, 1e-12, 1e-10]:
        jr = np.random.default_rng(JITTER_SEED)
        if jitter == 0.0:
            sc_esm_j, sc_oh_j = s_esm_raw[test_mask], s_oh_raw[test_mask]
        else:
            sc_esm_j = s_esm_raw[test_mask] + jr.uniform(-jitter, jitter, size=int(test_mask.sum()))
            sc_oh_j = s_oh_raw[test_mask] + jr.uniform(-jitter, jitter, size=int(test_mask.sum()))
        rgs_j = sc_esm_j if gate_v1 else sc_oh_j
        reg_j = float(selected_regrets(test_labels, rgs_j, test_ids, test_perms)[0].mean())
        perturb[str(jitter)] = {"rgs_mean_regret": reg_j,
                                "relative_regret_reduction_pct": 100.0 * (random_regret - reg_j) / random_regret}
    diag["perturbation_table_raw_caliber"] = perturb

    pos_regret = {a: np.zeros(len(plist)) for a in ["random", "rgs"]}
    pos_count = np.zeros(len(plist))
    pindex = {p: k for k, p in enumerate(plist)}
    for k in range(len(SEEDS)):
        for a in ["random", "rgs"]:
            idx = arm_chosen[a][k]
            pos_regret[a][pindex[test_pos[idx]]] += arm_regrets[a][k]
    for i, p in enumerate(test_pos):
        pos_count[pindex[p]] += 1
    per_pos_random = pos_regret["random"] / len(SEEDS)
    per_pos_rgs = pos_regret["rgs"] / len(SEEDS)
    per_pos_reduction = per_pos_random - per_pos_rgs
    coverage = np.asarray([wt_logprob[p - 1] for p in plist], dtype=float)
    rho = spearman(per_pos_reduction, coverage)
    prng = np.random.default_rng(PERM_SEED)
    nperm = 10000
    perm_rhos = np.empty(nperm)
    for t in range(nperm):
        perm_rhos[t] = spearman(per_pos_reduction, prng.permutation(coverage))
    perm_p = float((np.abs(perm_rhos) >= abs(rho)).sum() + 1) / (nperm + 1)
    predictability = {
        "proxy": "ESM2 WT masked-marginal log-probability per position, full-length context (evolutionary coverage proxy)",
        "outcome": "per-test-position mean regret reduction (random - rgs_v1) over 200 seeds",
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
        "analysis_id": "paper1_rbm20_esm_v1", "surface": nm, "role": cfg["role"],
        "mavedb_urn": cfg["mavedb_urn"], "endpoint": cfg["endpoint"],
        "protocol_sha256": digest,
        "caliber": "tie-robust primary: scores rounded to 1e-9; tail recall and BoN tie-break by (hgvs, row index)",
        "prior_test_exposure": "NONE - first evaluation of RBM20 in this project; quasi-prospective (data public 2026-11-26, protocol frozen before compute)",
        "model": protocol["model"],
        "variants": len(frame), "train_variants": int(train_mask.sum()),
        "dev_variants": int(dev_mask.sum()), "test_variants": int(test_mask.sum()),
        "positions": {"train": cfg["expected_split"]["train_positions"],
                      "dev": cfg["expected_split"]["dev_positions"], "test": len(plist)},
        "alpha": {"esm": alpha_esm, "onehot": alpha_oh},
        "subval_mse": {"esm": mse_esm, "onehot": mse_oh},
        "gate_v1": {"esm_tail_recall": esm_recall, "onehot_tail_recall": oh_recall,
                    "esm_dev_regret": esm_dev, "onehot_dev_regret": oh_dev,
                    "trusts_esm": gate_v1},
        "gate_degeneracy_aware_secondary": {
            "onehot_dev_distinct_round9": oh_dev_distinct_round9,
            "esm_dev_distinct_round9": esm_dev_distinct_round9,
            "onehot_degenerate_dev": oh_degenerate_dev,
            "rule": "if onehot dev round9 distinct<=1: regret-only condition; else v1 dual condition",
            "trusts_esm": gate_da},
        "arms": {a: arm_summary(a) for a in arms},
        "contrasts": {
            "rgs_minus_random": rgs_contrast,
            "esm_minus_random": contrast("random", "esm"),
            "onehot_minus_random": contrast("random", "onehot"),
            "rgs_minus_onehot": contrast("onehot", "rgs"),
            "rgs_minus_esm": contrast("esm", "rgs"),
            "rgs_da_minus_random": contrast("random", "rgs_da"),
        },
        "gate_selected_better_arm": bool(
            (gate_v1 and arm_regrets["esm"].mean() <= arm_regrets["onehot"].mean())
            or (not gate_v1 and arm_regrets["onehot"].mean() <= arm_regrets["esm"].mean())),
        "significant_benefit": bool(rgs_contrast["ci95"][1] < 0 and rgs_contrast["p"] < 0.05),
        "random_regret_mean": random_regret,
        "test_evaluations": 1,
        "diagnostics": diag,
        "predictability_q4": {k: v for k, v in predictability.items() if k != "per_position"},
        "compute": "ESM2 union embeddings on real CUDA (fp32, batch 8); ridge closed form CPU numpy float64",
    }
    res = ROOT / "results"
    dump_json(summary, res / f"{nm}_summary.json")
    dump_json(predictability, res / f"{nm}_predictability.json")
    np.savez(res / f"{nm}_test_scores.npz",
             test_labels=test_labels, test_ids=np.asarray(test_ids), test_pos=np.asarray(test_pos),
             s_esm=s_esm_raw[test_mask], s_onehot=s_oh_raw[test_mask],
             dev_labels=dev_labels, dev_ids=np.asarray(dev_ids),
             s_esm_dev=s_esm_raw[dev_mask], s_onehot_dev=s_oh_raw[dev_mask])
    print(json.dumps(summary, indent=1), flush=True)
    return summary


def decoupling_analysis(protocol, summaries):
    ref = load_ref(protocol)
    sp = load_surface(protocol, "splice", ref)
    lc = load_surface(protocol, "loc", ref)
    spd = {r.hgvs: (r.score, r.adj_p) for r in sp.itertuples()}
    lcd = {r.hgvs: (r.score, r.adj_p) for r in lc.itertuples()}
    shared = sorted(set(spd) & set(lcd))
    rho_all = spearman([spd[h][0] for h in shared], [lcd[h][0] for h in shared])
    sig = [h for h in shared if spd[h][1] < 0.05]
    rho_sig = spearman([spd[h][0] for h in sig], [lcd[h][0] for h in sig])
    out = {
        "note": "PREREGISTERED DESCRIPTIVE endpoint-decoupling comparison (no significance headline); same library, non-independent surfaces",
        "shared_variants": len(shared),
        "cross_endpoint_spearman_all": rho_all,
        "cross_endpoint_spearman_splice_adjp_lt_0.05": {"n": len(sig), "rho": rho_sig},
        "gate_v1_agreement": bool(summaries["splice"]["gate_v1"]["trusts_esm"] == summaries["loc"]["gate_v1"]["trusts_esm"]),
        "per_surface": {nm: {"trusts_esm_v1": s["gate_v1"]["trusts_esm"],
                             "trusts_esm_da": s["gate_degeneracy_aware_secondary"]["trusts_esm"],
                             "significant_benefit_v1": s["significant_benefit"],
                             "esm_test_r2": s["diagnostics"]["test_r2"]["esm"],
                             "esm_test_spearman": s["diagnostics"]["test_spearman"]["esm"],
                             "rgs_reduction_pct": s["arms"]["rgs"]["relative_regret_reduction_pct"],
                             "esm_reduction_pct": s["arms"]["esm"]["relative_regret_reduction_pct"]}
                        for nm, s in summaries.items()},
    }
    dump_json(out, ROOT / "results/decoupling.json")
    print(json.dumps(out, indent=1), flush=True)
    return out


def main():
    protocol, digest = load_protocol()
    print(f"protocol frozen sha256={digest}", flush=True)
    ref = load_ref(protocol)
    emb = load_union_embeddings(protocol)
    summaries = {}
    for nm in ["splice", "loc"]:
        print(f"=== surface {nm} ===", flush=True)
        summaries[nm] = run_surface(protocol, nm, digest, emb, ref)
    decoupling_analysis(protocol, summaries)
    headline = {
        "primary_surface": "splice",
        "primary_significant_benefit": summaries["splice"]["significant_benefit"],
        "primary_rgs_reduction_pct": summaries["splice"]["arms"]["rgs"]["relative_regret_reduction_pct"],
        "primary_rgs_minus_random": summaries["splice"]["contrasts"]["rgs_minus_random"],
        "secondary_surface": "loc",
        "secondary_significant_benefit": summaries["loc"]["significant_benefit"],
        "framing_rule": "headline third-surface expansion requires PRIMARY significance; secondary-alone significance = endpoint-specific evidence within same library",
    }
    dump_json(headline, ROOT / "results/headline.json")
    print(json.dumps(headline, indent=1), flush=True)
    print("RBM20_RUN_COMPLETE", flush=True)


if __name__ == "__main__":
    main()