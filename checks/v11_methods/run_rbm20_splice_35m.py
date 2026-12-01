#!/usr/bin/env python3
"""RBM20 splice surface: FINAL representation attempt with ESM2 t12_35M (frozen protocol).

THIRD evaluation of an already-evaluated surface (v1 70/15/15 protocol 52dac222...,
v2 60/20/20 protocol 827007d0...): NOT blind, cumulative disclosure in the protocol.
Only the pretrained representation scale changes (8M -> 35M, re-extracted union
embeddings on real CUDA fp32 batch 8). BOTH frozen splits are evaluated with their
ORIGINAL frozen evaluation/bootstrap seeds; the refit esm8 reference arm, the one-hot
arm and the random arm MUST reproduce the frozen v1/v2 anchors (tolerance 1e-9,
p exact) or the run aborts before reporting.

Preregistered success (dual-split stability): test R2(esm35) > 0 on BOTH splits AND
esm35_minus_random CI95 upper < 0 AND p < 0.05 on at least one split AND the 1e-12
perturbation guard does not collapse the benefit on any qualifying split.
Otherwise: intrinsic boundary, final representation attempt, no further tries.

Protocol rbm20_splice_35m_frozen_protocol.json must be frozen (SHA-256 record at
paper1_rbm20_splice_35m/protocol/protocol_sha256.txt) BEFORE this script runs.
One-shot guard: refuses to run if results/splice_35m_summary.json already exists.
"""
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
V1 = TEAMS / "paper1_rbm20_esm_v1"
V2 = TEAMS / "paper1_rbm20_splice_v2"
ROOT = TEAMS / "paper1_rbm20_splice_35m"
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {a: i for i, a in enumerate(AA)}
ROUND_DECIMALS = 9
OFFSET = 838
DOMAIN_LEN = 107
DEGEN_THRESHOLD = 0.5
SPLIT_SEEDS = {"split_v1": list(range(20261130, 20261330)),
               "split_v2": list(range(20261400, 20261600))}
ANCHOR_TOL = 1e-9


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
    protocol_path = Path(__file__).resolve().parent / "rbm20_splice_35m_frozen_protocol.json"
    protocol = json.loads(protocol_path.read_text())
    assert protocol["analysis_id"] == "paper1_rbm20_splice_35m"
    recorded = ROOT / "protocol/protocol_sha256.txt"
    digest = sha256(protocol_path)
    assert recorded.exists(), "protocol freeze record missing; freeze BEFORE compute"
    assert recorded.read_text().strip() == digest, "protocol changed after freeze"
    inp = protocol["inputs_readonly"]
    assert sha256(V1 / inp["embeddings_union_8m_npz"]["path"]) == inp["embeddings_union_8m_npz"]["sha256"], "frozen 8M embeddings changed"
    assert sha256(V1 / "derived" / inp["union_sequences"]["file"]) == inp["union_sequences"]["sha256"], "union sequences changed"
    assert sha256(V1 / inp["reference_fasta"]["file"]) == inp["reference_fasta"]["sha256"], "reference fasta changed"
    cfg = protocol["surface"]
    assert sha256(V1 / "derived" / cfg["derived_file"]) == cfg["derived_sha256"], "derived artifact changed"
    for key, rec in inp["anchor_sources"].items():
        assert sha256(TEAMS / rec["path"]) == rec["sha256"], f"anchor source changed: {key}"
    assert (V1 / "protocol/protocol_sha256.txt").read_text().strip() == protocol["freeze_history"][0]["sha256"], "v1 freeze record mismatch"
    assert (V2 / "protocol/protocol_sha256.txt").read_text().strip() == protocol["freeze_history"][1]["sha256"], "v2 freeze record mismatch"
    from huggingface_hub import try_to_load_from_cache
    for name, want in protocol["model_35m"]["weight_sha256"].items():
        cached = try_to_load_from_cache(protocol["model_35m"]["hf_id"], name)
        assert cached and sha256(cached) == want, f"35M model weight changed: {name}"
    manifest = {
        "protocol_sha256": digest,
        "embeddings_union_8m_npz": inp["embeddings_union_8m_npz"]["sha256"],
        "union_sequences": inp["union_sequences"]["sha256"],
        "reference_fasta": inp["reference_fasta"]["sha256"],
        "derived_splice": cfg["derived_sha256"],
        "anchor_v1_summary": inp["anchor_sources"]["v1_splice_summary"]["sha256"],
        "anchor_v2_summary": inp["anchor_sources"]["v2_splice_summary"]["sha256"],
        "v1_protocol_record": protocol["freeze_history"][0]["sha256"],
        "v2_protocol_record": protocol["freeze_history"][1]["sha256"],
        "model_35m_weights": protocol["model_35m"]["weight_sha256"],
    }
    dump_json(manifest, ROOT / "results/input_manifest.json")
    return protocol, digest, manifest


def load_ref(protocol):
    ref = read_fasta(V1 / protocol["inputs_readonly"]["reference_fasta"]["file"])
    rec = protocol["inputs_readonly"]["reference_fasta"]
    assert len(ref) == rec["length"]
    assert hashlib.sha256(ref.encode()).hexdigest() == rec["sequence_sha256"]
    assert ref[OFFSET:OFFSET + DOMAIN_LEN] == rec["domain_sequence"]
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


def load_union(protocol):
    inp = protocol["inputs_readonly"]
    union = pd.read_csv(V1 / "derived" / inp["union_sequences"]["file"], sep="\t")
    assert len(union) == inp["union_sequences"]["n"]
    return union


def make_split(frame, scfg):
    salt = scfg["salt"]
    positions = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    n = len(positions)
    f = scfg["fractions"]
    n_train = int(round(n * f["train"]))
    n_dev = int(round(n * f["dev"]))
    train_p = set(positions[:n_train])
    dev_p = set(positions[n_train:n_train + n_dev])
    train_mask = frame["pos"].isin(train_p).to_numpy()
    dev_mask = frame["pos"].isin(dev_p).to_numpy()
    test_mask = ~(train_mask | dev_mask)
    got = {"train_positions": len(train_p), "dev_positions": len(dev_p),
           "test_positions": int(frame.loc[test_mask, "pos"].nunique()),
           "train_variants": int(train_mask.sum()), "dev_variants": int(dev_mask.sum()),
           "test_variants": int(test_mask.sum())}
    assert got == scfg["expected_split"], f"split mismatch: {got}"
    return train_mask, dev_mask, test_mask


def _extract_once(protocol, ref, union, out_npz):
    import torch
    from transformers import EsmTokenizer, EsmModel, EsmForMaskedLM
    assert torch.cuda.is_available(), "CUDA required; CPU silent downgrade is forbidden"
    torch.manual_seed(0)
    model_id = protocol["model_35m"]["hf_id"]
    tok = EsmTokenizer.from_pretrained(model_id)
    model = EsmModel.from_pretrained(model_id, torch_dtype=torch.float32).to("cuda").eval()
    lm_model = EsmForMaskedLM.from_pretrained(model_id, torch_dtype=torch.float32).to("cuda").eval()
    dim = model.config.hidden_size
    assert dim == protocol["model_35m"]["embedding_dim"]
    assert model.config.num_hidden_layers == protocol["model_35m"]["num_layers"]
    batch = protocol["model_35m"]["batch_size"]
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
                print(f"embed35 {start + len(chunk)}/{n}", flush=True)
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
                print(f"masked35 {start + len(chunk)}/{len(ref)}", flush=True)
    X = np.concatenate([h_mut, h_mut - h_wt[poss - 1]], axis=1).astype(np.float32)
    np.savez(out_npz, X_esm=X, h_wt=h_wt, wt_masked_logprob=wt_logprob,
             pos=poss, hgvs=union["hgvs"].to_numpy(dtype=str))
    print(f"union 35M embeddings saved {out_npz} X{X.shape}", flush=True)
    del model, lm_model
    torch.cuda.empty_cache()


def extract_union_35m(protocol, ref, union, out_npz):
    import torch
    for attempt in range(120):
        try:
            _extract_once(protocol, ref, union, out_npz)
            return
        except torch.cuda.OutOfMemoryError:
            print(f"OOM on attempt {attempt}; waiting 60s for shared GPU (config unchanged)", flush=True)
            torch.cuda.empty_cache()
            time.sleep(60)
    raise RuntimeError("GPU OOM persisted after 120 retries; scientific config must not change")


def load_union_35m(protocol, ref, union):
    out_npz = ROOT / "results/embeddings_union_35m.npz"
    if not out_npz.exists():
        extract_union_35m(protocol, ref, union, out_npz)
    else:
        print("reusing cached 35M union embeddings", flush=True)
    emb = np.load(out_npz, allow_pickle=False)
    assert np.array_equal(emb["pos"], union["pos"].to_numpy())
    assert np.array_equal(emb["hgvs"], union["hgvs"].to_numpy(dtype=str))
    assert emb["X_esm"].shape == (1882, 960)
    return emb


def load_union_8m(protocol, union):
    emb = np.load(V1 / protocol["inputs_readonly"]["embeddings_union_8m_npz"]["path"], allow_pickle=False)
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


def degeneracy(scores):
    s9 = np.round(scores, 9)
    vals, counts = np.unique(s9, return_counts=True)
    n = len(scores)
    max_frac = float(counts.max() / n)
    return {"n_dev": int(n), "n_unique9": int(len(vals)), "unique_ratio9": float(len(vals) / n),
            "max_tie_group9": int(counts.max()), "max_tie_frac9": max_frac,
            "degenerate": bool(max_frac >= DEGEN_THRESHOLD)}


def gate_v31(deg_primary, deg_fallback, dual_condition):
    if deg_primary["degenerate"] and deg_fallback["degenerate"]:
        return False, "both_degenerate_reject"
    if deg_primary["degenerate"]:
        return False, "primary_degenerate_trust_fallback"
    if deg_fallback["degenerate"]:
        return True, "fallback_degenerate_trust_primary"
    return bool(dual_condition), "both_non_degenerate_frozen_v1_dual"


def r2(scores, labels):
    ss_res = float(((labels - scores) ** 2).sum())
    ss_tot = float(((labels - labels.mean()) ** 2).sum())
    return 1.0 - ss_res / ss_tot


def prepare_split(name, scfg, frame, ref, X35_64, X8_64, y, ids_all):
    train_mask, dev_mask, test_mask = make_split(frame, scfg)
    X_oh = onehot_domain(frame, ref)
    salt = scfg["salt"]
    train_pos_list = frame.loc[train_mask, "pos"].tolist()
    alpha35, mse35 = select_alpha(X35_64[train_mask], y[train_mask], train_pos_list, salt)
    alpha8, mse8 = select_alpha(X8_64[train_mask], y[train_mask], train_pos_list, salt)
    alpha_oh, mse_oh = select_alpha(X_oh[train_mask], y[train_mask], train_pos_list, salt)
    w35 = ridge_fit(X35_64[train_mask], y[train_mask], alpha35)
    w8 = ridge_fit(X8_64[train_mask], y[train_mask], alpha8)
    w_oh = ridge_fit(X_oh[train_mask], y[train_mask], alpha_oh)
    raw = {"esm35": X35_64 @ w35, "esm8": X8_64 @ w8, "onehot": X_oh @ w_oh}
    s9 = {a: tie_robust(v) for a, v in raw.items()}
    print(f"[{name}] alpha esm35={alpha35} esm8={alpha8} onehot={alpha_oh}; "
          f"subval mse {mse35:.5f}/{mse8:.5f}/{mse_oh:.5f}", flush=True)

    dev_labels = y[dev_mask]
    dev_ids = [ids_all[i] for i in np.flatnonzero(dev_mask)]
    seeds = SPLIT_SEEDS[name]
    dev_perms = [order_for_seed(len(dev_labels), s) for s in seeds]
    recall = {a: tail_recall(dev_labels, s9[a][dev_mask], dev_ids) for a in raw}
    dev_regret = {a: float(selected_regrets(dev_labels, s9[a][dev_mask], dev_ids, dev_perms)[0].mean()) for a in raw}
    deg = {a: degeneracy(raw[a][dev_mask]) for a in raw}
    dual35 = bool(recall["esm35"] > recall["onehot"] and dev_regret["esm35"] < dev_regret["onehot"])
    dual8 = bool(recall["esm8"] > recall["onehot"] and dev_regret["esm8"] < dev_regret["onehot"])
    trusts35, rule35 = gate_v31(deg["esm35"], deg["onehot"], dual35)
    trusts8, rule8 = gate_v31(deg["esm8"], deg["onehot"], dual8)
    print(f"[{name}] gate v3.1 esm35: trusts={trusts35} rule={rule35}; esm8 ref: trusts={trusts8} rule={rule8}", flush=True)
    return {"name": name, "scfg": scfg, "train_mask": train_mask, "dev_mask": dev_mask, "test_mask": test_mask,
            "alpha": {"esm35": alpha35, "esm8": alpha8, "onehot": alpha_oh},
            "subval_mse": {"esm35": mse35, "esm8": mse8, "onehot": mse_oh},
            "raw": raw, "s9": s9, "dev_labels": dev_labels, "dev_ids": dev_ids,
            "dev_recall": recall, "dev_regret": dev_regret, "deg": deg,
            "gate35": {"trusts": trusts35, "rule": rule35, "v1_dual": dual35},
            "gate8": {"trusts": trusts8, "rule": rule8, "v1_dual": dual8}}


def check_anchors(prep, anchor):
    name = prep["name"]
    fails = []

    def close(label, got, want, tol=ANCHOR_TOL):
        if abs(float(got) - float(want)) > tol:
            fails.append(f"{name}:{label} got={got} want={want}")

    def exact(label, got, want):
        if got != want:
            fails.append(f"{name}:{label} got={got} want={want}")

    exact("alpha_esm8", prep["alpha"]["esm8"], anchor["alpha_esm"])
    exact("alpha_onehot", prep["alpha"]["onehot"], anchor["alpha_onehot"])
    close("subval_mse_esm8", prep["subval_mse"]["esm8"], anchor["subval_mse_esm"])
    close("subval_mse_onehot", prep["subval_mse"]["onehot"], anchor["subval_mse_onehot"])
    close("dev_regret_esm8", prep["dev_regret"]["esm8"], anchor["esm_dev_regret"])
    close("dev_regret_onehot", prep["dev_regret"]["onehot"], anchor["onehot_dev_regret"])
    exact("dev_recall_esm8", prep["dev_recall"]["esm8"], anchor["dev_tail_recall_esm"])
    exact("dev_recall_onehot", prep["dev_recall"]["onehot"], anchor["dev_tail_recall_onehot"])
    exact("gate_v1_dual_esm8", prep["gate8"]["v1_dual"], anchor["gate_v1_dual_trusts_esm"])
    exact("v31_gate_esm8_trusts", prep["gate8"]["trusts"], anchor["v31_gate_esm8_trusts"])
    exact("v31_gate_esm8_rule", prep["gate8"]["rule"], anchor["v31_gate_esm8_rule"])
    exact("distinct_dev_esm8_round9", prep["deg"]["esm8"]["n_unique9"], anchor["distinct_dev_esm_round9"])
    exact("distinct_dev_onehot_round9", prep["deg"]["onehot"]["n_unique9"], anchor["distinct_dev_onehot_round9"])
    return fails


def evaluate_test(prep, frame, y, ids_all, pos_all, wt_logprob35, anchor, bootstrap_replicates):
    name = prep["name"]
    scfg = prep["scfg"]
    test_mask = prep["test_mask"]
    raw, s9 = prep["raw"], prep["s9"]
    seeds = SPLIT_SEEDS[name]
    test_labels = y[test_mask]
    test_ids = [ids_all[i] for i in np.flatnonzero(test_mask)]
    test_pos = [pos_all[i] for i in np.flatnonzero(test_mask)]
    test_perms = [order_for_seed(len(test_labels), s) for s in seeds]
    trusts = prep["gate35"]["trusts"]
    rgs9 = s9["esm35"][test_mask] if trusts else s9["onehot"][test_mask]
    arms = {"esm35": s9["esm35"][test_mask], "esm8": s9["esm8"][test_mask],
            "onehot": s9["onehot"][test_mask], "random": None, "rgs35": rgs9}
    arm_regrets, arm_chosen = {}, {}
    for a, sc in arms.items():
        arm_regrets[a], arm_chosen[a] = selected_regrets(test_labels, sc, test_ids, test_perms)

    plist = sorted(set(test_pos))
    prows = [np.asarray([i for i, p in enumerate(test_pos) if p == pl], dtype=int) for pl in plist]
    rng = np.random.default_rng(scfg["bootstrap_seed"])
    boot = {a: np.empty(bootstrap_replicates) for a in arms}
    for b in range(bootstrap_replicates):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = test_labels[idx]
        bids = [f"{test_ids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = [order_for_seed(len(bl), s) for s in seeds]
        for a, sc_full in arms.items():
            sc = None if sc_full is None else sc_full[idx]
            boot[a][b] = selected_regrets(bl, sc, bids, bperms)[0].mean()
        if b % 1000 == 0:
            print(f"[{name}] bootstrap {b}/{bootstrap_replicates}", flush=True)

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
        p = sign_p(dist, bootstrap_replicates)
        return {"delta": point, "ci95": ci, "p": float(p),
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    summaries = {a: arm_summary(a) for a in arms}
    contrasts = {
        "esm35_minus_random": contrast("random", "esm35"),
        "esm8_minus_random": contrast("random", "esm8"),
        "rgs35_minus_random": contrast("random", "rgs35"),
        "onehot_minus_random": contrast("random", "onehot"),
        "esm35_minus_esm8": contrast("esm8", "esm35"),
        "rgs35_minus_esm8": contrast("esm8", "rgs35"),
        "rgs35_minus_onehot": contrast("onehot", "rgs35"),
        "rgs35_minus_esm35": contrast("esm35", "rgs35"),
    }

    fails = []

    def close(label, got, want, tol=ANCHOR_TOL):
        if abs(float(got) - float(want)) > tol:
            fails.append(f"{name}:{label} got={got} want={want}")

    def exact(label, got, want):
        if got != want:
            fails.append(f"{name}:{label} got={got} want={want}")

    close("random_regret_mean", random_regret, anchor["random_regret_mean"])
    close("esm8_mean_regret", summaries["esm8"]["mean_regret"], anchor["esm_mean_regret"])
    close("esm8_rel_pct", summaries["esm8"]["relative_regret_reduction_pct"], anchor["esm_rel_pct"])
    for k in range(2):
        close(f"esm8_ci95[{k}]", summaries["esm8"]["regret_ci95"][k], anchor["esm_regret_ci95"][k])
        close(f"onehot_ci95[{k}]", summaries["onehot"]["regret_ci95"][k], anchor["onehot_regret_ci95"][k])
    close("onehot_mean_regret", summaries["onehot"]["mean_regret"], anchor["onehot_mean_regret"])
    close("onehot_rel_pct", summaries["onehot"]["relative_regret_reduction_pct"], anchor["onehot_rel_pct"])
    for key, arm in [("esm_minus_random", "esm8"), ("onehot_minus_random", "onehot")]:
        ac = anchor[key]
        close(f"{key}_delta", contrasts[f"{arm}_minus_random"]["delta"], ac["delta"])
        for k in range(2):
            close(f"{key}_ci95[{k}]", contrasts[f"{arm}_minus_random"]["ci95"][k], ac["ci95"][k])
        exact(f"{key}_p", contrasts[f"{arm}_minus_random"]["p"], ac["p"])
        exact(f"{key}_significant", contrasts[f"{arm}_minus_random"]["significant"], ac["significant"])
    test_r2 = {a: r2(raw[a][test_mask], test_labels) for a in raw}
    test_sp = {a: spearman(raw[a][test_mask], test_labels) for a in raw}
    close("test_r2_esm8", test_r2["esm8"], anchor["test_r2_esm"])
    close("test_spearman_esm8", test_sp["esm8"], anchor["test_spearman_esm"])
    exact("distinct_test_esm8_round9", int(np.unique(np.round(raw["esm8"][test_mask], 9)).size), anchor["distinct_test_esm_round9"])
    exact("distinct_test_onehot_round9", int(np.unique(np.round(raw["onehot"][test_mask], 9)).size), anchor["distinct_test_onehot_round9"])
    if fails:
        raise AssertionError("ANCHOR MISMATCH (abort before reporting):\n" + "\n".join(fails))
    print(f"[{name}] 8M/onehot/random anchors reproduced (tol 1e-9, p exact)", flush=True)

    diag = {
        "distinct_dev_scores": {a: {"raw": int(np.unique(raw[a][prep["dev_mask"]]).size),
                                     "round9": int(np.unique(np.round(raw[a][prep["dev_mask"]], 9)).size)} for a in raw},
        "distinct_test_scores": {a: {"raw": int(np.unique(raw[a][test_mask]).size),
                                      "round9": int(np.unique(np.round(raw[a][test_mask], 9)).size)} for a in raw},
        "dev_degeneracy_audit_v3_1": {a: prep["deg"][a] for a in raw},
        "test_r2": test_r2,
        "test_spearman": test_sp,
        "train_r2": {a: r2(raw[a][prep["train_mask"]], y[prep["train_mask"]]) for a in raw},
        "dev_tail_recall_tie_robust": prep["dev_recall"],
    }
    perturb = {"esm35_arm": {}, "rgs35_arm": {}}
    for jitter in [0.0, 1e-12, 1e-10]:
        jr = np.random.default_rng(scfg["jitter_seed"])
        if jitter == 0.0:
            sc35_j, scoh_j = raw["esm35"][test_mask], raw["onehot"][test_mask]
        else:
            sc35_j = raw["esm35"][test_mask] + jr.uniform(-jitter, jitter, size=int(test_mask.sum()))
            scoh_j = raw["onehot"][test_mask] + jr.uniform(-jitter, jitter, size=int(test_mask.sum()))
        rgs_j = sc35_j if trusts else scoh_j
        for key, sc_j in [("esm35_arm", sc35_j), ("rgs35_arm", rgs_j)]:
            reg_j = float(selected_regrets(test_labels, sc_j, test_ids, test_perms)[0].mean())
            perturb[key][str(jitter)] = {"mean_regret": reg_j,
                                         "relative_regret_reduction_pct": 100.0 * (random_regret - reg_j) / random_regret}
    diag["perturbation_table_raw_caliber"] = perturb

    pos_regret = {a: np.zeros(len(plist)) for a in ["random", "esm35"]}
    pos_count = np.zeros(len(plist))
    pindex = {p: k for k, p in enumerate(plist)}
    for k in range(len(seeds)):
        for a in ["random", "esm35"]:
            idx = arm_chosen[a][k]
            pos_regret[a][pindex[test_pos[idx]]] += arm_regrets[a][k]
    for p in test_pos:
        pos_count[pindex[p]] += 1
    per_pos_random = pos_regret["random"] / len(seeds)
    per_pos_esm35 = pos_regret["esm35"] / len(seeds)
    per_pos_reduction = per_pos_random - per_pos_esm35
    coverage = np.asarray([wt_logprob35[p - 1] for p in plist], dtype=float)
    rho = spearman(per_pos_reduction, coverage)
    prng = np.random.default_rng(scfg["coverage_perm_seed"])
    nperm = 10000
    perm_rhos = np.empty(nperm)
    for t in range(nperm):
        perm_rhos[t] = spearman(per_pos_reduction, prng.permutation(coverage))
    perm_p = float((np.abs(perm_rhos) >= abs(rho)).sum() + 1) / (nperm + 1)
    predictability = {
        "proxy": "ESM2-35M WT masked-marginal log-probability per position, full-length context (newly extracted)",
        "outcome": "per-test-position mean regret reduction (random - esm35) over 200 seeds",
        "n_positions": len(plist),
        "spearman_rho": rho, "permutation_p_two_sided": perm_p, "n_permutations": nperm,
        "preregistered_direction": "positive (better evolutionary coverage -> larger benefit)",
        "direction_confirmed": bool(rho > 0 and perm_p < 0.05),
        "per_position": [{"pos": int(p), "n_variants": int(pos_count[k]),
                          "wt_masked_logprob": float(coverage[k]),
                          "mean_random_regret": float(per_pos_random[k]),
                          "mean_esm35_regret": float(per_pos_esm35[k]),
                          "regret_reduction": float(per_pos_reduction[k])} for k, p in enumerate(plist)],
    }

    c35 = contrasts["esm35_minus_random"]
    sig35 = bool(c35["ci95"][1] < 0 and c35["p"] < 0.05)
    guard_ok = bool(perturb["esm35_arm"]["1e-12"]["relative_regret_reduction_pct"] > 0)
    summary = {
        "split": name, "origin": scfg["origin"],
        "variants": len(frame), "train_variants": int(prep["train_mask"].sum()),
        "dev_variants": int(prep["dev_mask"].sum()), "test_variants": int(test_mask.sum()),
        "positions": {"train": scfg["expected_split"]["train_positions"],
                      "dev": scfg["expected_split"]["dev_positions"], "test": len(plist)},
        "alpha": prep["alpha"], "subval_mse": prep["subval_mse"],
        "gate_v3_1_esm35": {"degeneracy_esm35": prep["deg"]["esm35"], "degeneracy_onehot": prep["deg"]["onehot"],
                            "rule_applied": prep["gate35"]["rule"], "trusts_esm35": bool(trusts),
                            "frozen_v1_dual_on_dev": prep["gate35"]["v1_dual"]},
        "gate_v3_1_esm8_reference": {"rule_applied": prep["gate8"]["rule"], "trusts_esm8": bool(prep["gate8"]["trusts"]),
                                     "frozen_v1_dual_on_dev": prep["gate8"]["v1_dual"]},
        "gate_v1_diagnostic_esm35": {"esm35_tail_recall": prep["dev_recall"]["esm35"],
                                     "onehot_tail_recall": prep["dev_recall"]["onehot"],
                                     "esm35_dev_regret": prep["dev_regret"]["esm35"],
                                     "onehot_dev_regret": prep["dev_regret"]["onehot"],
                                     "trusts_esm35": prep["gate35"]["v1_dual"]},
        "arms": summaries, "contrasts": contrasts,
        "gate_selected_better_arm": bool(
            (trusts and arm_regrets["esm35"].mean() <= arm_regrets["onehot"].mean())
            or (not trusts and arm_regrets["onehot"].mean() <= arm_regrets["esm35"].mean())),
        "significant_benefit_esm35": sig35,
        "significant_benefit_rgs35": bool(contrasts["rgs35_minus_random"]["ci95"][1] < 0
                                          and contrasts["rgs35_minus_random"]["p"] < 0.05),
        "perturbation_guard_esm35_ok_at_1e_12": guard_ok,
        "random_regret_mean": random_regret,
        "test_evaluations": 1,
        "anchors_8m_onehot_random_reproduced": True,
        "diagnostics": diag,
        "predictability_q4": {k: v for k, v in predictability.items() if k != "per_position"},
    }
    scores_npz = {"test_labels": test_labels, "test_ids": np.asarray(test_ids), "test_pos": np.asarray(test_pos),
                  "s_esm35": raw["esm35"][test_mask], "s_esm8": raw["esm8"][test_mask], "s_onehot": raw["onehot"][test_mask],
                  "dev_labels": prep["dev_labels"], "dev_ids": np.asarray(prep["dev_ids"]),
                  "s_esm35_dev": raw["esm35"][prep["dev_mask"]], "s_esm8_dev": raw["esm8"][prep["dev_mask"]],
                  "s_onehot_dev": raw["onehot"][prep["dev_mask"]]}
    return summary, predictability, scores_npz


def main():
    if (ROOT / "results/splice_35m_summary.json").exists():
        print("ONE_SHOT_GUARD: splice_35m_summary.json exists; second test evaluation forbidden", flush=True)
        sys.exit(2)
    protocol, digest, manifest = load_protocol()
    print(f"protocol frozen sha256={digest}", flush=True)
    ref = load_ref(protocol)
    frame = load_surface(protocol, ref)
    union = load_union(protocol)
    emb35 = load_union_35m(protocol, ref, union)
    emb8 = load_union_8m(protocol, union)
    umap = {h: i for i, h in enumerate(emb35["hgvs"].tolist())}
    assert set(frame["hgvs"]) <= set(umap), "surface variants missing from union embeddings"
    uidx = np.asarray([umap[h] for h in frame["hgvs"]], dtype=int)
    X35_64 = emb35["X_esm"][uidx].astype(np.float64)
    X8_64 = emb8["X_esm"][uidx].astype(np.float64)
    wt_logprob35 = emb35["wt_masked_logprob"]
    y = frame["score"].to_numpy(dtype=float)
    ids_all = frame["hgvs"].astype(str).tolist()
    pos_all = frame["pos"].tolist()
    replicates = protocol["evaluation"]["bootstrap"]["replicates"]

    preps = {}
    for name in ["split_v1", "split_v2"]:
        preps[name] = prepare_split(name, protocol["splits"][name], frame, ref, X35_64, X8_64, y, ids_all)
    anchor_fails = []
    for name, prep in preps.items():
        anchor_fails += check_anchors(prep, protocol["anchors_8m_reference"][name])
    if anchor_fails:
        raise AssertionError("DEV-SIDE ANCHOR MISMATCH (abort before test):\n" + "\n".join(anchor_fails))
    gate_audit = {"threshold": DEGEN_THRESHOLD,
                  "stage": "written BEFORE any test evaluation",
                  "splits": {name: {"esm35": prep["deg"]["esm35"], "esm8": prep["deg"]["esm8"],
                                    "onehot": prep["deg"]["onehot"],
                                    "gate_esm35": prep["gate35"], "gate_esm8_reference": prep["gate8"],
                                    "dev_tail_recall": prep["dev_recall"], "dev_regret": prep["dev_regret"]}
                             for name, prep in preps.items()}}
    dump_json(gate_audit, ROOT / "audit/gate_audit.json")
    print("gate audit written before test evaluation", flush=True)

    split_summaries, split_pred = {}, {}
    for name, prep in preps.items():
        summ, pred, npz = evaluate_test(prep, frame, y, ids_all, pos_all, wt_logprob35,
                                        protocol["anchors_8m_reference"][name], replicates)
        split_summaries[name] = summ
        split_pred[name] = pred
        dump_json(pred, ROOT / f"results/{name}_predictability.json")
        np.savez(ROOT / f"results/{name}_test_scores.npz", **npz)

    r2_both = bool(split_summaries["split_v1"]["diagnostics"]["test_r2"]["esm35"] > 0
                   and split_summaries["split_v2"]["diagnostics"]["test_r2"]["esm35"] > 0)
    qualifying = [name for name, s in split_summaries.items()
                  if s["significant_benefit_esm35"] and s["perturbation_guard_esm35_ok_at_1e_12"]]
    s1 = bool(r2_both and len(qualifying) >= 1)
    p1 = bool(all(split_summaries[n]["diagnostics"]["test_r2"]["esm35"] >= split_summaries[n]["diagnostics"]["test_r2"]["esm8"]
                  for n in split_summaries))
    p2 = bool(any(split_summaries[n]["contrasts"]["esm35_minus_esm8"]["delta"] <= 0 for n in split_summaries))
    p3 = bool(all(split_summaries[n]["diagnostics"]["distinct_test_scores"]["esm35"]["round9"] == split_summaries[n]["test_variants"]
                  for n in split_summaries))
    stability = {
        "test_r2_esm35": {n: split_summaries[n]["diagnostics"]["test_r2"]["esm35"] for n in split_summaries},
        "r2_positive_on_both_splits": r2_both,
        "significant_benefit_esm35_per_split": {n: split_summaries[n]["significant_benefit_esm35"] for n in split_summaries},
        "perturbation_guard_ok_per_split": {n: split_summaries[n]["perturbation_guard_esm35_ok_at_1e_12"] for n in split_summaries},
        "qualifying_splits": qualifying,
        "S1_dual_split_stability_met": s1,
        "secondary_predictions": {"P1_r2_35_ge_8_both": p1, "P2_paired_delta_nonpositive_any": p2,
                                  "P3_esm35_nondeg_both": p3},
    }
    summary = {
        "analysis_id": "paper1_rbm20_splice_35m", "surface": "splice",
        "mavedb_urn": protocol["surface"]["mavedb_urn"], "endpoint": protocol["surface"]["endpoint"],
        "protocol_sha256": digest,
        "caliber": "tie-robust primary: scores rounded to 1e-9; tail recall and BoN tie-break by (hgvs, row index)",
        "prior_evaluation_disclosure": protocol["prior_evaluation_disclosure"],
        "model": protocol["model_35m"],
        "splits": split_summaries,
        "stability": stability,
        "success_rule": protocol["success_failure_rules"]["S1_dual_split_stability_success"],
        "promotion": ("RBM20 splice upgraded to benefit surface (dual-split stability; THIRD evaluation, cumulative disclosure, NOT blind)"
                      if s1 else
                      "RBM20 splice remains an INTRINSIC boundary: 8M and 35M both evaluated on both frozen splits; FINAL representation attempt; no further tries on current data"),
        "mandatory_disclosure": "third evaluation of this surface (v1 70/15/15: 8.36% p=0.171; v2 60/20/20: -2.77% p=0.972); NOT a blind test",
        "compute": "35M union embeddings on real CUDA fp32 batch 8 (new extraction); ridge closed form CPU numpy float64; frozen v1/v2 evaluation seeds reused per split",
    }
    dump_json(summary, ROOT / "results/splice_35m_summary.json")
    headline = {
        "surface": "splice", "model": "esm2_t12_35M_UR50D",
        "per_split": {n: {"esm35_reduction_pct": split_summaries[n]["arms"]["esm35"]["relative_regret_reduction_pct"],
                          "esm35_minus_random": split_summaries[n]["contrasts"]["esm35_minus_random"],
                          "test_r2_esm35": split_summaries[n]["diagnostics"]["test_r2"]["esm35"],
                          "significant_benefit_esm35": split_summaries[n]["significant_benefit_esm35"]}
                      for n in split_summaries},
        "S1_dual_split_stability_met": s1,
        "promotion": summary["promotion"],
        "mandatory_disclosure": summary["mandatory_disclosure"],
    }
    dump_json(headline, ROOT / "results/headline.json")
    manifest_after = dict(manifest)
    inp = protocol["inputs_readonly"]
    assert sha256(V1 / inp["embeddings_union_8m_npz"]["path"]) == manifest["embeddings_union_8m_npz"]
    assert sha256(V1 / "derived" / inp["union_sequences"]["file"]) == manifest["union_sequences"]
    assert sha256(V1 / inp["reference_fasta"]["file"]) == manifest["reference_fasta"]
    assert sha256(V1 / "derived" / protocol["surface"]["derived_file"]) == manifest["derived_splice"]
    assert sha256(TEAMS / inp["anchor_sources"]["v1_splice_summary"]["path"]) == manifest["anchor_v1_summary"]
    assert sha256(TEAMS / inp["anchor_sources"]["v2_splice_summary"]["path"]) == manifest["anchor_v2_summary"]
    manifest_after["embeddings_union_35m_npz_sha256"] = sha256(ROOT / "results/embeddings_union_35m.npz")
    manifest_after["read_only_inputs_unchanged"] = True
    dump_json(manifest_after, ROOT / "results/input_manifest_after.json")
    print(json.dumps(stability, indent=1), flush=True)
    print(json.dumps(headline, indent=1), flush=True)
    print("RBM20_SPLICE_35M_RUN_COMPLETE", flush=True)


if __name__ == "__main__":
    main()