#!/usr/bin/env python3
"""RAD51D external-BENEFIT surface: 2026-public olaparib-fitness MAVE, held-out positions.

Position-cluster split train/dev/test (70/15/15); two ridge arms (dipeptide-composition
k-mer primary, full one-hot additive fallback) trained on train only, alpha chosen on a
train-internal subsplit; RGS gate calibrated on dev (tail recall + equal-budget regret);
one-shot test evaluation of blind_kmer / onehot / random / rgs at BoN-16 vs RandomN;
position-cluster bootstrap (5000 reps). Protocol frozen (SHA-256) before compute.

Endpoint = paper Supplementary Data 3 aascore (Rosace fitness, tile-normalized).
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_rad51d_external_v1"
PROTOCOL = Path(__file__).resolve().parent / "rad51d_external_frozen_protocol.json"
SEEDS = list(range(20261130, 20261330))
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INT = {a: i for i, a in enumerate(AA)}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def read_fasta(path):
    return "".join(l for l in Path(path).read_text().splitlines() if not l.startswith(">"))


def reconstruct():
    ref = read_fasta(ROOT / "raw/O75771.fasta")
    assert hashlib.sha256(ref.encode()).hexdigest() == "f2939789a24de9a38805f84db91e7d8e992ea7f3bc620c68d361ac25eaa3c537"
    paper = pd.read_csv(ROOT / "raw/rad51d_paper_scores.tsv", sep="\t")
    paper = paper.rename(columns={"lfsr.neg": "lfsr"})
    counts = pd.read_csv(ROOT / "raw/GSE312720_aa_counts.tsv.gz", sep="\t")
    cu = counts.drop_duplicates(["aa_num", "aa_ref", "aa_mut", "tile"])
    counts["cpm_p0"] = counts["counts_p0"] / counts.groupby(["tile", "repnum"])["counts_p0"].transform("sum") * 1e6
    low = counts.groupby(["aa_num", "aa_ref", "aa_mut"])["cpm_p0"].mean() <= 100
    joined = paper.merge(cu[["aa_num", "aa_ref", "aa_mut", "tile"]],
                         on=["aa_num", "aa_ref", "aa_mut", "tile"], how="left", indicator=True)
    recon = {
        "paper_rows": len(paper), "counts_unique": len(cu),
        "paper_not_in_counts": int((joined["_merge"] == "left_only").sum()),
        "counts_low_abundance": int(low.sum()),
        "paper_pass_cpm_false": int((paper["pass_cpm_filter"] == False).sum()),
        "paper_scored": int(paper["aascore"].notna().sum()),
    }
    assert recon["paper_rows"] == 6888 and recon["counts_unique"] == 6877
    assert recon["paper_not_in_counts"] == 11
    assert recon["counts_low_abundance"] == recon["paper_pass_cpm_false"] == 154
    keep = paper[(paper["varclass"] == "MIS") & paper["aascore"].notna() & (paper["pass_cpm_filter"] == True)]
    rows = []
    mismatches = 0
    for r in keep.itertuples():
        pos = int(r.aa_num)
        if ref[pos - 1] != r.aa_ref:
            mismatches += 1
            continue
        if r.aa_mut not in AA_TO_INT or r.aa_mut == r.aa_ref:
            continue
        seq = ref[:pos - 1] + r.aa_mut + ref[pos:]
        assert len(seq) == len(ref) and seq[pos - 1] == r.aa_mut
        rows.append({"hgvs": r.HGVSp, "pos": pos, "ref": r.aa_ref, "alt": r.aa_mut, "sequence": seq,
                     "score": float(r.aascore), "lfsr": float(r.lfsr), "tile": r.tile, "sd": float(r.sd)})
    frame = pd.DataFrame(rows)
    audit = {"reconciliation": recon, "kept": len(frame), "ref_mismatches": mismatches,
             "positions": int(frame.pos.nunique()),
             "score_min": float(frame.score.min()), "score_max": float(frame.score.max()),
             "score_median": float(frame.score.median()),
             "lfsr_le_0.01": int((frame.lfsr <= 0.01).sum()),
             "tiles": frame.tile.value_counts().to_dict(),
             "reference": "O75771", "reference_length": len(ref)}
    return frame, audit


def onehot(seqs, maxlen):
    x = np.zeros((len(seqs), maxlen * 20), dtype=np.float64)
    for i, s in enumerate(seqs):
        for j, ch in enumerate(s):
            x[i, j * 20 + AA_TO_INT[ch]] = 1.0
    return x


def kmer2(seqs, maxlen):
    x = np.zeros((len(seqs), 400), dtype=np.float64)
    for i, s in enumerate(seqs):
        for j in range(len(s) - 1):
            x[i, AA_TO_INT[s[j]] * 20 + AA_TO_INT[s[j + 1]]] += 1.0
        x[i] /= len(s) - 1
    return x


def ridge_fit(features, labels, alpha):
    gram = features.T @ features + alpha * np.eye(features.shape[1])
    return np.linalg.solve(gram, features.T @ labels)


def tail_recall(labels, scores):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k


def oracle_index(labels, ids):
    return sorted(range(len(labels)), key=lambda i: (-labels[i], ids[i], i))[0]


def choose(order, scores, ids, cap=16):
    return sorted(order[:cap], key=lambda i: (-scores[i], ids[i], int(i)))[0]


def selected_regrets(labels, scores, ids, perms):
    oracle_value = labels[oracle_index(labels, ids)]
    regrets = np.empty(len(perms))
    for k, order in enumerate(perms):
        index = int(order[0]) if scores is None else choose(order, scores, ids, 16)
        regrets[k] = oracle_value - labels[index]
    return regrets


def order_for_seed(n, seed):
    return np.random.default_rng(seed).permutation(n)


def sign_p(values, replicates):
    return min(1.0, 2 * min(((values >= 0).sum() + 1) / (replicates + 1),
                            ((values <= 0).sum() + 1) / (replicates + 1)))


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


def main():
    protocol = json.loads(PROTOCOL.read_text())
    recorded = ROOT / "protocol/protocol_sha256.txt"
    digest = sha256(PROTOCOL)
    if recorded.exists():
        assert recorded.read_text().strip() == digest, "protocol changed after freeze"
    else:
        recorded.parent.mkdir(parents=True, exist_ok=True)
        recorded.write_text(digest + "\n")
    assert protocol["analysis_id"] == "paper1_rad51d_external_v1"
    for name, want in protocol["source"]["raw_artifacts"].items():
        assert sha256(ROOT / "raw" / name) == want, f"raw artifact changed: {name}"

    frame, audit = reconstruct()
    assert len(frame) == protocol["eligibility"]["expected_n"]
    assert frame.pos.nunique() == protocol["eligibility"]["expected_positions"]
    assert audit["ref_mismatches"] == 0
    (ROOT / "derived").mkdir(parents=True, exist_ok=True)
    frame.to_csv(ROOT / "derived/rad51d_derived.tsv.gz", sep="\t", index=False)
    dump_json(audit, ROOT / "results/audit.json")

    salt = protocol["split"]["salt"]
    positions = sorted(frame["pos"].unique(), key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    n = len(positions)
    n_train = int(round(n * 0.7))
    n_dev = int(round(n * 0.15))
    train_p = set(positions[:n_train])
    dev_p = set(positions[n_train:n_train + n_dev])
    train_mask = frame["pos"].isin(train_p).to_numpy()
    dev_mask = frame["pos"].isin(dev_p).to_numpy()
    test_mask = ~(train_mask | dev_mask)

    seqs = frame["sequence"].tolist()
    maxlen = max(len(s) for s in seqs)
    y = frame["score"].to_numpy(dtype=float)
    ids_all = frame["hgvs"].astype(str).tolist()
    pos_all = frame["pos"].tolist()
    X_oh = onehot(seqs, maxlen)
    X_km = kmer2(seqs, maxlen)

    train_pos_list = frame.loc[train_mask, "pos"].tolist()
    alpha_oh, mse_oh = select_alpha(X_oh[train_mask], y[train_mask], train_pos_list, salt)
    alpha_km, mse_km = select_alpha(X_km[train_mask], y[train_mask], train_pos_list, salt)
    w_oh = ridge_fit(X_oh[train_mask], y[train_mask], alpha_oh)
    w_km = ridge_fit(X_km[train_mask], y[train_mask], alpha_km)
    s_oh = X_oh @ w_oh
    s_km = X_km @ w_km

    dev_labels = y[dev_mask]
    dev_ids = [ids_all[i] for i in np.flatnonzero(dev_mask)]
    dev_perms = [order_for_seed(len(dev_labels), s) for s in SEEDS]
    km_recall = tail_recall(dev_labels, s_km[dev_mask])
    oh_recall = tail_recall(dev_labels, s_oh[dev_mask])
    km_dev = float(selected_regrets(dev_labels, s_km[dev_mask], dev_ids, dev_perms).mean())
    oh_dev = float(selected_regrets(dev_labels, s_oh[dev_mask], dev_ids, dev_perms).mean())
    gate_trusts = bool(km_recall > oh_recall and km_dev < oh_dev)

    test_labels = y[test_mask]
    test_ids = [ids_all[i] for i in np.flatnonzero(test_mask)]
    test_pos = [pos_all[i] for i in np.flatnonzero(test_mask)]
    test_perms = [order_for_seed(len(test_labels), s) for s in SEEDS]
    rgs_scores = s_km[test_mask] if gate_trusts else s_oh[test_mask]
    arms = {"blind_kmer": s_km[test_mask], "onehot": s_oh[test_mask], "random": None, "rgs": rgs_scores}
    arm_regrets = {nm: selected_regrets(test_labels, sc, test_ids, test_perms) for nm, sc in arms.items()}

    plist = sorted(set(test_pos))
    prows = [np.asarray([i for i, p in enumerate(test_pos) if p == pl], dtype=int) for pl in plist]
    rng = np.random.default_rng(protocol["evaluation"]["bootstrap"]["seed"])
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
            boot[nm][b] = selected_regrets(bl, sc, bids, bperms).mean()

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

    summary = {
        "analysis_id": protocol["analysis_id"],
        "source": "GSE312720 / Nat Commun 10.1038/s41467-026-77941-y (2026-10), RAD51D olaparib fitness",
        "protocol_sha256": digest,
        "variants": len(frame), "train_variants": int(train_mask.sum()),
        "dev_variants": int(dev_mask.sum()), "test_variants": int(test_mask.sum()),
        "positions": {"train": len(train_p), "dev": len(dev_p), "test": len(plist)},
        "alpha": {"onehot": alpha_oh, "kmer": alpha_km},
        "subval_mse": {"onehot": mse_oh, "kmer": mse_km},
        "gate": {"kmer_tail_recall": km_recall, "onehot_tail_recall": oh_recall,
                 "kmer_dev_regret": km_dev, "onehot_dev_regret": oh_dev,
                 "trusts_kmer": gate_trusts},
        "arms": {nm: arm_summary(nm) for nm in arms},
        "contrasts": {
            "rgs_minus_random": contrast("random", "rgs"),
            "blind_kmer_minus_random": contrast("random", "blind_kmer"),
            "onehot_minus_random": contrast("random", "onehot"),
            "rgs_minus_onehot": contrast("onehot", "rgs"),
            "rgs_minus_blind_kmer": contrast("blind_kmer", "rgs"),
        },
        "gate_selected_better_arm": bool(
            (gate_trusts and arm_regrets["blind_kmer"].mean() <= arm_regrets["onehot"].mean())
            or (not gate_trusts and arm_regrets["onehot"].mean() <= arm_regrets["blind_kmer"].mean())),
        "significant_benefit": bool(contrast("random", "rgs")["ci95"][1] < 0 and contrast("random", "rgs")["p"] < 0.05),
        "random_regret_mean": random_regret,
        "test_evaluations": 1,
        "compute": "CPU numpy only; no GPU code path",
    }
    dump_json(summary, ROOT / "results/summary.json")
    np.savez(ROOT / "results/test_scores.npz",
             test_labels=test_labels, test_ids=np.asarray(test_ids), test_pos=np.asarray(test_pos),
             s_kmer=s_km[test_mask], s_onehot=s_oh[test_mask],
             dev_labels=dev_labels, dev_ids=np.asarray(dev_ids),
             s_kmer_dev=s_km[dev_mask], s_onehot_dev=s_oh[dev_mask])
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    sys.exit(main())