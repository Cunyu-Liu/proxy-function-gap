#!/usr/bin/env python3
"""CTC-Gate v2 verification round 2: full pipeline rerun with independent implementations.

Independence vs the main run:
  - features reimplemented (Counter-based kmer, run-length GC/T logic);
  - ridge solved with scipy Cholesky (assume_a='pos') instead of numpy LU;
  - elite selection and score ranks in pure Python (counting definition of rank,
    stable tie-break by index), no argsort;
  - quantile index via fractions.Fraction exact arithmetic;
  - effects recomputed with a pure-Python loop (sequential summation);
  - frozen proxy scores re-scored on GPU and bit-compared to the saved artifacts.
Everything is compared against the main run's summary.json and NPZ artifacts.
"""
import hashlib
import json
import math
import os
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_ctc_gate_v2"
PROTOCOL_PATH = Path(__file__).resolve().parent / "ctc_gate_v2_frozen_protocol.json"
PROTOCOL_SHA256 = "5f3e8ae9a7c6e5caa6fc6a2a0bc88bc98c1518c8368cd0820a61c978e92ddc4f"
SEEDS = list(range(20261129, 20261329))


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def kmer_feats2(seq):
    from collections import Counter
    b2i = {"A": 0, "C": 1, "G": 2, "T": 3}
    v = np.zeros(259, dtype=np.float32)
    cnt = Counter(seq[i:i + 4] for i in range(len(seq) - 3))
    for kmer, c in cnt.items():
        code = 0
        for ch in kmer:
            code = (code << 2) | b2i[ch]
        v[code] = c
    v[:256] /= (len(seq) - 3)
    v[256] = sum(ch in "GC" for ch in seq) / len(seq)
    v[257] = float("ATG" in seq)
    best = cur = 0
    for ch in seq:
        cur = cur + 1 if ch not in "ACG" else 0
        best = max(best, cur)
    v[258] = best / 50
    return v


def onehot2(seqs, alphabet):
    maxlen = max(map(len, seqs))
    A = len(alphabet)
    F = np.zeros((len(seqs), A * maxlen), dtype=np.float32)
    for i, s in enumerate(seqs):
        for j, ch in enumerate(s):
            idx = alphabet.get(ch)
            if idx is not None:
                F[i, j * A + idx] = 1.0
    return F


def ridge_solve_pos(F, y, alpha):
    from scipy import linalg
    gram = F.T @ F + alpha * np.eye(F.shape[1])
    return linalg.solve(gram, F.T @ y, assume_a="pos")


def elite_ranks_py(labels, scores):
    n = len(labels)
    k = max(3, (n + 9) // 10)
    order = sorted(range(n), key=lambda i: (-float(labels[i]), i))
    elite = order[:k]
    s = [float(x) for x in scores]
    ranks = []
    for i in elite:
        si = s[i]
        r = 1 + sum(1 for j in range(n) if s[j] > si or (s[j] == si and j < i))
        ranks.append(r)
    return sorted(ranks), k, len(elite)


def quantile_fraction(elite_ranks, alpha_frac):
    m = len(elite_ranks)
    q = math.ceil(Fraction(m + 1) * (1 - alpha_frac))
    if q > m:
        return None, q
    return elite_ranks[q - 1], q


def gate2(tp, tf):
    if tp is None:
        return False
    if tf is None:
        return True
    return tp <= tf


def effect_py(labels, scores, ids, perms):
    n = len(labels)
    oi = min(range(n), key=lambda i: (-float(labels[i]), ids[i], i))
    oracle = float(labels[oi])
    tot = 0.0
    for perm in perms:
        rr = oracle - float(labels[int(perm[0])])
        if scores is None:
            continue
        prefix = [int(i) for i in perm[:16]]
        best = max(float(scores[i]) for i in prefix)
        tied = [i for i in prefix if float(scores[i]) == best]
        chosen = min(tied, key=lambda i: (ids[i], i))
        tot += (oracle - float(labels[chosen])) - rr
    return tot / len(perms)


def main():
    if sha256(PROTOCOL_PATH) != PROTOCOL_SHA256:
        raise RuntimeError("protocol hash mismatch")
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    sys.path.insert(0, str(TEAMS / "paper1_rgs_multisurface_v1/protocol"))
    import run_rgs_multisurface as R
    import torch
    if not torch.cuda.is_available():
        raise RuntimeError("real CUDA required")
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    device = torch.device("cuda:0")

    summary = json.loads((ROOT / "results/summary.json").read_text())
    rows = {r["surface"]: r for r in summary["rows"]}
    v1_rows = {r["surface"]: r for r in json.loads(
        (TEAMS / "paper1_ctc_gate_v1/results/summary.json").read_text())["rows"]}

    surfaces = {}
    for ctx in ["defined_tcell_r1", "defined_tcell_r2", "n50_hek293t_r1", "defined_hepg2_r1"]:
        surfaces[ctx] = R.load_mrna(ctx)
    surfaces["cao_pc3"] = R.load_cao()
    gse = R.load_gse(); gse["proxy"] = R.score_frozen(gse, "kmer", device); surfaces["gse349290"] = gse
    og = R.load_ogden(); og["proxy"] = R.score_frozen(og, "cnn", device); surfaces["ogden"] = og

    checks = []
    all_pass = True
    for i, (name, frame) in enumerate(surfaces.items()):
        seed_split = 20261250 + i
        clusters = sorted(frame["cluster"].unique(),
                          key=lambda c: hashlib.sha256(f"{seed_split}:{c}".encode()).hexdigest())
        n = len(clusters); n_train = int(round(n * 0.5)); n_dev = int(round(n * 0.25))
        train_c = set(clusters[:n_train]); dev_c = set(clusters[n_train:n_train + n_dev])
        train_mask = frame["cluster"].isin(train_c).to_numpy()
        dev_mask = frame["cluster"].isin(dev_c).to_numpy()
        test_mask = ~(train_mask | dev_mask)
        labels = frame["label"].to_numpy(dtype=float)
        ids = frame["id"].astype(str).tolist()
        proxy = frame["proxy"].to_numpy(dtype=float)
        if name in ("cao_pc3", "gse349290"):
            feats = np.stack([kmer_feats2(s) for s in frame["sequence"].astype(str)])
        else:
            alphabet = R.BASES if name.startswith(("defined", "n50")) else {a: j for j, a in enumerate("ACDEFGHIKLMNPQRSTVWY")}
            feats = onehot2(list(frame["sequence"]), alphabet)
        best_alpha, best_mse = None, float("inf")
        for alpha in R.ALPHAS:
            w = ridge_solve_pos(feats[train_mask], labels[train_mask], alpha)
            mse = float(np.mean((feats[dev_mask] @ w - labels[dev_mask]) ** 2))
            if mse < best_mse:
                best_mse, best_alpha = mse, alpha
        w = ridge_solve_pos(feats[train_mask], labels[train_mask], best_alpha)
        ridge = feats @ w

        art = np.load(ROOT / "results/artifacts" / f"{name}.npz", allow_pickle=True)
        row = rows[name]
        c = {"surface": name}
        c["split_labels_dev_bitmatch"] = bool(np.array_equal(labels[dev_mask], art["dev_labels"]))
        c["split_labels_test_bitmatch"] = bool(np.array_equal(labels[test_mask], art["test_labels"]))
        c["proxy_dev_bitmatch"] = bool(np.array_equal(proxy[dev_mask], art["dev_proxy"]))
        c["proxy_test_bitmatch"] = bool(np.array_equal(proxy[test_mask], art["test_proxy"]))
        c["test_ids_match"] = bool(list(art["test_ids"]) == [ids[j] for j in np.flatnonzero(test_mask)])
        c["ridge_dev_maxabsdiff"] = float(np.max(np.abs(ridge[dev_mask] - art["dev_ridge"])))
        c["ridge_test_maxabsdiff"] = float(np.max(np.abs(ridge[test_mask] - art["test_ridge"])))
        c["ridge_alpha_match"] = bool(best_alpha == row["ridge_alpha"])

        ranks_p, k_req, m_dev = elite_ranks_py(labels[dev_mask], proxy[dev_mask])
        ranks_f, _, m_f = elite_ranks_py(labels[dev_mask], ridge[dev_mask])
        tp, q2 = quantile_fraction(ranks_p, Fraction(1, 20))
        tf, q2f = quantile_fraction(ranks_f, Fraction(1, 20))
        trusts = gate2(tp, tf)
        q1 = math.ceil(Fraction(m_dev + 1) * Fraction(9, 10))
        tp1 = ranks_p[min(q1, len(ranks_p)) - 1]
        tf1 = ranks_f[min(q1, len(ranks_f)) - 1]
        c["m_dev_match"] = bool(m_dev == row["m_dev"] == m_f)
        c["k_requested_match"] = bool(k_req == row["k_dev_requested"])
        c["q_v2_match"] = bool(q2 == row["q_v2"] == q2f)
        c["t_primary_match"] = (tp == row["t_primary"])
        c["t_fallback_match"] = (tf == row["t_fallback"])
        c["trusts_match"] = bool(trusts == row["ctc_trusts"])
        c["v1_t_primary_match"] = bool(tp1 == row["t_primary_v1_recomputed"] == v1_rows[name]["t_primary"])
        c["v1_t_fallback_match"] = bool(tf1 == row["t_fallback_v1_recomputed"] == v1_rows[name]["t_fallback"])

        test_labels = labels[test_mask]
        test_ids = [ids[j] for j in np.flatnonzero(test_mask)]
        perms = [np.random.default_rng(s).permutation(len(test_labels)) for s in SEEDS]
        ctc_scores = proxy[test_mask] if trusts else ridge[test_mask]
        eff_ctc = effect_py(test_labels, ctc_scores, test_ids, perms)
        eff_blind = effect_py(test_labels, proxy[test_mask], test_ids, perms)
        eff_ridge = effect_py(test_labels, ridge[test_mask], test_ids, perms)
        c["effect_ctc_absdiff"] = abs(eff_ctc - row["ctc_minus_random"])
        c["effect_blind_absdiff"] = abs(eff_blind - row["blind_minus_random"])
        c["effect_ridge_absdiff"] = abs(eff_ridge - row["ridge_minus_random"])
        better = "blind" if eff_blind <= eff_ridge else "ridge"
        c["better_arm_match"] = bool(better == row["better_arm"])
        c["selected_better_match"] = bool((("blind" if trusts else "ridge") == better) == row["selected_better_arm"])

        hard = [c["split_labels_dev_bitmatch"], c["split_labels_test_bitmatch"],
                c["proxy_dev_bitmatch"], c["proxy_test_bitmatch"], c["test_ids_match"],
                c["ridge_alpha_match"], c["m_dev_match"], c["k_requested_match"], c["q_v2_match"],
                c["t_primary_match"], c["t_fallback_match"], c["trusts_match"],
                c["v1_t_primary_match"], c["v1_t_fallback_match"],
                c["better_arm_match"], c["selected_better_match"],
                c["ridge_dev_maxabsdiff"] < 1e-6, c["ridge_test_maxabsdiff"] < 1e-6,
                c["effect_ctc_absdiff"] < 1e-9, c["effect_blind_absdiff"] < 1e-9,
                c["effect_ridge_absdiff"] < 1e-9]
        c["pass"] = bool(all(hard))
        all_pass = all_pass and c["pass"]
        checks.append(c)
        print(json.dumps(c), flush=True)

    out = {"verification": "round2_independent_pipeline", "all_pass": bool(all_pass),
           "script_sha256": sha256(Path(__file__)),
           "independence": "Counter kmer + run-length features; scipy Cholesky ridge; pure-python counting ranks; Fraction quantile; pure-python effects; GPU re-scoring bit-comparison",
           "checks": checks}
    (ROOT / "verification").mkdir(exist_ok=True)
    (ROOT / "verification/round2_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"round2_all_pass": bool(all_pass)}))
    if not all_pass:
        raise RuntimeError("round2 verification FAILED")


if __name__ == "__main__":
    sys.exit(main())