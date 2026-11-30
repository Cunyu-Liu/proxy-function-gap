#!/usr/bin/env python3
"""Round-2 independent verification of the eTIS quasi-prospective run (remote).

Independent implementations: pandas eligibility/split rebuild; GPU re-inference with a
different batch size; scipy cho_factor ridge refit; pure-Python sorted-key selection for
dev gate / CTC / test points; fractions.Fraction exact conformal quantile; manual
linear-interpolation quantile for bootstrap CIs. No import of the runner.
"""
import hashlib
import json
import math
import os
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.linalg import cho_factor, cho_solve

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_etis_quasiprospective_v1"
WEIGHTS = TEAMS / "fresh_proxy_cnn_v2/training/formal_run1_retry1"
SEEDS = list(range(20261201, 20261401))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"name": name, "ok": bool(ok), "detail": str(detail)})
    if not ok:
        print(f"FAIL {name}: {detail}", flush=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def kmer_features(sequence):
    values = np.zeros(259, dtype=np.float64)
    for index in range(len(sequence) - 3):
        code = 0
        for base in sequence[index:index + 4]:
            code = code * 4 + BASES[base]
        values[code] += 1
    values[:256] /= len(sequence) - 3
    values[256] = (sequence.count("G") + sequence.count("C")) / len(sequence)
    values[257] = float("ATG" in sequence)
    values[258] = max((len(p) for p in sequence.replace("A", " ").replace("C", " ").replace("G", " ").split()), default=0) / 50
    return values


def py_oracle(labels, ids):
    return max(range(len(labels)), key=lambda i: (labels[i], [-ord(c) for c in ids[i]], -i))


def py_choose(cands, scores, ids):
    if scores is None:
        return int(cands[0])
    return min(cands, key=lambda i: (-scores[i], ids[i], int(i)))


def py_regrets(labels, scores, ids, seeds):
    ov = labels[py_oracle(labels, ids)]
    out = []
    for s in seeds:
        order = np.random.default_rng(s).permutation(len(labels))
        idx = py_choose(order[:16].tolist(), scores, ids)
        out.append(ov - labels[idx])
    return np.asarray(out)


def py_recall(labels, scores, ids):
    n = len(labels)
    k = max(3, math.ceil(0.1 * n))
    pt = set(sorted(range(n), key=lambda i: (-scores[i], ids[i], i))[:k])
    tt = set(sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[:k])
    return len(pt & tt) / k


def manual_quantile(sorted_arr, q):
    n = len(sorted_arr)
    pos = (n - 1) * q
    lo = int(math.floor(pos))
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return sorted_arr[lo] * (1 - frac) + sorted_arr[hi] * frac


def main():
    protocol = json.loads((ROOT / "protocol/etis_frozen_protocol.json").read_text())
    check("protocol_digest", sha256(ROOT / "protocol/etis_frozen_protocol.json")
          == (ROOT / "protocol/etis_protocol_sha256.txt").read_text().strip())
    summary = json.loads((ROOT / "results/summary.json").read_text())
    gate = json.loads((ROOT / "results/gate_audit.json").read_text())
    ctc = json.loads((ROOT / "results/ctc_audit.json").read_text())
    z = np.load(ROOT / "results/scores_all.npz")

    # 1. rebuild eligibility + split from raw
    raw = pd.read_csv(ROOT / "data" / protocol["surface"]["file"], sep="\t", float_precision="round_trip")
    s = raw.Sequence
    elig = (s.str[-20:-17] == "ATG") & (s.str[:-20].str.len() >= 50) & raw["mean"].notna()
    e = raw[elig].copy().reset_index(drop=True)
    check("eligible_n", len(e) == 7319, len(e))
    cluster = s[elig].str[-50:].to_numpy()
    keys = sorted(set(cluster), key=lambda t: hashlib.sha256(("etis20261201:" + t).encode()).hexdigest())
    tr, dv = int(0.6 * len(keys)), int(0.2 * len(keys))
    split = np.array(["train" if i < tr else ("dev" if i < tr + dv else "test")
                      for i in range(len(keys))])
    key_index = {k: i for i, k in enumerate(keys)}
    split_rows = split[[key_index[c] for c in cluster]]
    check("split_match", np.array_equal(split_rows, z["split"]))
    check("label_match", np.array_equal(e["mean"].to_numpy(dtype=float), z["label"]))
    check("id_match", np.array_equal(e.Sequence.to_numpy(dtype=str), z["id"]))
    check("cluster_match", np.array_equal(cluster, z["cluster"]))
    for half in ["train", "dev", "test"]:
        fr = pd.read_csv(ROOT / "derived" / f"{half}_frame.tsv.gz", sep="\t", float_precision="round_trip")
        m = split_rows == half
        check(f"frame_{half}_n", len(fr) == int(m.sum()))
        check(f"frame_{half}_labels", np.array_equal(fr.label.to_numpy(dtype=float), z["label"][m]))

    # 2. independent GPU re-inference (batch 512)
    os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
    import torch
    from proxy_function_gap.trainer.model import FreshSampleCNN
    check("cuda_available", torch.cuda.is_available())
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")
    win50 = [seq[-70:-20] for seq in e.Sequence]
    enc = np.zeros((len(win50), 4, 50), dtype=np.float32)
    for r, seq in enumerate(win50):
        for c, b in enumerate(seq):
            enc[r, BASES[b], c] = 1.0
    members = []
    for seed in [11, 23, 37]:
        ck = torch.load(WEIGHTS / f"seed_{seed}/best.pt", map_location="cpu", weights_only=False)
        model = FreshSampleCNN().to(device).eval()
        model.load_state_dict(ck["model_state"])
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(enc), 512):
                x = torch.from_numpy(enc[start:start + 512]).to(device)
                out = model(x)
                chunks.append((out * ck["scaler"]["scale"] + ck["scaler"]["mean"]).cpu().numpy())
        members.append(np.concatenate(chunks).astype(np.float64))
        torch.cuda.synchronize(device)
    cnn2 = np.stack(members).mean(axis=0)
    maxdiff = float(np.abs(cnn2 - z["s_cnn_raw"]).max())
    check("cnn_reinference_maxdiff0", maxdiff == 0.0, maxdiff)

    # 3. ridge refit via scipy cho_factor (independent solve path)
    feats = np.stack([kmer_features(x) for x in e.Sequence])
    train_m = split_rows == "train"
    tr_clusters = sorted(set(cluster[train_m]), key=lambda t: hashlib.sha256(f"etis-alpha:{t}".encode()).hexdigest())
    cut = int(0.8 * len(tr_clusters))
    fit_m = train_m & np.isin(cluster, tr_clusters[:cut])
    val_m = train_m & ~fit_m
    y = z["label"]
    best_alpha, best_mse = None, float("inf")
    for alpha in [0.1, 1.0, 10.0, 100.0, 1000.0]:
        gram = feats[fit_m].T @ feats[fit_m] + alpha * np.eye(259)
        w = cho_solve(cho_factor(gram), feats[fit_m].T @ y[fit_m])
        mse = float(np.mean((feats[val_m] @ w - y[val_m]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    gram = feats[train_m].T @ feats[train_m] + best_alpha * np.eye(259)
    w = cho_solve(cho_factor(gram), feats[train_m].T @ y[train_m])
    ridge2 = feats @ w
    ridge_audit = json.loads((ROOT / "results/ridge_audit.json").read_text())
    check("ridge_alpha_match", best_alpha == ridge_audit["selected_alpha"], (best_alpha, ridge_audit["selected_alpha"]))
    rdiff = float(np.abs(ridge2 - z["s_ridge_raw"]).max())
    check("ridge_refit_maxdiff_lt_1e-8", rdiff < 1e-8, rdiff)

    # 4. pure-Python dev gate
    dev_m = split_rows == "dev"
    dl = y[dev_m]
    dids = z["id"][dev_m].tolist()
    dcnn = np.round(z["s_cnn_raw"][dev_m], 9).tolist()
    dridge = np.round(z["s_ridge_raw"][dev_m], 9).tolist()
    rec_c = py_recall(dl, dcnn, dids)
    rec_r = py_recall(dl, dridge, dids)
    reg_c = py_regrets(dl, dcnn, dids, SEEDS).mean()
    reg_r = py_regrets(dl, dridge, dids, SEEDS).mean()
    check("dev_recall_cnn", abs(rec_c - gate["dev_tail_recall"]["cnn"]) < 1e-12, (rec_c, gate["dev_tail_recall"]["cnn"]))
    check("dev_recall_ridge", abs(rec_r - gate["dev_tail_recall"]["ridge"]) < 1e-12)
    check("dev_regret_cnn", abs(reg_c - gate["dev_bon16_regret"]["cnn"]) < 1e-9, (reg_c, gate["dev_bon16_regret"]["cnn"]))
    check("dev_regret_ridge", abs(reg_r - gate["dev_bon16_regret"]["ridge"]) < 1e-9)
    for arm, raw_scores in [("cnn", z["s_cnn_raw"][dev_m]), ("ridge", z["s_ridge_raw"][dev_m])]:
        r9 = np.round(raw_scores, 9)
        _, counts = np.unique(r9, return_counts=True)
        deg = bool(counts.max() / len(r9) >= 0.5)
        check(f"degeneracy_{arm}", deg == gate["degeneracy"][arm]["degenerate"])
        check(f"max_tie_frac_{arm}", abs(counts.max() / len(r9) - gate["degeneracy"][arm]["max_tie_frac9"]) < 1e-12)
    dp = gate["degeneracy"]["cnn"]["degenerate"]
    df_ = gate["degeneracy"]["ridge"]["degenerate"]
    if dp and df_:
        trusts = False
    elif dp:
        trusts = False
    elif df_:
        trusts = True
    else:
        trusts = bool(rec_c > rec_r and reg_c < reg_r)
    check("gate_decision", trusts == gate["gate_trusts_primary"])

    # 5. CTC via Fraction exact quantile + counting ranks
    n_dev = len(dl)
    k = max(3, math.ceil(0.1 * n_dev))
    m = min(k, n_dev)
    q_frac = (Fraction(m + 1) * Fraction(19, 20))
    q = math.ceil(q_frac)
    check("ctc_q", q == ctc["cnn"]["q"] == ctc["ridge"]["q"], (q, ctc["cnn"]["q"]))
    elite = sorted(range(n_dev), key=lambda i: (-dl[i], dids[i], i))[:m]
    for arm, s9 in [("cnn", dcnn), ("ridge", dridge)]:
        ranks = {}
        for i in range(n_dev):
            ranks[i] = 1 + sum(1 for j in range(n_dev)
                               if (s9[j] > s9[i]) or (s9[j] == s9[i] and (dids[j], j) < (dids[i], i)))
        er = sorted(ranks[i] for i in elite)
        t = er[q - 1] if q <= m else None
        check(f"ctc_t_{arm}", t == ctc[arm]["t"], (t, ctc[arm]["t"]))
    tp, tf = ctc["cnn"]["t"], ctc["ridge"]["t"]
    ctc_trust = (tp is not None) and (tf is None or tp <= tf)
    check("ctc_decision", ctc_trust == ctc["trusts_primary"])

    # 6. pure-Python test point estimates
    test_m = split_rows == "test"
    tl = y[test_m]
    tids = z["id"][test_m].tolist()
    tcnn = np.round(z["s_cnn_raw"][test_m], 9).tolist()
    tridge = np.round(z["s_ridge_raw"][test_m], 9).tolist()
    regs_py = {"blind_frozen_bon": py_regrets(tl, tcnn, tids, SEEDS),
               "ridge_bon": py_regrets(tl, tridge, tids, SEEDS),
               "random_n": py_regrets(tl, None, tids, SEEDS)}
    sel = gate["selected_arm"]
    regs_py["rgs"] = regs_py["blind_frozen_bon"] if sel == "cnn" else regs_py["ridge_bon"]
    boot = np.load(ROOT / "results/boot/etis.npz")
    boot_map = {"blind_frozen_bon": "boot_cnn", "ridge_bon": "boot_ridge",
                "random_n": "boot_random", "rgs": "boot_rgs"}
    reg_map = {"blind_frozen_bon": "reg_cnn", "ridge_bon": "reg_ridge",
               "random_n": "reg_random", "rgs": "reg_rgs"}
    for arm in regs_py:
        check(f"test_perseed_{arm}", np.array_equal(regs_py[arm], boot[reg_map[arm]]))
        check(f"test_mean_{arm}", abs(regs_py[arm].mean() - summary["arms"][arm]["mean_regret"]) < 1e-9)
    random_mean = regs_py["random_n"].mean()
    for arm in regs_py:
        rel = 100.0 * (random_mean - regs_py[arm].mean()) / random_mean
        check(f"rel_pct_{arm}", abs(rel - summary["arms"][arm]["relative_regret_reduction_pct"]) < 1e-9)
        sb = np.sort(boot[boot_map[arm]])
        ci = [manual_quantile(sb, 0.025), manual_quantile(sb, 0.975)]
        frozen_ci = summary["arms"][arm]["regret_ci95"]
        check(f"ci95_{arm}", abs(ci[0] - frozen_ci[0]) < 1e-9 and abs(ci[1] - frozen_ci[1]) < 1e-9, (ci, frozen_ci))
    for cname, (a, b) in {"blind_frozen_minus_random": ("random_n", "blind_frozen_bon"),
                          "rgs_minus_random": ("random_n", "rgs"),
                          "ridge_minus_random": ("random_n", "ridge_bon"),
                          "rgs_minus_blind_frozen": ("blind_frozen_bon", "rgs"),
                          "blind_frozen_minus_ridge": ("ridge_bon", "blind_frozen_bon")}.items():
        dist = boot[boot_map[b]] - boot[boot_map[a]]
        sb = np.sort(dist)
        ci = [manual_quantile(sb, 0.025), manual_quantile(sb, 0.975)]
        p = min(1.0, 2 * min(((dist >= 0).sum() + 1) / (len(dist) + 1),
                             ((dist <= 0).sum() + 1) / (len(dist) + 1)))
        fz = summary["contrasts"][cname]
        check(f"contrast_delta_{cname}", abs((regs_py[b].mean() - regs_py[a].mean()) - fz["delta"]) < 1e-9)
        check(f"contrast_ci_{cname}", abs(ci[0] - fz["ci95"][0]) < 1e-9 and abs(ci[1] - fz["ci95"][1]) < 1e-9)
        check(f"contrast_p_{cname}", p == fz["p_two_sided_sign"], (p, fz["p_two_sided_sign"]))
    # 7. counts / decisions / semantics
    check("n_test", int(test_m.sum()) == summary["n_test"] == 1392)
    check("selected_arm", summary["selected_arm"] == gate["selected_arm"])
    check("mechanical_better", summary["mechanical_better_arm"]
          == ("cnn" if regs_py["blind_frozen_bon"].mean() < regs_py["ridge_bon"].mean() else "ridge"))
    check("endpoint_semantics_TIE", "TIE" in summary["endpoint_semantics"] and "NOT MRL" in summary["endpoint_semantics"])
    check("not_blind_disclosure", "NOT a blind test" in summary["quasi_prospective_note"])
    check("family_disclosure", "SAME translation-initiation endpoint family" in summary["family_disclosure"])
    n_fail = sum(1 for c in CHECKS if not c["ok"])
    result = {"round": 2, "n_checks": len(CHECKS), "n_fail": n_fail,
              "status": "PASS" if n_fail == 0 else "FAIL", "checks": CHECKS}
    (ROOT / "verification").mkdir(parents=True, exist_ok=True)
    (ROOT / "verification/round2_results.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({"round": 2, "n_checks": len(CHECKS), "n_fail": n_fail,
                      "status": result["status"]}, indent=1), flush=True)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())