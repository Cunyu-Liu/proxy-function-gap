#!/usr/bin/env python3
"""Round-2 independent verification of GSE349290 v2.

Independent implementations: sorted-key selection (pure Python), scipy ridge
solve, dict-based cluster bootstrap recomputation (first 300 replicates),
GPU deterministic re-inference of CNN + frozen checkpoints (maxdiff=0),
gate audit recomputation, contrast/CI/sign-p recomputation from boot arrays.
"""
import hashlib
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import linalg as sla
from scipy import stats

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_gse349290_v2"
V1 = TEAMS / "paper1_gse349290_quasiprospective_v1"
KMER = TEAMS / "kmer_proxy_v1_retry1/training"
SEEDS = list(range(20261129, 20261329))
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "ok": bool(ok), "detail": str(detail)})
    if not ok:
        print(f"FAIL {name}: {detail}", flush=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def r9(x):
    return np.round(np.asarray(x, dtype=float), 9)


def sel_sorted(labels, scores9, ids, perms, cap=16):
    """Pure-Python sorted-key selection, independent of lexsort vectorization."""
    n = len(labels)
    ov = sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[0]
    out = []
    for order in perms:
        if scores9 is None:
            idx = int(order[0])
        else:
            idx = sorted(order[:cap].tolist(), key=lambda i: (-scores9[i], ids[i], int(i)))[0]
        out.append(labels[ov] - labels[idx])
    return np.asarray(out)


def main():
    protocol = json.loads((ROOT / "protocol/gse349290_v2_frozen_protocol.json").read_text())
    digest = sha256(ROOT / "protocol/gse349290_v2_frozen_protocol.json")
    check("protocol_sha", digest == (ROOT / "protocol/gse349290_v2_protocol_sha256.txt").read_text().strip(), digest)
    summary = json.loads((ROOT / "results/summary.json").read_text())
    check("summary_protocol_sha", summary["protocol_sha256"] == digest)
    check("derived_hash", sha256(V1 / "derived/gse349290_5utr_derived.tsv.gz") == protocol["data"]["derived_sha256"])
    for s, d in protocol["arms"]["control_frozen_proxy"]["checkpoint_sha256"].items():
        check(f"ckpt_{s}", sha256(KMER / s / "best.pt") == d)

    frame = pd.read_csv(V1 / "derived/gse349290_5utr_derived.tsv.gz", sep="\t", float_precision="round_trip")
    frame["construct_id"] = frame["tile"] + "|" + frame["allele"] + "|" + frame["mr"]
    tiles = sorted(frame["tile"].unique(), key=lambda t: hashlib.sha256(f"20261240:{t}".encode()).hexdigest())
    dev_tiles = set(tiles[:len(tiles) // 2])
    frame["half"] = np.where(frame["tile"].isin(dev_tiles), "dev", "test")
    a = protocol["data"]["split"]["anchors"]
    check("split_anchors", len(frame) == a["constructs"] and len(tiles) == a["tiles"]
          and int((frame.half == "dev").sum()) == a["dev_constructs"]
          and int((frame.half == "test").sum()) == a["test_constructs"]
          and len(dev_tiles) == a["dev_tiles"])
    inner = sorted(dev_tiles, key=lambda t: hashlib.sha256(("gse349290v2-inner:" + t).encode()).hexdigest())
    fit_tiles = set(inner[:int(0.8 * len(inner))])
    frame["inner"] = np.where(frame.half != "dev", "none", np.where(frame.tile.isin(fit_tiles), "fit", "val"))
    ia = protocol["data"]["inner_train_split"]["anchors"]
    check("inner_anchors", int((frame.inner == "fit").sum()) == ia["fit_rows"]
          and int((frame.inner == "val").sum()) == ia["val_rows"]
          and len(fit_tiles) == ia["fit_tiles"])

    z = np.load(ROOT / "results/scores_all.npz")
    check("npz_ids_match_frame", np.array_equal(z["id"], frame.construct_id.to_numpy(dtype=str)))
    check("npz_labels_match_frame", np.array_equal(z["label"], frame.endpoint_mrl.to_numpy(dtype=float)))
    test = z["half"] == "test"
    tl, tids, tcl = z["label"][test], z["id"][test], z["tile"][test]
    perms = [np.random.default_rng(s).permutation(len(tl)) for s in SEEDS]
    boot = np.load(ROOT / "results/boot/gse349290_v2.npz")
    arm_scores = {"cnn_bon": z["s_cnn_raw"][test], "kmer_ridge_bon": z["s_ridge_raw"][test],
                  "frozen_bon": z["s_frozen_raw"][test], "random_n": None}
    selected = summary["selected_arm"]
    arm_scores["rgs"] = arm_scores["cnn_bon"] if selected == "cnn" else arm_scores["kmer_ridge_bon"]
    for name, raw in arm_scores.items():
        s9 = None if raw is None else r9(raw)
        regs = sel_sorted(tl, s9, tids, perms)
        md = float(np.max(np.abs(regs - boot[f"reg_{name}"])))
        check(f"regrets_sortedkey_{name}", md == 0.0, f"maxdiff={md}")
        check(f"mean_regret_{name}", abs(float(regs.mean()) - summary["arms"][name]["mean_regret"]) < 1e-12)

    # independent ridge solve (scipy Cholesky) with selected k/alpha
    ra = json.loads((ROOT / "results/ridge_audit.json").read_text())
    k, alpha = ra["selected_k"], ra["selected_alpha"]
    seqs = frame.construct.astype(str).tolist()

    def feats_k(seq, kk):
        dim = 4 ** kk
        v = np.zeros(dim + 3)
        for i in range(len(seq) - kk + 1):
            c = 0
            for b in seq[i:i + kk]:
                c = c * 4 + BASES[b]
            v[c] += 1
        v[:dim] /= len(seq) - kk + 1
        v[dim] = (seq.count("G") + seq.count("C")) / len(seq)
        v[dim + 1] = float("ATG" in seq)
        v[dim + 2] = max((len(p) for p in seq.replace("A", " ").replace("C", " ").replace("G", " ").split()), default=0) / 50
        return v

    F = np.stack([feats_k(s, k) for s in seqs])
    dm = (frame.half == "dev").to_numpy()
    y = frame.endpoint_mrl.to_numpy(dtype=float)
    gram = F[dm].T @ F[dm] + alpha * np.eye(F.shape[1])
    w = sla.cho_solve(sla.cho_factor(gram), F[dm].T @ y[dm])
    ridge_ind = F @ w
    md = float(np.max(np.abs(ridge_ind - z["s_ridge_raw"])))
    check("ridge_scipy_solve", md < 1e-8, f"maxdiff={md}")

    # independent bootstrap recomputation: first 300 replicates, dict-based clusters
    tile_rows = {}
    for i, t in enumerate(tcl):
        tile_rows.setdefault(str(t), []).append(i)
    cl_list = sorted(tile_rows)
    rows = [np.asarray(tile_rows[c]) for c in cl_list]
    rng = np.random.default_rng(20261241)
    nrep = 300
    maxdiff = {name: 0.0 for name in arm_scores}
    for b in range(nrep):
        sampled = rng.integers(0, len(cl_list), size=len(cl_list))
        idx = np.concatenate([rows[i] for i in sampled])
        bl = tl[idx]
        bids = [f"{tids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = [np.random.default_rng(s).permutation(len(bl)) for s in SEEDS]
        for name, raw in arm_scores.items():
            s9 = None if raw is None else r9(raw[idx])
            m = float(sel_sorted(bl, s9, bids, bperms).mean())
            maxdiff[name] = max(maxdiff[name], abs(m - boot[f"boot_{name}"][b]))
    for name, md in maxdiff.items():
        check(f"boot_recompute_{name}", md < 1e-9, f"maxdiff={md}")

    # CI + sign-p from saved boot arrays (independent percentile via sorted index)
    def pct(arr, q):
        s = np.sort(arr)
        pos = (len(s) - 1) * q / 100.0
        lo, hi = int(math.floor(pos)), int(math.ceil(pos))
        return float(s[lo] + (s[hi] - s[lo]) * (pos - lo))

    for cname, c in summary["contrasts"].items():
        if c.get("jitter_1e-10_carried"):
            continue
        aname, bname = cname.split("_minus_")
        amap = {"random": "random_n", "cnn": "cnn_bon", "kmer_ridge": "kmer_ridge_bon",
                "frozen": "frozen_bon", "rgs": "rgs"}
        da, db = boot[f"boot_{amap[aname]}"], boot[f"boot_{amap[bname]}"]
        dist = da - db
        ci = [pct(dist, 2.5), pct(dist, 97.5)]
        p = min(1.0, 2 * min(((dist >= 0).sum() + 1) / (len(dist) + 1), ((dist <= 0).sum() + 1) / (len(dist) + 1)))
        ok = abs(ci[0] - c["ci95"][0]) < 1e-9 and abs(ci[1] - c["ci95"][1]) < 1e-9 and abs(p - c["p_two_sided_sign"]) < 1e-12
        check(f"contrast_{cname}", ok, f"ci={ci} p={p}")
    # S1 rule recompute
    c = summary["contrasts"]["rgs_minus_random"]
    s1 = bool((c["ci95"][1] < 0 or c["ci95"][0] > 0) and c["p_two_sided_sign"] < 0.05 and c["delta"] < 0)
    check("S1_rule", s1 == summary["S1_significant_benefit"])
    check("S2_rule", summary["S2_substantial"] == bool(s1 and summary["arms"]["rgs"]["relative_regret_reduction_pct"] >= 10.0))

    # gate audit recomputation (dev, sorted-key)
    gate = json.loads((ROOT / "results/gate_audit.json").read_text())
    dev = z["half"] == "dev"
    dl, dids = z["label"][dev], z["id"][dev]
    dperms = [np.random.default_rng(s).permutation(len(dl)) for s in SEEDS]
    for a, key in [("cnn", "s_cnn_raw"), ("ridge", "s_ridge_raw")]:
        s9 = r9(z[key][dev])
        kk = max(3, int(np.ceil(0.1 * len(dl))))
        ptop = set(sorted(range(len(dl)), key=lambda i: (-s9[i], dids[i], i))[:kk])
        ttop = set(sorted(range(len(dl)), key=lambda i: (-dl[i], dids[i], i))[:kk])
        rec = len(ptop & ttop) / kk
        reg = float(sel_sorted(dl, s9, dids, dperms).mean())
        check(f"gate_recall_{a}", abs(rec - gate["dev_tail_recall"][a]) < 1e-12, f"{rec}")
        check(f"gate_regret_{a}", abs(reg - gate["dev_bon16_regret"][a]) < 1e-12, f"{reg}")
        raw = z[key][dev]
        uq, cnt = np.unique(np.round(raw, 9), return_counts=True)
        check(f"gate_degeneracy_{a}", bool(cnt.max() / len(raw) >= 0.5) == gate["degeneracy"][a]["degenerate"])
    dp, df_ = gate["degeneracy"]["cnn"]["degenerate"], gate["degeneracy"]["ridge"]["degenerate"]
    if dp and df_:
        trusts = False
    elif dp:
        trusts = False
    elif df_:
        trusts = True
    else:
        trusts = bool(gate["dev_tail_recall"]["cnn"] > gate["dev_tail_recall"]["ridge"]
                      and gate["dev_bon16_regret"]["cnn"] < gate["dev_bon16_regret"]["ridge"])
    check("gate_decision", trusts == gate["gate_trusts_primary"] and ("cnn" if trusts else "ridge") == gate["selected_arm"])

    # GPU deterministic re-inference: CNN final checkpoints + frozen ensemble
    os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
    assert os.environ.get("CUBLAS_WORKSPACE_CONFIG") == ":4096:8"
    import torch
    from torch import nn
    assert torch.cuda.is_available()
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")

    class SurfaceCNN(nn.Module):
        def __init__(self, dropout):
            super().__init__()
            self.features = nn.Sequential(
                nn.Conv1d(4, 32, kernel_size=9, padding=4), nn.ReLU(), nn.MaxPool1d(2),
                nn.Conv1d(32, 64, kernel_size=5, padding=2), nn.ReLU(), nn.MaxPool1d(2),
                nn.Conv1d(64, 64, kernel_size=3, padding=1), nn.ReLU(), nn.AdaptiveAvgPool1d(1))
            self.head = nn.Sequential(nn.Flatten(), nn.Linear(64, 32), nn.ReLU(),
                                      nn.Dropout(dropout), nn.Linear(32, 1))

        def forward(self, x):
            return self.head(self.features(x)).squeeze(1)

    X = np.zeros((len(seqs), 4, 155), dtype=np.float32)
    for r, s in enumerate(seqs):
        for c, b in enumerate(s):
            X[r, BASES[b], c] = 1.0
    ca = json.loads((ROOT / "results/cnn_audit.json").read_text())
    members = []
    for seed in [20261401, 20261402, 20261403]:
        ckp = ROOT / f"results/cnn_checkpoints/seed_{seed}/final.pt"
        check(f"cnn_ckpt_hash_{seed}", sha256(ckp) == ca["final_checkpoints"][str(seed)]["checkpoint_sha256"])
        ck = torch.load(ckp, map_location="cpu", weights_only=False)
        h = hashlib.sha256()
        for key in sorted(ck["model_state"]):
            h.update(key.encode())
            h.update(np.ascontiguousarray(ck["model_state"][key].numpy()).tobytes())
        check(f"cnn_state_hash_{seed}", h.hexdigest() == ck["model_state_sha256"])
        model = SurfaceCNN(ck["dropout"]).to(device).eval()
        model.load_state_dict(ck["model_state"])
        chunks = []
        with torch.inference_mode():
            for st in range(0, len(X), 2048):
                out = model(torch.from_numpy(X[st:st + 2048]).to(device))
                chunks.append((out * ck["scaler"]["scale"] + ck["scaler"]["mean"]).cpu().numpy())
        members.append(np.concatenate(chunks).astype(np.float64))
        torch.cuda.synchronize(device)
    cnn_re = np.stack(members).mean(axis=0)
    md = float(np.max(np.abs(cnn_re - z["s_cnn_raw"])))
    check("cnn_reinference_maxdiff0", md == 0.0, f"maxdiff={md}")

    class KmerRegressor(nn.Module):
        def __init__(self):
            super().__init__()
            self.layers = nn.Sequential(nn.Linear(259, 32), nn.ReLU(), nn.Linear(32, 1))

        def forward(self, x):
            return self.layers(x).squeeze(1)

    def feats32(seq):
        v = np.zeros(259, dtype=np.float32)
        for i in range(len(seq) - 3):
            c = 0
            for b in seq[i:i + 4]:
                c = c * 4 + BASES[b]
            v[c] += 1
        v[:256] /= len(seq) - 3
        v[256] = (seq.count("G") + seq.count("C")) / len(seq)
        v[257] = float("ATG" in seq)
        v[258] = max((len(p) for p in seq.replace("A", " ").replace("C", " ").replace("G", " ").split()), default=0) / 50
        return v

    F32 = np.stack([feats32(s) for s in seqs])
    fm = []
    for seed in (101, 202, 303):
        ck = torch.load(KMER / f"seed_{seed}/best.pt", map_location="cpu", weights_only=False)
        model = KmerRegressor().to(device).eval()
        model.load_state_dict(ck["model_state"])
        chunks = []
        with torch.inference_mode():
            for st in range(0, len(F32), 4096):
                out = model(torch.from_numpy(F32[st:st + 4096]).to(device))
                chunks.append((out * ck["scaler"]["scale"] + ck["scaler"]["mean"]).cpu().numpy())
        fm.append(np.concatenate(chunks).astype(np.float64))
        torch.cuda.synchronize(device)
    frozen_re = np.stack(fm).mean(axis=0)
    md = float(np.max(np.abs(frozen_re - z["s_frozen_raw"])))
    check("frozen_reinference_maxdiff0", md == 0.0, f"maxdiff={md}")

    # jitter point sensitivity independent recompute (selected arm)
    sel_raw = z["s_cnn_raw"][test] if selected == "cnn" else z["s_ridge_raw"][test]
    gaps = np.diff(np.sort(np.unique(sel_raw)))
    mg = float(gaps[gaps > 0].min())
    check("min_gap", abs(mg - summary["perturbation_guard"]["min_nonzero_raw_gap"]) < 1e-15)
    check("invariance_certificate", (mg > 2e-10) == summary["perturbation_guard"]["selection_invariance_certificate"])
    random_mean = summary["arms"]["random_n"]["mean_regret"]
    for eps in [1e-10, 1e-12]:
        u = np.array([int(hashlib.sha256(f"gse349290v2-jitter:{i}".encode()).hexdigest()[:16], 16) / 2**64 for i in tids])
        m = float(sel_sorted(tl, r9(sel_raw + u * eps), tids, perms).mean())
        rel = 100.0 * (random_mean - m) / random_mean
        got = summary["jitter_point_sensitivity"][selected][f"rel_pct_jitter_{eps:g}"]
        check(f"jitter_{eps:g}", abs(rel - got) < 1e-9, f"{rel} vs {got}")

    # diagnosis recompute
    diag = summary["diagnosis"]
    check("diag_cnn_r2", abs(diag["cnn_inner_val_r2"] - ca["inner_configs"][ca["selected_config"]]["val_r2"]) < 1e-12)
    check("diag_ridge_r2", abs(diag["ridge_inner_val_r2"] - ra["selected_val_r2"]) < 1e-12)
    mx = max(diag["cnn_inner_val_r2"], diag["ridge_inner_val_r2"])
    sp = summary["arms"]["rgs"]["global_spearman"]
    rule = "D1_intrinsic_noise_or_small_effects" if mx < 0.02 else (
        "D2_learnable_train_signal_does_not_transfer" if mx >= 0.05 and sp < 0.10 else "D3_descriptive_mixed")
    check("diag_rule", rule == diag["rule"], rule)
    sp_ind = float(stats.spearmanr(arm_scores["rgs"], tl).statistic)
    check("spearman_rgs", abs(sp_ind - sp) < 1e-12)

    n_fail = sum(1 for c in CHECKS if not c["ok"])
    out = {"round": 2, "n_checks": len(CHECKS), "n_fail": n_fail, "checks": CHECKS}
    (ROOT / "results/round2_results.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps({"round2": "PASS" if n_fail == 0 else "FAIL", "n_checks": len(CHECKS), "n_fail": n_fail}), flush=True)
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())