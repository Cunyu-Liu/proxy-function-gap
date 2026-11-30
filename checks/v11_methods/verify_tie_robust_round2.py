#!/usr/bin/env python3
"""Round-2 INDEPENDENT verification of paper1_tie_robust_audit_v1.

Does NOT import the frozen runner or the round-1 audit script. Rebuilds every surface from
raw inputs with its own split/feature/ridge/selection/bootstrap implementations (lexsort-based
tie handling instead of sorted-key), re-infers Ogden CNN scores with its own deterministic
CUDA path, and compares:
  - rebuilt test/dev frames vs round-1 saved frames (exact),
  - baseline delta/CI/p vs BOTH the frozen v1 summaries and round-1 audit JSON (exact),
  - perturb_1e-10 / perturb_1e-12 / idhash delta/CI/p vs round-1 audit JSON (exact),
  - degeneracy metrics and gate-audit numbers vs round-1 JSON (exact),
  - input artifact hashes vs round-1 input manifest (unchanged).
Outputs ONLY to paper1_tie_robust_audit_v1/verification/.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
OUT = TEAMS / "paper1_tie_robust_audit_v1"
MS_DIR = TEAMS / "paper1_rgs_multisurface_v1"
GSE_DIR = TEAMS / "paper1_gse304851_external_benefit_v1"
SRC = TEAMS / "paper1_v3_strict_h1_retry1"
EVAL = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1"
SEEDS = list(range(20261129, 20261329))
REPS = 5000
ALPHAS = [0.1, 1.0, 10.0, 100.0, 1000.0]
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
AA = "ACDEFGHIKLMNPQRSTVWY"
MS_SEEDS = {"defined_tcell_r1": (20261250, 20261260), "defined_tcell_r2": (20261251, 20261261),
            "defined_hepg2_r1": (20261253, 20261263), "ogden": (20261256, 20261266)}
CHECKS = []


def check(name, ok, detail=None):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + name + ("" if detail is None else f" | {detail}"), flush=True)
    return ok


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1) + "\n")


def jitter(ids, eps):
    return np.array([eps * ((int(hashlib.sha256(("tieaudit-perturb:" + str(i)).encode()).hexdigest()[:16], 16)
                             / 2 ** 64) - 0.5) for i in ids], dtype=np.float64)


def hashes(ids):
    return np.array([hashlib.sha256(("tieaudit-idhash:" + str(i)).encode()).hexdigest() for i in ids])


def lex_pick(prefix, scores, keys):
    """argmax over prefix with tie key (score desc, keys asc, position asc) via lexsort."""
    order = np.lexsort((np.arange(len(prefix)), np.asarray(keys)[prefix], -scores[prefix]))
    return int(prefix[order[0]])


def oracle_value(labels, ids):
    order = np.lexsort((np.arange(len(labels)), np.asarray(ids), -labels))
    return labels[order[0]]


def regrets(labels, scores, ids, perms, keys=None):
    ov = oracle_value(labels, ids)
    out = np.empty(len(perms))
    kk = np.asarray(ids) if keys is None else keys
    for k, perm in enumerate(perms):
        if scores is None:
            idx = int(perm[0])
        else:
            idx = lex_pick(perm[:16], scores, kk)
        out[k] = ov - labels[idx]
    return out


def regrets_expected(labels, scores, perms):
    ov = float(labels.max())
    out = np.empty(len(perms))
    for k, perm in enumerate(perms):
        prefix = perm[:16]
        best = scores[prefix].max()
        out[k] = ov - float(labels[prefix[scores[prefix] == best]].mean())
    return out


def perms_for(n):
    return [np.random.default_rng(s).permutation(n) for s in SEEDS]


def sign_p(dist):
    return float(min(1.0, 2 * min(((dist >= 0).sum() + 1) / (len(dist) + 1),
                                  ((dist <= 0).sum() + 1) / (len(dist) + 1))))


def ci95(dist):
    return [float(x) for x in np.percentile(dist, [2.5, 97.5])]


def deg(scores):
    scores = np.asarray(scores, dtype=np.float64)
    vals, counts = np.unique(scores, return_counts=True)
    gaps = np.diff(vals)
    return {"n": len(scores), "n_unique_raw": int(len(vals)),
            "n_unique_round9": int(len(np.unique(np.round(scores, 9)))),
            "n_unique_round6": int(len(np.unique(np.round(scores, 6)))),
            "largest_exact_tie_group": int(counts.max()),
            "frac_rows_in_ties": float(counts[counts > 1].sum() / len(scores)),
            "min_nonzero_gap": float(gaps.min()) if len(gaps) else None,
            "n_adjacent_gaps_lt_1e-10": int((gaps < 1e-10).sum()),
            "score_min": float(scores.min()), "score_max": float(scores.max()),
            "score_std": float(scores.std())}


def recall_stable(labels, scores):
    k = max(3, int(np.ceil(0.1 * len(labels))))
    return len(set(np.argsort(-scores, kind="stable")[:k]) & set(np.argsort(-labels, kind="stable")[:k])) / k


def recall_keys(labels, scores, keys):
    k = max(3, int(np.ceil(0.1 * len(labels))))
    order = np.lexsort((np.arange(len(labels)), keys, -scores))
    return len(set(order[:k].tolist()) & set(np.argsort(-labels, kind="stable")[:k].tolist())) / k


def recall_expected(labels, scores):
    k = max(3, int(np.ceil(0.1 * len(labels))))
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    boundary = np.sort(scores)[::-1][k - 1]
    above = np.flatnonzero(scores > boundary)
    at = np.flatnonzero(scores == boundary)
    ov = sum(1 for i in above if int(i) in true_top) + ((k - len(above)) / len(at)) * sum(1 for i in at if int(i) in true_top)
    return ov / k


def load_mrna_own(ctx):
    labels = pd.read_csv(EVAL / ctx / "evaluator/labels.tsv.gz", sep="\t")
    rec = {}
    for path in sorted((SRC / ctx / "cnn_scores").glob("castillo_*.json")):
        payload = json.loads(path.read_text())
        for r in payload["records"]:
            rec[r["sequence_id"]] = (r["proxy_mean"], path.stem)
    rows = [(sid, labels_row["utr50"], labels_row["measured_rl"], *rec[sid])
            for sid, labels_row in zip(labels["sequence_id"], labels.to_dict("records"))]
    frame = pd.DataFrame(rows, columns=["id", "sequence", "label", "proxy", "cluster"])
    return frame


def load_ogden_own(device):
    import torch
    from torch import nn
    pool = pd.read_csv(TEAMS / "paper1_independent_ogden_v1/derived/ogden_aav2_liver_tropism_pool.tsv.gz", sep="\t")
    frame = pd.DataFrame({"id": pool["sequence"], "sequence": pool["sequence"],
                          "label": pool["endpoint_log2_tropism"], "cluster": pool["component_id"]})
    aa_to_int = {a: i for i, a in enumerate(AA)}
    tokens = np.asarray([[aa_to_int[a] for a in s] for s in frame["sequence"]], dtype=np.int64)

    class Net(nn.Module):
        def __init__(self):
            super().__init__()
            self.conv1 = nn.Conv1d(20, 64, kernel_size=3, padding=1)
            self.conv2 = nn.Conv1d(64, 64, kernel_size=3, padding=1)
            self.activation = nn.GELU()
            self.dropout = nn.Dropout(0.1)
            self.fc1 = nn.Linear(64 * 28, 128)
            self.fc2 = nn.Linear(128, 1)

        def forward(self, x):
            h = nn.functional.one_hot(x, num_classes=20).float().transpose(1, 2)
            h = self.activation(self.conv1(h))
            h = self.activation(self.conv2(h))
            h = torch.flatten(h, start_dim=1)
            h = self.activation(self.fc1(h))
            return self.fc2(self.dropout(h)).squeeze(-1)

    members = []
    for seed in (11, 23, 37):
        ck = torch.load(TEAMS / f"paper1_independent_ogden_v1/training/seed_{seed}/best.pt",
                        map_location="cpu", weights_only=False)
        model = Net().to(device).eval()
        model.load_state_dict(ck["state_dict"])
        chunks = []
        with torch.inference_mode():
            for start in range(0, len(tokens), 512):
                chunks.append(model(torch.from_numpy(tokens[start:start + 512]).to(device)).detach().cpu().numpy())
        members.append(np.concatenate(chunks) * ck["y_std"] + ck["y_mean"])
        torch.cuda.synchronize(device)
    frame["proxy"] = np.stack(members).mean(axis=0)
    return frame


def onehot_features(frame, dna):
    alphabet = BASES if dna else {a: i for i, a in enumerate(AA)}
    maxlen = max(len(s) for s in frame["sequence"])
    X = np.zeros((len(frame), len(alphabet) * maxlen), dtype=np.float32)
    for i, s in enumerate(frame["sequence"]):
        for j, ch in enumerate(s):
            if ch in alphabet:
                X[i, j * len(alphabet) + alphabet[ch]] = 1.0
    return X


def split_own(frame, seed_split):
    clusters = sorted(frame["cluster"].unique(),
                      key=lambda c: hashlib.sha256(f"{seed_split}:{c}".encode()).hexdigest())
    n = len(clusters)
    n_tr = int(round(n * 0.5))
    n_dv = int(round(n * 0.25))
    tr = set(clusters[:n_tr])
    dv = set(clusters[n_tr:n_tr + n_dv])
    train_mask = frame["cluster"].isin(tr).to_numpy()
    dev_mask = frame["cluster"].isin(dv).to_numpy()
    return train_mask, dev_mask, ~(train_mask | dev_mask)


def ridge_own(X, y, train_mask, seed_split, clusters):
    train_genes = clusters[train_mask]
    rank = np.asarray([hashlib.sha256(f"{seed_split + 1}:{c}".encode()).hexdigest() for c in train_genes])
    order = np.argsort(rank, kind="stable")
    cut = int(0.8 * len(order))
    Xt, yt = X[train_mask], y[train_mask]
    best_alpha, best_mse = None, float("inf")
    for alpha in ALPHAS:
        w = np.linalg.solve(Xt[order[:cut]].T @ Xt[order[:cut]] + alpha * np.eye(X.shape[1]),
                            Xt[order[:cut]].T @ yt[order[:cut]])
        mse = float(np.mean((Xt[order[cut:]] @ w - yt[order[cut:]]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    w = np.linalg.solve(Xt.T @ Xt + best_alpha * np.eye(X.shape[1]), Xt.T @ yt)
    return X @ w, best_alpha


def boot_variants(labels, ids, clusters, variant_scores, seed_boot, modes):
    """variant_scores: dict name->full scores array; modes: name->'frozen'/'idhash'/'expected'."""
    cl_list = sorted(set(clusters))
    rows = [np.asarray([i for i, c in enumerate(clusters) if c == cl], dtype=int) for cl in cl_list]
    rng = np.random.default_rng(seed_boot)
    names = list(variant_scores)
    boot = {n: np.empty(REPS) for n in names}
    boot_rand = np.empty(REPS)
    for b in range(REPS):
        sampled = rng.integers(0, len(cl_list), size=len(cl_list))
        idx = np.concatenate([rows[i] for i in sampled])
        bl = labels[idx]
        bids = [f"{ids[i]}#{r}" for r, i in enumerate(idx)]
        bp = perms_for(len(bl))
        boot_rand[b] = regrets(bl, None, bids, bp).mean()
        bh = None
        for n in names:
            sc = variant_scores[n][idx]
            if modes[n] == "expected":
                boot[n][b] = regrets_expected(bl, sc, bp).mean()
            elif modes[n] == "idhash":
                if bh is None:
                    bh = hashes(bids)
                boot[n][b] = regrets(bl, sc, bids, bp, keys=bh).mean()
            else:
                boot[n][b] = regrets(bl, sc, bids, bp).mean()
        if (b + 1) % 1000 == 0:
            print(f"    boot {b + 1}/{REPS}", flush=True)
    return boot, boot_rand


def verify_ms_surface(name, device):
    print(f"== round2 {name} ==", flush=True)
    audit = json.loads((OUT / "results" / f"{name}_audit.json").read_text())
    frozen = json.loads((MS_DIR / "results/summary.json").read_text())["surfaces"][name]
    seed_split, seed_boot = MS_SEEDS[name]
    if name == "ogden":
        frame = load_ogden_own(device)
    else:
        frame = load_mrna_own(name)
    train_mask, dev_mask, test_mask = split_own(frame, seed_split)
    y = frame["label"].to_numpy(dtype=float)
    ids = frame["id"].astype(str).tolist()
    clusters = frame["cluster"].astype(str).tolist()
    X = onehot_features(frame, dna=name.startswith("defined"))
    ridge, alpha = ridge_own(X, y, train_mask, seed_split, frame["cluster"].to_numpy())
    proxy = frame["proxy"].to_numpy(dtype=float)
    check(f"{name}.alpha_vs_frozen", alpha == frozen["gate"]["ridge_alpha"], f"alpha={alpha}")

    tf = pd.read_csv(OUT / "results" / f"{name}_test_frame.tsv.gz", sep="\t", float_precision="round_trip")
    tids = [ids[i] for i in np.flatnonzero(test_mask)]
    tcl = [clusters[i] for i in np.flatnonzero(test_mask)]
    tl = y[test_mask]
    tp = proxy[test_mask]
    tr = ridge[test_mask]
    check(f"{name}.test_frame_ids", tf["id"].tolist() == tids)
    check(f"{name}.test_frame_clusters", tf["cluster"].tolist() == tcl)
    check(f"{name}.test_frame_labels_exact", np.array_equal(tf["label"].to_numpy(), tl))
    check(f"{name}.test_frame_proxy_exact", np.array_equal(tf["proxy"].to_numpy(), tp),
          None if np.array_equal(tf["proxy"].to_numpy(), tp) else float(np.max(np.abs(tf["proxy"].to_numpy() - tp))))
    check(f"{name}.test_frame_ridge_exact", np.array_equal(tf["ridge"].to_numpy(), tr),
          None if np.array_equal(tf["ridge"].to_numpy(), tr) else float(np.max(np.abs(tf["ridge"].to_numpy() - tr))))
    j10 = jitter(tids, 1e-10)
    j12 = jitter(tids, 1e-12)
    sel = tp if audit["gate_trusts_frozen"] else tr
    check(f"{name}.test_frame_perturb10_exact", np.array_equal(tf["proxy_perturb10"].to_numpy(), tp + j10)
          and np.array_equal(tf["ridge_perturb10"].to_numpy(), tr + j10))
    check(f"{name}.test_frame_perturb12_exact", np.array_equal(tf["proxy_perturb12"].to_numpy(), tp + j12)
          and np.array_equal(tf["ridge_perturb12"].to_numpy(), tr + j12))

    df = pd.read_csv(OUT / "results" / f"{name}_dev_frame.tsv.gz", sep="\t", float_precision="round_trip")
    dids = [ids[i] for i in np.flatnonzero(dev_mask)]
    dl = y[dev_mask]
    dp = proxy[dev_mask]
    dr = ridge[dev_mask]
    check(f"{name}.dev_frame_exact", df["id"].tolist() == dids and np.array_equal(df["label"].to_numpy(), dl)
          and np.array_equal(df["proxy"].to_numpy(), dp) and np.array_equal(df["ridge"].to_numpy(), dr))

    # degeneracy
    for part, arr in (("test.proxy", tp), ("test.ridge", tr), ("dev.proxy", dp), ("dev.ridge", dr)):
        side, arm = part.split(".")
        check(f"{name}.deg.{part}", deg(arr) == audit["degeneracy"][side][arm])

    # gate audit conventions
    dh = hashes(dids)
    dj = jitter(dids, 1e-10)
    dperms = perms_for(len(dl))
    gate_specs = {
        "stable": (recall_stable(dl, dp), recall_stable(dl, dr),
                   regrets(dl, dp, dids, dperms).mean(), regrets(dl, dr, dids, dperms).mean()),
        "perturb_1e-10": (recall_stable(dl, dp + dj), recall_stable(dl, dr + dj),
                          regrets(dl, dp + dj, dids, dperms).mean(), regrets(dl, dr + dj, dids, dperms).mean()),
        "idhash": (recall_keys(dl, dp, dh), recall_keys(dl, dr, dh),
                   regrets(dl, dp, dids, dperms, keys=dh).mean(), regrets(dl, dr, dids, dperms, keys=dh).mean()),
        "tie_neutral": (recall_expected(dl, dp), recall_expected(dl, dr),
                        regrets_expected(dl, dp, dperms).mean(), regrets_expected(dl, dr, dperms).mean()),
    }
    for conv, (rp, rr, dpr, drr) in gate_specs.items():
        g = audit["gate_audit"][conv]
        ok = (float(rp) == g["proxy_recall"] and float(rr) == g["ridge_recall"]
              and float(dpr) == g["proxy_dev_regret"] and float(drr) == g["ridge_dev_regret"]
              and bool(rp > rr and dpr < drr) == g["gate_trusts"])
        check(f"{name}.gate.{conv}", ok)

    # significance variants
    tperms = perms_for(len(tl))
    variants = {"baseline": sel, "perturb_1e-10": sel + j10, "perturb_1e-12": sel + j12, "idhash": sel}
    modes = {"baseline": "frozen", "perturb_1e-10": "frozen", "perturb_1e-12": "frozen", "idhash": "idhash"}
    for conv in ("perturb_1e-10", "idhash", "tie_neutral"):
        vn = f"gateflip_{conv}"
        if vn in audit["variants"]:
            flipped = tr if audit["gate_trusts_frozen"] else tp
            variants[vn] = flipped + j10 if conv == "perturb_1e-10" else flipped
            modes[vn] = {"perturb_1e-10": "frozen", "idhash": "idhash", "tie_neutral": "expected"}[conv]
    boot, boot_rand = boot_variants(tl, tids, tcl, variants, seed_boot, modes)
    rand_point = float(regrets(tl, None, tids, tperms).mean())
    check(f"{name}.random_point_vs_frozen", rand_point == frozen["arms"]["random"]["mean_regret"])
    th = hashes(tids)
    for vn, sc in variants.items():
        if modes[vn] == "expected":
            reg = regrets_expected(tl, sc, tperms)
        elif modes[vn] == "idhash":
            reg = regrets(tl, sc, tids, tperms, keys=th)
        else:
            reg = regrets(tl, sc, tids, tperms)
        point = float(reg.mean())
        dist = boot[vn] - boot_rand
        got = {"delta": float(point - rand_point), "ci95": ci95(dist), "p": sign_p(dist)}
        want = audit["variants"][vn]
        ok = got["delta"] == want["delta"] and got["ci95"] == want["ci95"] and got["p"] == want["p"]
        check(f"{name}.variant.{vn}", ok, None if ok else json.dumps({"got": got, "want": {k: want[k] for k in got}}))
        if vn == "baseline":
            fz = frozen["contrasts"]["rgs_minus_random"]
            check(f"{name}.baseline_vs_frozen_v1", got["delta"] == fz["delta"] and got["ci95"] == fz["ci95"] and got["p"] == fz["p"])
    # verdict re-application
    keep = [audit["variants"][v]["significant"] and audit["variants"][v]["delta"] < 0
            for v in ("perturb_1e-10", "idhash")]
    verdict = "CONFIRMED_ROBUST" if all(keep) else ("FRAGILE" if any(keep) else "ARTIFACT")
    check(f"{name}.verdict_rule", verdict == audit["verdict"], verdict)


def gse_effect_arr(labels, scores, ids, perms, keys=None):
    ids_arr = np.asarray(ids)
    order = np.lexsort((np.arange(len(ids)), ids_arr, -labels))
    oracle = labels[order[0]]
    out = np.empty(len(perms))
    kk = ids_arr if keys is None else keys
    for k, perm in enumerate(perms):
        rr = oracle - labels[int(perm[0])]
        if scores is None:
            out[k] = 0.0
            continue
        prefix = perm[:16]
        best = scores[prefix].max()
        tied = prefix[scores[prefix] == best]
        if len(tied) > 1:
            sub = np.lexsort((np.arange(len(tied)), kk[tied], -scores[tied]))
            chosen = int(tied[sub[0]])
        else:
            chosen = int(tied[0])
        out[k] = (oracle - labels[chosen]) - rr
    return out


def verify_gse():
    name = "gse304851"
    print("== round2 gse304851 ==", flush=True)
    audit = json.loads((OUT / "results/gse304851_audit.json").read_text())
    frozen = json.loads((GSE_DIR / "results/summary.json").read_text())
    frame = pd.read_csv(GSE_DIR / "derived/gse304851_derived.tsv.gz", sep="\t")
    maxlen = max(len(s) for s in frame["sequence"])
    aa_to_int = {a: i for i, a in enumerate(AA)}
    X = np.zeros((len(frame), maxlen * 20), dtype=np.float64)
    for i, s in enumerate(frame["sequence"]):
        for j, ch in enumerate(s[:maxlen]):
            if ch in aa_to_int:
                X[i, j * 20 + aa_to_int[ch]] = 1.0
    y = frame["score"].to_numpy(dtype=float)
    positions = sorted(frame["pos"].unique(),
                       key=lambda p: hashlib.sha256(f"20261280:{p}".encode()).hexdigest())
    n = len(positions)
    n_tr = int(round(n * 0.7))
    n_dv = int(round(n * 0.15))
    train_mask = frame["pos"].isin(set(positions[:n_tr])).to_numpy()
    dev_mask = frame["pos"].isin(set(positions[n_tr:n_tr + n_dv])).to_numpy()
    test_mask = ~(train_mask | dev_mask)
    best_alpha, best_mse = None, float("inf")
    for alpha in [1.0, 10.0, 100.0, 1000.0]:
        w = np.linalg.solve(X[train_mask].T @ X[train_mask] + alpha * np.eye(X.shape[1]),
                            X[train_mask].T @ y[train_mask])
        mse = float(np.mean((X[dev_mask] @ w - y[dev_mask]) ** 2))
        if mse < best_mse:
            best_mse, best_alpha = mse, alpha
    w = np.linalg.solve(X[train_mask].T @ X[train_mask] + best_alpha * np.eye(X.shape[1]),
                        X[train_mask].T @ y[train_mask])
    scores = X @ w
    check("gse.alpha_vs_frozen", best_alpha == frozen["alpha"], f"alpha={best_alpha}")
    tl = y[test_mask]
    ts = scores[test_mask]
    tids = frame.loc[test_mask, "hgvs"].astype(str).tolist()
    tpos = frame.loc[test_mask, "pos"].tolist()
    tf = pd.read_csv(OUT / "results/gse304851_test_frame.tsv.gz", sep="\t", float_precision="round_trip")
    check("gse.test_frame_ids", tf["id"].tolist() == tids)
    check("gse.test_frame_pos", tf["pos"].tolist() == tpos)
    check("gse.test_frame_labels_exact", np.array_equal(tf["label"].to_numpy(), tl))
    check("gse.test_frame_ridge_exact", np.array_equal(tf["ridge"].to_numpy(), ts),
          None if np.array_equal(tf["ridge"].to_numpy(), ts) else float(np.max(np.abs(tf["ridge"].to_numpy() - ts))))
    j10 = jitter(tids, 1e-10)
    j12 = jitter(tids, 1e-12)
    check("gse.test_frame_perturb_exact", np.array_equal(tf["ridge_perturb10"].to_numpy(), ts + j10)
          and np.array_equal(tf["ridge_perturb12"].to_numpy(), ts + j12))
    check("gse.deg.test", deg(ts) == audit["degeneracy"]["test"]["ridge"])

    perms = perms_for(len(tl))
    ids_arr = np.asarray(tids)
    order = np.lexsort((np.arange(len(tids)), ids_arr, -tl))
    oracle = tl[order[0]]
    random_regret = float(np.mean([oracle - tl[int(p[0])] for p in perms]))
    check("gse.random_regret_vs_frozen", random_regret == frozen["random_regret_mean"])
    plist = sorted(set(tpos))
    prows = [np.asarray([i for i, p in enumerate(tpos) if p == pl], dtype=int) for pl in plist]
    variants = {"baseline": ts, "perturb_1e-10": ts + j10, "perturb_1e-12": ts + j12, "idhash": ts}
    rng = np.random.default_rng(20261281)
    boot = {v: np.empty(REPS) for v in variants}
    for b in range(REPS):
        sampled = rng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = tl[idx]
        bids = [f"{tids[i]}#{r}" for r, i in enumerate(idx)]
        bp = perms_for(len(bl))
        bh = None
        for v, sc_full in variants.items():
            bs = sc_full[idx]
            if v == "idhash":
                if bh is None:
                    bh = hashes(bids)
                boot[v][b] = float(gse_effect_arr(bl, bs, bids, bp, keys=bh).mean())
            else:
                boot[v][b] = float(gse_effect_arr(bl, bs, bids, bp).mean())
        if (b + 1) % 1000 == 0:
            print(f"    boot {b + 1}/{REPS}", flush=True)
    th = hashes(tids)
    for v, sc in variants.items():
        eff = gse_effect_arr(tl, sc, tids, perms, keys=th if v == "idhash" else None)
        point = float(eff.mean())
        got = {"proxy_minus_random": point, "ci95": ci95(boot[v]), "p": sign_p(boot[v])}
        want = audit["variants"][v]
        ok = (got["proxy_minus_random"] == want["proxy_minus_random"] and got["ci95"] == want["ci95"]
              and got["p"] == want["p"])
        check(f"gse.variant.{v}", ok, None if ok else json.dumps({"got": got, "want": {k: want[k] for k in got}}))
        if v == "baseline":
            okf = (point == frozen["proxy_minus_random"] and got["ci95"] == frozen["ci95"]
                   and got["p"] == frozen["p_two_sided_sign"])
            check("gse.baseline_vs_frozen_v1", okf)
    keep = [audit["variants"][v]["significant_benefit"] and audit["variants"][v]["proxy_minus_random"] < 0
            for v in ("perturb_1e-10", "idhash")]
    verdict = "CONFIRMED_ROBUST" if all(keep) else ("FRAGILE" if any(keep) else "ARTIFACT")
    check("gse.verdict_rule", verdict == audit["verdict"], verdict)


def main():
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    import torch
    if not torch.cuda.is_available():
        raise RuntimeError("real CUDA required")
    os.environ["CUDA_VISIBLE_DEVICES"] = "0"
    torch.cuda.set_device(0)
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.deterministic = True
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    device = torch.device("cuda:0")

    manifest = json.loads((OUT / "results/input_manifest.json").read_text())
    bad = [p for p, h in manifest.items() if sha256(p) != h]
    check("input_artifacts_unchanged", not bad, bad if bad else f"{len(manifest)} files")

    for name in ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden"]:
        verify_ms_surface(name, device)
    verify_gse()

    n_fail = sum(not c["pass"] for c in CHECKS)
    result = {"round": 2, "n_checks": len(CHECKS), "n_fail": n_fail,
              "status": "PASS" if n_fail == 0 else "FAIL", "checks": CHECKS}
    dump_json(result, OUT / "verification/round2_results.json")
    print(f"ROUND2 {result['status']}: {len(CHECKS)} checks, {n_fail} failures", flush=True)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())