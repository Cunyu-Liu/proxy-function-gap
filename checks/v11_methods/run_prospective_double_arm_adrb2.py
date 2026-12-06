#!/usr/bin/env python3
"""Prospective double-information-arm net-increment switch (ProteinGym ADRB2 Jones 2020).

Frozen protocol: prospective_double_arm_adrb2_frozen_protocol.json (SHA-256 recorded
before any functional-label access). Analysis-prospective on a previously unevaluated
competitive-prior inventory; NOT a blind test (data public since 2020, disclosed).
New relative to the Parkin runner: PRE-REGISTERED competitive/dominant regime criterion
(tau_sd=0.02); Go requires the competitive regime.

Stages (order enforced):
  prepare   -> input hash assertions + sequence reconstruction + split
  extract   -> ESM2-35M / 8M frozen embeddings on real CUDA (OOM exits code 75 for retry)
  fit       -> train-only ridge alpha selection + fit, raw float64 scores
  dev_audit -> dev non-degeneracy audit + delta_dev BEFORE any test evaluation; rejection stops run
  replay    -> 200 seeds x 200 pilot labels, 12-policy battery (R11 A/D caliber) + delta_pilot_mean
  deploy    -> one-shot seed-0 BoN-16 regret vs RandomN, position-cluster bootstrap
  summarize -> regime gate + Go / harm-avoidance / limited decision + prediction checks

One-shot guard: results/summary.json existence aborts replay/deploy/summarize.
The post-freeze derived table (first label access) is built separately by
build_adrb2_derived_postfreeze.py, which refuses to run before the protocol freeze.
"""
import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "scripts" / "gate_cross_task"))
import esm_common as E
from policy import decide, utility

TEAMS = E.TEAMS
ROOT = TEAMS / "paper1_prospective_double_arm_adrb2_v1"
PROTOCOL_PATH = HERE / "prospective_double_arm_adrb2_frozen_protocol.json"
DEPLOY_SEEDS = list(range(20261205, 20261405))
REPLAY_SEEDS = list(range(200))
BOOT_B = 5000
REPLAY_BOOT_B = 10000
ROUND = 9


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def protocol():
    return json.loads(PROTOCOL_PATH.read_text())


def assert_protocol():
    recorded = ROOT / "protocol/protocol_sha256.txt"
    assert recorded.exists(), "protocol must be frozen on remote before compute"
    assert recorded.read_text().strip() == sha(PROTOCOL_PATH), "protocol changed after freeze"


def assert_env():
    assert os.environ.get("CUBLAS_WORKSPACE_CONFIG") == ":4096:8", "CUBLAS_WORKSPACE_CONFIG=:4096:8 required"


def one_shot_guard():
    assert not (ROOT / "results/summary.json").exists(), "one-shot: summary exists, refusing re-evaluation"


def load_inputs():
    P = protocol()
    surf = P["surface"]
    derived = ROOT / "derived/adrb2_derived.tsv.gz"
    manifest = json.loads((ROOT / "derived/postfreeze_manifest.json").read_text())
    assert manifest["protocol_sha256"] == sha(PROTOCOL_PATH)
    assert sha(derived) == manifest["derived_sha256"], "derived artifact changed"
    frame = pd.read_csv(derived, sep="\t")
    vo_path = ROOT / "derived/adrb2_variants_only.tsv.gz"
    vo = pd.read_csv(vo_path, sep="\t")
    assert sha(vo_path) == surf["variants_only_sha256"]
    id_cols = ["hgvs", "pos", "ref", "alt", "sequence"]
    assert frame[id_cols].equals(vo[id_cols]), "identity frame diverged from pre-freeze audit"
    assert len(frame) == surf["eligibility"]["expected"]["kept_missense"] - manifest["nonfinite_dropped"]
    assert frame["hgvs"].is_unique
    ref = "".join(l.strip() for l in (ROOT / "raw/adrb2_target_seq.fasta").read_text().splitlines()
                  if not l.startswith(">"))
    assert hashlib.sha256(ref.encode()).hexdigest() == surf["reference"]["sequence_sha256"]
    assert sha(ROOT / "raw/adrb2_target_seq.fasta") == surf["reference"]["fasta_file_sha256"]
    up = "".join(l.strip() for l in (ROOT / "raw/P07550.fasta").read_text().splitlines()
                 if not l.startswith(">"))
    assert hashlib.sha256(up.encode()).hexdigest() == surf["reference"]["uniprot_P07550_sha256"]
    assert (ref == up) == surf["reference"]["target_seq_equals_uniprot"]
    wt = {}
    for r in frame.itertuples():
        p = int(r.pos)
        assert ref[p - 1] == r.ref, f"ref mismatch {r.hgvs}"
        assert r.sequence == ref[:p - 1] + r.alt + ref[p:], f"sequence mismatch {r.hgvs}"
        assert r.sequence[p - 1] == r.alt
        wt.setdefault(p, r.ref)
    assert "".join(wt[p] for p in sorted(wt)) == "".join(
        ref[p - 1] for p in sorted(wt)), "WT reconstruction mismatch"
    assert np.isfinite(frame["score"].to_numpy()).all()

    salt = surf["split"]["salt"]
    positions = sorted(frame["pos"].unique(),
                       key=lambda p: hashlib.sha256(f"{salt}:{p}".encode()).hexdigest())
    n = len(positions)
    n_train, n_dev = int(round(n * 0.7)), int(round(n * 0.15))
    train_p = set(positions[:n_train])
    dev_p = set(positions[n_train:n_train + n_dev])
    tr = frame["pos"].isin(train_p).to_numpy()
    dv = frame["pos"].isin(dev_p).to_numpy()
    te = ~(tr | dv)
    got = {"train_positions": len(train_p), "dev_positions": len(dev_p),
           "test_positions": int(frame.loc[te, "pos"].nunique()),
           "train_variants": int(tr.sum()), "dev_variants": int(dv.sum()),
           "test_variants": int(te.sum())}
    assert got == manifest["split_final"], f"split mismatch: {got}"
    assert got["dev_variants"] >= 200 and got["test_variants"] >= 417 and len(frame) >= 1000
    frame = frame.sort_values("hgvs").reset_index(drop=True)
    tr = frame["pos"].isin(train_p).to_numpy()
    dv = frame["pos"].isin(dev_p).to_numpy()
    te = ~(tr | dv)
    return P, frame, ref, tr, dv, te, got


def stage_prepare():
    assert_protocol()
    P, frame, ref, tr, dv, te, got = load_inputs()
    manifest = {
        "protocol_sha256": sha(PROTOCOL_PATH),
        "derived_sha256": sha(ROOT / "derived/adrb2_derived.tsv.gz"),
        "raw_csv_sha256": sha(ROOT / "raw/ADRB2_HUMAN_Jones_2020.csv"),
        "variants_only_sha256": sha(ROOT / "derived/adrb2_variants_only.tsv.gz"),
        "n": len(frame), "positions": int(frame["pos"].nunique()), "split": got,
        "split_prefrozen_identity": P["surface"]["split"]["expected"],
        "split_unchanged": got == P["surface"]["split"]["expected"],
        "reference_sha256": hashlib.sha256(ref.encode()).hexdigest(),
        "sequence_assertions_passed": len(frame),
    }
    assert manifest["raw_csv_sha256"] == P["surface"]["raw_csv_sha256"]
    E.dump_json(manifest, ROOT / "results/input_manifest.json")
    print(json.dumps(manifest, indent=1), flush=True)


def stage_extract():
    assert_protocol()
    assert_env()
    P, frame, ref, tr, dv, te, got = load_inputs()
    import torch
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA required; CPU silent downgrade forbidden")
    from huggingface_hub import try_to_load_from_cache
    for arm in ("primary", "fallback"):
        cfg = P["arms"][arm]
        out_npz = ROOT / f"results/embeddings_{cfg['name']}.npz"
        if out_npz.exists():
            z = np.load(out_npz, allow_pickle=False)
            assert np.array_equal(z["pos"], frame["pos"].to_numpy())
            assert np.array_equal(z["hgvs"], frame["hgvs"].to_numpy(dtype=str))
            print(f"reusing cached embeddings {out_npz}", flush=True)
            continue
        for name, want in cfg["weight_sha256"].items():
            cached = try_to_load_from_cache(cfg["hf_id"], name)
            assert cached and sha(cached) == want, f"model weight changed: {cfg['hf_id']} {name}"
        proto_arm = {"model": {"hf_id": cfg["hf_id"], "embedding_dim": cfg["embedding_dim"],
                               "num_layers": cfg["num_layers"], "batch_size": cfg["batch_size"]}}
        try:
            E.extract_embeddings(frame, ref, None, proto_arm, out_npz)
        except torch.cuda.OutOfMemoryError:
            print("CUDA OOM during extraction; exit 75 for wait-and-retry", flush=True)
            sys.exit(75)
        except RuntimeError as exc:
            if "out of memory" in str(exc).lower():
                print("CUDA OOM (RuntimeError) during extraction; exit 75 for wait-and-retry", flush=True)
                sys.exit(75)
            raise
    print("extract done", flush=True)


def stage_fit():
    assert_protocol()
    P, frame, ref, tr, dv, te, got = load_inputs()
    y = frame["score"].to_numpy(dtype=float)
    salt = P["surface"]["split"]["salt"]
    train_pos_list = frame.loc[tr, "pos"].tolist()
    scores, fit_info = {}, {}
    for arm in ("primary", "fallback"):
        cfg = P["arms"][arm]
        z = np.load(ROOT / f"results/embeddings_{cfg['name']}.npz", allow_pickle=False)
        assert np.array_equal(z["pos"], frame["pos"].to_numpy())
        X = z["X_esm"].astype(np.float64)
        assert X.shape[1] == cfg["features_dim"]
        alpha, mse = E.select_alpha(X[tr], y[tr], train_pos_list, salt)
        w = E.ridge_fit(X[tr], y[tr], alpha)
        scores[arm] = X @ w
        fit_info[arm] = {"name": cfg["name"], "alpha": alpha, "subval_mse": mse,
                         "n_train": int(tr.sum()), "features_dim": int(X.shape[1])}
    np.savez(ROOT / "results/scores_raw.npz",
             primary=scores["primary"], fallback=scores["fallback"],
             pos=frame["pos"].to_numpy(), hgvs=frame["hgvs"].to_numpy(dtype=str),
             y=y, train_mask=tr, dev_mask=dv, test_mask=te)
    E.dump_json(fit_info, ROOT / "results/fit_summary.json")
    print(json.dumps(fit_info, indent=1), flush=True)


def r2(scores, labels):
    ss_res = float(((labels - scores) ** 2).sum())
    ss_tot = float(((labels - labels.mean()) ** 2).sum())
    return 1.0 - ss_res / ss_tot


def max_tie_fraction(scores):
    s = np.round(np.asarray(scores), ROUND)
    _, counts = np.unique(s, return_counts=True)
    return float(counts.max() / len(s))


def stage_dev_audit():
    assert_protocol()
    P, frame, ref, tr, dv, te, got = load_inputs()
    z = np.load(ROOT / "results/scores_raw.npz", allow_pickle=False)
    assert np.array_equal(z["hgvs"], frame["hgvs"].to_numpy(dtype=str))
    y = frame["score"].to_numpy(dtype=float)
    dev = pd.DataFrame({"id": frame.loc[dv, "hgvs"].to_numpy(dtype=str),
                        "label": y[dv],
                        "primary": z["primary"][dv], "fallback": z["fallback"][dv]})
    dev = dev.sort_values("id").reset_index(drop=True)
    audit = {"n_dev": len(dev), "stage_order": "written BEFORE any test evaluation"}
    for arm in ("primary", "fallback"):
        s9 = np.round(dev[arm].to_numpy(), ROUND)
        audit[arm] = {
            "max_tie_fraction_round9": max_tie_fraction(dev[arm]),
            "degenerate": bool(max_tie_fraction(dev[arm]) >= 0.5),
            "distinct_raw": int(np.unique(dev[arm].to_numpy()).size),
            "distinct_round9": int(np.unique(s9).size),
            "dev_r2": r2(dev[arm].to_numpy(), dev["label"].to_numpy()),
            "dev_spearman": E.spearman(dev[arm].to_numpy(), dev["label"].to_numpy()),
            "dev_tail_recall_tie_robust": E.tail_recall(
                dev["label"].to_numpy(), s9, dev["id"].tolist()),
            "dev_bon16_utility": utility(dev["label"].to_numpy(), dev[arm].to_numpy()),
        }
    audit["both_non_degenerate"] = bool(not audit["primary"]["degenerate"]
                                        and not audit["fallback"]["degenerate"])
    audit["candidate_rejected"] = not audit["both_non_degenerate"]
    audit["rejection_rule"] = P["dev_nondeg_audit"]["rejection_rule"]
    tau = float(P["regime_criterion"]["tau_sd"])
    dev_sd = float(dev["label"].to_numpy().std(ddof=0))
    delta_dev = ((audit["primary"]["dev_bon16_utility"] - audit["fallback"]["dev_bon16_utility"])
                 / dev_sd) if dev_sd > 0 else 0.0
    audit["regime_inputs"] = {
        "tau_sd": tau,
        "dev_label_sd": dev_sd,
        "delta_dev": float(delta_dev),
        "dev_competitive": bool(abs(delta_dev) <= tau),
        "note": "full regime also requires abs(delta_pilot_mean) <= tau from the replay stage; final regime decided in summarize",
    }
    E.dump_json(audit, ROOT / "results/dev_audit.json")
    print(json.dumps(audit, indent=1), flush=True)
    if audit["candidate_rejected"]:
        E.dump_json({"analysis_id": P["analysis_id"], "protocol_sha256": sha(PROTOCOL_PATH),
                     "status": "candidate_rejected_dev_degeneracy",
                     "disclosure": "either arm degenerate on dev; double-information-arm question not evaluable on this candidate; honest rejection per frozen protocol",
                     "dev_audit": audit}, ROOT / "results/rejection_summary.json")
        print("CANDIDATE REJECTED (dev degeneracy); stopping before test", flush=True)
        sys.exit(0)


def panels_from_frame(frame, z, mask):
    y = frame["score"].to_numpy(dtype=float)
    f = pd.DataFrame({"id": frame.loc[mask, "hgvs"].to_numpy(dtype=str),
                      "label": y[mask],
                      "primary": z["primary"][mask], "fallback": z["fallback"][mask]})
    return f.sort_values("id").reset_index(drop=True)


def utility_guarded(panel):
    d = decide(panel)
    deg = [max_tie_fraction(panel[a]) >= 0.5 for a in ("primary", "fallback")]
    return bool(not deg[0] and (deg[1] or d["utility"])), deg


def stage_replay():
    one_shot_guard()
    assert_protocol()
    assert (ROOT / "results/dev_audit.json").exists(), "dev audit must precede test evaluation"
    dev_audit = json.loads((ROOT / "results/dev_audit.json").read_text())
    assert not dev_audit["candidate_rejected"]
    P, frame, ref, tr, dv, te, got = load_inputs()
    z = np.load(ROOT / "results/scores_raw.npz", allow_pickle=False)
    dev = panels_from_frame(frame, z, dv)
    test = panels_from_frame(frame, z, te)
    rows, drift = [], []
    for seed in REPLAY_SEEDS:
        rng = np.random.default_rng(seed)
        source = dev.iloc[rng.choice(len(dev), 200, replace=False)]
        pilot_idx = rng.choice(len(test), 200, replace=False)
        pilot = test.iloc[pilot_idx]
        rest = test.drop(pilot_idx)
        y = rest["label"].to_numpy()
        sd = y.std()
        assert sd > 0
        p, f = (utility(y, rest[a].to_numpy()) for a in ("primary", "fallback"))
        choices = {"always_primary": True, "always_fallback": False}
        for nm, cal in (("source", source), ("target", pilot)):
            choices.update({nm + "_" + k: v for k, v in decide(cal).items()})
        ug, deg = utility_guarded(pilot)
        choices["target_utility_guarded"] = ug
        choices["oracle"] = bool(p > f + 1e-10)
        for policy, primary in choices.items():
            loss = max(p, f) - (p if primary else f)
            rows.append(dict(seed=seed, policy=policy, chose_primary=primary,
                             oracle_primary=bool(p > f + 1e-10),
                             oracle_tie=bool(abs(p - f) <= 1e-10),
                             correct=bool(loss <= 1e-10),
                             oracle_loss_sd=float(loss / sd),
                             primary_utility=p, fallback_utility=f,
                             gap_sd=float(abs(p - f) / sd), remaining=len(rest),
                             pilot_degenerate_primary=deg[0], pilot_degenerate_fallback=deg[1]))
        py = pilot["label"].to_numpy()
        psd = py.std()
        up, uf = (utility(py, pilot[a].to_numpy()) for a in ("primary", "fallback"))
        pilot_gap = (up - uf) / psd if psd > 0 else 0.0
        rest_gap = (p - f) / sd
        drift.append(dict(seed=seed, pilot_gap_sd=float(pilot_gap), rest_gap_sd=float(rest_gap),
                          winner_flip=bool((pilot_gap > 1e-10) != (rest_gap > 1e-10)
                                           and abs(pilot_gap) > 1e-10 and abs(rest_gap) > 1e-10)))
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "results/replay_draws.csv.gz", index=False)
    drift_df = pd.DataFrame(drift)
    drift_df.to_csv(ROOT / "results/replay_drift.csv.gz", index=False)

    stats = df.groupby("policy").agg(accuracy=("correct", "mean"),
                                     loss_sd=("oracle_loss_sd", "mean"),
                                     pick_primary=("chose_primary", "mean"),
                                     replays=("seed", "size")).reset_index()
    stats = stats.set_index("policy")
    oracle_frac = float(df.loc[df.policy == "oracle", "oracle_primary"].mean())
    mean_gap = float(df.loc[df.policy == "oracle", "gap_sd"].mean())

    per_seed = df.pivot(index="seed", columns="policy", values="oracle_loss_sd")
    acc_seed = df.pivot(index="seed", columns="policy", values="correct")
    rng = np.random.default_rng(20261205)
    bidx = rng.integers(0, len(REPLAY_SEEDS), (REPLAY_BOOT_B, len(REPLAY_SEEDS)))

    def compare(gate, other):
        d = (per_seed[gate] - per_seed[other]).to_numpy()
        boot = d[bidx].mean(axis=1)
        ci = [float(v) for v in np.percentile(boot, [2.5, 97.5])]
        acc_gain = float(stats.loc[gate, "accuracy"] - stats.loc[other, "accuracy"])
        loss_saved = float(stats.loc[other, "loss_sd"] - stats.loc[gate, "loss_sd"])
        return {"accuracy_gain": acc_gain, "loss_saved_sd": loss_saved,
                "dual_threshold_pass": bool(acc_gain >= 0.05 and loss_saved >= 0.01),
                "paired_loss_diff_mean": float(d.mean()), "replay_boot_ci95": ci,
                "replay_sig_favorable": bool(ci[1] < 0),
                "acc_boot_ci95": [float(v) for v in np.percentile(
                    (acc_seed[gate].to_numpy(dtype=float)
                     - acc_seed[other].to_numpy(dtype=float))[bidx].mean(axis=1),
                    [2.5, 97.5])]}

    G = "target_utility_guarded"
    comparisons = {
        "G_vs_always_primary": compare(G, "always_primary"),
        "G_vs_always_fallback": compare(G, "always_fallback"),
        "G_vs_target_guarded_dual_head": compare(G, "target_guarded_dual"),
        "G_vs_source_utility_label_source": compare(G, "source_utility"),
        "G_vs_target_utility_guard_effect": compare(G, "target_utility"),
        "G_vs_target_ctc": compare(G, "target_ctc"),
    }
    rho = E.spearman(drift_df["pilot_gap_sd"].to_numpy(), drift_df["rest_gap_sd"].to_numpy())
    summary = {
        "protocol_sha256": sha(PROTOCOL_PATH),
        "n_replays": len(REPLAY_SEEDS), "pilot_labels": 200,
        "n_dev": len(dev), "n_test": len(test),
        "oracle_primary_fraction": oracle_frac, "mean_gap_sd": mean_gap,
        "oracle_dominant_arm": ("primary" if oracle_frac == 1.0
                                else "fallback" if oracle_frac == 0.0 else None),
        "per_policy": stats.to_dict("index"),
        "comparisons": comparisons,
        "composition_drift": {"spearman_pilot_vs_rest_gap": rho,
                              "winner_flips": int(drift_df["winner_flip"].sum()),
                              "n": len(drift_df)},
        "regime_inputs": {
            "delta_pilot_mean": float(drift_df["pilot_gap_sd"].mean()),
            "mean_abs_pilot_gap_sd": float(drift_df["pilot_gap_sd"].abs().mean()),
        },
        "pilot_degeneracy_ever": {"primary": int(df.pilot_degenerate_primary.sum() > 0),
                                  "fallback": int(df.pilot_degenerate_fallback.sum() > 0)},
    }
    E.dump_json(summary, ROOT / "results/replay_summary.json")
    print(json.dumps({k: summary[k] for k in ("oracle_primary_fraction", "mean_gap_sd",
                                              "composition_drift", "regime_inputs")}, indent=1), flush=True)
    print(stats.to_string(), flush=True)


def stage_deploy():
    one_shot_guard()
    assert_protocol()
    assert (ROOT / "results/dev_audit.json").exists(), "dev audit must precede test evaluation"
    dev_audit = json.loads((ROOT / "results/dev_audit.json").read_text())
    assert not dev_audit["candidate_rejected"]
    P, frame, ref, tr, dv, te, got = load_inputs()
    z = np.load(ROOT / "results/scores_raw.npz", allow_pickle=False)
    dev = panels_from_frame(frame, z, dv)
    test = panels_from_frame(frame, z, te)
    rng = np.random.default_rng(0)
    source0 = dev.iloc[rng.choice(len(dev), 200, replace=False)]
    pilot0_idx = rng.choice(len(test), 200, replace=False)
    pilot0 = test.iloc[pilot0_idx]
    ev = test.drop(pilot0_idx).reset_index(drop=True)
    g_choice, deg = utility_guarded(pilot0)
    sg_choice = decide(source0)["guarded_dual"]
    y = ev["label"].to_numpy()
    ids = ev["id"].tolist()
    test_pos_full = frame.loc[te, "pos"].to_numpy()
    keep = np.setdiff1d(np.arange(len(test)), pilot0_idx)
    pos = test_pos_full[keep]
    assert len(pos) == len(ev)
    s35_raw, s8_raw = ev["primary"].to_numpy(), ev["fallback"].to_numpy()
    s35, s8 = np.round(s35_raw, ROUND), np.round(s8_raw, ROUND)
    gated_raw = s35_raw if g_choice else s8_raw
    sg_raw = s35_raw if sg_choice else s8_raw
    arms = {"random": None, "esm35": s35, "esm8": s8,
            "gated": np.round(gated_raw, ROUND),
            "source_gated": np.round(sg_raw, ROUND)}
    perms = [E.order_for_seed(len(ev), s) for s in DEPLOY_SEEDS]
    arm_regrets = {nm: E.selected_regrets(y, sc, ids, perms)[0] for nm, sc in arms.items()}

    plist = sorted(set(pos.tolist()))
    prows = [np.asarray([i for i, p in enumerate(pos) if p == pl], dtype=int) for pl in plist]
    brng = np.random.default_rng(20261206)
    boot = {nm: np.empty(BOOT_B) for nm in arms}
    for b in range(BOOT_B):
        sampled = brng.integers(0, len(plist), size=len(plist))
        idx = np.concatenate([prows[i] for i in sampled])
        bl = y[idx]
        bids = [f"{ids[i]}#{r}" for r, i in enumerate(idx)]
        bperms = [E.order_for_seed(len(bl), s) for s in DEPLOY_SEEDS]
        for nm, sc in arms.items():
            boot[nm][b] = E.selected_regrets(bl, None if sc is None else sc[idx], bids, bperms)[0].mean()
        if b % 500 == 0:
            print(f"deploy bootstrap {b}/{BOOT_B}", flush=True)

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
        p = E.sign_p(dist, BOOT_B)
        return {"delta": point, "ci95": ci, "p": float(p),
                "significant": bool((ci[1] < 0 or ci[0] > 0) and p < 0.05)}

    perturb = {}
    for jitter in (0.0, 1e-12, 1e-10):
        jr = np.random.default_rng(20261207)
        sc = gated_raw if jitter == 0.0 else gated_raw + jr.uniform(-jitter, jitter, size=len(ev))
        reg = float(E.selected_regrets(y, sc, ids, perms)[0].mean())
        perturb[str(jitter)] = {"gated_mean_regret": reg,
                                "relative_regret_reduction_pct": 100.0 * (random_regret - reg) / random_regret}

    def min_gap(s):
        u = np.sort(np.unique(np.round(s, ROUND)))
        d = np.diff(u)
        return float(d[d > 0].min()) if (d > 0).any() else 0.0

    summary = {
        "protocol_sha256": sha(PROTOCOL_PATH),
        "caliber": "tie-robust round9; BoN-16 choose tie-break (-score, hgvs, row index); RandomN=first of permutation",
        "deploy_split": {"seed": 0, "pilot_labels": 200, "eval_rows": len(ev),
                         "eval_positions": len(plist)},
        "gate_decisions": {"utility_guarded_chooses_primary": g_choice,
                           "source_guarded_dual_chooses_primary": sg_choice,
                           "pilot_degenerate": deg},
        "arms": {nm: arm_summary(nm) for nm in arms},
        "contrasts": {
            "gated_minus_random": contrast("random", "gated"),
            "gated_minus_esm35": contrast("esm35", "gated"),
            "gated_minus_esm8": contrast("esm8", "gated"),
            "esm35_minus_esm8": contrast("esm8", "esm35"),
            "source_gated_minus_random": contrast("random", "source_gated"),
        },
        "random_regret_mean": random_regret,
        "diagnostics": {
            "eval_r2": {"esm35": r2(s35_raw, y), "esm8": r2(s8_raw, y)},
            "eval_spearman": {"esm35": E.spearman(s35_raw, y), "esm8": E.spearman(s8_raw, y)},
            "distinct_scores": {nm: {"raw": int(np.unique(sc).size),
                                     "round9": int(np.unique(np.round(sc, ROUND)).size)}
                                for nm, sc in (("esm35", s35_raw), ("esm8", s8_raw))},
            "max_tie_fraction_round9": {"esm35": max_tie_fraction(s35_raw),
                                        "esm8": max_tie_fraction(s8_raw)},
            "min_nonzero_round9_gap": {"esm35": min_gap(s35_raw), "esm8": min_gap(s8_raw)},
            "perturbation_table_raw_caliber": perturb,
        },
        "test_evaluations": 1,
    }
    E.dump_json(summary, ROOT / "results/deploy_summary.json")
    print(json.dumps(summary["arms"], indent=1), flush=True)
    print(json.dumps(summary["contrasts"], indent=1), flush=True)


def regime_decision(dev_audit, rep, P):
    """Pre-registered competitive/dominant regime criterion (frozen before label access).

    competitive iff abs(delta_dev) <= tau_sd AND abs(delta_pilot_mean) <= tau_sd.
    Returns the regime record; Go is gated on competitive in stage_summarize.
    """
    crit = P["regime_criterion"]
    tau = float(crit["tau_sd"])
    delta_dev = float(dev_audit["regime_inputs"]["delta_dev"])
    delta_pilot_mean = float(rep["regime_inputs"]["delta_pilot_mean"])
    competitive = bool(abs(delta_dev) <= tau and abs(delta_pilot_mean) <= tau)
    return {
        "tau_sd": tau,
        "delta_dev": delta_dev,
        "delta_pilot_mean": delta_pilot_mean,
        "dev_competitive": bool(abs(delta_dev) <= tau),
        "pilot_competitive": bool(abs(delta_pilot_mean) <= tau),
        "regime": "competitive" if competitive else "dominant",
        "competitive_regime": competitive,
        "criterion": crit["competitive_regime"],
        "dominant_branch_note": crit["dominant_regime"],
    }


def stage_summarize():
    one_shot_guard()
    assert_protocol()
    P = protocol()
    dev_audit = json.loads((ROOT / "results/dev_audit.json").read_text())
    assert not dev_audit["candidate_rejected"]
    rep = json.loads((ROOT / "results/replay_summary.json").read_text())
    dep = json.loads((ROOT / "results/deploy_summary.json").read_text())
    fit = json.loads((ROOT / "results/fit_summary.json").read_text())
    inp = json.loads((ROOT / "results/input_manifest.json").read_text())

    regime = regime_decision(dev_audit, rep, P)
    G = "target_utility_guarded"
    cp, cf = rep["comparisons"]["G_vs_always_primary"], rep["comparisons"]["G_vs_always_fallback"]
    dom = rep["oracle_dominant_arm"]
    power_ceiling = dom is not None
    dual_both = cp["dual_threshold_pass"] and cf["dual_threshold_pass"]
    replay_sig_both = cp["replay_sig_favorable"] and cf["replay_sig_favorable"]
    d35, d8 = dep["contrasts"]["gated_minus_esm35"], dep["contrasts"]["gated_minus_esm8"]
    deploy_sig_both = (d35["significant"] and d35["delta"] < 0
                       and d8["significant"] and d8["delta"] < 0)
    go = bool(regime["competitive_regime"] and dual_both and replay_sig_both
              and deploy_sig_both and not power_ceiling)

    inferior = "always_fallback" if rep["per_policy"]["always_fallback"]["loss_sd"] >= \
        rep["per_policy"]["always_primary"]["loss_sd"] else "always_primary"
    inf_comp = rep["comparisons"]["G_vs_" + inferior]
    inf_deploy = dep["contrasts"]["gated_minus_esm8" if inferior == "always_fallback"
                                  else "gated_minus_esm35"]
    harm_avoidance = bool(inf_comp["replay_sig_favorable"] and inf_deploy["significant"]
                          and inf_deploy["delta"] < 0)
    if go:
        branch = "go_net_increment_established"
    elif harm_avoidance:
        branch = "gate_value_harm_avoidance_abstention"
    else:
        branch = "gate_value_limited_on_this_inventory"

    preds = {
        "P1": {"claim": "both arms dev non-degenerate and dev Spearman > 0.2",
               "hit": bool(dev_audit["both_non_degenerate"]
                           and dev_audit["primary"]["dev_spearman"] > 0.2
                           and dev_audit["fallback"]["dev_spearman"] > 0.2)},
        "P2": {"claim": "COMPETITIVE regime: abs(delta_dev) <= tau AND abs(delta_pilot_mean) <= tau",
               "hit": regime["competitive_regime"],
               "delta_dev": regime["delta_dev"],
               "delta_pilot_mean": regime["delta_pilot_mean"],
               "tau_sd": regime["tau_sd"],
               "oracle_primary_fraction": rep["oracle_primary_fraction"],
               "power_ceiling_triggered": power_ceiling},
        "P3": {"claim": "G passes dual threshold vs inferior fixed arm",
               "hit": bool(inf_comp["dual_threshold_pass"]), "inferior_arm": inferior},
        "P4": {"claim": "head effect G vs target_guarded_dual >= 5pp and >= 0.01 SD",
               "hit": bool(rep["comparisons"]["G_vs_target_guarded_dual_head"]["dual_threshold_pass"])},
        "P5": {"claim": "label-source effect G vs source_utility >= 5pp and >= 0.01 SD",
               "hit": bool(rep["comparisons"]["G_vs_source_utility_label_source"]["dual_threshold_pass"])},
        "P6": {"claim": "deploy gated_minus_random significant",
               "hit": bool(dep["contrasts"]["gated_minus_random"]["significant"]
                           and dep["contrasts"]["gated_minus_random"]["delta"] < 0)},
        "P7": {"claim": "pilot/rest composition-drift Spearman >= 0",
               "hit": bool(rep["composition_drift"]["spearman_pilot_vs_rest_gap"] >= 0)},
    }
    summary = {
        "analysis_id": P["analysis_id"],
        "protocol_sha256": sha(PROTOCOL_PATH),
        "surface": P["surface"]["name"],
        "input_manifest": inp,
        "fit": fit,
        "dev_audit": dev_audit,
        "replay": rep,
        "deploy": dep,
        "regime": regime,
        "decision": {
            "go": go, "applied_branch": branch,
            "regime_gate_pass": regime["competitive_regime"],
            "regime": regime["regime"],
            "regime_dependent_disclosure": (None if regime["competitive_regime"] else
                                           "dominant regime per pre-registered criterion: utility-only hypothesis NOT applicable; Go FALSE by pre-registration; dual-condition / fixed-arm branch is the applicable recommendation"),
            "power_ceiling": power_ceiling, "dominant_arm": dom,
            "dual_threshold_vs_primary": cp["dual_threshold_pass"],
            "dual_threshold_vs_fallback": cf["dual_threshold_pass"],
            "replay_sig_vs_primary": cp["replay_sig_favorable"],
            "replay_sig_vs_fallback": cf["replay_sig_favorable"],
            "deploy_sig_vs_esm35": bool(d35["significant"] and d35["delta"] < 0),
            "deploy_sig_vs_esm8": bool(d8["significant"] and d8["delta"] < 0),
            "harm_avoidance_vs_inferior": harm_avoidance, "inferior_arm": inferior,
        },
        "predictions": preds,
        "disclosures": P["disclosures"],
        "test_evaluations": 1,
    }
    E.dump_json(summary, ROOT / "results/summary.json")
    print(json.dumps({"regime": regime, "decision": summary["decision"],
                      "predictions": {k: v["hit"] for k, v in preds.items()}}, indent=1), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "extract", "fit", "dev_audit",
                                          "replay", "deploy", "summarize"])
    args = parser.parse_args()
    (ROOT / "results").mkdir(parents=True, exist_ok=True)
    {"prepare": stage_prepare, "extract": stage_extract, "fit": stage_fit,
     "dev_audit": stage_dev_audit, "replay": stage_replay, "deploy": stage_deploy,
     "summarize": stage_summarize}[args.stage]()