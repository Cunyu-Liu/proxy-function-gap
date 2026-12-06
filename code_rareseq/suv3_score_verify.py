"""Independent readout verification for SUV3 GSE301408 scoring (agent706 C2).

Recomputes every slice metric from the saved per-fold NPZ with sklearn, checks
the frozen 2-source x 5-fold x 3-seed grid (15 rows per source x slice), the
retained population and slice masks against the frozen panel/leakage/author
files, the G1 power gate, the sentinel embedding replay (from .npy files), and
the own-test checkpoint replay (re-run on CPU). Writes verification.json with
status=passed only when every check passes; the runner and the bootstrap read
results only after that. A --scores-root full-matrix mode asserts the complete
2-encoder x 2-experiment x 2-track grid before any readout. Partial runs
(partial_not_for_readout.json) are rejected. This script never scores external
pairs with the heads; it only replays source own-test predictions.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from suv3_ecclip_evaluate import (FOLDS, G1_MIN, N_SEEDS, RETAINED_FIELD, RETAINED_JSON,
                                  SLICES, SOURCE_CELLS, assert_g1, checkpoint_verification,
                                  retained_pairs, slice_masks)

ENCODERS = {"rnafm": "rnafm", "rinalmo": "rinalmo-giga"}
EXPERIMENTS = ["SUV3_Ngn2_ecCLIP", "SUV3_NK_ecCLIP"]
TRACKS = ["neg1c", "neg2"]


def check_grid(combo, sources, track, choices):
    scores = pd.read_csv(combo / "scores.tsv", sep="\t")
    problems = []
    expected_npz = {f"{s}.f{f}.npz" for s in sources for f in FOLDS}
    present = {p.name for p in combo.glob("*.npz")}
    if present != expected_npz:
        problems.append(f"npz grid mismatch: missing={sorted(expected_npz - present)} extra={sorted(present - expected_npz)}")
    if set(scores.track) != {track}:
        problems.append("scores.tsv track column inconsistent")
    if set(scores.source) != set(sources):
        problems.append("scores.tsv source set mismatch")
    if set(scores.fold) != set(FOLDS) or set(scores.seed) != set(range(N_SEEDS)):
        problems.append("scores.tsv fold/seed grid incomplete")
    if set(scores.slice) != set(SLICES):
        problems.append("scores.tsv slice set mismatch")
    grouped = scores.groupby(["source", "slice"]).size()
    if not (grouped == N_SEEDS * len(FOLDS)).all():
        problems.append("scores.tsv must have 15 rows per (source, slice)")
    if scores.duplicated(["source", "fold", "seed", "slice"]).any():
        problems.append("duplicate (source, fold, seed, slice) rows")
    for row in scores.itertuples():
        cell = row.source.rsplit("_", 1)[1]
        if int(choices.loc[(row.fold, cell)]) != row.k:
            problems.append(f"k disagrees with frozen table at {row.source} f{row.fold}")
            break
    return problems, scores


def recompute_metrics(combo, scores, sources):
    problems = []
    max_diff = 0.0
    reference = {}
    for s in sources:
        for f in FOLDS:
            with np.load(combo / f"{s}.f{f}.npz") as z:
                reference[(s, f)] = {k: z[k] for k in z.files}
    for row in scores.itertuples():
        z = reference[(row.source, row.fold)]
        y = z["label"]
        mask = z[f"slice_{row.slice}"]
        n = int(mask.sum()) // 2
        if n != row.n_pairs:
            problems.append(f"n_pairs mismatch {row.source} f{row.fold} {row.slice}")
        if n == 0 or len(np.unique(y[mask])) != 2:
            expected_status = "empty" if n == 0 else "single_class"
            if row.status != expected_status or not np.isnan(row.head_ap):
                problems.append(f"degenerate slice handling wrong: {row.source} f{row.fold} {row.slice}")
            continue
        if row.status != "ok":
            problems.append(f"status should be ok: {row.source} f{row.fold} {row.slice}")
        head = z["head"][row.seed]
        for col, pred, fn in (("head_ap", head, average_precision_score),
                              ("head_auroc", head, roc_auc_score),
                              ("knn_ap", z["knn"], average_precision_score),
                              ("knn_auroc", z["knn"], roc_auc_score)):
            value = fn(y[mask], pred[mask])
            diff = abs(value - getattr(row, col))
            max_diff = max(max_diff, diff)
            if diff > 1e-9:
                problems.append(f"metric {col} mismatch {row.source} f{row.fold} s{row.seed} {row.slice}: {diff}")
    return problems, max_diff


def check_population(combo, sources, name, track, panel_dir, leakage_dir, author_path):
    problems = []
    pos = pd.read_csv(panel_dir / f"{name}.windows.tsv", sep="\t")
    neg = pd.read_csv(panel_dir / f"{name}.negatives.tsv", sep="\t")
    leak, keep = retained_pairs(leakage_dir, name, track)
    pos = pos[pos.pair_id.isin(keep)].reset_index(drop=True)
    neg = neg[neg.pair_id.isin(keep)].reset_index(drop=True)
    g1 = assert_g1(name, pos)
    masks = slice_masks(pos, leak, author_path)
    joined = pd.concat([pos, neg], ignore_index=True)
    first = None
    for s in sources:
        for f in FOLDS:
            with np.load(combo / f"{s}.f{f}.npz") as z:
                if not np.array_equal(z["ids"], joined.window_id.to_numpy(dtype=str)):
                    problems.append(f"ids differ from frozen retained panel: {s} f{f}")
                if not np.array_equal(z["pair"], joined.pair_id.to_numpy()):
                    problems.append(f"pair ids differ: {s} f{f}")
                if not np.array_equal(z["gene"], pos.gene.to_numpy(dtype=str)):
                    problems.append(f"genes differ: {s} f{f}")
                if not np.array_equal(z["label"], np.repeat([1, 0], len(pos))):
                    problems.append(f"labels not 1:1 pos/neg: {s} f{f}")
                for sl, m in masks.items():
                    if not np.array_equal(z[f"slice_{sl}"], np.concatenate([m, m])):
                        problems.append(f"slice mask {sl} differs from frozen recompute: {s} f{f}")
                if first is None:
                    first = {k: z[k] for k in ("ids", "pair", "gene", "is_chrm")}
                else:
                    for k, v in first.items():
                        if not np.array_equal(z[k], v):
                            problems.append(f"population inconsistent across NPZs at {s} f{f}")
    return problems, g1, len(pos)


def check_summary(combo, scores):
    """F2: recompute source_summary.tsv as 15-row equal-weight means (no n_pairs weighting)."""
    problems = []
    path = combo / "source_summary.tsv"
    if not path.exists():
        return ["source_summary.tsv missing"], {}
    summary = pd.read_csv(path, sep="\t")
    ok = scores[scores.status == "ok"].copy()
    ok["ap_gain"] = ok.head_ap - ok.knn_ap
    recomputed = (ok.groupby(["source", "track", "slice"])
                  .agg(n_rows=("ap_gain", "size"), mean_head_ap=("head_ap", "mean"),
                       mean_knn_ap=("knn_ap", "mean"), mean_ap_gain=("ap_gain", "mean"),
                       mean_head_auroc=("head_auroc", "mean"), mean_knn_auroc=("knn_auroc", "mean"))
                  .reset_index())
    if len(summary) != len(recomputed):
        problems.append(f"source_summary row count {len(summary)} != recomputed {len(recomputed)}")
    merged = summary.merge(recomputed, on=["source", "track", "slice"], suffixes=("_f", "_r"))
    if len(merged) != len(recomputed):
        problems.append("source_summary keys differ from recomputed groupby")
    for row in merged.itertuples():
        if row.n_rows_f != row.n_rows_r:
            problems.append(f"n_rows mismatch {row.source}/{row.slice}")
        if row.n_rows_r != N_SEEDS * len(FOLDS):
            problems.append(f"summary group {row.source}/{row.slice} not 15 equal-weight rows")
        for col in ("mean_head_ap", "mean_knn_ap", "mean_ap_gain", "mean_head_auroc", "mean_knn_auroc"):
            if abs(getattr(row, col + "_f") - getattr(row, col + "_r")) > 1e-9:
                problems.append(f"summary {col} mismatch {row.source}/{row.slice}")
    return problems, dict(n_groups=len(recomputed))


def check_sentinel(combo, model, emb_dir, external_emb, panel_dir, rbp="SUPV3L1"):
    problems, cosines = [], {}
    for kind, suffix in [("pos", "windows"), ("neg", "negatives")]:
        check = pd.read_csv(panel_dir / f"{rbp}_encoder_check.{suffix}.tsv", sep="\t")
        src_ids = Path(emb_dir / f"{rbp}_K562.{kind}.{model}.ids").read_text().splitlines()
        src = np.load(emb_dir / f"{rbp}_K562.{kind}.{model}.npy")
        ext_ids = Path(external_emb / f"{rbp}_encoder_check.{kind}.{model}.ids").read_text().splitlines()
        ext = np.load(external_emb / f"{rbp}_encoder_check.{kind}.{model}.npy")
        si = {w: i for i, w in enumerate(src_ids)}
        ei = {w: i for i, w in enumerate(ext_ids)}
        if not set(check.window_id) <= set(si) or not set(check.window_id) <= set(ei):
            problems.append(f"sentinel {kind}: window ids missing from embeddings")
            continue
        a = src[[si[w] for w in check.window_id]].astype(np.float64)
        b = ext[[ei[w] for w in check.window_id]].astype(np.float64)
        cos = np.sum(a * b, axis=1) / (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1))
        cosines[kind] = float(cos.min())
        if cos.min() < 0.999:
            problems.append(f"sentinel {kind} cosine {cos.min()} < 0.999")
    return problems, cosines


def check_replay(combo, sources, track, args):
    import torch
    from e1_cross_cell_checkpoints import score_checkpoint
    from e1_frozen_baselines import TaskLoader, metrics, require_cuda
    # Same device/precision path as evaluate and the frozen E1 run that produced
    # modern_results.tsv: CUDA fp32. CPU replay drifts ~3e-7 and must not be used
    # (agent706 F-fix 2026-12-06); the 2e-7 threshold is unchanged.
    device, cuda_info = require_cuda()
    args.folds = ",".join(str(f) for f in FOLDS)
    args.tracks = track
    loader = TaskLoader(args)
    problems, max_diff = [], 0.0
    for task in loader.tasks(sources):
        source, fold = task["experiment"], task["fold"]
        (ids, ytr), (val_ids, _), (own_ids, own_y) = task["splits"]
        own_x = loader.embeddings(source, own_ids)
        for seed in range(N_SEEDS):
            folder = args.checkpoints / f"f{fold}_modern_bce_s{seed}"
            file = folder / f"checkpoints/{source}.f{fold}.{track}.best.pt"
            own, _ = score_checkpoint(file, task, seed, own_x, np.zeros((1, own_x.shape[1]), dtype=np.float32), device)
            ref = pd.read_csv(folder / "modern_results.tsv", sep="\t")
            reference = ref[(ref.experiment == source) & (ref.track == track) & (ref.split == "test")].iloc[0]
            diff = float(np.max(np.abs(metrics(own_y, own) - np.array([reference.auroc, reference.auprc]))))
            max_diff = max(max_diff, diff)
            if diff > 2e-7:
                problems.append(f"own-test replay mismatch {source} f{fold} s{seed}: {diff}")
    return problems, max_diff, str(device)


def verify_combo(args):
    from e1_locked_logger import E1RunLogger
    from log_run import sha256_file
    combo = args.combo
    logger = E1RunLogger(str(args.log), stage="E5", kind="suv3_score_verify")
    run_id = logger.start(
        config=dict(combo=str(combo), external_name=getattr(args, "external_name", None),
                    track=getattr(args, "track", None), model=getattr(args, "model", None)),
        inputs=[dict(path=str(p), sha256=sha256_file(p)) for p in
                [combo / "scores.tsv", combo / "source_summary.tsv"] if p.exists()],
        code_version=sha256_file(__file__))
    try:
        _verify_combo_inner(args, combo, run_id)
    except SystemExit:
        logger.finish(status="failed", outputs=[str(combo / "verification.json")])
        raise
    logger.finish(metrics=dict(status="passed"), outputs=[str(combo / "verification.json")])


def _verify_combo_inner(args, combo, run_id):
    from log_run import sha256_file
    if (combo / "partial_not_for_readout.json").exists():
        raise SystemExit(f"{combo}: partial_not_for_readout marker present; never a readout artefact")
    if (combo / "infeasible.json").exists():
        raise SystemExit(f"{combo}: declared infeasible; not a scored combo")
    sources = [f"{args.rbp}_{c}" for c in SOURCE_CELLS]
    choices = pd.read_csv(args.source_choices, sep="\t")
    choices = choices[choices.track == args.track].set_index(["fold", "source_cell"]).k
    checks = {}
    problems, scores = check_grid(combo, sources, args.track, choices)
    checks["grid_15_rows_per_source_slice"] = not problems
    p2, max_diff = recompute_metrics(combo, scores, sources)
    checks["metrics_recomputed_from_npz"] = not p2
    p6, summary_info = check_summary(combo, scores)
    checks["source_summary_recomputed_15row_equal_weight"] = not p6
    author = args.downloads / args.author_file
    p3, g1, n_retained = check_population(combo, sources, args.external_name, args.track,
                                          args.panel, args.leakage_dir, author)
    checks["population_and_slices_match_frozen"] = not p3
    checks["G1"] = g1
    p4, cosines = check_sentinel(combo, args.model, args.emb_dir, args.external_emb, args.panel, args.rbp)
    checks["sentinel_replay"] = not p4
    p5, replay_diff, replay_device = check_replay(combo, sources, args.track, args)
    checks["own_test_replay"] = not p5
    cv = checkpoint_verification(args.checkpoints)
    checks["checkpoint_acceptance_artifact"] = bool(cv.get("passed"))
    all_problems = problems + p2 + p6 + p3 + p4 + p5
    if not cv.get("passed"):
        all_problems.append("checkpoint acceptance artifact missing or not passed")
    status = "passed" if not all_problems else "failed"
    report = dict(status=status, run_id=run_id, combo=str(combo), external_name=args.external_name,
                  track=args.track, model=args.model, retained_pairs=n_retained, G1=g1,
                  code_version=sha256_file(__file__),
                  metric_recompute_max_abs_diff=max_diff, summary_recompute=summary_info,
                  sentinel_min_cosine=cosines,
                  own_test_replay_max_abs_diff=replay_diff, own_test_replay_device=replay_device,
                  checkpoint_verification=cv,
                  checks=checks, problems=all_problems,
                  note="independent recomputation from saved NPZ (sklearn); readout gate per §7.7/C2/F2")
    (combo / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(dict(combo=str(combo), status=status, problems=all_problems)), flush=True)
    if status != "passed":
        raise SystemExit(1)


def verify_full_matrix(args):
    from e1_locked_logger import E1RunLogger
    from log_run import sha256_file
    root = args.scores_root
    logger = E1RunLogger(str(args.log), stage="E5", kind="suv3_full_matrix_verify")
    run_id = logger.start(config=dict(scores_root=str(root)),
                          inputs=[dict(path=str(root / "verification.json"), sha256=sha256_file(root / "verification.json"))]
                          if (root / "verification.json").exists() else [],
                          code_version=sha256_file(__file__))
    current_sha = sha256_file(__file__)
    combos, problems = [], []
    for enc in ENCODERS:
        for name in EXPERIMENTS:
            for track in TRACKS:
                combo = root / f"scores_{enc}" / f"{name}_{track}"
                entry = dict(encoder=enc, external_name=name, track=track, path=str(combo))
                if not combo.exists():
                    problems.append(f"missing combo dir {combo}")
                    entry["status"] = "missing"
                elif (combo / "infeasible.json").exists():
                    if track == "neg1c":
                        problems.append(f"primary neg1c combo infeasible: {combo}")
                    entry["status"] = "infeasible_declared"
                elif (combo / "partial_not_for_readout.json").exists():
                    problems.append(f"partial run in readout grid: {combo}")
                    entry["status"] = "partial_rejected"
                elif not (combo / "verification.json").exists():
                    problems.append(f"no independent verification: {combo}")
                    entry["status"] = "unverified"
                else:
                    vpath = combo / "verification.json"
                    v = json.loads(vpath.read_text())
                    entry["status"] = v["status"]
                    entry["retained_pairs"] = v.get("retained_pairs")
                    entry["verification_sha256"] = sha256_file(vpath)
                    if v["status"] != "passed":
                        problems.append(f"verification not passed: {combo}")
                    if v.get("code_version") != current_sha:
                        problems.append(f"stale verification (code_version mismatch): {combo}")
                combos.append(entry)
    neg1c = [c for c in combos if c["track"] == "neg1c"]
    if len(neg1c) != 4 or not all(c["status"] == "passed" for c in neg1c):
        problems.append("primary readout requires all 4 neg1c combos (2 enc x 2 experiments) passed")
    for name in EXPERIMENTS:
        for track in TRACKS:
            counts = {c.get("retained_pairs") for c in combos
                      if c["external_name"] == name and c["track"] == track and c["status"] == "passed"}
            if len(counts) > 1:
                problems.append(f"retained population differs across encoders for {name}/{track}: {counts}")
    status = "passed" if not problems else "failed"
    report = dict(status=status, run_id=run_id, code_version=current_sha,
                  grid="2 encoders x 2 experiments x 2 tracks; neg1c primary readout",
                  combos=combos, problems=problems,
                  note="full-matrix gate; bootstrap and readout require status=passed")
    (root / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(dict(status=status, problems=problems)), flush=True)
    logger.finish(metrics=dict(status=status, n_combos=len(combos)),
                  outputs=[str(root / "verification.json")],
                  status="completed" if status == "passed" else "failed")
    if status != "passed":
        raise SystemExit(1)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--combo", type=Path)
    p.add_argument("--scores-root", type=Path)
    for name in ("panel", "leakage-dir", "downloads", "emb-dir", "external-emb",
                 "checkpoints", "source-choices", "windows-dir", "neg-dir", "positives-audit"):
        p.add_argument("--" + name, type=Path)
    p.add_argument("--external-name", choices=EXPERIMENTS)
    p.add_argument("--track", choices=TRACKS)
    p.add_argument("--model")
    p.add_argument("--rbp", default="SUPV3L1")
    p.add_argument("--author-file")
    p.add_argument("--log", type=Path, required=True)
    args = p.parse_args()
    if args.scores_root is not None:
        verify_full_matrix(args)
        return
    required = ["combo", "panel", "leakage_dir", "downloads", "emb_dir", "external_emb",
                "checkpoints", "source_choices", "windows_dir", "neg_dir", "positives_audit",
                "external_name", "track", "model", "author_file"]
    missing = [k for k in required if getattr(args, k) is None]
    if missing:
        raise SystemExit(f"per-combo verification requires: {missing}")
    verify_combo(args)


if __name__ == "__main__":
    main()