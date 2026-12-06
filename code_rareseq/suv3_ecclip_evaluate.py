"""Score the frozen SUV3 GSE301408 external panels (pre-registration §7).

Reuses the ecclip_ssb_evaluate embedding/checkpoint/kNN machinery, with these
SUV3-specific obligations: (1) pairs are filtered by the frozen leakage audit
before any scoring -- neg1c source track uses the primary retained population,
neg2 source track uses the strict-all-track retained population (§7.2); (2) the
fixed slices all / novel_genes / q05 / non_chrm are all computed and all
reported, never selected on results; (3) every run is logged via E1RunLogger
(§7.7); (4) the scoring matrix is frozen at 2 sources x 5 folds x 3 seeds
(agent706 C1): runtime subsetting is rejected unless --partial-not-for-readout
is given, and partial runs never write readout artefacts (source_summary.tsv,
verification.json) and are marked partial_not_for_readout.json; (5) this script
only writes a self-report (evaluate_run.json) -- the readout gate is the
independent suv3_score_verify.py verification.json (agent706 C2).
--dry-run performs static input/feasibility validation without GPU or scoring.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from e1_cross_cell_checkpoints import score_checkpoint
from e1_frozen_baselines import TaskLoader, knn_scores, metrics, require_cuda
from e1_locked_logger import E1RunLogger
from log_run import sha256_file

SLICES = ["all", "novel_genes", "q05", "non_chrm"]
RETAINED_FIELD = {"neg1c": "excluded", "neg2": "excluded_strict_all_tracks"}
RETAINED_JSON = {"neg1c": "retained_P", "neg2": "retained_strict_all_tracks"}
SOURCE_CELLS = ["HepG2", "K562"]
FOLDS = [0, 1, 2, 3, 4]
N_SEEDS = 3
G1_MIN = {"SUV3_Ngn2_ecCLIP": (400, 150), "SUV3_NK_ecCLIP": (120, 60)}


def resolve_matrix(args):
    """C1: the full matrix is frozen; deviations need an explicit partial flag."""
    deviation = (args.folds is not None or args.seeds is not None
                 or args.only_source is not None or args.only_fold is not None)
    if deviation and not args.partial_not_for_readout:
        raise SystemExit(
            "C1: folds/seeds/only-source/only-fold deviate from the frozen "
            "2-source x 5-fold x 3-seed matrix; pass --partial-not-for-readout "
            "for a marked partial run that writes no readout artefacts")
    folds = FOLDS if args.folds is None else [int(x) for x in args.folds.split(",")]
    seeds = list(range(N_SEEDS if args.seeds is None else args.seeds))
    sources = [f"{args.rbp}_{cell}" for cell in SOURCE_CELLS]
    if args.only_source is not None:
        if args.only_source not in sources:
            raise SystemExit(f"--only-source must be one of {sources}")
        sources = [args.only_source]
    if args.only_fold is not None:
        if args.only_fold not in folds:
            raise SystemExit("--only-fold outside --folds")
        folds = [args.only_fold]
    if not folds or not seeds or not sources:
        raise SystemExit("empty matrix subset")
    if len(set(folds)) != len(folds) or sorted(folds) != folds:
        raise SystemExit("folds must be sorted and unique")
    return sources, folds, seeds, bool(deviation)


def retained_pairs(leakage_dir, name, track):
    table = pd.read_csv(leakage_dir / f"{name}.leakage.tsv", sep="\t")
    audit = json.loads((leakage_dir / f"{name}.leakage.json").read_text())
    field = RETAINED_FIELD[track]
    keep = table.loc[~table[field], "pair_id"].tolist()
    expected = audit[RETAINED_JSON[track]]
    expected_n = expected["n_pairs"] if isinstance(expected, dict) else expected
    if len(keep) != expected_n:
        raise ValueError(f"{name}/{track}: retained {len(keep)} != frozen audit {expected_n}")
    return table.set_index("pair_id"), keep


def assert_g1(name, pos):
    min_pairs, min_genes = G1_MIN[name]
    n_pairs, n_genes = len(pos), int(pos.gene.nunique())
    if n_pairs < min_pairs or n_genes < min_genes:
        raise ValueError(f"G1 power gate failed for {name}: {n_pairs} pairs / {n_genes} genes "
                         f"< required {min_pairs}/{min_genes}")
    return dict(n_pairs=n_pairs, n_genes=n_genes, min_pairs=min_pairs, min_genes=min_genes)


def slice_masks(pos, leak, author_path):
    if not pos.pair_id.isin(leak.index).all():
        raise ValueError("leakage table does not cover the panel pairs")
    leak = leak.reindex(pos.pair_id)
    author = pd.read_csv(author_path, sep="\t", usecols=["name", "q_max"])
    qmax = pos.author_name.map(dict(zip(author.name, author.q_max)))
    if qmax.isna().any():
        raise ValueError("author q_max join failed for some panel positives")
    masks = {
        "all": np.ones(len(pos), dtype=bool),
        "novel_genes": leak.novel_gene.to_numpy(dtype=bool),
        "q05": (qmax <= 0.05).to_numpy(dtype=bool),
        "non_chrm": ~pos.is_chrm.to_numpy(dtype=bool),
    }
    return masks


def slice_table(pos, masks):
    rows = []
    for name, mask in masks.items():
        sub = pos[mask]
        rows.append(dict(slice=name, n_pairs=len(sub), n_genes=int(sub.gene.nunique()),
                         n_exonic=int(sub.exonic.sum()), n_chrm=int(sub.is_chrm.sum())))
    return pd.DataFrame(rows)


def external_vectors(folder, rows, name, kind, model):
    stem = folder / f"{name}.{kind}.{model}"
    ids = Path(str(stem) + ".ids").read_text().splitlines()
    if len(set(ids)) != len(ids):
        raise ValueError(f"{stem}: duplicate embedding ids")
    values = np.load(str(stem) + ".npy")
    if len(values) != len(ids):
        raise ValueError(f"{stem}: embedding row count disagrees with ids")
    index = {w: i for i, w in enumerate(ids)}
    missing = [w for w in rows.window_id if w not in index]
    if missing:
        raise ValueError(f"{stem}: {len(missing)} panel windows missing embeddings")
    out = values[[index[w] for w in rows.window_id]].astype(np.float32)
    if not np.isfinite(out).all():
        raise ValueError(f"{stem}: non-finite embeddings")
    return out


def checkpoint_verification(root):
    path = root / "verification" / "verification.json"
    if not path.exists():
        return {"present": False}
    flags = json.loads(path.read_text())
    keys = ["cv_metrics_recalculated", "all_npz_finite", "strict_train_and_cuda_audit_passed"]
    return {"present": True, "passed": all(bool(flags.get(k)) for k in keys),
            **{k: flags.get(k) for k in keys}}


def feasibility(args, sources, folds, seeds):
    rows = []
    choices = pd.read_csv(args.source_choices, sep="\t")
    choices = choices[choices.track == args.track].set_index(["fold", "source_cell"]).k
    verification = checkpoint_verification(args.checkpoints)
    for source in sources:
        cell = source.rsplit("_", 1)[1]
        for fold in folds:
            k_present = (fold, cell) in choices.index
            for seed in seeds:
                folder = args.checkpoints / f"f{fold}_modern_bce_s{seed}"
                ck = folder / f"checkpoints" / f"{source}.f{fold}.{args.track}.best.pt"
                rows.append(dict(source=source, fold=fold, seed=seed,
                                 checkpoint_exists=ck.exists(),
                                 modern_results_exists=(folder / "modern_results.tsv").exists(),
                                 k_present=k_present, k=int(choices.loc[(fold, cell)]) if k_present else -1))
    frame = pd.DataFrame(rows)
    ok = bool(frame.checkpoint_exists.all() and frame.modern_results_exists.all()
              and frame.k_present.all() and verification.get("passed"))
    return frame, verification, ok


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("windows-dir", "neg-dir", "emb-dir", "positives-audit", "model"):
        p.add_argument("--" + name, required=True)
    for name in ("external", "external-emb", "checkpoints", "source-choices", "out",
                 "leakage-dir", "author-windows", "log"):
        p.add_argument("--" + name, required=True, type=Path)
    p.add_argument("--rbp", default="SUPV3L1")
    p.add_argument("--external-name", required=True, choices=["SUV3_Ngn2_ecCLIP", "SUV3_NK_ecCLIP"])
    p.add_argument("--track", required=True, choices=["neg1c", "neg2"])
    p.add_argument("--folds", default=None, help="C1: deviation only with --partial-not-for-readout")
    p.add_argument("--seeds", type=int, default=None, help="C1: deviation only with --partial-not-for-readout")
    p.add_argument("--only-source", default=None, help="C1: deviation only with --partial-not-for-readout")
    p.add_argument("--only-fold", type=int, default=None, help="C1: deviation only with --partial-not-for-readout")
    p.add_argument("--partial-not-for-readout", action="store_true",
                   help="mark a partial run; writes no source_summary/verification readout artefacts")
    p.add_argument("--data-version", default="suv3-gse301408-20261206")
    p.add_argument("--dry-run", action="store_true")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    sources, folds, seeds, partial = resolve_matrix(args)
    args.folds = ",".join(str(f) for f in folds)
    args.tracks = args.track

    pos = pd.read_csv(args.external / f"{args.external_name}.windows.tsv", sep="\t")
    neg = pd.read_csv(args.external / f"{args.external_name}.negatives.tsv", sep="\t")
    leak, keep = retained_pairs(args.leakage_dir, args.external_name, args.track)
    pos = pos[pos.pair_id.isin(keep)].reset_index(drop=True)
    neg = neg[neg.pair_id.isin(keep)].reset_index(drop=True)
    np.testing.assert_array_equal(pos[["pair_id", "gene"]].to_numpy(), neg[["pair_id", "gene"]].to_numpy())
    g1 = assert_g1(args.external_name, pos)
    masks = slice_masks(pos, leak, args.author_windows)
    slices = slice_table(pos, masks)
    if masks["all"].sum() == 0 or len(pos) == 0:
        raise ValueError("empty retained population")
    grid, verification, feasible = feasibility(args, sources, folds, seeds)
    grid.to_csv(args.out / "feasibility.tsv", sep="\t", index=False)
    slices.to_csv(args.out / "slices.tsv", sep="\t", index=False)

    logger = E1RunLogger(str(args.log), stage="E5",
                         kind=("suv3_external_dry_run" if args.dry_run else
                               "suv3_external_score_partial" if partial else "suv3_external_score"))
    inputs = [dict(path=str(p), sha256=sha256_file(p)) for p in [
        args.external / f"{args.external_name}.windows.tsv",
        args.external / f"{args.external_name}.negatives.tsv",
        args.leakage_dir / f"{args.external_name}.leakage.tsv",
        args.author_windows]]
    run_id = logger.start(
        config=dict(external_name=args.external_name, track=args.track, model=args.model,
                    rbp=args.rbp, sources=sources, folds=folds, seeds=seeds, dry_run=args.dry_run,
                    partial_not_for_readout=partial,
                    retained_field=RETAINED_FIELD[args.track], slices=SLICES),
        data_version=args.data_version, inputs=inputs, code_version=sha256_file(__file__))

    if args.dry_run:
        emb_status = {}
        for kind in ("pos", "neg"):
            stem = args.external_emb / f"{args.external_name}.{kind}.{args.model}"
            emb_status[f"external_{kind}"] = Path(str(stem) + ".npy").exists() and Path(str(stem) + ".ids").exists()
        for kind in ("windows", "negatives"):
            emb_status[f"sentinel_{kind}"] = (args.external / f"{args.rbp}_encoder_check.{kind}.tsv").exists()
        report = dict(run_id=run_id, dry_run=True, scoring_performed=False,
                      external_name=args.external_name, track=args.track, model=args.model,
                      retained_pairs=len(pos), retained_genes=int(pos.gene.nunique()),
                      G1=g1, slices=slices.to_dict(orient="records"),
                      checkpoint_verification=verification, feasible=bool(feasible),
                      feasibility_grid=grid.to_dict(orient="records"),
                      embedding_inputs_present=emb_status,
                      note="static validation only; no GPU, no scoring; full matrix awaits agent706 code review")
        (args.out / "dry_run.json").write_text(json.dumps(report, indent=2) + "\n")
        logger.finish(metrics=dict(retained_pairs=len(pos), feasible=bool(feasible)),
                      outputs=[str(args.out / "dry_run.json")], notes="no scoring performed")
        print(json.dumps({k: report[k] for k in ("external_name", "track", "model", "retained_pairs",
                                                 "retained_genes", "G1", "feasible", "checkpoint_verification")}), flush=True)
        print(slices.to_string(index=False), flush=True)
        return

    if not feasible:
        logger.finish(status="infeasible", notes="checkpoint/k/verification feasibility failed; arm not run (§7.2)")
        (args.out / "infeasible.json").write_text(json.dumps(dict(
            run_id=run_id, track=args.track, verification=verification,
            grid=grid.to_dict(orient="records"),
            note="arm declared infeasible/not run per pre-registration §7.2; no scoring"), indent=2) + "\n")
        raise SystemExit(f"{args.external_name}/{args.track}: infeasible, arm not run")

    if partial:
        (args.out / "partial_not_for_readout.json").write_text(json.dumps(dict(
            run_id=run_id, sources=sources, folds=folds, seeds=seeds,
            warning="PARTIAL RUN -- not the frozen full matrix; must not be used for readout; "
                    "no source_summary.tsv or verification.json is written; the independent "
                    "verifier rejects directories carrying this marker"), indent=2) + "\n")

    device, cuda = require_cuda()
    loader = TaskLoader(args)
    sentinels, replay_diff = {}, 0.0
    for kind, suffix in [("pos", "windows"), ("neg", "negatives")]:
        check = pd.read_csv(args.external / f"{args.rbp}_encoder_check.{suffix}.tsv", sep="\t")
        known = loader.embeddings(f"{args.rbp}_K562", check.window_id.tolist())
        replay = external_vectors(args.external_emb, check, f"{args.rbp}_encoder_check", kind, args.model)
        norms = np.linalg.norm(known, axis=1) * np.linalg.norm(replay, axis=1)
        cosines = np.sum(known * replay, axis=1) / norms
        if cosines.min() < 0.999:
            raise ValueError(f"{kind}: external embedding pipeline differs from source: {cosines.min()}")
        sentinels[kind] = float(cosines.min())
    xext = np.concatenate([
        external_vectors(args.external_emb, pos, args.external_name, "pos", args.model),
        external_vectors(args.external_emb, neg, args.external_name, "neg", args.model)])
    y = np.repeat([1, 0], len(pos))
    joined = pd.concat([pos, neg], ignore_index=True)
    choices = pd.read_csv(args.source_choices, sep="\t")
    choices = choices[choices.track == args.track].set_index(["fold", "source_cell"]).k
    results = []
    for task in loader.tasks(sources):
        source, fold = task["experiment"], task["fold"]
        if fold not in folds:
            continue
        (ids, ytr), (val_ids, _), (own_ids, own_y) = task["splits"]
        k = int(choices.loc[(fold, source.rsplit("_", 1)[1])])
        nn = knn_scores(loader.embeddings(source, ids), ytr, xext, [k], device, batch=512)[k]
        own_x = loader.embeddings(source, own_ids)
        heads = []
        for seed in seeds:
            folder = args.checkpoints / f"f{fold}_modern_bce_s{seed}"
            file = folder / f"checkpoints/{source}.f{fold}.{args.track}.best.pt"
            own, external = score_checkpoint(file, task, seed, own_x, xext, device)
            ref = pd.read_csv(folder / "modern_results.tsv", sep="\t")
            reference = ref[(ref.experiment == source) & (ref.track == args.track) & (ref.split == "test")].iloc[0]
            diff = np.max(np.abs(metrics(own_y, own) - np.array([reference.auroc, reference.auprc])))
            np.testing.assert_allclose(metrics(own_y, own), [reference.auroc, reference.auprc],
                                       rtol=0, atol=2e-7, err_msg=str(file))
            replay_diff = max(replay_diff, float(diff))
            heads.append(external)
            for slice_name, mask in masks.items():
                n = int(mask.sum())
                wmask = np.concatenate([mask, mask])
                if n == 0 or len(np.unique(y[wmask])) != 2:
                    status = "empty" if n == 0 else "single_class"
                    h_roc = h_ap = n_roc = n_ap = float("nan")
                else:
                    status = "ok"
                    h_roc, h_ap = metrics(y[wmask], external[wmask])
                    n_roc, n_ap = metrics(y[wmask], nn[wmask])
                if slice_name == "all" and status != "ok":
                    raise ValueError(f"{source} f{fold}: degenerate primary slice")
                results.append((source, fold, seed, k, args.track, slice_name, n,
                                int(pos.gene[mask].nunique()), h_roc, h_ap, n_roc, n_ap, status))
        np.savez_compressed(args.out / f"{source}.f{fold}.npz",
                            ids=joined.window_id.to_numpy(dtype=str), pair=joined.pair_id.to_numpy(),
                            label=y, gene=pos.gene.to_numpy(dtype=str), is_chrm=pos.is_chrm.to_numpy(),
                            knn=nn, head=np.stack(heads), k=k, track=args.track,
                            **{f"slice_{s}": np.concatenate([m, m]) for s, m in masks.items()})
    frame = pd.DataFrame(results, columns=["source", "fold", "seed", "k", "track", "slice", "n_pairs",
                                           "n_genes", "head_auroc", "head_ap", "knn_auroc", "knn_ap", "status"])
    frame.to_csv(args.out / "scores.tsv", sep="\t", index=False)
    if partial:
        logger.finish(metrics=dict(retained_pairs=len(pos), partial=True),
                      outputs=[str(args.out / "scores.tsv")],
                      notes="partial_not_for_readout; no readout artefacts written")
        print("PARTIAL RUN COMPLETE -- not for readout", flush=True)
        return
    ok = frame[frame.status == "ok"].copy()
    ok["ap_gain"] = ok.head_ap - ok.knn_ap
    summary = (ok.groupby(["source", "track", "slice"])
               .agg(n_rows=("ap_gain", "size"), mean_head_ap=("head_ap", "mean"),
                    mean_knn_ap=("knn_ap", "mean"), mean_ap_gain=("ap_gain", "mean"),
                    mean_head_auroc=("head_auroc", "mean"), mean_knn_auroc=("knn_auroc", "mean"))
               .reset_index())
    summary.to_csv(args.out / "source_summary.tsv", sep="\t", index=False)
    # Self-report only: the readout gate is suv3_score_verify.py's independent
    # verification.json (agent706 C2); this file must not be used as the gate.
    self_report = dict(run_id=run_id, sentinel_min_cosine=sentinels, device=cuda, encoder=args.model,
                       own_test_replay_max_abs_diff=replay_diff,
                       checkpoint_verification=checkpoint_verification(args.checkpoints),
                       retained_pairs=len(pos), retained_genes=int(pos.gene.nunique()),
                       retained_field=RETAINED_FIELD[args.track], G1=g1,
                       slices=slices.to_dict(orient="records"),
                       scoring_performed=True, self_report=True,
                       note="independent verification by suv3_score_verify.py is required before readout")
    (args.out / "evaluate_run.json").write_text(json.dumps(self_report, indent=2) + "\n")
    logger.finish(metrics=dict(retained_pairs=len(pos), sentinel_min_cosine=min(sentinels.values()),
                               replay_max_abs_diff=replay_diff),
                  outputs=[str(args.out / "scores.tsv"), str(args.out / "source_summary.tsv")],
                  notes="all slices reported; readout gated on independent suv3_score_verify.py")
    print(summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()