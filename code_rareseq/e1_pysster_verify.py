"""Verify converged Pysster-101 runs against archived E1 rows and paired baselines."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import average_precision_score, roc_auc_score

from e1_cross_cell_checkpoints import sequences
from e1_pysster101 import Pysster, logits, one_hot


def interval(values):
    # The same resampling schedule is used for every nine-protein comparison.
    if len(values) < 2:
        return np.nan, np.nan
    rng = np.random.default_rng(20261203)
    draws = rng.choice(np.asarray(values), size=(10_000, len(values)), replace=True)
    return np.quantile(draws.mean(axis=1), [0.025, 0.975])


def keras_layout_forward(state, seqs):
    """Independent channels-last calculation using Keras kernel layout."""
    a = np.array([["ACGU".index(b) for b in s.replace("T", "U")] for s in seqs])
    return channels_last_forward(state, np.eye(4)[a])


def channels_last_forward(state, x):
    for i in range(3):
        k = state[f"convs.{i}.weight"].numpy().transpose(2, 1, 0)
        patches = np.lib.stride_tricks.sliding_window_view(x, k.shape[0], axis=1)
        x = np.maximum(
            0, np.einsum("nlik,kio->nlo", patches, k, optimize=True) + state[f"convs.{i}.bias"].numpy()
        )
        length = x.shape[1] // 2
        x = x[:, : 2 * length].reshape(len(x), length, 2, 150).max(axis=2)
    h = np.maximum(
        0, x.reshape(len(x), -1) @ state["hidden.weight"].numpy().T + state["hidden.bias"].numpy()
    )
    z = h @ state["output.weight"].numpy().T + state["output.bias"].numpy()
    return 1 / (1 + np.exp(z[:, 1] - z[:, 0]))


def accepted_rows(reference, fold):
    tables = {}
    for split, file in [("val", "val"), ("test", "test")]:
        df = pd.read_csv(
            reference / f"rnafm/f{fold}/knn_{file}_predictions.tsv.gz",
            sep="\t",
            usecols=["experiment", "track", "window_id", "label"],
        )
        tables[split] = df.groupby(["experiment", "track"], sort=False)
    return tables


def verify_probabilities(directory, split, ids, stored, lookup, device=None, original_mask=None):
    selected = np.linspace(0, len(ids) - 1, 12, dtype=int)
    state = torch.load(directory / "best.pt", map_location="cpu", weights_only=True)
    sequences = [lookup[i] for i in ids[selected]]
    independent = keras_layout_forward(state, sequences)
    maximum = float(np.max(np.abs(independent - stored[selected])))
    if maximum <= 3e-4:
        return
    if device is None:
        np.testing.assert_allclose(
            independent,
            stored[selected],
            rtol=0,
            atol=3e-4,
            err_msg=f"channels-last forward {directory} {split}",
        )
    if original_mask is None:
        native_ids, native_scores = ids, stored
    else:
        with np.load(directory / "predictions.npz") as original:
            native_ids, native_scores = original[split + "_id"], original[split + "_p"]
        np.testing.assert_array_equal(native_ids[original_mask], ids)
        np.testing.assert_array_equal(native_scores[original_mask], stored)
    length = len(sequences[0])
    # Preserve initialization state for any later fits in this process.
    with torch.random.fork_rng(devices=[]):
        model = Pysster(length)
    model.to(device).load_state_dict(state)
    full = one_hot([lookup[i] for i in native_ids], device, length=length)
    replay = logits(model, full).softmax(1)[:, 0].cpu().numpy()
    np.testing.assert_array_equal(replay, native_scores)
    conv_mode = torch.backends.cudnn.allow_tf32
    dense_mode = torch.backends.cuda.matmul.allow_tf32
    try:
        torch.backends.cudnn.allow_tf32 = False
        torch.backends.cuda.matmul.allow_tf32 = False
        x = one_hot(sequences, device, length=length)
        precise = logits(model, x).softmax(1)[:, 0].cpu().numpy()
    finally:
        torch.backends.cudnn.allow_tf32 = conv_mode
        torch.backends.cuda.matmul.allow_tf32 = dense_mode
    np.testing.assert_allclose(independent, precise, rtol=0, atol=3e-6)
    print(
        "PRECISION_REPLAY",
        directory,
        split,
        len(native_ids),
        maximum,
        float(np.max(np.abs(independent - precise))),
        flush=True,
    )


def training_metadata(directory):
    meta = json.loads((directory / "metadata.json").read_text())
    hist = pd.read_csv(directory / "history.tsv", sep="\t")
    val = hist.val_loss.to_numpy()
    if not np.isfinite(hist.to_numpy()).all() or hist.epoch.tolist() != list(range(1, len(hist) + 1)):
        raise ValueError(f"{directory}: invalid history")
    if (
        int(np.argmin(val)) + 1 != meta["best_epoch"]
        or len(hist) != meta["stopped_epoch"]
        or len(hist) - meta["best_epoch"] != 15
        or meta["cuda"]["device"] != "cuda:0"
    ):
        raise ValueError(f"{directory}: checkpoint/early stopping/CUDA mismatch")
    np.testing.assert_allclose(val.min(), meta["best_validation_loss"], atol=1e-9, rtol=0)
    return meta


def check_training(directory, label_data, lookup, device=None):
    meta = training_metadata(directory)
    verify_probabilities(directory, "val", label_data["val_id"], label_data["val_p"], lookup, device)
    return meta


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("root", "e0", "exps", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--folds", default="0")
    p.add_argument("--seeds", default="0")
    args = p.parse_args()
    root = args.root
    cnn = root / "e1_tail_pysster101_20261204"
    ref = root / "e1_tail_same_library_20261204"
    ext = root / "e5/ecclip_panel/ssb_matched"
    sources = args.exps.read_text().split()
    folds = [int(f) for f in args.folds.split(",")]
    seeds = [int(s) for s in args.seeds.split(",")]
    index = ["source", "fold", "track", "seed", "encoder"]
    cross = (
        pd.read_csv(root / "e1_tail_cross_cell_20261204/tasks.tsv", sep="\t")
        .query("subset=='all'")
        .set_index(index)
    )
    eclip = {
        "rnafm": root / "e1_main_strict3train_p20_v2",
        "rinalmo": root / "e1_rinalmo_main_strict3train_p20_v1/main",
    }
    extbase = {
        e: pd.read_csv(ext / f"scores_{e}/scores.tsv", sep="\t")
        .query("subset=='all'")
        .set_index(["source", "fold", "seed"])
        for e in eclip
    }
    extids = pd.concat(
        [
            pd.read_csv(ext / f"SSB_HEK293T_ecCLIP.{s}.tsv", sep="\t", usecols=["window_id"]).assign(
                label=l
            )
            for s, l in [("windows", 1), ("negatives", 0)]
        ],
        ignore_index=True,
    )
    all_pos = pd.read_csv(args.e0 / "neg/window_fold_map.tsv", sep="\t", usecols=["window_id", "fold"])
    fold_by = dict(zip(all_pos.window_id, all_pos.fold))
    del all_pos
    rows = []
    for fold in folds:
        targets = accepted_rows(ref, fold)
        same = {
            (e, s): pd.read_csv(base / f"f{fold}_modern_bce_s{s}/modern_results.tsv", sep="\t")
            .query("split=='test'")
            .set_index(["experiment", "track"])
            for e, base in eclip.items()
            for s in seeds
        }
        for source in sources:
            rbp, cell = source.rsplit("_", 1)
            target = rbp + ("_HepG2" if cell == "K562" else "_K562")
            pos = pd.read_csv(args.e0 / f"windows/{source}.windows.tsv", sep="\t", usecols=["window_id"])
            neg = pd.read_csv(
                args.e0 / f"neg/{source}.negatives.tsv", sep="\t", usecols=["window_id", "fold", "track"]
            )
            train_folds = set(range(5)) - {fold, (fold + 1) % 5}
            ptr = pos[pos.window_id.map(fold_by.get).isin(train_folds)].window_id.tolist()
            lookup = sequences(args.e0 / "windows", args.e0 / "neg", source)
            for track in ["neg1c", "neg2"]:
                ntr = neg[(neg.track == track) & neg.fold.isin(train_folds)].window_id.tolist()
                for seed in seeds:
                    path = cnn / f"f{fold}_s{seed}" / f"{source}.{track}"
                    with np.load(path / "predictions.npz") as d:
                        meta = check_training(path, d, lookup)
                        if (
                            meta["source"],
                            meta["target"],
                            meta["track"],
                            meta["seed"],
                            meta["fold"],
                        ) != (source, target, track, seed, fold):
                            raise ValueError(f"Wrong run metadata: {path}")
                        np.testing.assert_array_equal(d["train_ids"], ptr + ntr)
                        for split, frame in [
                            ("val", targets["val"].get_group((source, track))),
                            ("test", targets["test"].get_group((source, track))),
                            ("cross", targets["test"].get_group((target, track))),
                            *(([("hek", extids)]) if rbp == "SSB" and track == "neg2" else []),
                        ]:
                            np.testing.assert_array_equal(d[split + "_id"], frame.window_id.to_numpy())
                            y = d[split + "_y"]
                            score = d[split + "_p"]
                            np.testing.assert_array_equal(y, frame.label.to_numpy())
                            if not np.isfinite(score).all() or score.min() < 0 or score.max() > 1:
                                raise ValueError(f"Invalid probabilities: {path}/{split}")
                            ap = average_precision_score(y, score)
                            roc = roc_auc_score(y, score)
                            if split == "val":
                                continue
                            for e in eclip:
                                if split == "test":
                                    b = same[e, seed].loc[(source, track), :]
                                    ap_b, roc_b = b.auprc, b.auroc
                                elif split == "cross":
                                    b = cross.loc[(source, fold, track, seed, e), :]
                                    ap_b, roc_b = b.head_ap, b.head_auroc
                                else:
                                    b = extbase[e].loc[(source, fold, seed), :]
                                    ap_b, roc_b = b.head_ap, b.head_auroc
                                rows.append(
                                    (
                                        rbp,
                                        source,
                                        fold,
                                        track,
                                        seed,
                                        split,
                                        e,
                                        len(y),
                                        ap,
                                        roc,
                                        ap_b,
                                        roc_b,
                                        ap_b - ap,
                                        roc_b - roc,
                                        meta["best_epoch"],
                                        meta["stopped_epoch"],
                                    )
                                )
    data = pd.DataFrame(
        rows,
        columns=[
            "rbp",
            "source",
            "fold",
            "track",
            "seed",
            "split",
            "encoder",
            "n_test",
            "cnn_ap",
            "cnn_auroc",
            "head_ap",
            "head_auroc",
            "delta_ap",
            "delta_auroc",
            "best_epoch",
            "stopped_epoch",
        ],
    )
    args.out.mkdir(parents=True, exist_ok=True)
    data.to_csv(args.out / "tasks.tsv", sep="\t", index=False)
    key = ["split", "track", "encoder"]
    metrics = ["cnn_ap", "cnn_auroc", "head_ap", "head_auroc", "delta_ap", "delta_auroc"]
    unit = data.groupby(key + ["rbp"])[metrics].mean().reset_index()
    unit.to_csv(args.out / "per_rbp.tsv", sep="\t", index=False)
    summary = unit.groupby(key)[metrics].mean().join(unit.groupby(key).rbp.size().rename("n_rbp"))
    summary["n_positive_ap"] = unit.groupby(key).delta_ap.apply(lambda s: int((s > 0).sum()))
    for group_key, group in unit.groupby(key):
        for metric in ["delta_ap", "delta_auroc"]:
            lo, hi = interval(group[metric])
            summary.loc[group_key, metric + "_lo"] = lo
            summary.loc[group_key, metric + "_hi"] = hi
    summary.to_csv(args.out / "summary.tsv", sep="\t")
    n = len(sources) * len(folds) * len(seeds) * 2
    (args.out / "verification.json").write_text(
        json.dumps(
            {
                "status": "passed",
                "sources": len(sources),
                "folds": folds,
                "seeds": seeds,
                "fits": n,
                "channels_last_forward_values": 12 * n,
                "data_rows": len(data),
            },
            indent=2,
        )
        + "\n"
    )
    print(f"ACCEPTED {n} converged runs", flush=True)


if __name__ == "__main__":
    main()
