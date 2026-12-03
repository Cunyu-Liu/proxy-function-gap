"""Transfer archived eCLIP heads and matched-library kNN to a paired external site atlas."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from e1_cross_cell_checkpoints import score_checkpoint, sequences
from e1_frozen_baselines import TaskLoader, knn_scores, metrics, require_cuda

EXTERNAL = "SSB_HEK293T_ecCLIP"


def external_vectors(folder, rows, name, kind, model):
    stem = folder / f"{name}.{kind}.{model}"
    ids = Path(str(stem) + ".ids").read_text().splitlines()
    if ids != rows.window_id.tolist():
        raise ValueError(f"{stem}: embedding row order disagrees with the sequence file")
    values = np.load(str(stem) + ".npy")
    if len(values) != len(rows) or not np.isfinite(values).all():
        raise ValueError(f"{stem}: incomplete embeddings")
    return values.astype(np.float32)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("windows-dir", "neg-dir", "emb-dir", "positives-audit", "model"):
        p.add_argument("--" + name, required=True)
    for name in ("external", "external-emb", "checkpoints", "source-choices", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--rbp", default="SSB")
    p.add_argument("--external-name", default=EXTERNAL)
    p.add_argument("--track", choices=["neg1c", "neg2"], default="neg2")
    args = p.parse_args()
    sentinel = f"{args.rbp}_encoder_check"
    args.folds, args.tracks = "0,1,2,3,4", args.track
    args.out.mkdir(parents=True, exist_ok=True)
    device, cuda = require_cuda()
    loader = TaskLoader(args)
    rows, vectors, sentinels = [], [], {}
    for kind, suffix in [("pos", "windows"), ("neg", "negatives")]:
        check = pd.read_csv(args.external / f"{sentinel}.{suffix}.tsv", sep="\t")
        known = loader.embeddings(f"{args.rbp}_K562", check.window_id.tolist())
        replay = external_vectors(args.external_emb, check, sentinel, kind, args.model)
        norms = np.linalg.norm(known, axis=1) * np.linalg.norm(replay, axis=1)
        cosines = np.sum(known * replay, axis=1) / norms
        if cosines.min() < .999:
            raise ValueError(f"{kind}: external embedding pipeline differs from source: {cosines.min()}")
        sentinels[kind] = float(cosines.min())
        part = pd.read_csv(args.external / f"{args.external_name}.{suffix}.tsv", sep="\t")
        vectors.append(external_vectors(args.external_emb, part, args.external_name, kind, args.model))
        rows.append(part)
    np.testing.assert_array_equal(rows[0][["pair_id", "gene"]], rows[1][["pair_id", "gene"]])
    xext = np.concatenate(vectors)
    joined = pd.concat(rows, ignore_index=True)
    y = np.repeat([1, 0], len(rows[0]))
    choices = pd.read_csv(args.source_choices, sep="\t")
    choices = choices[choices.track == args.track].set_index(["fold","source_cell"]).k
    results = []
    for task in loader.tasks([f"{args.rbp}_HepG2", f"{args.rbp}_K562"]):
        source, fold = task["experiment"], task["fold"]
        (ids, ytr), (val_ids, _), (own_ids, own_y) = task["splits"]
        source_seq = sequences(args.windows_dir, args.neg_dir, source)
        taken = {source_seq[i] for part in (ids, val_ids) for i in part}
        shared = joined.seq.isin(taken)
        clean = ~joined.pair_id.isin(joined.loc[shared, "pair_id"]).to_numpy()
        k = int(choices.loc[(fold, source.rsplit("_", 1)[1])])
        nn = knn_scores(loader.embeddings(source, ids), ytr, xext, [k], device, batch=512)[k]
        own_x = loader.embeddings(source, own_ids)
        heads = []
        for seed in range(3):
            folder = args.checkpoints / f"f{fold}_modern_bce_s{seed}"
            file = folder / f"checkpoints/{source}.f{fold}.{args.track}.best.pt"
            own, external = score_checkpoint(file, task, seed, own_x, xext, device)
            ref = pd.read_csv(folder / "modern_results.tsv", sep="\t")
            reference = ref[(ref.experiment == source) & (ref.track == args.track) & (ref.split == "test")].iloc[0]
            np.testing.assert_allclose(metrics(own_y, own), [reference.auroc, reference.auprc],
                                       rtol=0, atol=2e-7, err_msg=str(file))
            heads.append(external)
            for subset, mask in [("all", np.ones(len(y), dtype=bool)), ("novel_pairs", clean)]:
                if len(np.unique(y[mask])) != 2:
                    raise ValueError(f"{source} f{fold}: empty external {subset} class")
                h_roc, h_ap = metrics(y[mask], external[mask])
                n_roc, n_ap = metrics(y[mask], nn[mask])
                results.append((source, fold, seed, k, subset, int(mask.sum())//2, h_roc, h_ap, n_roc, n_ap))
        np.savez_compressed(args.out / f"{source}.f{fold}.npz", ids=joined.window_id.to_numpy(dtype=str),
                            pair=joined.pair_id, label=y, novel=clean, knn=nn, head=np.stack(heads))
    frame = pd.DataFrame(results, columns=["source","fold","seed","k","subset","n_pairs","head_auroc",
                                          "head_ap","knn_auroc","knn_ap"])
    frame.to_csv(args.out / "scores.tsv", sep="\t", index=False)
    (args.out / "embedding_check.json").write_text(json.dumps({"sentinel_min_cosine":sentinels,
             "device": cuda, "encoder":args.model}, indent=2) + "\n")
    print(frame.groupby(["source","subset"])[["n_pairs","head_auroc","head_ap","knn_auroc","knn_ap"]].mean())


if __name__ == "__main__":
    main()
