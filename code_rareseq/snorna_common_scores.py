"""Score each snoRNA input once for all assays sharing a protein, fold and source fit."""

import argparse
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from snorna_three_positions import assays

BANK = "snoRNA_common"


def entries(root):
    for assay, rbp, accession, mid in assays(root):
        for q in ("q1", "center", "q3"):
            folder = mid if q == "center" else root / "e5/snorna_three_positions_20261204" / assay / q
            yield assay, rbp, q, folder, mid


def prepare(args):
    raw, features, rows = {}, [], []
    for assay, rbp, q, folder, _ in entries(args.root):
        metadata = pd.read_csv(folder / "candidates.tsv", sep="\t")
        encoded = np.load(folder / "inputs.npy")
        for r in metadata.itertuples():
            key = (r.chrom, r.strand, r.tile_start)
            tensor = encoded[r.tile]
            if key in raw:
                np.testing.assert_array_equal(tensor, features[raw[key]])
            else:
                raw[key] = len(features)
                features.append(tensor)
            rows.append(
                dict(
                    assay=assay,
                    rbp=rbp,
                    pos=q,
                    name=r.name,
                    fold=r.fold,
                    tile=raw[key],
                    seq=r.seq,
                    input_reads=r.input_reads,
                    ip_reads=r.ip_reads,
                    log_enrichment=r.log_enrichment,
                )
            )
    out = args.out
    out.mkdir(exist_ok=True, parents=True)
    table = pd.DataFrame(rows)
    unique = pd.DataFrame({"seq": sorted(table.seq.unique())})
    unique["window_id"] = [f"snoRNA_{i}" for i in range(len(unique))]
    table["seq_id"] = table.seq.map(dict(zip(unique.seq, unique.index)))
    bank = out / "embeddings"
    bank.mkdir(exist_ok=True)
    unique[["window_id", "seq"]].to_csv(bank / f"{BANK}.windows.tsv", sep="\t", index=False)
    # Include the archived LARP7 controls so both encoding pipelines can be anchored to source inference.
    native = args.root / "e5/larp7_small_rna_hek_20261204"
    shutil.copyfile(native / "LARP7_HEK293_snoRNA_RIP.negatives.tsv", bank / f"{BANK}.negatives.tsv")
    (bank / "embed_experiments.txt").write_text(BANK + "\n")
    table.to_csv(out / "inputs.tsv.gz", sep="\t", index=False)
    np.save(out / "tiles.npy", np.stack(features))
    print(
        "assay positions, distinct sequences, distinct annotated tiles",
        len(table),
        len(unique),
        len(features),
        flush=True,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", choices=["inputs", "score", "summarize"], required=True)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    {"inputs": prepare, "score": score, "summarize": summarize}[args.stage](args)


def score(args):
    import torch
    from e1_cross_cell_checkpoints import score_checkpoint
    from e1_frozen_baselines import embedding_rows, require_cuda
    from e5_multiresbind_external import multitask_scores
    from ecclip_ssb_evaluate import external_vectors

    out, root = args.out, args.root
    device, hw = require_cuda()
    torch.backends.cudnn.allow_tf32 = False
    table = pd.read_csv(out / "inputs.tsv.gz", sep="\t")
    tiles = torch.as_tensor(np.load(out / "tiles.npy"), device=device)
    codes = torch.cat([torch.eye(4, device=device), torch.full((1, 4), 0.25, device=device)])
    strict = root / "e1_tail_cross_cell_strict_20261204"
    multi = root / "e1_multiresbind_cross_cell_20261204"
    proteins = (multi / "rbps.txt").read_text().split()
    bank = out / "embeddings"
    positive = pd.read_csv(bank / f"{BANK}.windows.tsv", sep="\t")
    sentinel = pd.read_csv(bank / f"{BANK}.negatives.tsv", sep="\t")
    np.testing.assert_array_equal(positive.seq.to_numpy()[table.seq_id], table.seq)
    frames, cosines = [], {}
    for model in ("Multi-resBind", "rnafm", "rinalmo"):
        if model != "Multi-resBind":
            cfg = json.loads((strict / f"{model}_full_config.json").read_text())
            cache = bank / f"emb_{model}"
            vectors = external_vectors(cache, positive, BANK, "pos", cfg["model"])
            test = external_vectors(cache, sentinel, BANK, "neg", cfg["model"])
            old = embedding_rows(cfg["emb_dir"], cfg["model"], "LARP7_K562", sentinel.window_id)
            cosines[model] = float(
                np.min((test * old).sum(1) / (np.linalg.norm(test, axis=1) * np.linalg.norm(old, axis=1)))
            )
            if cosines[model] < 0.999:
                raise ValueError(f"Shared embedding bank disagrees with source controls for {model}")
        for (rbp, fold), group in table.groupby(["rbp", "fold"]):
            ids, inv = np.unique(
                group.tile if model == "Multi-resBind" else group.seq_id, return_inverse=True
            )
            for cell in ("HepG2", "K562"):
                source = rbp + "_" + cell
                if model == "Multi-resBind":
                    predictions = multitask_scores(
                        multi, tiles, ids, cell, fold, range(3), proteins.index(rbp), codes
                    )
                else:
                    folder = strict / model / f"{source}.f{fold}"
                    with np.load(folder / "retrieval.npz") as lib:
                        vx = embedding_rows(cfg["emb_dir"], cfg["model"], source, lib["val_id"])
                    val_fold = (fold + 1) % 5
                    task = dict(
                        experiment=source,
                        fold=fold,
                        val_fold=val_fold,
                        track="neg2",
                        train_folds=sorted(set(range(5)) - {fold, val_fold}),
                    )
                    predictions = []
                    for seed in range(3):
                        val, logits = score_checkpoint(
                            folder / f"s{seed}.pt", task, seed, vx, vectors[ids], device
                        )
                        with np.load(folder / f"s{seed}.npz") as prior:
                            np.testing.assert_array_equal(prior["val"], val)
                        predictions.append(logits)
                for seed, logits in enumerate(predictions):
                    frames.append(group.assign(cell=cell, model=model, seed=seed, score=logits[inv]))
    collected = pd.concat(frames, ignore_index=True)
    if (
        collected.duplicated(["assay", "pos", "name", "cell", "model", "seed"]).any()
        or len(collected) != len(table) * 18
    ):
        raise ValueError("Shared scoring matrix is incomplete")
    for (assay, pos), g in collected.groupby(["assay", "pos"]):
        dest = out / assay / pos
        dest.mkdir(exist_ok=True, parents=True)
        g = g.copy()
        rank = g.groupby(["cell", "fold", "seed", "model"])
        g["model_rank"] = rank.score.rank(method="average", ascending=False)
        g["measured_rank"] = rank.log_enrichment.rank(method="average", ascending=False)
        g.drop(columns=["seq", "rbp", "tile", "seq_id", "assay", "pos"]).to_csv(
            dest / "scores.tsv.gz", sep="\t", index=False
        )
    (out / "scoring.json").write_text(
        json.dumps(dict(cuda=hw, rows=len(collected), sentinel_min_cosine=cosines), indent=2) + "\n"
    )


def summarize(args):
    from chimeric_snorna_enrichment import compare_readouts, guide_ranks
    from e1_frozen_baselines import require_cuda
    from larp7_small_rna_score import summarize_scores
    from larp7_sno_family_intervals import intervals
    from snorna_three_positions import compare

    device, _ = require_cuda()
    out = args.out
    original_chim = args.root / "e5/chimeric_snorna_20261204/reconciled"
    for assay, rbp, q, old, mid in entries(args.root):
        dest = out / assay / q
        for filename in ["coverage.tsv", "candidates.tsv"]:
            shutil.copyfile(old / filename, dest / filename)
        if q == "center":
            scores = pd.read_csv(dest / "scores.tsv.gz", sep="\t")
            summarize_scores(scores, dest, device)
            intervals(dest)
            if "chimeric" in assay:
                chem = out / "chimeric" / rbp
                chem.mkdir(exist_ok=True, parents=True)
                for filename in ["scores.tsv.gz", "candidates.tsv", "coverage.tsv"]:
                    shutil.copyfile(dest / filename, chem / filename)
                for filename in ["counts.tsv", "strict_transcript_counts.tsv"]:
                    shutil.copyfile(mid / filename, chem / filename)
    shutil.copyfile(original_chim / "larp7_snrna_chimeras.tsv", out / "chimeric/larp7_snrna_chimeras.tsv")
    guide_ranks(out / "chimeric")
    compare_readouts(args.root, out / "chimeric")
    compare(args)
    keys = ["name", "cell", "model", "fold", "seed"]
    common = []
    for pos in ("center", "q1", "q3"):
        a, b = [
            pd.read_csv(out / k / pos / "scores.tsv.gz", sep="\t").set_index(keys)
            for k in ("LARP7_RIP", "LARP7_chimeric")
        ]
        a, b = a.align(b, join="inner", axis=0)
        np.testing.assert_array_equal(a.score, b.score)
        common.append(
            dict(
                position=pos,
                rnas=a.index.get_level_values("name").nunique(),
                matched_scores=len(a),
                max_abs_score_difference=float((a.score - b.score).abs().max()),
            )
        )
    pd.DataFrame(common).to_csv(out / "shared_score_check.tsv", sep="\t", index=False)
    (out / "complete.json").write_text(
        json.dumps(dict(status="passed", positions=3, assays=4, panel_cells_models=24)) + "\n"
    )


if __name__ == "__main__":
    main()
