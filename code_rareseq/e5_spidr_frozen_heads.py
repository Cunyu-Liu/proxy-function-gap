import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import roc_auc_score

from e0_g0_models import _fast_tokenizer_setup
from e1_frozen_baselines import predict_torch, require_cuda, stable_seed
from e5_spidr_multiresbind_signal import FILES


ROOTS = {
    "rnafm": "e1_main_strict3train_p20_v2",
    "rinalmo": "e1_rinalmo_main_strict3train_p20_v1/main",
}
REPOS = {
    "rnafm": "multimolecule/rnafm",
    "rinalmo": "multimolecule/rinalmo-giga",
}
BATCH = {"rnafm": 256, "rinalmo": 16}


def sequences_from_inputs(path):
    raw = np.load(path, mmap_mode="r")
    codes = raw[:, 25:126, 0]
    valid = np.all(codes < 4, axis=1)
    indices = np.flatnonzero(valid)
    bases = np.asarray(list("ACUG"), dtype="U1")
    seqs = ["".join(bases[row]) for row in codes[valid]]
    return seqs, indices


def encode(encoder, seqs, out):
    from multimolecule import AutoModel, AutoTokenizer

    device, hardware = require_cuda()
    repo = REPOS[encoder]
    if encoder == "rinalmo":
        repo = "/root/hf_home/hub/models--multimolecule--rinalmo-giga/snapshots/2a71f6f98fb41dd2e6542a5e131d3778111d1468"
    tok = AutoTokenizer.from_pretrained(repo, trust_remote_code=True)
    fast = _fast_tokenizer_setup(tok)[0] if encoder == "rnafm" else None
    model = AutoModel.from_pretrained(repo, trust_remote_code=True).to(device).eval()
    for parameter in model.parameters():
        parameter.requires_grad_(False)
    values = []
    with torch.no_grad():
        for start in range(0, len(seqs), BATCH[encoder]):
            chunk = seqs[start : start + BATCH[encoder]]
            enc = fast(chunk) if fast is not None else tok(chunk, return_tensors="pt", padding=True, truncation=True, max_length=103)
            enc = {key: value.to(device) for key, value in enc.items()}
            with torch.autocast("cuda", dtype=torch.bfloat16):
                hidden = model(**enc).last_hidden_state
            mask = enc["attention_mask"].unsqueeze(-1).float()
            pooled = (hidden.float() * mask).sum(1) / mask.sum(1).clamp(min=1)
            values.append(pooled.half().cpu().numpy())
    matrix = np.concatenate(values)
    np.save(out / f"emb_{encoder}.npy", matrix)
    (out / f"emb_{encoder}.json").write_text(json.dumps(dict(status="passed", rows=len(matrix), dim=matrix.shape[1], cuda=hardware), indent=2) + "\n")
    del model
    torch.cuda.empty_cache()
    return matrix


def load_head(path, task, seed, device):
    checkpoint = torch.load(path, map_location="cpu", weights_only=False)
    expected = {key: task[key] for key in checkpoint["task"]}
    if checkpoint["task"] != expected or checkpoint["seed"] != stable_seed(seed, task) or not checkpoint["early_stopped"]:
        raise ValueError(f"Wrong checkpoint or convergence record: {path}")
    state = checkpoint["model_state"]
    hidden, dim = state["0.weight"].shape
    model = torch.nn.Sequential(torch.nn.Linear(dim, hidden), torch.nn.GELU(), torch.nn.Dropout(), torch.nn.Linear(hidden, 1)).to(device)
    model.load_state_dict(state)
    model.eval()
    return model, checkpoint["mean"].numpy(), checkpoint["std"].numpy()


def score_heads(root, out, tiles, indices, embeddings, encoder, rbp):
    device, _ = require_cuda()
    fold_by_tile = tiles.fold.to_numpy()
    output = {}
    for cell in ("HepG2", "K562"):
        source = f"{rbp}_{cell}"
        for track in ("neg1c", "neg2"):
            scores = np.full(len(tiles), np.nan, dtype=np.float32)
            for fold in range(5):
                local = np.flatnonzero(fold_by_tile[indices] == fold)
                if not len(local):
                    continue
                x = embeddings[local]
                seed_scores = []
                task = dict(
                    experiment=source,
                    fold=fold,
                    val_fold=(fold + 1) % 5,
                    train_folds=sorted(set(range(5)) - {fold, (fold + 1) % 5}),
                    track=track,
                )
                for seed in range(3):
                    path = root / ROOTS[encoder] / f"f{fold}_modern_bce_s{seed}" / "checkpoints" / f"{source}.f{fold}.{track}.best.pt"
                    model, mean, std = load_head(path, task, seed, device)
                    seed_scores.append(predict_torch(model, torch.from_numpy((x - mean) / std).to(device), 512))
                scores[indices[local]] = np.mean(seed_scores, axis=0)
            if not np.isfinite(scores[indices]).all():
                raise ValueError(f"Incomplete head coverage: {encoder} {source} {track}")
            output[f"{encoder}_{cell}_{track}"] = scores
    return output


def summarize(out, tiles, indices, rbp, target, igg, empty, enrichment, scores):
    valid = np.zeros(len(tiles), dtype=bool)
    valid[indices] = True
    covered = valid & ((target + igg + empty) > 0)
    positive = covered & (enrichment > 0)
    high = np.zeros(len(tiles), dtype=bool)
    if positive.any():
        high[positive] = enrichment[positive] >= np.quantile(enrichment[positive], 0.9)
    rows = []
    for model, score in scores.items():
        for fold in list(range(5)) + ["all"]:
            base = valid if fold == "all" else valid & (tiles.fold.to_numpy() == fold)
            for scope, take in (("all", base), ("covered", base & covered)):
                if take.sum() < 100 or len(np.unique(high[take])) < 2:
                    continue
                rows.append(
                    dict(
                        rbp=rbp,
                        model=model,
                        fold=fold,
                        scope=scope,
                        tiles=int(take.sum()),
                        covered_tiles=int((take & covered).sum()),
                        high_tiles=int(high[take].sum()),
                        pearson_target=float(np.corrcoef(score[take], target[take])[0, 1]),
                        spearman_target=float(pd.Series(score[take]).corr(pd.Series(target[take]), method="spearman")),
                        pearson_enrichment=float(np.corrcoef(score[take], enrichment[take])[0, 1]),
                        spearman_enrichment=float(pd.Series(score[take]).corr(pd.Series(enrichment[take]), method="spearman")),
                        auroc_top_decile=float(roc_auc_score(high[take], score[take])),
                    )
                )
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--encoders", nargs="+", choices=list(REPOS), default=list(REPOS))
    parser.add_argument("--evaluate-only", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    work = args.root / "e1_multiresbind_cross_cell_20261204"
    tiles = pd.read_csv(work / "tiles.tsv.gz", sep="\t")
    seqs, indices = sequences_from_inputs(work / "inputs.npy")
    rows = []
    for encoder in args.encoders:
        emb_path = args.out / f"emb_{encoder}.npy"
        if args.evaluate_only or emb_path.exists():
            embeddings = np.load(emb_path, mmap_mode="r")
        else:
            embeddings = encode(encoder, seqs, args.out)
        for rbp in ("DDX52", "LARP7", "SSB"):
            score_path = args.out / f"{rbp}_{encoder}_heads.npz"
            if args.evaluate_only or score_path.exists():
                with np.load(score_path) as saved:
                    scores = {key: saved[key] for key in saved.files}
            else:
                scores = score_heads(args.root, args.out, tiles, indices, embeddings, encoder, rbp)
                np.savez_compressed(score_path, **scores)
            with np.load(args.out / f"{rbp}.npz") as base:
                target, igg, empty, enrichment = base["target"], base["igg"], base["empty"], base["enrichment"]
                scores = {**scores, **{f"multiresbind_{cell}": base[cell] for cell in ("HepG2", "K562")}}
            rows.extend(summarize(args.out, tiles, indices, rbp, target, igg, empty, enrichment, scores))
            print("SCORED", encoder, rbp, flush=True)
    pd.DataFrame(rows).to_csv(args.out / "head_summary.tsv", sep="\t", index=False)
    (args.out / "head_evaluation.json").write_text(json.dumps(dict(status="passed", tiles=len(tiles), valid_sequences=len(indices), encoders=args.encoders), indent=2) + "\n")


if __name__ == "__main__":
    main()
