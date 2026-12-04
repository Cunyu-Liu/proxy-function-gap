"""Compare replay-verified RNA-FM adapters with frozen heads in independent site assays."""

import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import torch

import e1_finetune as ft
from e1_long_context_overlap import nearest_training_center
from e1_multiresbind_evaluate import checked_metrics
from e5_external_pair_choices import gene_interval
from e5_lora_replay_sources import TRACK
from e5_multiresbind_external import bootstrap
from e5_multiresbind_external_data import ASSAYS


def source_exposure(cfg, task, ext):
    name = task["experiment"]
    fields = ["window_id", "seq", "chrom", "start", "end", "strand"]
    pos = pd.read_csv(Path(cfg.windows_dir) / f"{name}.windows.tsv", sep="\t", usecols=fields)
    neg = pd.read_csv(Path(cfg.neg_dir) / f"{name}.negatives.tsv", sep="\t", usecols=fields + ["track"])
    src = (
        pd.concat([pos, neg.loc[neg.track == task["track"], fields]]).drop_duplicates().set_index("window_id")
    )
    if not src.index.is_unique:
        raise ValueError(f"Nonunique source coordinates in {name}")
    src = src.loc[list(task["splits"][0][0]) + list(task["splits"][1][0])]
    if not (src.end - src.start == 101).all() or not (ext.end - ext.start == 101).all():
        raise ValueError("Expected 101-nt intervals")
    exact = ext.seq.isin(src.seq).to_numpy()
    overlap = (
        nearest_training_center(ext.assign(center=ext.start + 50), src.assign(center=src.start + 50)) < 101
    )
    return exact, overlap


def paired_accuracy(scores, device):
    positive, negative = torch.as_tensor(scores, device=device).chunk(2)
    return (positive > negative).double() + 0.5 * (positive == negative).double()


def strand_sensitivity(root, device):
    work = root / "e5/lora_matched_external_f0s0"
    conflicts = pd.read_csv(
        root / "e5/ro60_iclip_2015/unknown_strand_sensitivity/excluded_controls.tsv", sep="\t"
    )
    rows = []
    for cell in ("HepG2", "K562"):
        name = "TROVE2_" + cell
        with np.load(work / f"{name}.npz") as rec:
            keep = ~np.isin(rec["pair_id"][rec["retained"]], conflicts.pair_id)
            mask = np.tile(keep, 2)
            y, lora, frozen = (rec[k][mask] for k in ("y", "lora", "frozen"))
            genes = rec["gene"][rec["retained"]][keep]
        diff, ci = bootstrap([dict(gene=genes, y=y, multi=[lora], heads=[frozen])], device)
        check = checked_metrics(y, lora, device) - checked_metrics(y, frozen, device)
        np.testing.assert_allclose(diff, check[[0, 2]], atol=1e-12, rtol=0)
        rows.append(
            dict(
                source=name,
                removed=int((~keep).sum()),
                pairs=int(keep.sum()),
                delta_ap=diff[0],
                ap_lo=ci[0, 0],
                ap_hi=ci[1, 0],
            )
        )
    pd.DataFrame(rows).to_csv(work / "strand_sensitivity.tsv", sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    root = parser.parse_args().root
    base = root / "e1_rnafm_finetune_strict3train_p20"
    work = root / "e5/lora_matched_external_f0s0"
    if json.loads((work / "replay.json").read_text())["status"] != "passed":
        raise ValueError("Four original source models must have reproduced before external evaluation")
    cfg = SimpleNamespace(**json.loads((base / "f0_lora_r16_s0/finetune_config.json").read_text())["args"])
    device, cuda = ft.require_cuda()
    tokenizer, fast, _ = ft.load_tokenizer(cfg.model)
    tasks = [t for t in ft.cached_tasks(ft.SequenceLoader(cfg), cfg) if TRACK.get(t["rbp"]) == t["track"]]
    rows = []
    for task in tasks:
        name, rbp = task["experiment"], task["rbp"]
        atlas_dir, prefix = ASSAYS[rbp]
        atlas = root / "e5" / atlas_dir
        if json.loads((atlas / "verification.json").read_text())["status"] != "passed":
            raise ValueError("External input must have passed prior independent verification")
        pos, neg = [pd.read_csv(atlas / f"{prefix}.{tag}.tsv", sep="\t") for tag in ("windows", "negatives")]
        np.testing.assert_array_equal(pos[["pair_id", "gene"]], neg[["pair_id", "gene"]])
        if not pos.pair_id.is_unique or pos.gene.isna().any():
            raise ValueError("Expected unique, gene-matched pairs")
        observed = pd.concat((pos, neg), ignore_index=True)
        labels = np.repeat([1, 0], len(pos))
        exact, overlap = source_exposure(cfg, task, observed)

        def pair_flag(flag):
            a, b = np.split(flag, 2)
            return a | b

        exact, overlap = pair_flag(exact), pair_flag(overlap)
        keep = ~(exact | overlap)
        mask = np.tile(keep, 2)
        with np.load(atlas / "scores_rnafm" / f"{name}.f0.npz") as original:
            np.testing.assert_array_equal(original["ids"], observed.window_id)
            np.testing.assert_array_equal(original["pair"], observed.pair_id)
            np.testing.assert_array_equal(original["label"], labels)
            np.testing.assert_array_equal(original["novel"], np.tile(~exact, 2))
            frozen = original["head"][0, mask]
        saved = Path(ft.task_dir(str(work / "source_replay"), task))
        receipt = json.loads((saved / "replayed.json").read_text())
        if not receipt["source_test_scores_exact"] or receipt["source"] != name:
            raise ValueError("Wrong source adapter")
        ck = ft.load_checkpoint_compressed(str(saved))
        model, head = ft.build_model(cfg, cfg.model, device)
        ft.restore_state(model, head, ck)
        tuned = ft.evaluate_scores(
            model, head, tokenizer, fast, observed.loc[mask, "seq"].tolist(), cfg.batch, device
        )
        del model, head, ck
        y = labels[mask]
        genes = pos.loc[keep, "gene"].to_numpy(dtype=str)
        metrics = [checked_metrics(y, v, device) for v in (tuned, frozen)]
        diff, ci = bootstrap([dict(gene=genes, y=y, multi=[tuned], heads=[frozen])], device)
        np.testing.assert_allclose(diff, (metrics[0] - metrics[1])[[0, 2]], atol=1e-12, rtol=0)
        correct = torch.stack([paired_accuracy(v, device) for v in (tuned, frozen)], dim=1)
        choices = correct.mean(0).cpu().numpy()
        _, _, _, choice_ci = gene_interval(genes, (correct[:, 0] - correct[:, 1])[:, None], device)
        row = dict(
            source=name,
            track=task["track"],
            atlas=prefix,
            initial_pairs=len(pos),
            exact_sequence_pairs=int(exact.sum()),
            overlapping_pairs=int(overlap.sum()),
            excluded_pairs=int((~keep).sum()),
            retained_pairs=int(keep.sum()),
            genes=len(np.unique(genes)),
            fold=0,
            seed=0,
            rank=16,
        )
        for idx, key in enumerate(("ap", "auroc")):
            row.update(
                {
                    f"lora_{key}": metrics[0][2 * idx],
                    f"frozen_{key}": metrics[1][2 * idx],
                    f"delta_{key}": diff[idx],
                    f"{key}_lo": ci[0, idx],
                    f"{key}_hi": ci[1, idx],
                }
            )
        row.update(
            lora_accuracy=choices[0],
            frozen_accuracy=choices[1],
            delta_accuracy=choices[0] - choices[1],
            accuracy_lo=choice_ci[0, 0],
            accuracy_hi=choice_ci[1, 0],
        )
        ft.atomic_npz(
            str(work / f"{name}.npz"),
            pair_id=pos.pair_id.to_numpy(),
            gene=pos.gene.to_numpy(dtype=str),
            exact=exact,
            overlap=overlap,
            retained=keep,
            retained_row_id=observed.loc[mask, "window_id"].to_numpy(dtype=str),
            y=y,
            lora=tuned,
            frozen=frozen,
        )
        rows.append(row)
        print(name, json.dumps(row), flush=True)
    if len(rows) != 4:
        raise ValueError("Missing source or target")
    pd.DataFrame(rows).to_csv(work / "external.tsv", sep="\t", index=False)
    strand_sensitivity(root, device)
    ft.atomic_json(
        str(work / "external.json"),
        dict(status="passed", fits=len(rows), bootstrap_gene_draws=1000, cuda=cuda),
    )


if __name__ == "__main__":
    main()
