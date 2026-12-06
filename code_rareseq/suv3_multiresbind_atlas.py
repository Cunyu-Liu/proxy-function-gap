"""Build the SUPV3L1 Multi-resBind optional-arm atlas from leakage-retained Ngn2 pairs.

Subsets the frozen SUV3_Ngn2_ecCLIP panel to the primary neg1c leakage gate's
retained pairs (SUV3 GSE301408 pre-registration sections 6/7.3), independently
re-verifies every member against hg38 and the frozen matching rules, subsets the
already-frozen full-panel encoder embeddings into atlas row order, and writes
verification.json. Build/audit only -- no scoring happens here.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from ecclip_ssb_windows import sequence
from ro60_iclip_background import interval_index, touches
from suv3_ecclip_background import EXCLUSION_NT, FILES, OFFSETS, WIDTH

EXPERIMENT = "SUV3_Ngn2_ecCLIP"
EMB_MODELS = {"rnafm": "rnafm", "rinalmo": "rinalmo-giga"}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_author_exclusion(downloads):
    parts = []
    for filename, _ in FILES.values():
        raw = pd.read_csv(downloads / filename, sep="\t", usecols=["chr", "start", "end", "strand"])
        parts.append(raw.rename(columns={"chr": "chrom"}))
    return interval_index(pd.concat(parts, ignore_index=True))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("panel", "leakage", "emb-root", "downloads", "genome", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    audit = json.loads((args.leakage / f"{EXPERIMENT}.leakage.json").read_text())
    leakage = pd.read_csv(args.leakage / f"{EXPERIMENT}.leakage.tsv", sep="\t")
    retained = pd.read_csv(args.leakage / f"{EXPERIMENT}.retained_pairs.tsv", sep="\t")
    kept_ids = retained.pair_id.tolist()
    if len(set(kept_ids)) != len(kept_ids):
        raise ValueError("Duplicate retained pair_id")
    if set(kept_ids) != set(leakage.loc[~leakage.excluded, "pair_id"]):
        raise ValueError("Retained pairs disagree with the leakage gate")
    if len(kept_ids) != audit["retained_P"]["n_pairs"]:
        raise ValueError("Retained pair count disagrees with the frozen leakage audit")

    arms = {}
    for role, suffix in (("windows", "windows"), ("negatives", "negatives")):
        frame = pd.read_csv(args.panel / f"{EXPERIMENT}.{suffix}.tsv", sep="\t")
        arms[role] = frame[frame.pair_id.isin(kept_ids)].reset_index(drop=True)
    pos, neg = arms["windows"], arms["negatives"]
    np.testing.assert_array_equal(pos.pair_id, neg.pair_id)
    np.testing.assert_array_equal(pos.pair_id, kept_ids)
    np.testing.assert_array_equal(pos[["gene", "chrom", "strand"]], neg[["gene", "chrom", "strand"]])
    np.testing.assert_array_equal(pos.exonic, neg.exonic)
    if pos.window_id.duplicated().any() or neg.window_id.duplicated().any():
        raise ValueError("Duplicate window_id inside an atlas arm")
    if len(pos) != audit["retained_P"]["n_pairs"] or pos.gene.nunique() != audit["retained_P"]["n_genes"]:
        raise ValueError("Atlas pair/gene counts disagree with the frozen leakage audit")

    exclusion = load_author_exclusion(args.downloads)
    neg_centers = neg.start.to_numpy() + WIDTH // 2
    if len(np.unique(neg_centers)) != len(neg_centers):
        raise ValueError("Negative centres are not unique")
    checks = dict(members_sequence_refetched=0, negatives_exclusion_rechecked=0, offsets_rechecked=0)
    with pysam.FastaFile(str(args.genome)) as fasta:
        for role, frame in arms.items():
            if ((frame.end - frame.start) != WIDTH).any() or (frame.seq.str.len() != WIDTH).any():
                raise ValueError(f"{role}: atlas windows are not {WIDTH} nt")
            if not frame.strand.isin(["+", "-"]).all():
                raise ValueError(f"{role}: unexpected strand values")
            for row in frame.itertuples():
                observed = sequence(fasta, row.chrom, row.start + WIDTH // 2, row.strand)
                if observed != row.seq:
                    raise ValueError(f"{role} {row.window_id}: hg38 re-fetch disagrees with the frozen seq")
                checks["members_sequence_refetched"] += 1
    pos_centers = pos.start.to_numpy() + WIDTH // 2
    author_centers = (pos.author_start.to_numpy() + pos.author_end.to_numpy()) // 2
    np.testing.assert_array_equal(pos_centers, author_centers)
    deltas = neg_centers - pos_centers
    if not np.isin(deltas, OFFSETS).all():
        raise ValueError("Negative offset outside the pre-registered set")
    np.testing.assert_array_equal(neg.offset.to_numpy(), deltas)
    checks["offsets_rechecked"] = len(deltas)
    for row in neg.itertuples():
        c = row.start + WIDTH // 2
        if touches(exclusion, (row.chrom, row.strand), c - WIDTH // 2 - EXCLUSION_NT, c + WIDTH // 2 + 1 + EXCLUSION_NT):
            raise ValueError(f"negative {row.window_id}: candidate touches an author window")
        checks["negatives_exclusion_rechecked"] += 1

    outputs = {}
    for role, suffix in (("windows", "windows"), ("negatives", "negatives")):
        dest = args.out / f"{EXPERIMENT}.{suffix}.tsv"
        arms[role].to_csv(dest, sep="\t", index=False)
        outputs[dest.name] = sha256(dest)

    emb_counts = {}
    for enc, model in EMB_MODELS.items():
        folder = args.out / f"emb_{enc}"
        folder.mkdir(exist_ok=True)
        for kind, frame in (("pos", pos), ("neg", neg)):
            stem = args.emb_root / f"emb_{enc}" / f"{EXPERIMENT}.{kind}.{model}"
            ids = Path(str(stem) + ".ids").read_text().splitlines()
            if len(set(ids)) != len(ids):
                raise ValueError(f"{stem}: duplicate embedding ids")
            index = {wid: i for i, wid in enumerate(ids)}
            wanted = frame.window_id.tolist()
            missing = [wid for wid in wanted if wid not in index]
            if missing:
                raise ValueError(f"{stem}: {len(missing)} atlas windows lack frozen embeddings")
            values = np.load(str(stem) + ".npy")
            subset = values[[index[wid] for wid in wanted]]
            if not np.isfinite(subset).all():
                raise ValueError(f"{stem}: non-finite embeddings")
            np.save(str(folder / f"{EXPERIMENT}.{kind}.{model}.npy"), subset)
            (folder / f"{EXPERIMENT}.{kind}.{model}.ids").write_text("\n".join(wanted) + "\n")
            np.testing.assert_array_equal(
                np.load(str(folder / f"{EXPERIMENT}.{kind}.{model}.npy")), subset
            )
            emb_counts[f"{enc}.{kind}"] = len(wanted)
            for ext in ("npy", "ids"):
                name = f"emb_{enc}/{EXPERIMENT}.{kind}.{model}.{ext}"
                outputs[name] = sha256(args.out / name)

    inputs = {
        f"panel/{EXPERIMENT}.windows.tsv": sha256(args.panel / f"{EXPERIMENT}.windows.tsv"),
        f"panel/{EXPERIMENT}.negatives.tsv": sha256(args.panel / f"{EXPERIMENT}.negatives.tsv"),
        f"leakage/{EXPERIMENT}.leakage.tsv": sha256(args.leakage / f"{EXPERIMENT}.leakage.tsv"),
        f"leakage/{EXPERIMENT}.retained_pairs.tsv": sha256(args.leakage / f"{EXPERIMENT}.retained_pairs.tsv"),
        f"leakage/{EXPERIMENT}.leakage.json": sha256(args.leakage / f"{EXPERIMENT}.leakage.json"),
    }
    for enc, model in EMB_MODELS.items():
        for kind in ("pos", "neg"):
            for ext in ("npy", "ids"):
                rel = f"emb_{enc}/{EXPERIMENT}.{kind}.{model}.{ext}"
                inputs[rel] = sha256(args.emb_root / rel)
    for filename, _ in FILES.values():
        inputs[f"downloads/{filename}"] = sha256(args.downloads / filename)
    verification = dict(
        status="passed",
        experiment=EXPERIMENT,
        rbp="SUPV3L1",
        gate="primary neg1c leakage-retained pairs (pre-registration sections 6/7.3)",
        pairs=len(pos),
        genes=int(pos.gene.nunique()),
        chrm_pairs=int(pos.is_chrm.sum()),
        checks=checks,
        embeddings=emb_counts,
        inputs_sha256=inputs,
        outputs_sha256=outputs,
    )
    (args.out / "verification.json").write_text(json.dumps(verification, indent=2) + "\n")
    print(json.dumps({k: verification[k] for k in ("status", "pairs", "genes", "chrm_pairs", "checks", "embeddings")}), flush=True)


if __name__ == "__main__":
    main()
