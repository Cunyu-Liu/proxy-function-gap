import argparse
import subprocess
import tempfile
from pathlib import Path

import pandas as pd


def bed(frame):
    output = frame[["chrom", "start", "end", "window_id", "strand"]].copy()
    output.insert(4, "score", 0)
    return output[["chrom", "start", "end", "window_id", "score", "strand"]]


def count_unique(command):
    result = subprocess.run(command, text=True, capture_output=True)
    if result.returncode:
        raise RuntimeError(f"Command failed: {' '.join(command)}\n{result.stderr}")
    return len({line.split("\t")[3] for line in result.stdout.splitlines() if line.strip()})


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--windows-dir", type=Path, required=True)
    parser.add_argument("--neg-dir", type=Path, required=True)
    parser.add_argument("--exps-file", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    experiments = [line.strip() for line in args.exps_file.read_text().splitlines() if line.strip()]
    fold_map = pd.read_csv(args.neg_dir / "window_fold_map.tsv", sep="\t").set_index("window_id").fold
    rows = []
    with tempfile.TemporaryDirectory(dir=args.out) as temporary:
        tmp = Path(temporary)
        for experiment in experiments:
            positives = pd.read_csv(args.windows_dir / f"{experiment}.windows.tsv", sep="\t")
            positives["fold"] = positives.window_id.map(fold_map)
            negatives = pd.read_csv(args.neg_dir / f"{experiment}.negatives.tsv", sep="\t")
            for fold in range(5):
                reference = positives[(positives.fold >= 0) & (positives.fold != fold)]
                reference_bed = tmp / "reference.bed"
                bed(reference).to_csv(reference_bed, sep="\t", header=False, index=False)
                reference_sequences = set(reference.seq)
                for track in ("neg1c", "neg2"):
                    tested = negatives[(negatives.track == track) & (negatives.fold == fold)]
                    tested_bed = tmp / "tested.bed"
                    bed(tested).to_csv(tested_bed, sep="\t", header=False, index=False)
                    overlap = count_unique(["bedtools", "intersect", "-s", "-a", str(tested_bed), "-b", str(reference_bed), "-u"])
                    near = count_unique(["bedtools", "window", "-sm", "-w", "300", "-a", str(tested_bed), "-b", str(reference_bed), "-u"])
                    exact = int(tested.seq.isin(reference_sequences).sum())
                    rows.append(dict(experiment=experiment, fold=fold, track=track, negatives=len(tested), physical_overlap=overlap, within_300nt=near, exact_sequence=exact, overlap_fraction=overlap / max(len(tested), 1), near_fraction=near / max(len(tested), 1), exact_fraction=exact / max(len(tested), 1)))
                    print(rows[-1], flush=True)
    result = pd.DataFrame(rows)
    result.to_csv(args.out / "negative_train_overlap.tsv", sep="\t", index=False)
    summary = result.groupby("track")[["negatives", "physical_overlap", "within_300nt", "exact_sequence"]].sum()
    summary["overlap_fraction"] = summary.physical_overlap / summary.negatives
    summary["near_fraction"] = summary.within_300nt / summary.negatives
    summary["exact_fraction"] = summary.exact_sequence / summary.negatives
    summary.to_csv(args.out / "summary.tsv", sep="\t")
    print(summary.to_string(), flush=True)


if __name__ == "__main__":
    main()
