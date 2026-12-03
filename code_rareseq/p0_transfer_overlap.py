"""Count exact training loci and sequences in each legacy P0 cross-protein evaluation."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--e0", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    report = json.loads(args.report.read_text())
    names = report["transfer_matrix"]["exps"]
    columns = ["chrom", "start", "end", "strand", "seq"]
    targets, sources = {}, {}
    for name in names:
        pos = pd.read_csv(args.e0 / "windows" / f"{name}.windows.tsv", sep="\t", usecols=columns)
        neg = pd.read_csv(args.e0 / "neg" / f"{name}.negatives.tsv", sep="\t", usecols=[*columns, "track"])
        frame = pd.concat([pos, neg.loc[neg.track == "neg1c", columns]], ignore_index=True)
        loci = list(frame[columns[:4]].itertuples(index=False, name=None))
        sequence = frame.seq.str.upper().str.replace("T", "U").tolist()
        targets[name] = loci, sequence, len(pos)
        indices = np.arange(len(frame))
        if len(frame) > 20_000:
            indices = np.random.default_rng(20261129).choice(len(frame), 20_000, replace=False)
        sources[name] = {loci[i] for i in indices}, {sequence[i] for i in indices}

    rows = []
    for source, (seen_loci, seen_seq) in sources.items():
        for target, (loci, seq, npos) in targets.items():
            if source == target:
                continue
            for label, a, b in [("positive", 0, npos), ("negative", npos, len(seq))]:
                rows.append(dict(source=source, target=target, label=label, n=b-a,
                                 same_locus=sum(key in seen_loci for key in loci[a:b]),
                                 same_sequence=sum(key in seen_seq for key in seq[a:b])))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
