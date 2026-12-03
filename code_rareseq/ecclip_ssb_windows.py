"""Construct a 1:1 same-gene, same-protocol SSB external test panel from CIMS."""
import argparse
from collections import Counter, defaultdict
from itertools import groupby
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

EXPERIMENT = "SSB_HEK293T_ecCLIP"


def sites(path):
    bed = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2, 5],
                      names=["chrom", "start", "end", "strand"])
    if not (bed.end == bed.start + 1).all() or not set(bed.strand).issubset({"+", "-"}):
        raise ValueError(f"{path} is not a stranded point BED")
    return {key: group.start.to_numpy(dtype=np.int64) for key, group in bed.groupby(["chrom", "strand"])}


def annotation(group, codes):
    # At each transcript boundary encode the sole active BASIC gene; -1 covers gaps/ambiguous spans.
    events = []
    for tx in group.itertuples():
        g = codes[tx.gene_id]
        events.extend([(int(tx.start), g, 1), (int(tx.end), g, -1)])
    active = Counter()
    starts, genes = [-1], [-1]
    for position, same in groupby(sorted(events), key=lambda event: event[0]):
        for _, g, step in same:
            active[g] += step
            if active[g] == 0:
                del active[g]
        starts.append(position)
        genes.append(next(iter(active)) if len(active) == 1 else -1)
    return np.asarray(starts), np.asarray(genes)


def distant(points, positives):
    # Compare both flanking SSB centres, including centres outside the annotation.
    pos = np.r_[-10**12, np.sort(positives), 10**12]
    right = np.searchsorted(pos, points)
    return (points - pos[right - 1] > 300) & (pos[right] - points > 300)


def sequence(fasta, chrom, centre, strand):
    if centre < 50 or centre + 51 > fasta.get_reference_length(chrom):
        return None
    dna = fasta.fetch(chrom, centre - 50, centre + 51).upper()
    if len(dna) != 101 or set(dna) - set("ACGT"):
        return None
    if strand == "-":
        dna = dna.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    return dna.replace("T", "U")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ["downloads", "transcripts", "fasta", "out"]:
        p.add_argument("--" + key, type=Path, required=True)
    args = p.parse_args()
    panel = pd.read_csv(args.downloads / "ecclip_panel_20261204.tsv", sep="\t").dropna(subset=["eclip_rbp"])
    donors = sorted(n for n in panel.ecclip_rbp if n != "SSB")
    if len(donors) != 15:
        raise ValueError("Expected the fifteen other matched atlas targets")
    pos = sites(args.downloads / "rareseq-ecclip-SSB.bed.gz")
    neg = defaultdict(list)
    for name in donors:
        for key, positions in sites(args.downloads / "donors" / f"{name}.bed.gz").items():
            if key in pos:
                neg[key].append(positions)
    tx = pd.read_csv(args.transcripts, sep="\t", usecols=["gene_id", "chrom", "start", "end", "strand", "basic"])
    tx = tx[tx.basic == 1]
    genes = sorted(tx.gene_id.unique())
    codes = {name: i for i, name in enumerate(genes)}
    annotations = tx.groupby(["chrom", "strand"])
    rng = np.random.default_rng(20261204)
    total = Counter(n_ssb_raw=sum(len(a) for a in pos.values()))
    selected = {0: [], 1: []}
    fasta = pysam.FastaFile(str(args.fasta))
    for key in sorted(pos):
        positive = np.unique(pos[key])
        if key not in annotations.groups or not neg[key] or key[0] not in fasta.references:
            continue
        chrom, strand = key
        starts, gene_codes = annotation(annotations.get_group(key), codes)
        gids = gene_codes[np.searchsorted(starts, positive, side="right") - 1]
        total["n_ssb_unique_gene"] += int((gids >= 0).sum())
        donors_pos = np.unique(np.concatenate(neg[key]))
        donors_pos = donors_pos[distant(donors_pos, positive)]
        donor_genes = gene_codes[np.searchsorted(starts, donors_pos, side="right") - 1]
        wanted = set(gids[gids >= 0].tolist())
        frame = pd.DataFrame({"gene": donor_genes, "site": donors_pos})
        pools = frame[frame.gene.isin(wanted)].groupby("gene").site
        for g, pool in pools:
            source = positive[gids == g]
            n = min(len(source), len(pool))
            total["n_pairs_before_sequence_filter"] += n
            for a, b in zip(rng.choice(source, n, replace=False),
                            rng.choice(pool.to_numpy(), n, replace=False)):
                seqs = [sequence(fasta, chrom, c, strand) for c in (b, a)]
                if None in seqs:
                    continue
                pair_id = len(selected[1])
                for label, (c, seq) in enumerate(zip((b, a), seqs)):
                    selected[label].append((f"{EXPERIMENT}|{chrom}|{c}|{strand}", chrom, int(c)-50,
                                            int(c)+51, strand, seq, pair_id, genes[g]))
    fasta.close()
    args.out.mkdir(parents=True, exist_ok=True)
    cols = ["window_id", "chrom", "start", "end", "strand", "seq", "pair_id", "gene"]
    for label, suffix in [(1, "windows"), (0, "negatives")]:
        frame = pd.DataFrame(selected[label], columns=cols)
        if frame.empty or not frame.window_id.is_unique:
            raise ValueError("Empty or reused external sites")
        frame.to_csv(args.out / f"{EXPERIMENT}.{suffix}.tsv", sep="\t", index=False)
    total["n_final_pairs"] = len(selected[1])
    total["n_final_genes"] = len({row[-1] for row in selected[1]})
    audit = dict(total, assembly="hg38", width=101, exclusion_nt=300, donors=donors, seed=20261204)
    (args.out / "matching.json").write_text(json.dumps(audit, indent=2) + "\n")
    (args.out / "experiments.txt").write_text(EXPERIMENT + "\n")
    print(json.dumps(audit), flush=True)


if __name__ == "__main__":
    main()
