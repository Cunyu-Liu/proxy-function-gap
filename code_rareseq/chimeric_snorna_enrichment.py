"""Extract unambiguously assigned SNORD counts and test held-out scores for three accessory proteins."""

import argparse
import gzip
import json
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from larp7_small_rna_inputs import inputs


PANEL = {
    "LARP7": ("HepG2", "GSM8521926", "GSM8521927"),
    "WDR43": ("K562", "GSM8521932", "GSM8521933"),
    "UTP18": ("K562", "GSM8741794", "GSM8741795"),
}


def annotation_tables(folder, hgnc_path, ref):
    fields = ["hgnc_id", "symbol", "status", "alias_symbol", "prev_symbol"]
    hgnc = pd.read_csv(hgnc_path, sep="\t", usecols=fields, dtype=str).fillna("")
    selected = hgnc[hgnc.symbol.str.startswith("SNORD") & hgnc.status.eq("Approved")]
    selected[fields].to_csv(folder / "hgnc_snord_names.tsv", sep="\t", index=False)
    genome = pd.read_csv(
        ref / "gencode_v42_parsed/transcripts.tsv",
        sep="\t",
        usecols=["transcript_id", "gene_name", "transcript_type"],
    )
    snord = genome.gene_name.str.startswith("SNORD", na=False) & genome.transcript_type.eq("snoRNA")
    genome.loc[snord, ["transcript_id", "gene_name"]].drop_duplicates().sort_values("transcript_id").to_csv(
        folder / "gencode_snord_ids.tsv", sep="\t", index=False
    )


def snord_identifiers(folder):
    hgnc = pd.read_csv(folder / "hgnc_snord_names.tsv", sep="\t", dtype=str).fillna("")
    transcripts = pd.read_csv(folder / "gencode_snord_ids.tsv", sep="\t")
    aliases = defaultdict(set)
    official = set(hgnc.symbol) | set(transcripts.gene_name)
    for row in hgnc.itertuples():
        for label in [*row.alias_symbol.split("|"), *row.prev_symbol.split("|")]:
            if label:
                aliases[label].add(row.symbol)
    for name in official:
        aliases[name] = {name}
    for row in transcripts.itertuples():
        aliases[row.transcript_id.split(".")[0]].add(row.gene_name)
    return aliases


def identifiers(field):
    ids = []
    for raw in re.split(r";;|\|", field):
        key = raw.removesuffix("_uniquegenomic").removesuffix("--ext")
        ids.append(key.split(".")[0] if key.startswith("ENST") else key)
    return ids


def read_counts(folder, accession, lookup):
    (file,) = folder.glob(accession + "*repeatquant*sam.tsv.gz")
    counts, core = Counter(), Counter()
    assigned, ambiguous, unresolved, total = 0, 0, 0, None
    assignments = []
    with gzip.open(file, "rt") as stream:
        for line in stream:
            a = line.rstrip("\n").split("\t")
            if a[:2] == ["TOTAL", "SNORD"]:
                total = int(a[2])
            if a[:2] != ["ELEMENT", "SNORD"]:
                continue
            n = int(a[2])
            assigned += n
            labels = identifiers(a[5])
            resolved = [lookup.get(label, set()) for label in labels]
            known = set().union(*resolved)
            # Transcript identifiers in the element column can reveal an additional possible origin.
            for token in identifiers(a[4].partition("||")[2]):
                if token.startswith("ENST"):
                    known.update(lookup.get(token, set()))
            if any(not x for x in resolved):
                unresolved += n
                status = "unresolved"
            elif len(known) != 1:
                ambiguous += n
                status = "multiple_genes"
            else:
                gene = next(iter(known))
                counts[gene] += n
                if "--ext" not in a[4] and "--ext" not in a[5]:
                    core[gene] += n
                status = "assigned"
            assignments.append(
                dict(
                    accession=accession,
                    element=a[4],
                    published_names=a[5],
                    reads=n,
                    status=status,
                    mapped_genes="|".join(sorted(known)),
                )
            )
    if assigned != total or sum(counts.values()) + ambiguous + unresolved != assigned:
        raise ValueError(f"Published {accession} class total is inconsistent with its elements")
    return (
        counts,
        core,
        assignments,
        dict(
            accession=accession,
            snord_reads=total,
            single_name=sum(counts.values()),
            multiple_names=ambiguous,
            unresolved_names=unresolved,
            without_extended=sum(core.values()),
        ),
    )


def extract(folder, raw):
    summaries, assignments = [], []
    lookup = snord_identifiers(raw)
    folder.mkdir(exist_ok=True, parents=True)
    for rbp, (cell, input_id, ip_id) in PANEL.items():
        out = folder / rbp
        out.mkdir(exist_ok=True)
        libraries = {}
        for kind, accession in (("input", input_id), ("ip", ip_id)):
            reads, core, mapped, r = read_counts(raw, accession, lookup)
            assignments.extend(mapped)
            libraries[kind + "_reads"] = pd.Series(reads, dtype=int)
            libraries[kind + "_core"] = pd.Series(core, dtype=int)
            summaries.append(dict(rbp=rbp, cell=cell, kind=kind, **r))
        table = pd.DataFrame(libraries).fillna(0).astype(int).rename_axis("name").reset_index()
        table["log_enrichment"] = np.log2((table.ip_reads + 0.5) / (table.input_reads + 0.5))
        table["core_log_enrichment"] = np.log2((table.ip_core + 0.5) / (table.input_core + 0.5))
        table.to_csv(out / "counts.tsv", sep="\t", index=False)
    pd.DataFrame(assignments).to_csv(folder / "element_assignment.tsv.gz", sep="\t", index=False)
    pd.DataFrame(summaries).to_csv(folder / "read_assignment.tsv", sep="\t", index=False)


def snrna_chimeras(folder, raw):
    # Keep ambiguous guide names together and collapse indistinguishable numbered snRNA loci to the family.
    _, _, acc = PANEL["LARP7"]
    (file,) = raw.glob(acc + "*snoRNA.snRNA.chimeras.csv.gz")
    reads = pd.read_csv(file, usecols=["read_name", "reference_snoRNA", "reference_snRNA"])

    def components(values, small_nuclear):
        labels = {t.split(".")[0] for value in values for t in value.split("|")}
        if small_nuclear:
            labels = {re.sub(r"^RNU(\d+)-\d+$", r"U\1", s) for s in labels}
        return "|".join(sorted(labels))

    unique = reads.groupby("read_name", sort=False).agg(
        guide=("reference_snoRNA", lambda v: components(v, False)),
        partner=("reference_snRNA", lambda v: components(v, True)),
    )
    summary = unique.value_counts(["guide", "partner"]).rename("reads").reset_index()
    summary.to_csv(folder / "larp7_snrna_chimeras.tsv", sep="\t", index=False)


def guide_ranks(folder):
    chimeras = pd.read_csv(folder / "larp7_snrna_chimeras.tsv", sep="\t")
    guides = chimeras[chimeras.guide.str.fullmatch(r"SNORD[0-9A-Z-]+") & chimeras.partner.eq("U6")]
    coverage = pd.read_csv(folder / "LARP7/coverage.tsv", sep="\t")
    measured = guides.rename(columns={"guide": "name", "reads": "U6_reads"}).merge(
        coverage[["name", "reason"]], how="left", on="name", validate="one_to_one"
    )
    measured["reason"] = measured.reason.fillna("no_assigned_element")
    scores = pd.read_csv(folder / "LARP7/scores.tsv.gz", sep="\t")
    scores["fold_size"] = scores.groupby(["cell", "model", "seed", "fold"]).name.transform("size")
    measured.merge(scores, on="name", how="left", validate="one_to_many").to_csv(
        folder / "larp7_u6_guide_ranks.tsv", sep="\t", index=False
    )


def stricter_transcript_counts(raw, folder):
    # The author's element names can remain interpretable even when old ENST IDs have retired.
    # Measure the consequence of dropping those elements in their entirety.
    mapping = snord_identifiers(raw)
    rows = pd.read_csv(folder / "element_assignment.tsv.gz", sep="\t")
    rows = rows[rows.status == "assigned"].copy()
    resolved = rows.element.map(
        lambda v: all(
            token in mapping for token in identifiers(v.partition("||")[2]) if token.startswith("ENST")
        )
    )
    keep = rows[resolved].groupby(["accession", "mapped_genes"]).reads.sum()
    for rbp, (_, inp, ip) in PANEL.items():
        counts = pd.concat(
            [keep.loc[inp].rename("strict_input"), keep.loc[ip].rename("strict_ip")], axis=1
        ).fillna(0)
        counts["strict_enrichment"] = np.log2((counts.strict_ip + 0.5) / (counts.strict_input + 0.5))
        counts.rename_axis("name").to_csv(folder / rbp / "strict_transcript_counts.tsv", sep="\t")


def compare_readouts(root, folder):
    from scipy.stats import spearmanr
    from e1_frozen_baselines import require_cuda
    from larp7_small_rna_score import statistics, centered_ranks, correlation

    device, _ = require_cuda()
    records = []
    for rbp in PANEL:
        dest = folder / rbp
        measured = pd.read_csv(dest / "counts.tsv", sep="\t")
        scored = pd.read_csv(dest / "scores.tsv.gz", sep="\t").merge(
            measured[["name", "core_log_enrichment", "input_core"]], on="name", validate="many_to_one"
        )
        strict = pd.read_csv(dest / "strict_transcript_counts.tsv", sep="\t")
        strict_scores = scored.merge(strict, on="name", validate="many_to_one")
        # Isolate annotation treatment on the same RNA list and also show the input gate's consequence.
        for condition, frame in (
            ("same_candidates", scored),
            ("core_input_ge10", scored[scored.input_core >= 10]),
            (
                "all_enst_resolved",
                strict_scores[strict_scores.strict_input >= 10].assign(
                    core_log_enrichment=lambda d: d.strict_enrichment, input_core=lambda d: d.strict_input
                ),
            ),
        ):
            frame = frame.assign(log_enrichment=frame.core_log_enrichment, input_reads=frame.input_core)
            for key, g in frame.groupby(["cell", "model", "seed", "fold"]):
                result = (
                    statistics(g, device)
                    if len(g) >= 3
                    else dict(rho=np.nan, partial_rho=np.nan, input_vs_enrichment=np.nan)
                )
                records.append(
                    dict(
                        rbp=rbp,
                        condition=condition,
                        cell=key[0],
                        model=key[1],
                        seed=key[2],
                        fold=key[3],
                        rnas=len(g),
                        **result,
                    )
                )
    pd.DataFrame(records).to_csv(folder / "core_only_folds.tsv", sep="\t", index=False)
    samples = [
        pd.read_csv(p / "candidates.tsv", sep="\t")[["name", "fold", "log_enrichment"]]
        for p in (root / "e5/larp7_small_rna_hek_20261204", folder / "LARP7")
    ]
    shared = samples[0].merge(
        samples[1], on=["name", "fold"], suffixes=("_rip", "_chimera"), validate="one_to_one"
    )
    a, b = shared.log_enrichment_rip, shared.log_enrichment_chimera
    rho = correlation(centered_ranks(a, device), centered_ranks(b, device))
    np.testing.assert_allclose(rho, spearmanr(a, b).statistic, atol=1e-12)
    shared.to_csv(folder / "larp7_shared_rnas.tsv", sep="\t", index=False)
    (folder / "readout_agreement.json").write_text(
        json.dumps(dict(rnas=len(shared), spearman=rho), indent=2) + "\n"
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--stage", choices=["annotations", "counts", "inputs", "score", "compare"], required=True
    )
    p.add_argument("--folder", type=Path, required=True)
    p.add_argument("--assay-files", type=Path)
    p.add_argument("--hgnc", type=Path, help="HGNC complete set, tab-delimited")
    p.add_argument("--root", type=Path)
    p.add_argument("--e0", type=Path)
    p.add_argument("--ref", type=Path)
    args = p.parse_args()
    folder = args.folder
    if args.stage == "annotations":
        folder.mkdir(parents=True, exist_ok=True)
        annotation_tables(folder, args.hgnc, args.ref)
        return
    if args.stage == "counts":
        extract(folder, args.assay_files or folder)
        snrna_chimeras(folder, args.assay_files or folder)
        stricter_transcript_counts(args.assay_files or folder, folder)
        return
    if args.stage == "compare":
        guide_ranks(folder)
        compare_readouts(args.root, folder)
        return
    shared = folder / "embeddings"
    shared.mkdir(exist_ok=True)
    experiments = []
    for rbp, (cell, _, _) in PANEL.items():
        experiment = f"{rbp}_{cell}_chimeric_snoRNA"
        experiments.append(experiment)
        out = folder / rbp
        if args.stage == "inputs":
            inputs(args.root, out, args.e0, args.ref, rbp, experiment, "GSE277414")
            for kind in ("windows", "negatives"):
                filename = f"{experiment}.{kind}.tsv"
                shutil.copyfile(out / filename, shared / filename)
        else:
            from larp7_small_rna_score import score

            score(args.root, out, rbp, experiment, shared)
    if args.stage == "inputs":
        (shared / "embed_experiments.txt").write_text("\n".join(experiments) + "\n")


if __name__ == "__main__":
    main()
