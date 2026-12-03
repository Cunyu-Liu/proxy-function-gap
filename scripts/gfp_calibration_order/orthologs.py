"""External replication on the three measured GFP scaffolds in eLife 75842."""
import argparse
import json
import re
from collections import Counter

import numpy as np
import pandas as pd
import torch

from score import GFP, OUTPUT, cnn, ridge, tokens
from evaluate import ARMS, panel, ranks

ROOT = OUTPUT / "orthologs"
STEMS = {"amacGFP":"amacGFP","cgreGFP":"cgreGFP","ppluGFP2":"ppluGFP"}
ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
SUB = re.compile(f"([{ALPHABET}])([0-9]+)([{ALPHABET}])")
BASE = "amacGFP_cgreGFP_ppluGFP2__final_aminoacid_genotypes_to_brightness.csv"
FASTA = "avGFP_amacGFP_cgreGFP_ppluGFP2__protein_sequences.fasta"


def reference(gene):
    for block in (ROOT / FASTA).read_text().split(">")[1:]:
        title, *lines = block.strip().splitlines()
        if title == gene:
            return "".join(lines)
    raise ValueError(gene)


def read_rows(gene):
    ref = reference(gene)
    all_rows = pd.read_csv(ROOT / BASE, keep_default_na=False)
    source = all_rows.loc[all_rows.gene == STEMS[gene]]
    excluded = Counter()
    records = []
    for r in source.itertuples():
        name = r.aa_genotype_native
        muts = [] if name.lower() == "wt" else name.split(":")
        if any(SUB.fullmatch(m) is None for m in muts):
            excluded["nonstandard_substitution"] += 1
            continue
        seq = list(ref)
        for m in muts:
            aa, pos, alt = SUB.fullmatch(m).groups()
            pos = int(pos)
            if seq[pos] != aa or aa == alt:
                raise ValueError((gene, m, seq[pos]))
            seq[pos] = alt
        label = pd.to_numeric(r.replicates_mean_brightness, errors="coerce")
        if not np.isfinite(label):
            excluded["missing_brightness"] += 1
            continue
        records.append((name, len(muts), "".join(seq), float(label), int(r.n_replicates)))
    frame = pd.DataFrame(records,columns=["variant_id","order","mutated_sequence","label","replicates"])
    n_before = len(frame)
    if not frame.mutated_sequence.is_unique:
        frame = frame.groupby("mutated_sequence",as_index=False).agg(
            variant_id=("variant_id","min"),order=("order","first"),label=("label","mean"),replicates=("replicates","sum"))
    original = pd.read_csv(GFP / "raw/GFP_AEQVI_Sarkisyan_2016.csv",usecols=["mutated_sequence"])
    overlap = len(set(frame.mutated_sequence) & set(original.mutated_sequence))
    assert frame.variant_id.is_unique
    frame["source_overlap"] = frame.mutated_sequence.isin(original.mutated_sequence)
    overlaps = frame.loc[frame.source_overlap]
    assert overlaps.empty or overlaps.order.ge(5).all()
    source_low = pd.read_csv(GFP / "learner/low_order_labeled.csv")
    source_test = pd.read_csv(GFP / "learner/high_order_sequences.csv")
    overlap_roles = {role:int(overlaps.mutated_sequence.isin(source_low.loc[source_low.role == role,"mutated_sequence"]).sum())
                     for role in ("train","dev")}
    overlap_roles["test"] = int(overlaps.mutated_sequence.isin(source_test.mutated_sequence).sum())
    audit = dict(source_rows=len(source), retained=len(frame), dropped=dict(excluded), duplicates_combined=n_before-len(frame),
                 source_sequence_overlap=overlap, source_overlap_roles=overlap_roles, replicate_range=[int(frame.replicates.min()),int(frame.replicates.max())],
                 single_replicate_rows=int(frame.replicates.eq(1).sum()),
                 order_counts={str(k):int(v) for k,v in frame.order.value_counts().sort_index().items()})
    return frame,audit


def calibrate(gene):
    dest = ROOT/gene
    dest.mkdir(exist_ok=True)
    assert not (dest/"calibration.json").exists() and torch.cuda.is_available()
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    frame,audit = read_rows(gene)
    train = frame.loc[frame.order <= 1].rename(columns={"label":"DMS_score"})
    idx = tokens(frame.mutated_sequence.tolist())
    frame["cnn"] = cnn(idx).astype(np.float64)
    frame["ridge"] = ridge(train, idx)
    assert np.isfinite(frame[list(ARMS)].to_numpy()).all()
    n = min(1410, *(int(frame.order.eq(k).sum()) for k in (2,3,4)))
    assert n >= 190
    panels = {}
    for k in (2,3,4):
        cal = frame.loc[frame.order == k].sort_values("variant_id").reset_index(drop=True)
        assert cal.label.nunique() > 1
        keep = np.random.default_rng(20261203).choice(len(cal), n, replace=False)
        panels[f"order{k}_matched"] = panel(cal.iloc[keep])
        panels[f"order{k}_all"] = panel(cal)
    audit.update(train_rows=len(train), matched_n=n, test_rows=int(frame.order.ge(5).sum()),
                 gpu=torch.cuda.get_device_name(), gpu_peak_allocated_bytes=torch.cuda.max_memory_allocated())
    frame[["variant_id","order","cnn","ridge"]].to_csv(dest/"scores.csv.gz",index=False)
    (dest/"calibration.json").write_text(json.dumps(dict(audit=audit,panels=panels),indent=2)+"\n")


def test_summary(test, panels, gene):
    n = len(test)
    assert test.label.nunique()>1
    k_test = (n+9)//10
    elite = ranks(test,"label") <= k_test
    test_ranks = {a:ranks(test,a) for a in ARMS}
    result = {}
    for name,cal in panels.items():
        by_arm = {}
        for arm,order in test_ranks.items():
            numerator = n*cal["t"][arm]
            prefix = (numerator + cal["n"]-1)//cal["n"]
            by_arm[arm] = dict(prefix=prefix, hits=int((elite & (order <= prefix)).sum()),
                               strict_hits=int((elite & (order*cal["n"] <= numerator)).sum()))
        result[name] = dict(selected=cal["selected"],arms=by_arm)
    def selected(order):
        row = result[f"order{order}_matched"]
        return row["arms"][row["selected"]]
    second,third,fourth = map(selected,(2,3,4))
    saving = (second["prefix"]-fourth["prefix"])/n
    report = dict(gene=gene,n_test=n,elite=k_test,elite_boundary_ties=int((test.label == test.nlargest(k_test,"label").label.min()).sum()),
                  unique_labels=int(test.label.nunique()),panels=result,primary_saving_fraction=saving,
                  primary_joint_pass=bool(saving>=0.10 and fourth["hits"]/k_test>=0.90),
                  mechanism_direction_pass=bool(fourth["prefix"]<=third["prefix"] and min(fourth["hits"],third["hits"])/k_test>=0.90))
    return report


def evaluate(gene):
    dest = ROOT/gene
    assert all((ROOT/g/"calibration.json").exists() for g in STEMS)
    assert not (dest/"results.json").exists()
    panels = json.loads((dest/"calibration.json").read_text())["panels"]
    scores = pd.read_csv(dest/"scores.csv.gz", float_precision="round_trip").query("order >= 5")
    labels,_ = read_rows(gene)
    test = scores.merge(labels[["variant_id","label","source_overlap"]],on="variant_id",validate="one_to_one")
    assert len(test) == len(scores)
    report = test_summary(test, panels, gene)
    if test.source_overlap.any():
        report["source_disjoint_sensitivity"] = test_summary(test.loc[~test.source_overlap].copy(), panels, gene)
    (dest/"results.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=["calibrate","evaluate"])
    parser.add_argument("gene",choices=list(STEMS))
    args = parser.parse_args()
    (calibrate if args.stage=="calibrate" else evaluate)(args.gene)
