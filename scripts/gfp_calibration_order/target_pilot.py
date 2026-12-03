"""Fully costed retrospective 400-label pilots with paired single-arm comparators."""
import argparse
import json
import numpy as np
import pandas as pd
from orthologs import ROOT, STEMS, read_rows
from evaluate import ranks


def main(gene):
    dest = ROOT/gene
    if (dest/"pilot_summary.json").exists():
        raise FileExistsError("Pilot complete")
    labels,_ = read_rows(gene)
    scores = pd.read_csv(dest/"scores.csv.gz",float_precision="round_trip").query("order >= 5")
    frame = scores.merge(labels[["variant_id","label","source_overlap"]],validate="one_to_one",on="variant_id")
    frame = frame.loc[~frame.source_overlap].sort_values("variant_id").reset_index(drop=True)
    n = len(frame)
    records = []
    for seed in range(200):
        draw = np.random.default_rng(seed).permutation(n)
        pilot, test = frame.iloc[draw[:400]], frame.iloc[draw[400:]]
        nt = len(test)
        elite = ranks(pilot,"label")<=40
        future_elite = ranks(test,"label")<=(nt+9)//10
        cut = {arm:np.sort(ranks(pilot,arm)[elite]) for arm in ("cnn","ridge")}
        # ceil((40+1)*0.95)=39 and ceil((40+1)*0.90)=37, both one-based.
        choice = min(cut,key=lambda arm:cut[arm][38])
        test_ranks = {arm:ranks(test,arm) for arm in cut}
        for policy,arm,q in [("gate",choice,39),("single_ridge","ridge",37),("single_cnn","cnn",37)]:
            prefix = (int(cut[arm][q-1])*nt+399)//400
            hits = int((future_elite & (test_ranks[arm]<=prefix)).sum())
            records.append(dict(seed=seed, policy=policy, arm=arm, prefix=prefix, pilot=400,
                                pool=n, remaining=nt, elite=int(future_elite.sum()), hits=hits,
                                cost=(400+prefix)/n, coverage=hits/future_elite.sum(),
                                random_expected_coverage=prefix/nt))
    runs = pd.DataFrame(records)
    runs.to_csv(dest/"pilot_draws.csv",index=False)
    summary = {}
    for policy,r in runs.groupby("policy"):
        pass_count = int(r.coverage.ge(.9).sum())
        summary[policy] = dict(draws=len(r), pass_coverage=pass_count, median_total_cost=float(r.cost.median()),
                cost_p05_p95=r.cost.quantile([.05,.95]).tolist(),median_coverage=float(r.coverage.median()),
                coverage_p05_p95=r.coverage.quantile([.05,.95]).tolist(),
                median_random_expected_coverage=float(r.random_expected_coverage.median()),
                selected_cnn=int(r.arm.eq("cnn").sum()),operational_pass=bool(pass_count>=180 and r.cost.median()<=.8))
    paired = runs.pivot(index="seed",columns="policy",values="cost")
    summary["gate_minus_single_ridge_median_paired_cost"]=float((paired.gate-paired.single_ridge).median())
    (dest/"pilot_summary.json").write_text(json.dumps(summary,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gene",choices=list(STEMS))
    main(parser.parse_args().gene)
