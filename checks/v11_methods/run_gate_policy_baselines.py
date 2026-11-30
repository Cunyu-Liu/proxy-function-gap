#!/usr/bin/env python3
"""Gate-policy baselines + oracle upper bound for RGS (per surface).

Policies: always-proxy (blind), always-fallback (ridge), RGS (dev-calibrated gate),
oracle-gate (post-hoc better arm, upper bound), uncertainty-threshold gate (trust proxy iff
dev mean ensemble disagreement <= dev median disagreement). Quantifies RGS increment over
always-* and gap to the oracle upper bound.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_gate_policy_baselines_v1"
RGS_SUM = TEAMS / "paper1_rgs_multisurface_v1/results/summary.json"
SRC = TEAMS / "paper1_v3_strict_h1_retry1"
EVAL = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1"
ORDER = ["defined_tcell_r1", "defined_tcell_r2", "n50_hek293t_r1", "defined_hepg2_r1",
         "cao_pc3", "gse349290", "ogden"]


def dev_std_mrna(ctx, seed_split):
    labels = pd.read_csv(EVAL / ctx / "evaluator/labels.tsv.gz", sep="\t")
    records = []
    for path in sorted((SRC / ctx / "cnn_scores").glob("castillo_*.json")):
        payload = json.loads(path.read_text())
        for r in payload["records"]:
            r = dict(r); r["pool_id"] = path.stem; records.append(r)
    sc = pd.DataFrame(records)
    merged = labels.merge(sc, on="sequence_id", validate="one_to_one")
    clusters = sorted(merged["pool_id"].unique(),
                      key=lambda c: hashlib.sha256(f"{seed_split}:{c}".encode()).hexdigest())
    n = len(clusters); n_train = int(round(n * 0.5)); n_dev = int(round(n * 0.25))
    dev_clusters = set(clusters[n_train:n_train + n_dev])
    dev = merged.loc[merged["pool_id"].isin(dev_clusters)]
    return float(dev["proxy_std"].mean()), float(dev["proxy_std"].median())


def dev_std_cao(seed_split):
    frame = pd.read_csv(TEAMS / "paper1_independent_cao_v1/protocol/cao_pc3_eligible.tsv.gz", sep="\t")
    pred = pd.read_csv(TEAMS / "paper1_independent_cao_v1/results/pc3/predictions.tsv", sep="\t")
    merged = frame.merge(pred, on="transcript_id", validate="one_to_one", suffixes=("", "_p"))
    clusters = sorted(merged["gene_symbol"].unique(),
                      key=lambda c: hashlib.sha256(f"{seed_split}:{c}".encode()).hexdigest())
    n = len(clusters); n_train = int(round(n * 0.5)); n_dev = int(round(n * 0.25))
    dev_clusters = set(clusters[n_train:n_train + n_dev])
    dev = merged.loc[merged["gene_symbol"].isin(dev_clusters)]
    return float(dev["member_std"].mean()), float(dev["member_std"].median())


def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    (ROOT / "results").mkdir(exist_ok=True)
    rgs = json.loads(RGS_SUM.read_text())["surfaces"]
    rows = []
    for i, name in enumerate(ORDER):
        v = rgs[name]
        blind = v["arms"]["blind_proxy"]["mean_regret"]
        ridge = v["arms"]["ridge"]["mean_regret"]
        rgs_r = v["arms"]["rgs"]["mean_regret"]
        oracle = min(blind, ridge)
        seed_split = 20261250 + i
        unc = None
        if name in ("defined_tcell_r1", "defined_tcell_r2", "n50_hek293t_r1", "defined_hepg2_r1"):
            mean_std, med_std = dev_std_mrna(name, seed_split)
            trust = mean_std <= med_std
            unc = blind if trust else ridge
        elif name == "cao_pc3":
            mean_std, med_std = dev_std_cao(seed_split)
            trust = mean_std <= med_std
            unc = blind if trust else ridge
        rows.append({"surface": name, "always_proxy": blind, "always_fallback": ridge,
                     "rgs": rgs_r, "oracle_gate": oracle, "uncertainty_gate": unc,
                     "rgs_minus_always_proxy": rgs_r - blind,
                     "rgs_minus_always_fallback": rgs_r - ridge,
                     "rgs_minus_oracle": rgs_r - oracle,
                     "uncertainty_minus_oracle": (unc - oracle) if unc is not None else None})
    frame = pd.DataFrame(rows)
    frame.to_csv(ROOT / "results/gate_policy_baselines.tsv", sep="\t", index=False)
    summary = {"analysis_id": "paper1_gate_policy_baselines_v1", "rows": rows,
               "rgs_beats_always_proxy_on": int((frame["rgs_minus_always_proxy"] < 0).sum()),
               "rgs_beats_always_fallback_on": int((frame["rgs_minus_always_fallback"] < 0).sum()),
               "rgs_equals_oracle_on": int((frame["rgs_minus_oracle"].abs() < 1e-9).sum()),
               "n_surfaces": len(rows)}
    (ROOT / "results/summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(frame.to_string(index=False))
    print(json.dumps({k: summary[k] for k in ("rgs_beats_always_proxy_on", "rgs_beats_always_fallback_on", "rgs_equals_oracle_on", "n_surfaces")}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
