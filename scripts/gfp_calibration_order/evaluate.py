"""Calibrate on fixed mutation-order panels, then evaluate their screening prefixes."""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
GFP = TEAMS / "scenario_gfp_v1"
OUT = Path(os.environ.get("GFP_CALIBRATION_OUTPUT", TEAMS / "paper1_gfp_calibration_order_v1"))
CACHE = TEAMS / "paper1_rgs_multisurface_v2/results/cache/scenario_gfp.npz"
ARMS = ("cnn", "ridge")


def export(name, data):
    (OUT / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def ranks(frame, column):
    values = frame[column].to_numpy()
    if column in ARMS:
        values = np.round(values, 9)
    order = np.lexsort((frame.variant_id.to_numpy(dtype=str), -values))
    ranked = np.empty(len(frame), dtype=int)
    ranked[order] = np.arange(1, len(frame) + 1)
    return ranked


def panel(frame):
    n = len(frame)
    elite_count = (n + 9) // 10
    quantile_index = (19 * (elite_count + 1) + 19) // 20
    elite = ranks(frame, "label") <= elite_count
    cutoffs = {arm: int(np.sort(ranks(frame, arm)[elite])[quantile_index - 1]) for arm in ARMS}
    selected = min(ARMS, key=cutoffs.get)
    return dict(n=n, elite=elite_count, q=quantile_index, t=cutoffs, selected=selected,
                unique_scores_round9={arm:int(frame[arm].round(9).nunique()) for arm in ARMS},
                elite_boundary_ties=int((frame.label == frame.nlargest(elite_count, "label").label.min()).sum()))


def calibrate():
    if (OUT / "calibration.json").exists():
        raise FileExistsError("Calibration already locked")
    low = pd.read_csv(GFP / "learner/low_order_labeled.csv").query("role == 'dev'")
    with np.load(CACHE) as z:
        mask = z["split"] == "dev"
        assert np.array_equal(z["id"][mask], low.variant_id)
        dev = pd.DataFrame(dict(variant_id=low.variant_id, label=low.DMS_score,
                                cnn=z["proxy"][mask], ridge=z["ridge"][mask]))
    data = pd.read_csv(GFP / "evaluator/pressure_excluded_manifest.csv")
    for arm in ARMS:
        with np.load(OUT / f"{arm}.npz") as z:
            assert np.array_equal(data.variant_id, z["variant_id"]) and np.array_equal(data.order, z["order"])
            data[arm] = z["score"]
    # Only look up labels of rows named by the sealed calibration manifest.
    labels = pd.read_csv(GFP / "raw/GFP_AEQVI_Sarkisyan_2016.csv", usecols=["mutant","DMS_score"])
    middle_labels = labels.loc[labels.mutant.isin(data.variant_id)].rename(columns={"mutant":"variant_id","DMS_score":"label"})
    data = data.merge(middle_labels, on="variant_id", validate="one_to_one")
    assert len(data) == 21723 and np.isfinite(data.label).all()
    panels = {"original_dev":panel(dev)}
    for order in (3, 4):
        frame = data.loc[data.order == order].sort_values("variant_id").reset_index(drop=True)
        indices = np.random.default_rng(20261203).choice(len(frame), len(dev), replace=False)
        panels[f"order{order}_matched"] = panel(frame.iloc[indices])
        panels[f"order{order}_all"] = panel(frame)
    export("calibration.json", panels)


def evaluate():
    if (OUT / "results.json").exists():
        raise FileExistsError("Test results already exist")
    panels = json.loads((OUT / "calibration.json").read_text())
    with np.load(CACHE) as z:
        mask = z["split"] == "test"
        test = pd.DataFrame(dict(variant_id=z["id"][mask], label=z["label"][mask], pool=z["cluster"][mask],
                                 cnn=z["proxy"][mask], ridge=z["ridge"][mask]))
    n = len(test)
    assert n == 16000 and test.pool.value_counts().to_list() == [1000]*16 and test.variant_id.is_unique
    assert test.label.notna().all()
    elite = ranks(test, "label") <= (n + 9) // 10
    scores = {arm:ranks(test, arm) for arm in ARMS}
    report = {}
    for name, cal in panels.items():
        results = {}
        for arm in ARMS:
            t, nc = cal["t"][arm], cal["n"]
            prefix = (t*n + nc - 1) // nc
            hits = elite & (scores[arm] <= prefix)
            strict = elite & (scores[arm]*nc <= t*n)
            by_pool = pd.DataFrame({"pool":test.pool, "elite":elite, "hits":hits}).groupby("pool").sum()
            results[arm] = dict(prefix=prefix, hits=int(hits.sum()), strict_hits=int(strict.sum()), elite=int(elite.sum()),
                                pool_counts={p:[int(v.hits),int(v.elite)] for p,v in by_pool.iterrows()})
        report[name] = dict(selected=cal["selected"], arms=results)
    def selected(name):
        return report[name]["arms"][report[name]["selected"]]
    prior, primary, secondary = map(selected, ("original_dev", "order4_matched", "order3_matched"))
    saving = (prior["prefix"] - primary["prefix"]) / n
    retained = primary["hits"] / primary["elite"] >= 0.90
    export("results.json", dict(n_test=n, scope="one public study; previously evaluated test set",
        panels=report, primary_saving_fraction=saving, primary_coverage_pass=retained,
        primary_joint_pass=bool(saving >= 0.10 and retained),
        mechanism_direction_pass=bool(primary["prefix"] <= secondary["prefix"] and retained
                                      and secondary["hits"]/secondary["elite"] >= 0.90)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["calibrate","evaluate"])
    if parser.parse_args().stage == "calibrate":
        calibrate()
    else:
        evaluate()
