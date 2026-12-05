"""Pre-registered pilot-stability gate replay on the frozen Parkin inventory."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import gammaln

from policy import top_membership


def best_rank_weights_stable(n, budget=16):
    if n < budget:
        raise ValueError("Fewer candidates than the decision budget")
    ranks = np.arange(1, n - budget + 2)
    log_den = gammaln(n + 1) - gammaln(budget + 1) - gammaln(n - budget + 1)
    log_num = gammaln(n - ranks + 1) - gammaln(budget) - gammaln(n - ranks - budget + 2)
    weights = np.zeros(n)
    weights[: len(ranks)] = np.exp(log_num - log_den)
    weights /= weights.sum()
    assert np.isfinite(weights).all() and abs(weights.sum() - 1) < 1e-12
    return weights


def utility_stable(y, scores, budget=16):
    scores = np.round(scores, 9)
    order = np.argsort(-scores, kind="stable")
    sorted_scores = scores[order]
    first = np.r_[0, np.flatnonzero(sorted_scores[1:] != sorted_scores[:-1]) + 1]
    widths = np.diff(np.r_[first, len(y)])
    group_y = np.add.reduceat(y[order], first) / widths
    mass = np.add.reduceat(best_rank_weights_stable(len(y), budget), first)
    return float(math.fsum((mass * group_y).tolist()))


def decide_stable(panel):
    y = panel["label"].to_numpy()
    ids = panel["id"].to_numpy(dtype=str)
    k = (len(y) + 9) // 10
    weighted_truth = top_membership(y, k)
    exact_elites = np.lexsort((ids, -y))[:k]
    q = math.ceil(19 * (k + 1) / 20)
    values, recalls, cutoffs, degenerate = [], [], [], []
    for arm in ("primary", "fallback"):
        scores = panel[arm].to_numpy().round(9)
        degenerate.append(np.unique(scores, return_counts=True)[1].max() >= len(y) / 2)
        values.append(utility_stable(y, scores))
        recalls.append(float(top_membership(scores, k) @ weighted_truth / k))
        order = np.lexsort((ids, -scores))
        rank = np.empty(len(y), dtype=int)
        rank[order] = np.arange(1, len(y) + 1)
        cutoffs.append(int(np.sort(rank[exact_elites])[q - 1]) if q <= k else len(y))
    better = values[0] > values[1] + 1e-10
    dual = bool(better and recalls[0] > recalls[1] + 1e-12)
    guarded = bool(not degenerate[0] and (degenerate[1] or dual))
    return {"dual": dual, "guarded_dual": guarded, "utility": bool(better),
            "ctc": bool(cutoffs[0] <= cutoffs[1])}

SIZES = (50, 100, 200, 400, 600)
N_REPLAYS = 300
N_INNER = 50
BOOTSTRAP = 10000
BASE_SEED = 20261205


def load_test(path):
    with np.load(path, allow_pickle=True) as z:
        mask = z["test_mask"]
        frame = pd.DataFrame({
            "id": z["hgvs"][mask].astype(str),
            "label": z["y"][mask].astype(float),
            "primary": z["primary"][mask].astype(float),
            "fallback": z["fallback"][mask].astype(float),
            "pos": z["pos"][mask].astype(int),
        })
    frame = frame.sort_values("id").reset_index(drop=True)
    assert len(frame) == 1324 and frame.id.is_unique
    assert np.isfinite(frame[["label", "primary", "fallback"]]).all().all()
    return frame


def normalized_loss(panel, choose_primary):
    y = panel.label.to_numpy()
    up = utility_stable(y, panel.primary.to_numpy())
    uf = utility_stable(y, panel.fallback.to_numpy())
    sd = float(y.std())
    assert sd > 0
    return float((max(up, uf) - (up if choose_primary else uf)) / sd)


def run_replay(frame, size, seed):
    rng = np.random.default_rng(np.random.SeedSequence([BASE_SEED, size, seed]))
    pilot_idx = rng.choice(len(frame), size=size, replace=False)
    mask = np.ones(len(frame), dtype=bool)
    mask[pilot_idx] = False
    pilot = frame.iloc[pilot_idx].reset_index(drop=True)
    rest = frame.iloc[np.flatnonzero(mask)].reset_index(drop=True)
    assert set(pilot.id).isdisjoint(set(rest.id))

    full = decide_stable(pilot)
    inner_loss = {"utility": [], "dual": []}
    for _ in range(N_INNER):
        order = rng.permutation(size)
        cut = int(round(0.6 * size))
        subpilot = pilot.iloc[order[:cut]].reset_index(drop=True)
        subrest = pilot.iloc[order[cut:]].reset_index(drop=True)
        choice = decide_stable(subpilot)
        for name in inner_loss:
            inner_loss[name].append(normalized_loss(subrest, choice[name]))
    mean_inner = {k: float(np.mean(v)) for k, v in inner_loss.items()}
    stable_choice = "utility" if mean_inner["utility"] < mean_inner["dual"] - 1e-12 else "dual"

    y = rest.label.to_numpy()
    up = utility_stable(y, rest.primary.to_numpy())
    uf = utility_stable(y, rest.fallback.to_numpy())
    sd = float(y.std())
    oracle_primary = up > uf + 1e-10
    policies = {
        "always_primary": True,
        "always_fallback": False,
        "utility": full["utility"],
        "dual": full["dual"],
        "guarded_dual": full["guarded_dual"],
        "stable_gate": full[stable_choice],
    }
    oracle_gate = "utility" if normalized_loss(rest, full["utility"]) <= normalized_loss(rest, full["dual"]) else "dual"
    policies["cv_oracle_gate"] = full[oracle_gate]

    rows = []
    for policy, chosen in policies.items():
        loss = float((max(up, uf) - (up if chosen else uf)) / sd)
        rows.append({
            "pilot_size": size,
            "seed": seed,
            "policy": policy,
            "chose_primary": bool(chosen),
            "correct": bool(loss <= 1e-10),
            "loss_sd": loss,
            "oracle_primary": bool(oracle_primary),
            "gap_sd": float(abs(up - uf) / sd),
            "remaining": len(rest),
            "stable_choice": stable_choice,
            "inner_utility_loss": mean_inner["utility"],
            "inner_dual_loss": mean_inner["dual"],
        })
    return rows


def paired_bootstrap(draws, new, old, seed):
    wide = draws.pivot(index="seed", columns="policy", values="loss_sd")
    delta = (wide[new] - wide[old]).to_numpy()
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(delta), size=(BOOTSTRAP, len(delta)))
    means = delta[idx].mean(axis=1)
    return {
        "mean_delta": float(delta.mean()),
        "ci95": [float(x) for x in np.quantile(means, [0.025, 0.975])],
        "p_favorable": float(min(1.0, 2 * min((means >= 0).mean(), (means <= 0).mean()))),
    }


def summarize(draws):
    metrics = draws.groupby(["pilot_size", "policy"]).agg(
        accuracy=("correct", "mean"),
        loss_sd=("loss_sd", "mean"),
        pick_primary=("chose_primary", "mean"),
        oracle_primary=("oracle_primary", "mean"),
        mean_gap_sd=("gap_sd", "mean"),
        replays=("seed", "size"),
    ).reset_index()
    comparisons = {}
    for size in SIZES:
        part = draws[draws.pilot_size == size]
        comparisons[str(size)] = {
            "stable_minus_utility": paired_bootstrap(part, "stable_gate", "utility", BASE_SEED + size + 1),
            "stable_minus_dual": paired_bootstrap(part, "stable_gate", "dual", BASE_SEED + size + 2),
        }
    overall = {}
    for old in ("utility", "dual"):
        wide = draws.pivot(index=["pilot_size", "seed"], columns="policy", values="loss_sd")
        delta = (wide["stable_gate"] - wide[old]).to_numpy()
        rng = np.random.default_rng(BASE_SEED + 999)
        idx = rng.integers(0, len(delta), size=(BOOTSTRAP, len(delta)))
        means = delta[idx].mean(axis=1)
        overall[old] = {
            "mean_delta": float(delta.mean()),
            "ci95": [float(x) for x in np.quantile(means, [0.025, 0.975])],
            "p_favorable": float(min(1.0, 2 * min((means >= 0).mean(), (means <= 0).mean()))),
        }
    stable = metrics[metrics.policy == "stable_gate"].set_index("pilot_size")
    h1 = {}
    h2 = {}
    for size in (50, 100):
        dual = metrics[(metrics.pilot_size == size) & (metrics.policy == "dual")].iloc[0]
        row = stable.loc[size]
        h1[str(size)] = bool(row.loss_sd <= dual.loss_sd + 0.005 and row.accuracy >= dual.accuracy - 0.02)
    for size in (400, 600):
        util = metrics[(metrics.pilot_size == size) & (metrics.policy == "utility")].iloc[0]
        row = stable.loc[size]
        h2[str(size)] = bool(row.loss_sd <= util.loss_sd + 0.005 and row.accuracy >= util.accuracy - 0.02)
    h3 = bool(
        (overall["utility"]["ci95"][1] < 0 and overall["dual"]["ci95"][0] > -0.005)
        or (overall["dual"]["ci95"][1] < 0 and overall["utility"]["ci95"][0] > -0.005)
    )
    stable_rows = draws[draws.policy == "stable_gate"]
    utility_choice_rate = stable_rows.groupby("pilot_size").stable_choice.apply(lambda s: float((s == "utility").mean()))
    h4 = bool(utility_choice_rate.loc[600] > utility_choice_rate.loc[50])
    return {
        "metrics": metrics.to_dict(orient="records"),
        "comparisons": comparisons,
        "overall": overall,
        "hypotheses": {"H1": h1, "H2": h2, "H3": h3, "H4": h4},
        "candidate_pass": bool(all(h1.values()) and all(h2.values()) and h3),
        "stable_utility_choice_rate": utility_choice_rate.to_dict(),
        "design": {
            "sizes": SIZES,
            "n_replays": N_REPLAYS,
            "n_inner": N_INNER,
            "bootstrap": BOOTSTRAP,
            "base_seed": BASE_SEED,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--input", type=Path, default=Path(".pool_staging/prospective_double_arm_staging/results/scores_raw.npz"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    frame = load_test(args.input)
    rows = []
    for size in SIZES:
        for seed in range(N_REPLAYS):
            rows.extend(run_replay(frame, size, seed))
        print(f"finished pilot_size={size}", flush=True)
    draws = pd.DataFrame(rows)
    draws.to_csv(args.output / "draws.csv.gz", index=False)
    summary = summarize(draws)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary["hypotheses"], indent=2), flush=True)
    print(f"candidate_pass={summary['candidate_pass']}", flush=True)


if __name__ == "__main__":
    main()
