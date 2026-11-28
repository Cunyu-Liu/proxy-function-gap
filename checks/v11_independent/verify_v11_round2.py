#!/usr/bin/env python3
"""V11 round-2 independent verification: recompute the primary estimands of all four
new analyses from raw artifacts with an independent implementation (no imports of the
analysis scripts) and compare against the frozen summaries bit-for-bit where applicable.

Checks:
  V1  P1a PC3 primary: mean paired BoN-16 minus RandomN regret over 200 seeds, recomputed
      from predictions.tsv + eligible labels via an independent permutation/tie path.
  V2  P1a HEK/Muscle primary: same recomputation.
  V3  P1b Ogden cap16 primary: recomputed from test_predictions.tsv.
  V4  P2b coverage: decomposition identity and the opportunity 16->64 contrast recomputed
      from frozen T-cell scores.
  V5  P2a gate: dev tail recalls and dev BoN-16 regrets recomputed from the eligible pool
      and the P1a predictions with an independent split implementation.
  V6  Protocol hashes: every frozen protocol sha256 matches the recorded freeze hash.
"""
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
CAO = TEAMS / "paper1_independent_cao_v1"
OGDEN = TEAMS / "paper1_independent_ogden_v1"
P2B = TEAMS / "paper1_p2b_opportunity_coverage_v1"
P2A = TEAMS / "paper1_p2a_trgs_v1"
SEEDS = list(range(20261129, 20261329))
OUT = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_v11_verification")
OUT.mkdir(parents=True, exist_ok=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def recompute_effect(labels, scores, ids, perms):
    """Independent implementation: oracle via numpy argmax on a lexicographic key array;
    BoN via argsort of the prefix scores with tie-break on ids."""
    order_key = np.lexsort((np.arange(len(ids)), ids, -labels))
    oracle_value = labels[order_key[0]]
    effects = np.empty(len(perms))
    for k, perm in enumerate(perms):
        random_regret = oracle_value - labels[int(perm[0])]
        prefix = perm[:16]
        prefix_scores = scores[prefix]
        best = prefix_scores.max()
        tied = [int(i) for i in prefix if scores[i] == best]
        if len(tied) > 1:
            chosen = min(tied, key=lambda i: (ids[i], i))
        else:
            chosen = tied[0]
        bon_regret = oracle_value - labels[chosen]
        effects[k] = bon_regret - random_regret
    return float(effects.mean()), oracle_value


def main():
    results = {}
    perms_cache = {}

    def perms_for(n):
        if n not in perms_cache:
            perms_cache[n] = [np.random.default_rng(s).permutation(n) for s in SEEDS]
        return perms_cache[n]

    # V1/V2: Cao pools
    for pool in ("pc3", "HEK_Andrev2015", "Muscle"):
        eligible = pd.read_csv(CAO / f"protocol/cao_{pool}_eligible.tsv.gz", sep="\t")
        pred = pd.read_csv(CAO / f"results/{pool}/predictions.tsv", sep="\t")
        merged = eligible.merge(pred, on="transcript_id", validate="one_to_one", suffixes=("", "_p"))
        labels = merged["endpoint_te"].to_numpy(dtype=float)
        scores = merged["prediction"].to_numpy(dtype=float)
        ids = merged["transcript_id"].astype(str).tolist()
        effect, oracle = recompute_effect(labels, scores, ids, perms_for(len(labels)))
        summary = json.loads((CAO / f"results/{pool}/summary.json").read_text())
        recorded = summary["primary"]["bon_minus_random_regret"]
        results[f"V_cao_{pool}"] = {
            "recomputed": effect, "recorded": recorded,
            "abs_diff": abs(effect - recorded),
            "match": bool(abs(effect - recorded) < 1e-9),
            "oracle_te": oracle,
        }
        print(f"[cao {pool}] recomputed {effect:.12f} recorded {recorded:.12f} "
              f"diff {abs(effect - recorded):.2e}", flush=True)

    # V3: Ogden CNN cap16
    test = pd.read_csv(OGDEN / "results/test_predictions.tsv", sep="\t")
    labels = test["endpoint_log2_tropism"].to_numpy(dtype=float)
    scores = test["prediction"].to_numpy(dtype=float)
    ids = test["sequence"].astype(str).tolist()
    effect, oracle = recompute_effect(labels, scores, ids, perms_for(len(labels)))
    summary = json.loads((OGDEN / "results/summary.json").read_text())
    recorded = summary["primary_cap16"]["bon_minus_random_regret"]
    results["V_ogden_cnn_cap16"] = {
        "recomputed": effect, "recorded": recorded, "abs_diff": abs(effect - recorded),
        "match": bool(abs(effect - recorded) < 1e-9), "oracle_log2": oracle,
    }
    print(f"[ogden cnn cap16] recomputed {effect:.12f} recorded {recorded:.12f} "
          f"diff {abs(effect - recorded):.2e}", flush=True)

    # V4: P2b decomposition identity + opportunity contrast (repeat 2)
    sys.path.insert(0, "/home/proxy-function-gap-persist-mrl")
    p2b_summary = json.loads((P2B / "results/summary.json").read_text())
    labels_path = TEAMS / "data/derived/castillo_fixed_pools_v3_strict_h1_retry1/defined_tcell_r2/evaluator/labels.tsv.gz"
    labels_frame = pd.read_csv(labels_path, sep="\t")
    records = []
    score_dir = TEAMS / "paper1_v3_strict_h1_retry1/defined_tcell_r2/cnn_scores"
    for path in sorted(score_dir.glob("castillo_*.json")):
        payload = json.loads(path.read_text())
        for record in payload["records"]:
            record = dict(record)
            record["pool_id"] = path.stem
            records.append(record)
    scores_frame = pd.DataFrame(records)
    merged = labels_frame.merge(scores_frame, on="sequence_id", validate="one_to_one")
    identity_ok = True
    pool_means = {16: [], 64: []}
    for pool in sorted(merged["pool_id"].unique()):
        frame = merged.loc[merged["pool_id"] == pool].reset_index(drop=True)
        pl = frame["measured_rl"].to_numpy(dtype=float)
        ps = frame["proxy_mean"].to_numpy(dtype=float)
        pids = frame["sequence_id"].astype(str).tolist()
        for seed in SEEDS:
            order = [int(i) for i in np.random.default_rng(seed).permutation(64)]
            oracle_value = pl[sorted(range(64), key=lambda i: (-pl[i], pids[i], i))[0]]
            for c in (16, 64):
                subset = order[:c]
                best_in = subset[int(np.argmax([pl[i] for i in subset]))]
                best_in = sorted(subset, key=lambda i: (-pl[i], pids[i], i))[0]
                prefix_scores = np.asarray([ps[i] for i in subset])
                chosen = sorted(subset, key=lambda i: (-ps[i], pids[i], i))[0]
                regret = oracle_value - pl[chosen]
                opportunity = oracle_value - pl[best_in]
                within = pl[best_in] - pl[chosen]
                if abs(regret - (opportunity + within)) > 1e-9:
                    identity_ok = False
                if c == 16:
                    pool_means[16].append(opportunity)
                else:
                    pool_means[64].append(opportunity)
    opp16 = float(np.mean(pool_means[16]))
    opp64 = float(np.mean(pool_means[64]))
    recorded = p2b_summary["contexts"]["defined_tcell_r2"]["contrasts"]["opportunity_16_to_64"]["delta"]
    results["V_p2b_decomposition"] = {
        "identity_asserted_all_replicates": identity_ok,
        "opportunity_16": opp16, "opportunity_64": opp64,
        "recomputed_delta": opp64 - opp16, "recorded_delta": recorded,
        "match": bool(abs((opp64 - opp16) - recorded) < 1e-9),
    }
    print(f"[p2b r2] identity_ok={identity_ok} opp16={opp16:.9f} opp64={opp64:.9f} "
          f"delta={opp64 - opp16:.12f} recorded={recorded:.12f}", flush=True)

    # V5: P2a gate recomputation
    p2a_summary = json.loads((P2A / "results/pc3/summary.json").read_text())
    eligible = pd.read_csv(CAO / "protocol/cao_pc3_eligible.tsv.gz", sep="\t")
    pred = pd.read_csv(CAO / "results/pc3/predictions.tsv", sep="\t")
    merged = eligible.merge(pred, on="transcript_id", validate="one_to_one", suffixes=("", "_p"))
    genes_sorted = sorted(merged["gene_symbol"].unique(),
                          key=lambda g: hashlib.sha256(f"20261202:{g}".encode()).hexdigest())
    half = len(genes_sorted) // 2
    dev_mask = merged["gene_symbol"].isin(set(genes_sorted[:half])).to_numpy()
    dev_labels = merged.loc[dev_mask, "endpoint_te"].to_numpy(dtype=float)
    dev_scores = merged.loc[dev_mask, "prediction"].to_numpy(dtype=float)
    k = int(np.ceil(0.1 * len(dev_labels)))
    proxy_top = set(np.argsort(-dev_scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-dev_labels, kind="stable")[:k].tolist())
    recall = len(proxy_top & true_top) / k
    dev_ids = merged.loc[dev_mask, "transcript_id"].astype(str).tolist()
    effect, dev_oracle = recompute_effect(dev_labels, dev_scores, dev_ids, perms_for(len(dev_labels)))
    # proxy BoN regret = random regret + effect (effect = bon - random, negative favors BoN)
    random_dev_regret = float(np.mean([dev_oracle - dev_labels[int(p[0])]
                                       for p in perms_for(len(dev_labels))]))
    proxy_dev_regret = random_dev_regret + effect
    gate = p2a_summary["gate"]
    results["V_p2a_gate"] = {
        "dev_constructs": int(dev_mask.sum()),
        "recomputed_tail_recall": recall, "recorded_tail_recall": gate["proxy_tail_recall"],
        "recall_match": bool(abs(recall - gate["proxy_tail_recall"]) < 1e-12),
        "recomputed_proxy_dev_bon_regret": proxy_dev_regret,
        "recorded_proxy_dev_bon_regret": gate["proxy_dev_bon16_regret"],
        "regret_match": bool(abs(proxy_dev_regret - gate["proxy_dev_bon16_regret"]) < 1e-6),
        "match": bool(abs(recall - gate["proxy_tail_recall"]) < 1e-12
                      and abs(proxy_dev_regret - gate["proxy_dev_bon16_regret"]) < 1e-6),
        "gate_trusts": gate["gate_trusts"],
    }
    print(f"[p2a gate] recall {recall:.9f} vs {gate['proxy_tail_recall']:.9f}; "
          f"proxy dev regret {proxy_dev_regret:.9f} vs {gate['proxy_dev_bon16_regret']:.9f}", flush=True)

    # V6: protocol freeze hashes
    protocols = {
        "p1a": (CAO / "protocol/p1a_cao_frozen_protocol.json", CAO / "protocol/p1a_protocol_sha256.txt"),
        "p1b": (OGDEN / "protocol/p1b_ogden_frozen_protocol.json", OGDEN / "protocol/p1b_protocol_sha256.txt"),
        "p2a": (P2A / "protocol/p2a_trgs_frozen_protocol.json", P2A / "protocol/p2a_protocol_sha256.txt"),
        "p2b": (P2B / "protocol/p2b_coverage_frozen_protocol.json", P2B / "protocol/p2b_protocol_sha256.txt"),
    }
    for name, (protocol_path, recorded_path) in protocols.items():
        digest = sha256(protocol_path)
        recorded = recorded_path.read_text().strip() if recorded_path.exists() else None
        results[f"V_protocol_{name}"] = {"sha256": digest, "recorded": recorded,
                                         "match": bool(recorded == digest)}
        print(f"[protocol {name}] {digest[:16]} recorded={str(recorded)[:16]} match={recorded == digest}", flush=True)

    all_match = all(v.get("match", v.get("identity_asserted_all_replicates", False))
                    for v in results.values())
    report = {"verification": "V11 round-2 independent recomputation", "all_match": bool(all_match),
              "results": results}
    (OUT / "round2_independent_recomputation.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps({"all_match": all_match}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
