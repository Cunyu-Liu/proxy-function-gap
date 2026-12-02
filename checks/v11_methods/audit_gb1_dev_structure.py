#!/usr/bin/env python3
"""READ-ONLY dev-only design audit for the GB1 repeated-split calibration task.

No test label/score is read. No frozen artifact is modified.
Outputs: audit/gb1_dev_structure.json (design-audit evidence, pre-protocol).
"""
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else TEAMS / "paper1_gb1_repeated_split_v1/audit"
OUT.mkdir(parents=True, exist_ok=True)

V1_SEEDS = list(range(20261129, 20261329))
PAT = re.compile(r"^([A-Z])([0-9]+)([A-Z])$")


def positions(mutant):
    return tuple(int(PAT.fullmatch(t).group(2)) for t in str(mutant).split(":"))


def tail_recall(labels, scores):
    n = len(labels)
    k = max(3, int(np.ceil(0.1 * n)))
    p = set(np.argsort(-scores, kind="stable")[:k].tolist())
    t = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(p & t) / k, k, p, t


def bon16_regret(labels, scores, ids, seeds):
    n = len(labels)
    ov = labels[sorted(range(n), key=lambda i: (-labels[i], ids[i], i))[0]]
    regs = []
    for s in seeds:
        order = np.random.default_rng(s).permutation(n)
        idx = int(order[0]) if scores is None else sorted(order[:16].tolist(), key=lambda i: (-scores[i], ids[i], int(i)))[0]
        regs.append(ov - labels[idx])
    return float(np.mean(regs)), np.asarray(regs)


def dual(labels, sp, sf, ids, seeds):
    rp, k, ptop, ttop = tail_recall(labels, sp)
    rf, _, ftop, _ = tail_recall(labels, sf)
    gp, _ = bon16_regret(labels, sp, ids, seeds)
    gf, _ = bon16_regret(labels, sf, ids, seeds)
    return {"recall_p": rp, "recall_f": rf, "regret_p": gp, "regret_f": gf,
            "k": k, "trusts": bool(rp > rf and gp < gf),
            "_ptop": ptop, "_ttop": ttop, "_ftop": ftop}


def main():
    z = np.load(TEAMS / "paper1_rgs_v3/results/frames/scenario_gb1.npz", allow_pickle=True)
    fr = {k: z[k] for k in z.files}
    dids = fr["dev_id"].astype(str)
    dl = fr["dev_label"].astype(float)
    dp = fr["dev_primary"].astype(float)
    df = fr["dev_fallback"].astype(float)
    n = len(dl)

    cache = np.load(TEAMS / "paper1_rgs_multisurface_v2/results/cache/scenario_gb1.npz", allow_pickle=True)
    cm = cache["split"].astype(str) == "dev"
    assert np.array_equal(cache["id"].astype(str)[cm], dids), "cache dev id order mismatch"
    cl_cache = cache["cluster"].astype(str)[cm]
    ez = np.load(TEAMS / "paper1_exchangeability_note_v1/scenario_gb1_clusters.npz", allow_pickle=True)
    cl = ez["dev_cluster"].astype(str)
    assert len(cl) == n and np.array_equal(cl, cl_cache), "cluster npz alignment mismatch"

    # full-dev anchor vs frozen v3.1 gate audit
    full = dual(dl, dp, df, dids.tolist(), V1_SEEDS)
    ga = json.loads((TEAMS / "paper1_rgs_v3/v3_1/audit/gate_audit.json").read_text())["surfaces"]["scenario_gb1"]
    anchor = {"recall_p_diff": abs(full["recall_p"] - ga["frozen_recall_primary"]),
              "recall_f_diff": abs(full["recall_f"] - ga["frozen_recall_fallback"]),
              "regret_p_diff": abs(full["regret_p"] - ga["dev_regret_primary"]),
              "regret_f_diff": abs(full["regret_f"] - ga["dev_regret_fallback"])}
    assert max(anchor.values()) == 0.0, anchor
    assert full["trusts"] == ga["gate_v31_trusts"] == False

    clusters = sorted(set(cl.tolist()))
    pos_of_cluster = {}
    per_cluster = []
    for c in clusters:
        m = cl == c
        ids_c = dids[m]
        pos = sorted(set(p for mid in ids_c for p in positions(mid)))
        pos_of_cluster[c] = pos
        lab, sp, sf = dl[m], dp[m], df[m]
        rp, k, ptop, ttop = tail_recall(lab, sp)
        rf, _, ftop, _ = tail_recall(lab, sf)
        gp, _ = bon16_regret(lab, sp, ids_c.tolist(), V1_SEEDS)
        gf, _ = bon16_regret(lab, sf, ids_c.tolist(), V1_SEEDS)
        # contribution to full-dev top-k sets
        idx = np.flatnonzero(m)
        per_cluster.append({
            "cluster": c, "n": int(m.sum()), "positions": pos,
            "n_single": int(sum(len(positions(i)) == 1 for i in ids_c)),
            "label_mean": float(lab.mean()),
            "within_cluster_recall_p": rp, "within_cluster_recall_f": rf, "k_within": k,
            "within_cluster_bon16_regret_p": gp, "within_cluster_bon16_regret_f": gf,
            "full_dev_score_topk_hits_p": int(len(set(idx.tolist()) & full["_ptop"])),
            "full_dev_score_topk_hits_f": int(len(set(idx.tolist()) & full["_ftop"])),
            "full_dev_true_topk_members": int(len(set(idx.tolist()) & full["_ttop"])),
        })

    # position-level aggregation (5 positions)
    allpos = sorted(set(p for ps in pos_of_cluster.values() for p in ps))
    per_position = []
    for p in allpos:
        m = np.asarray([p in pos_of_cluster[c] for c in cl])
        lab, sp, sf = dl[m], dp[m], df[m]
        rp, k, _, _ = tail_recall(lab, sp)
        rf, _, _, _ = tail_recall(lab, sf)
        gp, _ = bon16_regret(lab, sp, dids[m].tolist(), V1_SEEDS)
        gf, _ = bon16_regret(lab, sf, dids[m].tolist(), V1_SEEDS)
        per_position.append({"position": p, "n": int(m.sum()),
                             "recall_p": rp, "recall_f": rf,
                             "bon16_regret_p": gp, "bon16_regret_f": gf,
                             "trusts_within": bool(rp > rf and gp < gf)})

    # leave-one-cluster-out full-dev dual condition (diagnostic)
    loo = []
    for c in clusters:
        m = cl != c
        d = dual(dl[m], dp[m], df[m], dids[m].tolist(), V1_SEEDS)
        loo.append({"removed_cluster": c, "n_removed": int((~m).sum()),
                    "recall_p": d["recall_p"], "recall_f": d["recall_f"],
                    "regret_p": d["regret_p"], "regret_f": d["regret_f"], "trusts": d["trusts"]})

    # 17-surface degeneracy branch census (frozen audits, read-only)
    census = {}
    all_gates = json.loads((TEAMS / "paper1_rgs_v3/v3_1/audit/gate_audit.json").read_text())["surfaces"]
    for name, g in all_gates.items():
        census[name] = {"deg_p": g["degeneracy_primary"]["degenerate"],
                        "deg_f": g["degeneracy_fallback"]["degenerate"],
                        "v31_trusts": g["gate_v31_trusts"], "rule": g["rule_applied"]}
    etis_gate = json.loads((TEAMS / "paper1_etis_quasiprospective_v1/results/gate_audit.json").read_text())
    census["etis_tie"] = {"deg_p": etis_gate["degeneracy"]["cnn"]["degenerate"],
                          "deg_f": etis_gate["degeneracy"]["ridge"]["degenerate"],
                          "v31_trusts": etis_gate["gate_trusts_primary"], "rule": etis_gate["rule"]}

    payload = {
        "stage": "dev_only_design_audit_read_only",
        "surface": "scenario_gb1",
        "n_dev": n, "n_clusters": len(clusters), "n_positions": len(allpos),
        "positions": allpos,
        "cluster_to_positions": pos_of_cluster,
        "full_dev_dual": {k: v for k, v in full.items() if not k.startswith("_")},
        "frozen_anchor_diffs": anchor,
        "per_cluster": per_cluster,
        "per_position": per_position,
        "leave_one_cluster_out": loo,
        "loo_flip_count": int(sum(r["trusts"] for r in loo)),
        "degeneracy_census_17": census,
        "no_test_read": True,
    }
    (OUT / "gb1_dev_structure.json").write_text(json.dumps(payload, indent=1) + "\n")
    print(json.dumps({k: payload[k] for k in ("n_dev", "n_clusters", "n_positions", "positions",
                                              "full_dev_dual", "frozen_anchor_diffs", "loo_flip_count")}, indent=1))
    print("per_position:")
    for r in per_position:
        print(" ", r)
    print("census both-non-degenerate:", [k for k, v in census.items() if not v["deg_p"] and not v["deg_f"]])


if __name__ == "__main__":
    main()