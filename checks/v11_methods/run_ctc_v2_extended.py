#!/usr/bin/env python3
"""CTC-Gate v2 extended-surface certificates (frozen protocol, read-only scores).

Extends CTC-Gate v2 (per-arm alpha/2=0.05 + q>m -> t=+inf cap fix) to 11 frozen
surfaces: five paper1_rgs_multisurface_v2 surfaces + GBA1/RAD51D ESM + GCK
missense calibers A/B + RBM20 splice/loc. ALL scores are read-only frozen
artifacts (hash-asserted); NO new model computation, NO new test evaluation.
Equivalence anchors (frozen CTC v1 t values for the v2 family; frozen dev
recall/regret and test arm mean regrets for every surface) must pass BEFORE the
summary is written. Per-arm degeneracy, tie-break sensitivity, and a Monte-Carlo
test of CTC's structural immunity to degenerate constant-score arms are
preregistered diagnostics.

Protocol: checks/v11_methods/ctc_v2_extended_frozen_protocol.json (SHA-256 frozen).
"""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_ctc_v2_extended"
REPO = Path("/home/proxy-function-gap")
PROTOCOL_PATH = Path(__file__).resolve().parent / "ctc_v2_extended_frozen_protocol.json"
PROTOCOL_SHA256 = "ade283c72ceb5d55ef1c48510c5c620a99210b64839994c31fd17d84977b2655"
ALPHA_TOTAL = 0.1
ALPHA_PER_ARM = 0.05
SEEDS_V2MS = list(range(20261129, 20261329))
SEEDS_ESM = list(range(20261130, 20261330))
MC_SEED = 20261141
MC_B = 2000
TIE_HASH_SALT = "20261142ctctie:"
JITTER_SALT = "20261143ctcjitter:"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=1, ensure_ascii=False) + "\n")


# ---------------------------------------------------------------------------
# Family conventions (verbatim from the frozen upstream runners)
# ---------------------------------------------------------------------------

def is_v2ms(family):
    return family == "v2_multisurface"


def seeds_for(family):
    return SEEDS_V2MS if is_v2ms(family) else SEEDS_ESM


def score_order(scores, ids, family):
    """Indices sorted best-first under the family's frozen score tie convention."""
    n = len(scores)
    if is_v2ms(family):
        return np.argsort(-scores, kind="stable")
    return np.lexsort((np.arange(n), np.asarray(ids), -scores))


def label_order(labels, ids, family):
    n = len(labels)
    if is_v2ms(family):
        return np.argsort(-labels, kind="stable")
    return np.lexsort((np.arange(n), np.asarray(ids), -labels))


def ranks_from_scores(scores, ids, family):
    n = len(scores)
    ranks = np.empty(n, dtype=np.int64)
    ranks[score_order(scores, ids, family)] = np.arange(1, n + 1)
    return ranks


def elite_indices(labels, ids, family, k):
    return label_order(labels, ids, family)[:k]


def k_rule(n):
    return max(3, int(np.ceil(0.1 * n)))


def ctc_quantile(labels, scores, ids, family, alpha):
    """Returns (t_or_None, k, m, q). None encodes t=+inf. v2: no cap truncation."""
    n = len(labels)
    k = k_rule(n)
    elite = elite_indices(labels, ids, family, k)
    ranks = ranks_from_scores(scores, ids, family)
    er = np.sort(ranks[elite])
    m = len(er)
    q = int(np.ceil((m + 1) * (1 - alpha)))
    if alpha == ALPHA_PER_ARM and q > m:
        return None, k, m, q
    q = min(q, m)  # v1 anchor formula only (alpha=0.1)
    return int(er[q - 1]), k, m, q


def gate_trusts(t_primary, t_fallback):
    if t_primary is None:
        return False
    if t_fallback is None:
        return True
    return bool(t_primary <= t_fallback)


def tail_recall(labels, scores, ids, family):
    n = len(labels)
    k = k_rule(n)
    pt = set(score_order(scores, ids, family)[:k].tolist())
    tt = set(label_order(labels, ids, family)[:k].tolist())
    return len(pt & tt) / k


def oracle_value(labels, ids, family):
    return float(labels[label_order(labels, ids, family)[0]])


def bon_regrets(labels, scores, ids, perms, family):
    ov = oracle_value(labels, ids, family)
    out = np.empty(len(perms))
    for k, order in enumerate(perms):
        if scores is None:
            idx = int(order[0])
        else:
            idx = sorted(order[:16], key=lambda i: (-scores[i], ids[i], int(i)))[0]
        out[k] = ov - labels[idx]
    return out


def perms_for(n, family):
    return [np.random.default_rng(s).permutation(n) for s in seeds_for(family)]


# ---------------------------------------------------------------------------
# Loaders (read-only frozen artifacts)
# ---------------------------------------------------------------------------

def load_surface(spec):
    fam = spec["family"]
    src = TEAMS / spec["score_source"]
    if fam == "v2_multisurface":
        z = np.load(src, allow_pickle=True)
        split = z["split"].astype(str)
        labels = z["label"].astype(float)
        ids = z["id"].astype(str).tolist()
        raw = {a: z[k].astype(float) for a, k in
               [("primary", "proxy"), ("fallback", "ridge")]}
        ev = raw  # frozen v2 multisurface estimator evaluates RAW scores
        r9 = {a: np.round(v, 9) for a, v in raw.items()}
        dm, tm = split == "dev", split == "test"
    elif fam == "esm_tie_robust":
        z = np.load(src, allow_pickle=False)
        ids_dev = z["dev_ids"].astype(str).tolist()
        ids_test = z["test_ids"].astype(str).tolist()
        raw = {"primary": {"dev": z["s_esm_dev"].astype(float), "test": z["s_esm"].astype(float)},
               "fallback": {"dev": z["s_onehot_dev"].astype(float), "test": z["s_onehot"].astype(float)}}
        ev = {a: {h: np.round(v, 9) for h, v in d.items()} for a, d in raw.items()}
        r9 = ev
        return {"family": fam,
                "dev": {"labels": z["dev_labels"].astype(float), "ids": ids_dev,
                        "raw": {a: d["dev"] for a, d in raw.items()},
                        "ev": {a: d["dev"] for a, d in ev.items()},
                        "r9": {a: d["dev"] for a, d in r9.items()}},
                "test": {"labels": z["test_labels"].astype(float), "ids": ids_test,
                         "raw": {a: d["test"] for a, d in raw.items()},
                         "ev": {a: d["test"] for a, d in ev.items()},
                         "r9": {a: d["test"] for a, d in r9.items()}}}
    else:  # gck_missense_stabilized
        cal = spec["caliber"]
        base = TEAMS / "paper1_gse304851_missense_v1/results"
        dd = pd.read_csv(base / f"dev_frame_{cal}.tsv.gz", sep="\t", float_precision="round_trip")
        tt = pd.read_csv(base / f"test_frame_{cal}.tsv.gz", sep="\t", float_precision="round_trip")
        arms = {"primary": "s_esm", "fallback": "s_onehot", "kmer": "s_kmer"}
        out = {}
        for half, fr in [("dev", dd), ("test", tt)]:
            out[half] = {"labels": fr["label"].to_numpy(dtype=float),
                         "ids": fr["id"].astype(str).tolist(),
                         "raw": {a: fr[c + "_raw"].to_numpy(dtype=float) for a, c in arms.items()},
                         "ev": {a: fr[c + "_r9"].to_numpy(dtype=float) for a, c in arms.items()},
                         "r9": {a: fr[c + "_r9"].to_numpy(dtype=float) for a, c in arms.items()}}
        return {"family": fam, **out}
    return {"family": fam,
            "dev": {"labels": labels[dm], "ids": [ids[i] for i in np.flatnonzero(dm)],
                    "raw": {a: v[dm] for a, v in raw.items()},
                    "ev": {a: v[dm] for a, v in ev.items()},
                    "r9": {a: v[dm] for a, v in r9.items()}},
            "test": {"labels": labels[tm], "ids": [ids[i] for i in np.flatnonzero(tm)],
                     "raw": {a: v[tm] for a, v in raw.items()},
                     "ev": {a: v[tm] for a, v in ev.items()},
                     "r9": {a: v[tm] for a, v in r9.items()}}}


# ---------------------------------------------------------------------------
# Diagnostics
# ---------------------------------------------------------------------------

def degeneracy(half, arm, family, half_name):
    raw, ev, r9 = half["raw"][arm], half["ev"][arm], half["r9"][arm]
    n = len(ev)
    u, c = np.unique(ev, return_counts=True)
    u9, c9 = np.unique(r9, return_counts=True)
    n9 = int(u9.size)
    frac9 = float(c9.max() / n)
    if n9 <= 1:
        cls = "degenerate"
    elif n9 <= 10 and frac9 >= 0.5:
        cls = "layered"
    else:
        cls = "non_degenerate"
    out = {"n_unique_raw_INFO": int(np.unique(raw).size),
           "n_unique_round9": n9,
           "largest_tie_group_fraction_frozen_convention": float(c.max() / n),
           "largest_tie_group_fraction_round9": frac9,
           "score_span": float(ev.max() - ev.min()),
           "class": cls}
    if cls == "layered" and half_name == "dev":
        layers = []
        for v in u9:
            m = r9 == v
            layers.append({"round9_value": float(v), "n": int(m.sum()),
                           "mean_label": float(half["labels"][m].mean())})
        out["layers_dev_descriptive"] = layers
    return out


def hash_keys(ids, salt):
    return np.asarray([hashlib.sha256((salt + i).encode()).hexdigest() for i in ids])


def jitter_values(ids, scale):
    hh = hash_keys(ids, JITTER_SALT)
    u = np.asarray([int(h[:16], 16) / 2**64 for h in hh])
    return u * scale


def variant_ranks(scores, ids, family, variant):
    n = len(scores)
    row = np.arange(n)
    if variant == "frozen":
        return ranks_from_scores(scores, ids, family)
    if variant == "row_reverse":
        order = np.lexsort((-row, -scores))
    elif variant == "idhash":
        order = np.lexsort((row, hash_keys(ids, TIE_HASH_SALT), -scores))
    elif variant in ("jitter_1e-12", "jitter_1e-10"):
        scale = 1e-12 if variant == "jitter_1e-12" else 1e-10
        return ranks_from_scores(scores + jitter_values(ids, scale), ids, family)
    else:
        raise ValueError(variant)
    ranks = np.empty(n, dtype=np.int64)
    ranks[order] = np.arange(1, n + 1)
    return ranks


def t_from_ranks(ranks, elite, alpha):
    er = np.sort(ranks[elite])
    m = len(er)
    q = int(np.ceil((m + 1) * (1 - alpha)))
    if q > m:
        return None, q
    return int(er[q - 1]), q


def sensitivity(dev, family, elite, k):
    out = {}
    for variant in ["frozen", "row_reverse", "idhash", "jitter_1e-12", "jitter_1e-10"]:
        ts = {}
        for arm in ["primary", "fallback"]:
            ranks = variant_ranks(dev["ev"][arm], dev["ids"], family, variant)
            t, q = t_from_ranks(ranks, elite, ALPHA_PER_ARM)
            ts[arm] = t
        out[variant] = {"t_primary": ts["primary"], "t_fallback": ts["fallback"],
                        "trusts": gate_trusts(ts["primary"], ts["fallback"])}
    return out


def mc_immunity(dev, family, elite, k, t_primary_frozen, recall_primary_frozen, q, t_fallback_actual):
    n = len(dev["labels"])
    rng = np.random.default_rng(MC_SEED)
    elite_set = set(elite.tolist())
    t_perms = np.empty(MC_B)
    rec_perms = np.empty(MC_B)
    ranks = np.empty(n, dtype=np.int64)
    for b in range(MC_B):
        perm = rng.permutation(n)
        ranks[perm] = np.arange(1, n + 1)
        er = np.sort(ranks[elite])
        t_perms[b] = er[q - 1] if q <= len(er) else np.inf
        rec_perms[b] = len(set(perm[:k].tolist()) & elite_set) / k
    finite = np.isfinite(t_perms)
    tp = float(t_primary_frozen) if t_primary_frozen is not None else np.inf
    out = {
        "B": MC_B, "seed": MC_SEED, "n_dev": n, "k": k, "q": q,
        "t_perm_over_n_dev_mean": float((t_perms[finite] / n).mean()),
        "t_perm_over_n_dev_p5": float(np.percentile(t_perms[finite] / n, 5)),
        "t_perm_over_n_dev_p95": float(np.percentile(t_perms[finite] / n, 95)),
        "P_t_perm_le_t_primary_frozen": float((t_perms <= tp).mean()),
        "P_recall_perm_ge_recall_primary_frozen": float((rec_perms >= recall_primary_frozen).mean()),
        "P_recall_perm_gt_recall_primary_frozen": float((rec_perms > recall_primary_frozen).mean()),
        "recall_perm_mean": float(rec_perms.mean()),
        "actual_t_fallback_percentile_in_MC": None,
    }
    if t_fallback_actual is not None:
        out["actual_t_fallback_percentile_in_MC"] = float((t_perms <= t_fallback_actual).mean())
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    digest = sha256(PROTOCOL_PATH)
    if digest != PROTOCOL_SHA256:
        raise RuntimeError(f"protocol hash mismatch: {digest}")
    protocol = json.loads(PROTOCOL_PATH.read_text())
    if os.environ.get("CUBLAS_WORKSPACE_CONFIG") != ":4096:8":
        raise RuntimeError("CUBLAS_WORKSPACE_CONFIG=:4096:8 required")
    for rel, expected in protocol["frozen_inputs_sha256"].items():
        p = REPO / rel if rel.startswith("checks/") else TEAMS / rel
        actual = sha256(p)
        if actual != expected:
            raise RuntimeError(f"frozen input hash mismatch: {rel} {actual}")
    ROOT.mkdir(parents=True, exist_ok=True)
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results/artifacts").mkdir(exist_ok=True)
    (ROOT / "protocol").mkdir(exist_ok=True)
    (ROOT / "protocol/ctc_v2_extended_frozen_protocol.json").write_bytes(PROTOCOL_PATH.read_bytes())
    (ROOT / "protocol/protocol_sha256.txt").write_text(digest + "\n")

    specs = {s["surface"]: s for s in protocol["surfaces"]}
    assert list(specs) == protocol["surfaces_order"]
    tol_dev = protocol["equivalence_gates"]["dev_anchor_tolerance"]
    tol_test = protocol["equivalence_gates"]["test_anchor_tolerance"]

    rows, failures = [], []
    max_anchor_dev = 0.0
    for name in protocol["surfaces_order"]:
        spec = specs[name]
        fam = spec["family"]
        data = load_surface(spec)
        dev, test = data["dev"], data["test"]
        nd, nt = len(dev["labels"]), len(test["labels"])
        if nd != spec["n_dev_expected"] or nt != spec["n_test_expected"]:
            failures.append(f"{name}: n mismatch dev {nd}/{spec['n_dev_expected']} test {nt}/{spec['n_test_expected']}")
        arms = ["primary", "fallback"] + spec["reference_arms"]
        k = k_rule(nd)
        elite = elite_indices(dev["labels"], dev["ids"], fam, k)

        # --- equivalence anchors: dev recall/regret + test mean regrets ---
        anchor = spec["anchors"]
        a_dev = anchor["dev"]
        rec = {a: tail_recall(dev["labels"], dev["ev"][a], dev["ids"], fam) for a in arms}
        dperms = perms_for(nd, fam)
        dreg = {a: float(bon_regrets(dev["labels"], dev["ev"][a], dev["ids"], dperms, fam).mean()) for a in arms}
        tperms = perms_for(nt, fam)
        treg = {a: float(bon_regrets(test["labels"], test["ev"][a], test["ids"], tperms, fam).mean()) for a in arms}
        treg["random"] = float(bon_regrets(test["labels"], None, test["ids"], tperms, fam).mean())
        devs = [abs(rec["primary"] - a_dev["proxy_recall"]), abs(rec["fallback"] - a_dev["ridge_recall"]),
                abs(dreg["primary"] - a_dev["proxy_dev_regret"]), abs(dreg["fallback"] - a_dev["ridge_dev_regret"])]
        if "kmer" in arms:
            devs += [abs(rec["kmer"] - a_dev["kmer_recall"]), abs(dreg["kmer"] - a_dev["kmer_dev_regret"])]
        tmap = {"primary": "blind_proxy", "fallback": "ridge"}
        for a, key in tmap.items():
            devs.append(abs(treg[a] - anchor["test_mean_regret"][key]))
        devs.append(abs(treg["random"] - anchor["test_mean_regret"]["random"]))
        if "kmer" in arms:
            devs.append(abs(treg["kmer"] - anchor["test_mean_regret"]["kmer"]))
        dev_max = max(devs)
        max_anchor_dev = max(max_anchor_dev, dev_max)
        if dev_max > max(tol_dev, tol_test):
            failures.append(f"{name}: anchor deviation {dev_max} > tolerance")

        # --- CTC v1 anchor (v2 family) + v2 certificates ---
        t_p_v1 = t_f_v1 = None
        v1_match = None
        if anchor["ctc_v1"] is not None:
            t_p_v1, _, _, _ = ctc_quantile(dev["labels"], dev["ev"]["primary"], dev["ids"], fam, ALPHA_TOTAL)
            t_f_v1, _, _, _ = ctc_quantile(dev["labels"], dev["ev"]["fallback"], dev["ids"], fam, ALPHA_TOTAL)
            v1 = anchor["ctc_v1"]
            v1_match = bool(t_p_v1 == v1["t_primary"] and t_f_v1 == v1["t_fallback"] and k == v1["k_dev"]
                            and gate_trusts(t_p_v1, t_f_v1) == v1["trusts"])
            if not v1_match:
                failures.append(f"{name}: CTC v1 anchor mismatch recomputed=({t_p_v1},{t_f_v1}) frozen=({v1['t_primary']},{v1['t_fallback']})")
        t_p, k_req, m, q = ctc_quantile(dev["labels"], dev["ev"]["primary"], dev["ids"], fam, ALPHA_PER_ARM)
        t_f, _, m_f, q_f = ctc_quantile(dev["labels"], dev["ev"]["fallback"], dev["ids"], fam, ALPHA_PER_ARM)
        if m != m_f or q != q_f:
            failures.append(f"{name}: m/q differ between arms")
        trusts = gate_trusts(t_p, t_f)
        t_kmer = None
        if "kmer" in arms:
            t_kmer, _, _, _ = ctc_quantile(dev["labels"], dev["ev"]["kmer"], dev["ids"], fam, ALPHA_PER_ARM)

        # --- degeneracy ---
        deg = {a: {h: degeneracy(data[h], a, fam, h) for h in ("dev", "test")} for a in arms}

        # --- decision semantics ---
        frozen_regret = {"primary": anchor["test_mean_regret"]["blind_proxy"],
                         "fallback": anchor["test_mean_regret"]["ridge"]}
        mech_better = "primary" if frozen_regret["primary"] <= frozen_regret["fallback"] else "fallback"
        selected = "primary" if trusts else "fallback"
        other = "fallback" if trusts else "primary"
        sel_deg = deg[selected]["test"]["class"] == "degenerate"
        oth_deg = deg[other]["test"]["class"] == "degenerate"
        if not sel_deg and oth_deg:
            quality = "structurally_sound"
        elif sel_deg and not oth_deg:
            quality = "structurally_unsound"
        elif sel_deg and oth_deg:
            quality = "uninformative"
        else:
            quality = "mechanical"
        artifact_contaminated = bool(sel_deg or oth_deg)

        # --- sensitivity + MC ---
        sens = sensitivity(dev, fam, elite, k)
        flips = [v for v, r in sens.items() if r["trusts"] != trusts]
        mc = None
        if deg["fallback"]["dev"]["class"] == "degenerate":
            mc = mc_immunity(dev, fam, elite, k, t_p, rec["primary"], q, t_f)
        if deg["primary"]["dev"]["class"] == "degenerate":
            mc_p = mc_immunity(dev, fam, elite, k, t_f, rec["fallback"], q, t_p)
        else:
            mc_p = None

        sel_t = t_p if trusts else t_f
        row = {
            "surface": name, "family": fam, "role": spec["role"],
            "primary_arm": spec["primary_arm"], "fallback_arm": spec["fallback_arm"],
            "n_dev": nd, "n_test": nt, "k_dev": k, "m": m, "q_v2": q,
            "t_primary": t_p, "t_fallback": t_f, "t_kmer_reference": t_kmer,
            "primary_finite": t_p is not None, "fallback_finite": t_f is not None,
            "cap_fired_primary": t_p is None, "cap_fired_fallback": t_f is None,
            "ctc_v2_trusts": trusts, "selected_arm": selected,
            "selected_t_over_n_test": (sel_t / nt) if sel_t is not None else None,
            "gate_margin_t_f_minus_t_p": (t_f - t_p) if (t_p is not None and t_f is not None) else None,
            "t_primary_v1_recomputed": t_p_v1, "t_fallback_v1_recomputed": t_f_v1,
            "ctc_v1_anchor_match": v1_match,
            "decision_v1_frozen": (anchor["ctc_v1"]["trusts"] if anchor["ctc_v1"] is not None else None),
            "decision_changed_vs_v1": (bool(trusts != anchor["ctc_v1"]["trusts"]) if anchor["ctc_v1"] is not None else None),
            "dev_recall": rec, "dev_bon16_regret": dreg,
            "test_mean_regret_recomputed": treg,
            "test_mean_regret_frozen": anchor["test_mean_regret"],
            "max_anchor_deviation": dev_max,
            "degeneracy": deg,
            "mechanical_better_arm": mech_better,
            "selected_better_arm_mechanical": bool(selected == mech_better),
            "artifact_contaminated": artifact_contaminated,
            "decision_quality_class": quality,
            "tie_break_sensitivity": sens,
            "decision_flips_under_tie_variants": flips,
            "mc_fallback_immunity": mc,
            "mc_primary_immunity": mc_p,
            "certificate_semantics": protocol["certificate_semantics"]["selected_arm"],
        }
        rows.append(row)
        # dev artifacts for round-3 local verification (small)
        np.savez(ROOT / "results/artifacts" / f"dev_{name}.npz",
                 labels=dev["labels"], ids=np.asarray(dev["ids"], dtype=object),
                 **{f"ev_{a}": dev["ev"][a] for a in arms},
                 **{f"raw_{a}": dev["raw"][a] for a in arms})
        if fam != "v2_multisurface":
            np.savez(ROOT / "results/artifacts" / f"test_{name}.npz",
                     labels=test["labels"], ids=np.asarray(test["ids"], dtype=object),
                     **{f"ev_{a}": test["ev"][a] for a in arms},
                     **{f"raw_{a}": test["raw"][a] for a in arms})
        dump_json(row, ROOT / "results" / f"{name}.json")
        print(json.dumps({name: {"t_p": t_p, "t_f": t_f, "trusts": trusts,
                                 "mech_better": mech_better, "quality": quality,
                                 "anchor_dev": dev_max, "v1_match": v1_match,
                                 "fb_dev_class": deg["fallback"]["dev"]["class"]}}, indent=1), flush=True)

    if failures:
        dump_json({"failures": failures, "rows": rows}, ROOT / "results/equivalence_failures.json")
        raise RuntimeError("equivalence gates failed; summary NOT written: " + "; ".join(failures))

    pred = protocol["preregistered_predictions"]
    by = {r["surface"]: r for r in rows}
    p1 = bool(by["gba1_esm"]["ctc_v2_trusts"] and by["rad51d_esm"]["ctc_v2_trusts"])
    p5_pairs = []
    for s in ["gba1_esm", "rad51d_esm", "gck_missense_A", "gck_missense_B", "rbm20_splice", "rbm20_loc"]:
        mc = by[s]["mc_fallback_immunity"]
        p5_pairs.append((s, mc["P_t_perm_le_t_primary_frozen"] if mc else None))
    p5 = all(v is not None and v <= 0.01 for _, v in p5_pairs)
    p2 = bool(by["gck_missense_A"]["ctc_v2_trusts"] and by["gck_missense_B"]["ctc_v2_trusts"])
    p3 = bool(by["rbm20_splice"]["ctc_v2_trusts"] and by["rbm20_loc"]["ctc_v2_trusts"])
    summary = {
        "analysis_id": "paper1_ctc_v2_extended",
        "protocol_sha256": digest, "script_sha256": sha256(Path(__file__)),
        "alpha_total": ALPHA_TOTAL, "alpha_per_arm": ALPHA_PER_ARM,
        "null_encodes": "t=null means t=+inf (cap regime, arm untrusted)",
        "n_surfaces": len(rows),
        "rows": rows,
        "ctc_v2_trusts_count": sum(r["ctc_v2_trusts"] for r in rows),
        "selected_better_arm_mechanical_count": sum(r["selected_better_arm_mechanical"] for r in rows),
        "structurally_sound_count": sum(r["decision_quality_class"] == "structurally_sound" for r in rows),
        "structurally_unsound_count": sum(r["decision_quality_class"] == "structurally_unsound" for r in rows),
        "artifact_contaminated_surfaces": [r["surface"] for r in rows if r["artifact_contaminated"]],
        "decision_changes_vs_v1": [r["surface"] for r in rows if r["decision_changed_vs_v1"]],
        "cap_fired_surfaces": [r["surface"] for r in rows if r["cap_fired_primary"] or r["cap_fired_fallback"]],
        "equivalence": {"all_pass": True, "max_anchor_deviation": max_anchor_dev},
        "predictions": {
            "P1_trust_esm_gba1_rad51d": {"predicted": True, "observed": p1, "confirmed": p1},
            "P2_trust_esm_gck_missense": {"predicted": True, "observed": p2, "confirmed": p2},
            "P3_trust_esm_rbm20": {"predicted": True, "observed": p3, "confirmed": p3,
                                   "note": "no benefit claimed; upstream ESM single-arm nulls"},
            "P4_v2ms_no_direction": {"cap_fired": [r["surface"] for r in rows if r["cap_fired_primary"] or r["cap_fired_fallback"]],
                                     "decision_changes": [r["surface"] for r in rows if r["decision_changed_vs_v1"]]},
            "P5_mc_immunity": {"predicted": "P(t_perm<=t_p)<=0.01 all degenerate fallbacks",
                               "observed": dict(p5_pairs), "confirmed": p5},
        },
        "S2_structural_advantage_confirmed": bool(p1 and p5),
        "certificate_semantics": protocol["certificate_semantics"],
        "disclosures": protocol["disclosures"],
    }
    dump_json(summary, ROOT / "results/summary.json")
    print(json.dumps({"trusts": summary["ctc_v2_trusts_count"],
                      "mech_correct": summary["selected_better_arm_mechanical_count"],
                      "structurally_sound": summary["structurally_sound_count"],
                      "S2_confirmed": summary["S2_structural_advantage_confirmed"],
                      "max_anchor_dev": max_anchor_dev, "n": len(rows)}, indent=1))


if __name__ == "__main__":
    sys.exit(main())
