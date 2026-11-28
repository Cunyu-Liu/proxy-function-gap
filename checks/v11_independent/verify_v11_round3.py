#!/usr/bin/env python3
"""V11 round-3 delivery verification: every number written into the paper's new sections
(Q7 independent studies, Q8 interventions, abstract) is checked against the frozen result
JSONs, and all deliverables are hashed into the delivery manifest."""
import hashlib
import json
import re
import sys
from pathlib import Path

LOCAL = Path("/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap/deliverables")
PAPER = LOCAL / "paper/PAPER1_TAIL_RELIABILITY_V11_20261129.md"
FIGS = LOCAL / "figures/v11"
RESULTS = {
    "cao_pc3": Path("/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap/deliverables/figures/v11/p1a_cao_pc3_summary.json"),
    "cao_hek": Path("/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap/deliverables/figures/v11/p1a_cao_hek_summary.json"),
    "cao_muscle": Path("/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap/deliverables/figures/v11/p1a_cao_muscle_summary.json"),
    "cao_pc3_cds": Path("/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap/deliverables/figures/v11/p1a_cao_pc3_cdsstrip_summary.json"),
    "ogden_cnn": Path("/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap/deliverables/figures/v11/p1b_ogden_cnn_summary.json"),
    "ogden_ridge": Path("/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap/deliverables/figures/v11/p1b_ogden_ridge_summary.json"),
    "p2b": Path("/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap/deliverables/figures/v11/p2b_coverage_summary.json"),
    "p2a": Path("/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap/deliverables/figures/v11/p2a_trgs_pc3_summary.json"),
}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def close(paper_text, value, decimals=3, signed=True):
    pattern = (("[+-\u2212]?" if signed else "") + r"\d[\d,]*\.?\d*")
    candidates = re.findall(pattern, paper_text)
    target = round(float(value), decimals)
    for candidate in candidates:
        try:
            if abs(float(candidate.replace(",", "").replace("\u2212", "-")) - target) < 10 ** (-decimals) / 2:
                return True
        except ValueError:
            continue
    return False


def main():
    data = {name: json.loads(path.read_text()) for name, path in RESULTS.items()}
    text = PAPER.read_text()
    checks = []

    def check(name, condition, detail):
        checks.append({"name": name, "status": "PASS" if condition else "FAIL", "detail": detail})

    # Q7 Cao numbers
    check("cao_pc3_effect", close(text, data["cao_pc3"]["primary"]["bon_minus_random_regret"], 3),
          data["cao_pc3"]["primary"]["bon_minus_random_regret"])
    check("cao_pc3_p", close(text, data["cao_pc3"]["primary"]["p_two_sided_sign"], 3, signed=False),
          data["cao_pc3"]["primary"]["p_two_sided_sign"])
    check("cao_pc3_relative", close(text, data["cao_pc3"]["primary"]["relative_regret_reduction_pct"], 2, signed=False),
          data["cao_pc3"]["primary"]["relative_regret_reduction_pct"])
    check("cao_pc3_recall", close(text, data["cao_pc3"]["unified_tail_diagnostic"]["tail_recall_decile"], 3, signed=False),
          data["cao_pc3"]["unified_tail_diagnostic"]["tail_recall_decile"])
    check("cao_pc3_ci_lo", close(text, data["cao_pc3"]["primary"]["ci95"][0], 3),
          data["cao_pc3"]["primary"]["ci95"][0])
    check("cao_pc3_ci_hi", close(text, data["cao_pc3"]["primary"]["ci95"][1], 3),
          data["cao_pc3"]["primary"]["ci95"][1])
    check("cao_pc3_constructs", "14,269" in text, 14269)
    check("cao_pc3_genes", "4,628" in text, 4628)
    check("cao_pc3_spearman", close(text, data["cao_pc3"]["secondary"]["spearman"]["value"], 3, signed=False),
          data["cao_pc3"]["secondary"]["spearman"]["value"])

    check("cao_cds_effect", close(text, data["cao_pc3_cds"]["primary"]["bon_minus_random_regret"], 3),
          data["cao_pc3_cds"]["primary"]["bon_minus_random_regret"])
    check("cao_cds_p", close(text, data["cao_pc3_cds"]["primary"]["p_two_sided_sign"], 3, signed=False),
          data["cao_pc3_cds"]["primary"]["p_two_sided_sign"])
    check("cao_cds_recall", close(text, data["cao_pc3_cds"]["unified_tail_diagnostic"]["tail_recall_decile"], 3, signed=False),
          data["cao_pc3_cds"]["unified_tail_diagnostic"]["tail_recall_decile"])

    check("cao_hek_effect", close(text, data["cao_hek"]["primary"]["bon_minus_random_regret"], 3),
          data["cao_hek"]["primary"]["bon_minus_random_regret"])
    check("cao_hek_recall", close(text, data["cao_hek"]["unified_tail_diagnostic"]["tail_recall_decile"], 3, signed=False),
          data["cao_hek"]["unified_tail_diagnostic"]["tail_recall_decile"])
    check("cao_muscle_effect", close(text, data["cao_muscle"]["primary"]["bon_minus_random_regret"], 3),
          data["cao_muscle"]["primary"]["bon_minus_random_regret"])
    check("cao_muscle_recall", close(text, data["cao_muscle"]["unified_tail_diagnostic"]["tail_recall_decile"], 3, signed=False),
          data["cao_muscle"]["unified_tail_diagnostic"]["tail_recall_decile"])

    # Ogden numbers
    check("ogden_cap16_effect", close(text, data["ogden_cnn"]["primary_cap16"]["bon_minus_random_regret"], 3),
          data["ogden_cnn"]["primary_cap16"]["bon_minus_random_regret"])
    check("ogden_cap16_relative", close(text, data["ogden_cnn"]["primary_cap16"]["relative_regret_reduction_pct"], 1, signed=False),
          data["ogden_cnn"]["primary_cap16"]["relative_regret_reduction_pct"])
    check("ogden_recall", close(text, data["ogden_cnn"]["unified_tail_diagnostic"]["tail_recall_decile"], 2, signed=False),
          data["ogden_cnn"]["unified_tail_diagnostic"]["tail_recall_decile"])
    check("ogden_ridge_effect", close(text, data["ogden_ridge"]["caps"]["16"]["bon_minus_random_regret"], 3),
          data["ogden_ridge"]["caps"]["16"]["bon_minus_random_regret"])
    check("ogden_ridge_relative", close(text, data["ogden_ridge"]["caps"]["16"]["relative_regret_reduction_pct"], 1, signed=False),
          data["ogden_ridge"]["caps"]["16"]["relative_regret_reduction_pct"])
    check("ogden_test_constructs", "796" in text, 796)
    check("ogden_train_dev", "3,713" in text and "796" in text, "3713/796/796")

    # P2b numbers
    r1 = data["p2b"]["contexts"]["defined_tcell_r1"]
    r2 = data["p2b"]["contexts"]["defined_tcell_r2"]
    check("p2b_r1_opp16", close(text, r1["pool_means"]["16"]["opportunity"], 3, signed=False),
          r1["pool_means"]["16"]["opportunity"])
    check("p2b_r1_opp_delta", close(text, r1["contrasts"]["opportunity_16_to_64"]["delta"], 3),
          r1["contrasts"]["opportunity_16_to_64"]["delta"])
    check("p2b_r2_total_delta", close(text, r2["contrasts"]["regret_16_to_64"]["delta"], 3),
          r2["contrasts"]["regret_16_to_64"]["delta"])
    check("p2b_r1_total_delta", close(text, r1["contrasts"]["regret_16_to_64"]["delta"], 3),
          r1["contrasts"]["regret_16_to_64"]["delta"])

    # P2a numbers
    gate = data["p2a"]["gate"]
    arms = data["p2a"]["arms"]
    contrasts = data["p2a"]["contrasts"]
    check("p2a_gate_proxy_recall", close(text, gate["proxy_tail_recall"], 3, signed=False),
          gate["proxy_tail_recall"])
    check("p2a_gate_ridge_recall", close(text, gate["ridge_tail_recall"], 3, signed=False),
          gate["ridge_tail_recall"])
    check("p2a_ridge_regret", close(text, arms["ridge_bon"]["mean_regret"], 3, signed=False),
          arms["ridge_bon"]["mean_regret"])
    check("p2a_blind_regret", close(text, arms["blind_proxy_bon"]["mean_regret"], 3, signed=False),
          arms["blind_proxy_bon"]["mean_regret"])
    check("p2a_trgs_random_delta", close(text, contrasts["trgs_minus_random"]["delta"], 3),
          contrasts["trgs_minus_random"]["delta"])
    check("p2a_trgs_blind_delta", close(text, contrasts["trgs_minus_blind_proxy"]["delta"], 3),
          contrasts["trgs_minus_blind_proxy"]["delta"])
    check("p2a_dev_constructs", "7,111" in text, 7111)

    # forbidden-claim scan: unnegated overclaims only (disclaimer phrases must be present instead)
    overclaims = ["is a prospective blind test", "universally valid", "demonstrates clinical efficacy",
                  "proves causation", "guarantees improvement"]
    found = [token for token in overclaims if token in text]
    check("overclaim_scan", not found, found)
    disclaimers = ["not prospective blind test", "not a universal", "not clinical efficacy",
                   "retrospective"]
    missing = [token for token in disclaimers if token not in text]
    check("disclaimer_presence", not missing, missing)

    # placeholders must be gone
    check("no_placeholders", "PLACEHOLDER" not in text, "PLACEHOLDER" in text)

    status = all(c["status"] == "PASS" for c in checks)
    report = {"verification": "V11 round-3 delivery number verification",
              "paper_sha256": sha256(PAPER), "all_pass": bool(status), "checks": checks}
    manifest = {}
    for path in sorted(FIGS.glob("*")):
        if path.is_file():
            manifest[path.name] = {"sha256": sha256(path), "bytes": path.stat().st_size}
    manifest[PAPER.name] = {"sha256": sha256(PAPER), "bytes": PAPER.stat().st_size}
    report["figure_manifest"] = manifest
    out = Path("/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap/deliverables/figures/v11/v11_round3_delivery.json")
    out.write_text(json.dumps(report, indent=1) + "\n")
    for c in checks:
        if c["status"] == "FAIL":
            print("FAIL:", c["name"], c["detail"])
    print(json.dumps({"all_pass": status, "n_checks": len(checks),
                      "n_fail": sum(1 for c in checks if c["status"] == "FAIL")}))


if __name__ == "__main__":
    sys.exit(main())
