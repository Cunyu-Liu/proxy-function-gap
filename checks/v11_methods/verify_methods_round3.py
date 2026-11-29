#!/usr/bin/env python3
"""Round-3 number verification for the RGS methods paper."""
import json
import re
from pathlib import Path

D = Path("/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap/deliverables")
MD = (D / "paper/PAPER1_RGS_METHODS_V1_20261130.md").read_text()
F = D / "figures/v12"
RGS = json.loads((F / "rgs_ablation_summary.json").read_text())
COV = json.loads((F / "p2b_coverage_summary.json").read_text())
GSE = json.loads((F / "gse349290_summary.json").read_text())
CAO = json.loads((F / "p1c_architecture_cao_summary.json").read_text())
ADAPT = json.loads((F / "p1c_cao_adaptation_summary.json").read_text())
STUDY = json.loads((F / "study_level_summary.json").read_text())


def has(value, dec):
    target = round(float(value), dec)
    for cand in re.findall(r"[+-−]?\d[\d,]*\.?\d*", MD):
        try:
            if abs(float(cand.replace(",", "").replace("−", "-")) - target) < 10 ** (-dec) / 2:
                return True
        except ValueError:
            pass
    return False


checks = []


def ck(name, cond):
    checks.append((name, bool(cond)))


for k, label in [("defined_tcell_r1", "22.76"), ("defined_tcell_r2", "6.82"),
                 ("defined_hepg2_r1", "20.53"), ("ogden", "47.43")]:
    v = RGS["surfaces"][k]["arms"]["rgs"]["relative_regret_reduction_pct"]
    ck(f"rgs_{k}_rel", has(v, 2))
    ck(f"rgs_{k}_p", has(RGS["surfaces"][k]["contrasts"]["rgs_minus_random"]["p"], 4 if k != "defined_tcell_r2" else 3))
ck("rgs_better_5of7", RGS["gate_selected_better_arm_count"] == 5 and "5 of 7" in MD)
ck("signal_disagree_0", RGS["gate_signal_disagreements"] == 0)
ck("calibration_control_3", "3/7" in MD or "3 of 7" in MD)
ck("cov_r1_opp", has(COV["contexts"]["defined_tcell_r1"]["contrasts"]["opportunity_16_to_64"]["delta"], 3))
ck("cov_r2_net", has(COV["contexts"]["defined_tcell_r2"]["contrasts"]["regret_16_to_64"]["delta"], 3))
ck("gse_proxy_recall", has(GSE["gate"]["proxy_tail_recall"], 3))
ck("gse_ridge_recall", has(GSE["gate"]["ridge_tail_recall"], 3))
ck("cao_edl_rel", has(CAO["arms"]["transformer_edl"]["relative_regret_reduction_pct"], 2))
ck("cao_edl_p", has(CAO["contrasts"]["transformer_edl_minus_random"]["p_two_sided_sign"], 3))
ck("study_rho", has(STUDY["rho_tail"], 3))
ck("study_p", has(STUDY["p_tail"], 5))
ck("no_placeholder", "PLACEHOLDER" not in MD)
ck("draft_marked", "DRAFT_NOT_SUBMITTED" in MD)
fails = [n for n, ok in checks if not ok]
print(json.dumps({"n_checks": len(checks), "n_fail": len(fails), "fails": fails}, indent=1))
(D / "figures/v12/methods_round3_checks.json").write_text(json.dumps({"checks": checks, "fails": fails}, indent=1) + "\n")
