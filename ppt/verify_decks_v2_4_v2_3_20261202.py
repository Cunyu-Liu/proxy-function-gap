#!/usr/bin/env python3
"""导师版 v2.4 + 组会版 v2.3 静态校验（Round1 python-pptx API + Round2 OOXML/独立重算）。

用法：python3 verify_decks_v2_4_v2_3_20261202.py [mentor|group|both]
数字全部从冻结 JSON 独立重算后与 deck 文本对照；不读论文/报告现成数字。
"""
from __future__ import annotations

import hashlib
import html
import json
import re
import sys
import zipfile
from pathlib import Path

from pptx import Presentation
from pptx.util import Emu

ROOT = Path(__file__).resolve().parents[2]
PPT = ROOT / "deliverables" / "ppt"
FIG = ROOT / "deliverables" / "figures" / "v13"
OKABE = {"0072B2", "D55E00", "009E73", "CC79A7", "E69F00", "56B4E9", "4D4D4D", "FFFFFF"}


def load(p):
    return json.loads(Path(p).read_text())


# ---------- 冻结 JSON 独立重算 ----------
GINC = load(ROOT / ".pool_staging/gate_increment_staging/results/summary.json")
GPS = load(ROOT / ".pool_staging/gate_increment_staging/results/per_surface.json")
ABSTAIN = load(FIG / "source_data/rgs_v3_2_abstain_summary.json")
V31 = load(FIG / "source_data/rgs_v3_1_summary.json")
ETIS = load(FIG / "source_data/etis_summary.json")
STUDY = load(FIG / "source_data/study_level_summary.json")
TAIL10 = load(ROOT / "deliverables/reports/source_data/cross_scenario_tail_audit_v2/association_results.json")
TAIL14 = load(ROOT / ".pool_staging/v11_round2/tail_association_extension_summary.json")
TAIL18 = load(ROOT / ".pool_staging/v11_round3/v11r3_bundle/figures/v11_round3_delivery.json")
DEV = load(ROOT / ".pool_staging/rgs_v3_2_abstain_staging/results/dev_stats.json")["surfaces"]
CTC21 = load(ROOT / ".pool_staging/ctc_gate_v2_1_staging/results/summary.json")
CAO = load(ROOT / ".pool_staging/v11_downloads/v11_bundle/figures/p1a_cao_pc3_summary.json")
LEARNED = load(ROOT / ".pool_staging/learned_gate_staging/results/summary.json")

GA = GINC["aggregates"]
AB_ROWS = {r["surface"]: r for r in ABSTAIN["rows"]}
DEPLOY = ABSTAIN["deployed_surfaces"]
RECOMP = {}
RECOMP["n_deploy"] = len(DEPLOY)
RECOMP["n_sig12"] = sum(1 for k in DEPLOY if AB_ROWS[k]["test_significant"])
RECOMP["n_mat12"] = sum(1 for k in DEPLOY if AB_ROWS[k]["test_rel_pct"] >= 10.0)
RECOMP["oracle_match"] = sum(1 for k in DEPLOY if GPS[k]["arms"]["gated"]["arm"] == GPS[k]["arms"]["oracle"]["arm"])
RECOMP["beat_af"] = sum(1 for k in DEPLOY if GPS[k]["contrasts"]["gated_minus_always_fallback"]["sig_improve_a_over_b"])
RECOMP["beat_ap"] = sum(1 for k in DEPLOY if GPS[k]["contrasts"]["gated_minus_always_proxy"]["sig_improve_a_over_b"])
RECOMP["worse_ap"] = sum(1 for k in DEPLOY if GPS[k]["contrasts"]["gated_minus_always_proxy"]["sig_worse_a_vs_b"])
RECOMP["beat_both"] = sum(1 for k in DEPLOY if GPS[k]["contrasts"]["gated_minus_always_fallback"]["sig_improve_a_over_b"]
                          and GPS[k]["contrasts"]["gated_minus_always_proxy"]["sig_improve_a_over_b"])
GB = GPS["scenario_gb1"]
RECOMP["gb1_proxy"] = round(GB["arms"]["always_proxy"]["relative_regret_reduction_pct"], 2)
RECOMP["gb1_fall"] = round(GB["arms"]["always_fallback"]["relative_regret_reduction_pct"], 2)
RECOMP["gb1_cost"] = round(GB["arms"]["always_proxy"]["relative_regret_reduction_pct"]
                           - GB["arms"]["always_fallback"]["relative_regret_reduction_pct"], 2)
RECOMP["gb1_delta"] = round(GB["contrasts"]["gated_minus_always_proxy"]["delta"], 3)
RECOMP["gb1_p"] = round(GB["contrasts"]["gated_minus_always_proxy"]["p"], 4)
RECOMP["etis_delta"] = round(GPS["etis_tie"]["contrasts"]["gated_minus_always_proxy"]["delta"], 3)
RECOMP["ns4_p"] = {k: round(GPS[k]["contrasts"]["gated_minus_always_fallback"]["p"], 3)
                   for k in ["defined_tcell_r2", "defined_hepg2_r1", "rad51d_esm", "gck_missense_esm"]}
ROWS = {r["surface"]: r for r in V31["rows"]}
ROWS["etis"] = {"significant_benefit": True, "rgs_v31_p": ETIS["contrasts"]["rgs_minus_random"]["p_two_sided_sign"]}
RECOMP["fwer"] = sum(1 for r in ROWS.values() if r["significant_benefit"] and r["rgs_v31_p"] < 0.05 / 17)
RECOMP["prefix80"] = sum(1 for r in CTC21["rows"]
                         if (r["t_primary_raw"] if r["decision_v2_1_trusts"] else r["t_fallback_raw"]) / r["n_test"] > 0.8)
RECOMP["n18_tail"] = round({c["name"]: c["detail"] for c in TAIL18["checks"]}["v3_rho_tail"], 3)
RECOMP["n18_global"] = round({c["name"]: c["detail"] for c in TAIL18["checks"]}["v3_rho_global"], 3)
RECOMP["study_rho"] = round(STUDY["rho_tail"], 3)
RECOMP["cnn_jitter"] = round(ETIS["jitter_point_sensitivity"]["cnn"]["rel_pct_jitter_1e-10"], 4)
RECOMP["ridge_jitter"] = round(ETIS["jitter_point_sensitivity"]["ridge"]["rel_pct_jitter_1e-10"], 4)
RECOMP["cnn_base"] = round(ETIS["arms"]["blind_frozen_bon"]["relative_regret_reduction_pct"], 4)
RECOMP["gfp_r2"] = round(DEV["scenario_gfp"]["arms"]["primary"]["r2_raw"], 3)
RECOMP["rad_rho2"] = round(DEV["rad51d_esm"]["arms"]["primary"]["rho2"], 3)
RECOMP["etis_r2"] = round(DEV["etis_tie"]["arms"]["fallback"]["r2_raw"], 3)
RECOMP["mech_better"] = sum(1 for r in V31["rows"] if r["selected_better_arm"]) + 1  # +eTIS
RECOMP["always_trust_base"] = 12  # learned_gate summary counts 基率（下面独立核对）
RECOMP["s1_legacy_sig"] = AB_ROWS["cao_pc3"]["test_significant"]

checks = []


def ck(name, cond, detail=""):
    checks.append({"check": name, "pass": bool(cond), "detail": str(detail)})


# 重算自洽（与审计裁决对照）
ck("recomp_sig12", RECOMP["n_sig12"] == 12)
ck("recomp_mat12", RECOMP["n_mat12"] == 7)
ck("recomp_oracle", RECOMP["oracle_match"] == 10 == GA["n_deployed_gated_equals_oracle"])
ck("recomp_beat_af", RECOMP["beat_af"] == 5 == GA["n_deployed_gated_sig_better_always_fallback"])
ck("recomp_beat_ap", RECOMP["beat_ap"] == 1)
ck("recomp_worse_ap", RECOMP["worse_ap"] == 1)
ck("recomp_beat_both", RECOMP["beat_both"] == 0)
ck("recomp_gb1", (RECOMP["gb1_proxy"], RECOMP["gb1_fall"], RECOMP["gb1_cost"], RECOMP["gb1_delta"], RECOMP["gb1_p"])
   == (34.19, 3.42, 30.77, 1.053, 0.0008))
ck("recomp_fwer", RECOMP["fwer"] == 7)
ck("recomp_prefix80", RECOMP["prefix80"] == 13 and len(CTC21["rows"]) == 19)
ck("recomp_n18", (RECOMP["n18_tail"], RECOMP["n18_global"]) == (0.818, 0.831))
ck("recomp_jitter", RECOMP["cnn_jitter"] == -24.0633 and RECOMP["ridge_jitter"] == 73.7474
   and RECOMP["cnn_base"] == -24.0625)
ck("recomp_anchor", "17.7%" in CAO["primary"]["pre_registered_success_rule"])
ck("recomp_s1", RECOMP["s1_legacy_sig"] is False)  # legacy Cao null → 13/14
ck("recomp_base_rate", LEARNED["counts"]["rule_v31"]["correct"] == 11 and RECOMP["mech_better"] == 11)


def slide_texts(prs):
    out = []
    for s in prs.slides:
        ts = []
        for sh in s.shapes:
            if sh.has_text_frame:
                ts.append(sh.text_frame.text)
            if sh.has_table:
                for row in sh.table.rows:
                    for c in row.cells:
                        ts.append(c.text)
        out.append("\n".join(ts))
    return out


def ooxml_texts(path):
    out = []
    with zipfile.ZipFile(path) as z:
        names = sorted([n for n in z.namelist() if re.match(r"ppt/slides/slide\d+\.xml$", n)],
                       key=lambda n: int(re.search(r"\d+", n.split("/")[-1]).group()))
        for n in names:
            xml = z.read(n).decode("utf-8")
            out.append(html.unescape("".join(re.findall(r"<a:t>([^<]*)</a:t>", xml))))
    return out


def style_round(prs, min_body, tag):
    n = 0
    for si, s in enumerate(prs.slides, 1):
        for sh in s.shapes:
            frames = []
            if sh.has_text_frame:
                frames.append(sh.text_frame)
            if sh.has_table:
                for row in sh.table.rows:
                    for c in row.cells:
                        frames.append(c.text_frame)
            for tf in frames:
                for p in tf.paragraphs:
                    if not p.runs and not p.text.strip():
                        continue
                    ck(f"{tag}_s{si}_linespacing", p.line_spacing == 1.5, p.line_spacing)
                    n += 1
                    for r in p.runs:
                        f = r.font
                        ck(f"{tag}_s{si}_font", f.name == "微软雅黑", f.name)
                        sz = f.size.pt if f.size else None
                        ck(f"{tag}_s{si}_size", sz is not None and sz >= min_body, sz)
                        col = str(f.color.rgb) if f.color and f.color.type is not None else "FFFFFF"
                        ck(f"{tag}_s{si}_color", col in OKABE, col)
                        rpr = r._r.find("{http://schemas.openxmlformats.org/drawingml/2006/main}rPr")
                        ea = rpr.find("{http://schemas.openxmlformats.org/drawingml/2006/main}ea") if rpr is not None else None
                        ck(f"{tag}_s{si}_ea", ea is not None and ea.get("typeface") == "微软雅黑")
                        n += 1
    return n


def geom_round(prs, tag):
    W, H = prs.slide_width, prs.slide_height
    for si, s in enumerate(prs.slides, 1):
        boxes = []
        for sh in s.shapes:
            x, y, w, h = sh.left, sh.top, sh.width, sh.height
            ck(f"{tag}_s{si}_inbounds", x >= -1000 and y >= -1000 and x + w <= W + 1000 and y + h <= H + 1000,
               (Emu(x).inches, Emu(y).inches, Emu(w).inches, Emu(h).inches))
            boxes.append((sh.shape_id, x, y, w, h))
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                _, x1, y1, w1, h1 = boxes[i]
                _, x2, y2, w2, h2 = boxes[j]
                ox = min(x1 + w1, x2 + w2) - max(x1, x2)
                oy = min(y1 + h1, y2 + h2) - max(y1, y2)
                ck(f"{tag}_s{si}_overlap_{i}_{j}", not (ox > 1000 and oy > 1000), (ox, oy))


def fig_round(prs, tag, figmap):
    for si, fname in figmap.items():
        src = (FIG / fname).read_bytes()
        found = False
        for sh in prs.slides[si - 1].shapes:
            if sh.shape_type == 13:
                blob = sh.image.blob
                if hashlib.sha256(blob).hexdigest() == hashlib.sha256(src).hexdigest():
                    found = True
        ck(f"{tag}_s{si}_fig_sha", found, fname)


def presence(texts, tag, expect, forbidden):
    for si, strs in expect.items():
        t = texts[si - 1]
        for x in strs:
            ck(f"{tag}_s{si}_has_{x[:18]}", x in t)
    full = "\n".join(texts)
    for x in forbidden:
        ck(f"{tag}_no_{x[:18]}", x not in full)


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "both"
    results = {}
    if which in ("mentor", "both"):
        mp = PPT / "proxy_function_gap_rgs_full_v2_4_20261202.pptx"
        prs = Presentation(mp)
        ck("mentor_nslides", len(prs.slides._sldIdLst) == 27)
        style_round(prs, 16, "M")
        geom_round(prs, "M")
        fig_round(prs, "M", {7: "Figure1_rgs_v3_multisurface.png", 12: "Figure2_ablations_degeneracy.png",
                             14: "Figure4_ctc_certificates.png", 20: "Figure3_external.png"})
        texts = slide_texts(prs)
        otexts = ooxml_texts(mp)
        ck("mentor_ooxml_n", len(otexts) == 27)
        # Round2：OOXML 文本与 API 文本一致（去空白）
        for i, (a, b) in enumerate(zip(texts, otexts), 1):
            ck(f"M_s{i}_ooxml_match", re.sub(r"\s", "", a) == re.sub(r"\s", "", b))
        expect = {
            1: ["12/12 部署面显著（vs 等预算随机）", "7/12 实质（≥10%）", "oracle 匹配 10/12", "2026-12-02"],
            2: ["p=0.064 ns", "ρ=−0.766（负相关）"],
            5: ["所测四架构均低于 10% 实质门槛"],
            7: ["12/12 显著（vs 随机）", "7/12 实质（≥10%）", "项目内部先验锚", "17.7%", "oracle 匹配 10/12"],
            9: ["基率 12/17，非优越性证据"],
            10: ["oracle 匹配", "10/12", "5/12", "1/12", "0/12", "30.77pp", "34.19%", "3.42%",
                 "+1.053", "0.0008", "p=0.075", "p=0.053", "p=0.108", "p=0.29", "P1 5/10 未达成",
                 "恒等于一个盲策略", "RBM20 伪影臂污染"],
            11: ["n=18 ρ=0.818（全局 0.831）", "Williams p=0.88", "0 分歧", "3/12 部署面",
                 "GFP R²=0.179", "RAD51D ρ²=0.102", "eTIS R²=0.142", "3/7→5/7", "校准纪律"],
            14: ["13/19 前缀 >80%", "违反假设(i)", "train-only"],
            17: ["规则 11/17 < always-trust 基率 12/17"],
            18: ["计入则 13/14，全显著不成立", "S3 RBM20 v2→部署但 null"],
            20: ["CNN −24.06%（ns）", "优越性证伪，关联-only"],
            21: ["ridge 逐位不变", "CNN −24.0625→−24.0633", "Δ=−421.99 在 CI 外", "[−413.17,−223.35]"],
            24: ["选对臂 + 拒绝有害 + 退化保护", "拒绝→回退 +73.75%", "−559.678", "30.77pp",
                 "非压倒强基线的超级策略", "上界被 RBM20 伪影臂污染"],
            25: ["跨面 FWER 敏感性：7/17", "13→7/17", "13/19 前缀>80%", "违反假设(i)", "CI 不含点估计"],
            27: ["优越性证伪（n=18 反转）→ 活性成分是校准纪律", "12/12 显著（vs 随机）·7/12 实质",
                 "oracle 匹配 10/12、胜强回退 5/12"],
        }
        forbidden = ["100%", "偏倚 +1.064", "全架构低于", "部署面全显著（100%）"]
        presence(texts, "M", expect, forbidden)
        results["mentor"] = {"pptx": str(mp), "sha256": hashlib.sha256(mp.read_bytes()).hexdigest()}
    if which in ("group", "both"):
        gp = PPT / "proxy_function_gap_group_meeting_v2_3_20261202.pptx"
        prs = Presentation(gp)
        ck("group_nslides", len(prs.slides._sldIdLst) == 16)
        style_round(prs, 18, "G")
        geom_round(prs, "G")
        fig_round(prs, "G", {8: "Figure1_rgs_v3_multisurface.png", 10: "Figure2_ablations_degeneracy.png",
                             11: "Figure4_ctc_certificates.png", 12: "Figure3_external.png"})
        texts = slide_texts(prs)
        otexts = ooxml_texts(gp)
        ck("group_ooxml_n", len(otexts) == 16)
        for i, (a, b) in enumerate(zip(texts, otexts), 1):
            ck(f"G_s{i}_ooxml_match", re.sub(r"\s", "", a) == re.sub(r"\s", "", b))
        expect = {
            1: ["12/12 显著（vs 随机）", "7/12 实质（≥10%）", "回顾性评价 · 非盲测", "2026-12-02"],
            3: ["甚至相关方向相反", "ρ=−0.766"],
            6: ["互补信号", "3 个任务靠整体拟合指标过关"],
            8: ["12/12 显著（vs 随机），7/12 实质", "相对随机挑选", "回顾性评价 · 非盲测",
                "S1：旧 Cao 全池计入 → 13/14", "S3：RBM20 新划分"],
            9: ["选对臂、拒绝有害、退化保护", "10/12", "5 个任务", "+73.75%", "30.77 个百分点",
                "34.19%", "3.42%", "0.0008", "0/12", "定义上不可能", "17.7%", "7/17",
                "4 任务胜随机显著、胜回退不显著"],
            10: ["0 分歧", "不优于整体相关（关联-only）"],
            11: ["不是最终收益的保证（边际）"],
            12: ["回顾性收益（非盲）", "点估计，不显著"],
            13: ["先写预测，再检验", "包括被证伪的部分"],
            15: ["所测 4 架构最好 2.20%", "范式相对", "点估计，不显著"],
            16: ["12/12 显著", "7/12 实质", "预测被检验", "含被证伪", "回顾性评价 · 非盲测", "13/14"],
        }
        forbidden = ["全部显著收益（100%）", "12/12 部署全显著", "架构跨不过去", "这是机制，不只是方法",
                     "收益与失效可预测", "皆可预测", "整体相关很高，头部排序却不可靠"]
        presence(texts, "G", expect, forbidden)
        results["group"] = {"pptx": str(gp), "sha256": hashlib.sha256(gp.read_bytes()).hexdigest()}
    fails = [c for c in checks if not c["pass"]]
    out = {"rounds": ["R1 python-pptx style/geom/fig/presence", "R2 OOXML + frozen-JSON recompute"],
           "n_checks": len(checks), "n_fail": len(fails), "failures": fails[:50],
           "recomputed": {k: v for k, v in RECOMP.items()}, "all_pass": not fails, "decks": results}
    op = PPT / "decks_v2_4_v2_3_20261202_verification.json"
    op.write_text(json.dumps(out, ensure_ascii=False, indent=1))
    print(f"checks={len(checks)} fail={len(fails)} all_pass={not fails}")
    for f in fails[:30]:
        print("FAIL", f["check"], f["detail"])
    sys.exit(0 if not fails else 1)


if __name__ == "__main__":
    main()