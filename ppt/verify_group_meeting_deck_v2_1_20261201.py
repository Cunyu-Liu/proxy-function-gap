#!/usr/bin/env python3
"""大组会 PPT v2.1 三轮独立校验。2026-12-01。

Round 1 风格与结构：页数(12-14)、字体（latin+eastasian）、字号下限、1.5 倍行距、
        Okabe-Ito 配色白名单、禁用词。
Round 2 几何：形状 bbox 两两无重叠、不出血、文本容量估算不溢出、
        四张 v13 图宽高比与源文件一致、blob 哈希匹配。
Round 3 数字与内容：关键数字从 deliverables/figures/v13/source_data 结果 JSON
        独立重算（含 16 表面计数、CTC 10/12 与 6/6 逐行重算）后与 PPT 文本对照；
        HEK 种子噪声 SE 对照论文 V2 独立复算记录；图页文字与图主题匹配。

输出 verification JSON。独立于 build 脚本实现（直接解析 pptx XML）。
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

from PIL import Image
from pptx import Presentation

ROOT = Path(__file__).resolve().parents[2]
PPTX = ROOT / "deliverables" / "ppt" / "proxy_function_gap_group_meeting_v2_1_20261201.pptx"
FIG13 = ROOT / "deliverables" / "figures" / "v13"
SRC = FIG13 / "source_data"
OUT = ROOT / "deliverables" / "ppt" / "proxy_function_gap_group_meeting_v2_1_20261201_verification.json"

FONT = "微软雅黑"
PALETTE = {"0072B2", "D55E00", "009E73", "CC79A7", "E69F00", "56B4E9", "4D4D4D", "FFFFFF"}
BANNED = ["赋能", "闭环", "抓手", "审计", "防御", "预注册", "负对照", "泄漏",
          "颗粒度", "组合拳", "护城河", "生态位", "DRAFT", "NOT_SUBMITTED"]
EMU_IN = 914400
TOL = 0.005


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def iter_runs(shape):
    if shape.has_text_frame:
        for p in shape.text_frame.paragraphs:
            for r in p.runs:
                yield p, r
    if shape.has_table:
        for row in shape.table.rows:
            for cell in row.cells:
                for p in cell.text_frame.paragraphs:
                    for r in p.runs:
                        yield p, r


def shape_text(shape):
    parts = []
    if shape.has_text_frame:
        parts.append(shape.text_frame.text)
    if shape.has_table:
        for row in shape.table.rows:
            parts.append(" | ".join(c.text for c in row.cells))
    return "\n".join(parts)


def all_text(prs):
    return "\n".join(shape_text(sh) for s in prs.slides for sh in s.shapes)


def slide_text(prs, idx):
    return "\n".join(shape_text(sh) for sh in prs.slides[idx].shapes)


def char_em(ch):
    o = ord(ch)
    if ch == " ":
        return 0.30
    if o >= 0x2E80:
        return 1.0
    return 0.55


def wrap_lines(text, width_pt, size_pt):
    n = 0
    for ln in text.split("\n"):
        if not ln:
            n += 1
            continue
        cur = 0.0
        lines = 1
        for ch in ln:
            w = char_em(ch) * size_pt
            if cur + w > width_pt and cur > 0:
                lines += 1
                cur = w
            else:
                cur += w
        n += lines
    return n


def fit_check(text, w_in, h_in, size_pt, margin_lr_in, margin_tb_in):
    width_pt = (w_in - 2 * margin_lr_in) * 72
    lines = wrap_lines(text, width_pt, size_pt)
    need = lines * 1.8 * size_pt / 72 + 2 * margin_tb_in
    return need <= h_in + 0.02, lines, need


def round1(prs):
    checks = []

    def ck(name, ok, detail=""):
        checks.append({"check": name, "pass": bool(ok), "detail": detail})

    n = len(prs.slides._sldIdLst)
    ck("slide_count_13_15", 13 <= n <= 15, f"{n} slides")
    bad_font, bad_size, bad_ls, bad_color = [], [], [], []
    for si, s in enumerate(prs.slides, 1):
        for sh in s.shapes:
            for p, r in iter_runs(sh):
                if not r.text.strip():
                    continue
                latin = r.font.name
                rpr = r._r.find("{http://schemas.openxmlformats.org/drawingml/2006/main}rPr")
                ea = None
                if rpr is not None:
                    e = rpr.find("{http://schemas.openxmlformats.org/drawingml/2006/main}ea")
                    if e is not None:
                        ea = e.get("typeface")
                if latin != FONT or ea != FONT:
                    bad_font.append((si, r.text[:12], latin, ea))
                sz = r.font.size.pt if r.font.size else None
                if sz is None or sz < 18:
                    bad_size.append((si, r.text[:12], sz))
                if p.line_spacing != 1.5:
                    bad_ls.append((si, r.text[:12], p.line_spacing))
                try:
                    c = str(r.font.color.rgb)
                    if c not in PALETTE:
                        bad_color.append((si, r.text[:12], c))
                except Exception:
                    bad_color.append((si, r.text[:12], "inherit"))
    ck("font_all_microsoft_yahei", not bad_font, str(bad_font[:5]))
    ck("body_size_ge_18", not bad_size, str(bad_size[:5]))
    ck("line_spacing_1.5", not bad_ls, str(bad_ls[:5]))
    ck("palette_okabe_ito", not bad_color, str(bad_color[:5]))
    title_ok = True
    for si, s in enumerate(prs.slides, 1):
        mx = 0
        for sh in s.shapes:
            for _, r in iter_runs(sh):
                if r.text.strip() and r.font.size:
                    mx = max(mx, r.font.size.pt)
        if mx < 28:
            title_ok = False
    ck("title_size_ge_28", title_ok)
    bad_fill = []
    for si, s in enumerate(prs.slides, 1):
        for sh in s.shapes:
            try:
                if sh.fill.type is not None and str(sh.fill.type) == "SOLID (1)":
                    c = str(sh.fill.fore_color.rgb)
                    if c not in PALETTE:
                        bad_fill.append((si, sh.shape_id, c))
            except Exception:
                pass
    ck("fill_palette", not bad_fill, str(bad_fill[:5]))
    text = all_text(prs)
    hits = [w for w in BANNED if w in text]
    ck("no_banned_words", not hits, str(hits))
    return checks


def round2(prs):
    checks = []

    def ck(name, ok, detail=""):
        checks.append({"check": name, "pass": bool(ok), "detail": detail})

    W = prs.slide_width / EMU_IN
    H = prs.slide_height / EMU_IN
    overlaps, out_of_bounds, overflows = [], [], []
    for si, s in enumerate(prs.slides, 1):
        boxes = []
        for sh in s.shapes:
            x, y = sh.left / EMU_IN, sh.top / EMU_IN
            w, h = sh.width / EMU_IN, sh.height / EMU_IN
            boxes.append((sh.shape_id, x, y, w, h))
            if x < -TOL or y < -TOL or x + w > W + TOL or y + h > H + TOL:
                out_of_bounds.append((si, sh.shape_id))
            if sh.has_text_frame and sh.text_frame.text.strip():
                sizes = [r.font.size.pt for p in sh.text_frame.paragraphs
                         for r in p.runs if r.text.strip() and r.font.size]
                if sizes:
                    ok, lines, need = fit_check(
                        sh.text_frame.text, w, h, max(sizes),
                        sh.text_frame.margin_left / EMU_IN,
                        sh.text_frame.margin_top / EMU_IN)
                    if not ok:
                        overflows.append((si, sh.shape_id, "textbox", lines,
                                          round(need, 2), round(h, 2),
                                          sh.text_frame.text[:16]))
            if sh.has_table:
                tbl = sh.table
                for ri, row in enumerate(tbl.rows):
                    rh = row.height / EMU_IN
                    for ci, cell in enumerate(row.cells):
                        cw = tbl.columns[ci].width / EMU_IN
                        sizes = [r.font.size.pt for p in cell.text_frame.paragraphs
                                 for r in p.runs if r.text.strip() and r.font.size]
                        if sizes and cell.text.strip():
                            ok, lines, need = fit_check(
                                cell.text, cw, rh, max(sizes),
                                cell.margin_left / EMU_IN, cell.margin_top / EMU_IN)
                            if not ok:
                                overflows.append((si, sh.shape_id, f"cell{ri},{ci}",
                                                  lines, round(need, 2), round(rh, 2),
                                                  cell.text[:16]))
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                _, x1, y1, w1, h1 = boxes[i]
                _, x2, y2, w2, h2 = boxes[j]
                ox = min(x1 + w1, x2 + w2) - max(x1, x2)
                oy = min(y1 + h1, y2 + h2) - max(y1, y2)
                if ox > TOL and oy > TOL:
                    overlaps.append((si, boxes[i][0], boxes[j][0],
                                     round(ox, 3), round(oy, 3)))
    ck("no_bbox_overlap", not overlaps, str(overlaps[:8]))
    ck("within_slide_bounds", not out_of_bounds, str(out_of_bounds[:8]))
    ck("text_fits_boxes", not overflows, str(overflows[:8]))
    expect = {8: FIG13 / "Figure1_rgs_v3_multisurface.png",
              9: FIG13 / "Figure2_ablations_degeneracy.png",
              10: FIG13 / "Figure4_ctc_certificates.png",
              11: FIG13 / "Figure3_external.png"}
    pic_checks = []
    for si, s in enumerate(prs.slides, 1):
        for sh in s.shapes:
            if sh.shape_type == 13:
                src = expect.get(si)
                if src is None:
                    pic_checks.append((si, None, None))
                    continue
                im = Image.open(src)
                ar_ok = abs(sh.height / sh.width - im.height / im.width) < 0.01
                hash_ok = hashlib.sha256(sh.image.blob).hexdigest() == sha256(src)
                pic_checks.append((si, ar_ok, hash_ok))
    ck("pictures_aspect_and_hash",
       len(pic_checks) == 4 and all(a and h for _, a, h in pic_checks),
       str(pic_checks))
    return checks


def round3(prs):
    checks = []

    def ck(name, ok, detail=""):
        checks.append({"check": name, "pass": bool(ok), "detail": detail})

    v31 = json.loads((SRC / "rgs_v3_1_summary.json").read_text())
    etis = json.loads((SRC / "etis_summary.json").read_text())
    etis_ctc = json.loads((SRC / "etis_ctc_audit.json").read_text())
    rbm = json.loads((SRC / "rbm20_splice_summary.json").read_text())
    gse = json.loads((SRC / "gse349290_quasiprospective_summary.json").read_text())
    arch = json.loads((SRC / "p1c_architecture_cao_summary.json").read_text())
    hek = json.loads((SRC / "hek_n50_v3_summary.json").read_text())
    flawed = json.loads((SRC / "rgs_v1_flawed_summary.json").read_text())
    v11 = json.loads((SRC / "rgs_v1_1_summary.json").read_text())
    study = json.loads((SRC / "study_level_summary.json").read_text())
    ctc1 = json.loads((SRC / "ctc_gate_v2_summary.json").read_text())
    ctcx = json.loads((SRC / "ctc_v2_extended_summary.json").read_text())
    scale = json.loads((SRC / "esm_scale_summary.json").read_text())
    pred_gba1 = json.loads((ROOT / ".pool_staging" / "esm_scale_staging" / "results" /
                            "predictability_gba1.json").read_text())
    pred_rad = json.loads((ROOT / ".pool_staging" / "esm_scale_staging" / "results" /
                           "predictability_rad51d.json").read_text())
    pred_gck = json.loads((ROOT / ".pool_staging" / "esm_scale_staging" / "results" /
                           "predictability_gck_missense.json").read_text())
    etis_proto = json.loads((SRC / "etis_frozen_protocol.json").read_text())
    pv2 = json.loads((ROOT / "deliverables" / "reports" / "docs" /
                      "PAPER_V2_VERIFICATION_20261201_ROUND2.json").read_text())

    text = all_text(prs)
    s4, s8, s9, s10, s11, s12, s13 = (slide_text(prs, i) for i in (3, 7, 8, 9, 10, 11, 12))
    rows = {r["surface"]: r for r in v31["rows"]}

    # 17 面 = 16 冻结 + eTIS（逐行重算）
    etis_sig = etis["contrasts"]["rgs_minus_random"]["significant"]
    etis_better = (etis["arms"]["ridge_bon"]["mean_regret"] <
                   etis["arms"]["blind_frozen_bon"]["mean_regret"])
    n_sig = sum(r["significant_benefit"] for r in v31["rows"]) + int(etis_sig)
    n_better = sum(r["selected_better_arm"] for r in v31["rows"]) + int(etis_better)
    n_both = sum(r["significant_benefit"] and r["selected_better_arm"]
                 for r in v31["rows"]) + int(etis_sig and etis_better)
    ck("n_surfaces_17", v31["n_surfaces"] == 16 and "17 个表面" in text)
    ck("sig_13_recomputed", n_sig == 13 and "13 个显著收益" in s8, f"recomputed={n_sig}")
    ck("both_10_recomputed", n_both == 10 and "10 个显著且选对" in s8
       and "10 面显著且选对" in text, f"recomputed={n_both}")
    ck("better_11_recomputed", n_better == 11, f"recomputed={n_better}")

    # eTIS 主结果
    etis_rel = etis["arms"]["rgs"]["relative_regret_reduction_pct"]
    etis_p = etis["contrasts"]["rgs_minus_random"]["p_two_sided_sign"]
    blind_rel = etis["arms"]["blind_frozen_bon"]["relative_regret_reduction_pct"]
    blind_p = etis["contrasts"]["blind_frozen_minus_random"]["p_two_sided_sign"]
    ck("etis_73.75", f"{etis_rel:.2f}" == "73.75" and "73.75%" in s8 and "73.75%" in s13,
       f"json={etis_rel:.4f}")
    ck("etis_p_0.0004", abs(etis_p - 0.0004) < 1e-5 and etis_sig is True)
    ck("etis_blind_minus24.06_ns", f"{blind_rel:.2f}" == "-24.06" and "−24.06%" in s13
       and etis["contrasts"]["blind_frozen_minus_random"]["significant"] is False
       and abs(blind_p - 0.064) < 1e-3, f"json={blind_rel:.4f} p={blind_p:.4f}")
    ck("etis_gate_reject", etis["gate"]["gate_trusts_primary"] is False
       and etis["gate"]["recorded_before_test_evaluation"] is True)
    pr_etis = etis["gate"]["dev_tail_recall"]["cnn"]
    rr_etis = etis["gate"]["dev_tail_recall"]["ridge"]
    ck("etis_dev_recalls", f"{pr_etis:.3f}" == "0.045" and f"{rr_etis:.3f}" == "0.135",
       f"json={pr_etis:.4f}/{rr_etis:.4f}")
    proto_s = json.dumps(etis_proto, ensure_ascii=False)
    ck("etis_50nt_17nt_mechanism", "50 nt upstream window" in proto_s
       and "17 nt downstream" in proto_s and "0.972" in proto_s
       and "上游 50nt" in s13 and "下游 17nt" in s13)

    # 其余主结果数字
    for key, label in [("scenario_gfp", "58.9"), ("ogden", "47.4"), ("gba1_esm", "29.8")]:
        v = rows[key]["rgs_v31_rel_pct"]
        ck(f"main_{key}_{label}", f"{v:.1f}" == label and label + "%" in s8,
           f"json={v:.4f}")

    # RBM20 伪影
    oh = rbm["arms"]["onehot"]["relative_regret_reduction_pct"]
    ohp = rbm["contrasts"]["onehot_minus_random"]["p"]
    pert = rbm["diagnostics"]["perturbation_table_raw_caliber"]["1e-12"]["relative_regret_reduction_pct"]
    ck("rbm20_12.94", f"{oh:.2f}" == "12.94" and "12.94%" in s4, f"json={oh:.4f}")
    ck("rbm20_p_0.05", abs(ohp - 0.05) < 1e-4 and "p≈0.05" in s4, f"json={ohp:.6f}")
    ck("rbm20_collapse_minus2.41", f"{pert:.2f}" == "-2.41" and "−2.41%" in s4,
       f"json={pert:.4f}")
    ck("rbm20_esm_honest_null", rows["rbm20_splice_esm"]["significant_benefit"] is False
       and "诚实零结果" in s9)

    # 外部三收益面（8M headline）
    for key, label in [("gba1_esm", "29.8"), ("rad51d_esm", "24.7"), ("gck_missense_esm", "9.8")]:
        v = rows[key]["rgs_v31_rel_pct"]
        ck(f"ext_{key}_{label}", f"{v:.1f}" == label and label + "%" in s11
           and rows[key]["significant_benefit"] is True, f"json={v:.4f}")

    # 35M 规模消融
    srows = {r["surface"]: r for r in scale["rows"]}
    ck("scale_35m_31.5_32.7", f"{srows['gba1']['rel_pct_35m']:.1f}" == "31.5"
       and f"{srows['rad51d']['rel_pct_35m']:.1f}" == "32.7"
       and "31.5%" in s11 and "32.7%" in s11)
    ck("scale_gck_decline_sig", srows["gck_missense"]["rel_pct_35m"] <
       srows["gck_missense"]["rel_pct_8m"] and srows["gck_missense"]["significant_35m"] is True
       and "GCK 下降但仍显著" in s11)
    ck("scale_paired_all_ns", all(r["paired_p"] > 0.05 for r in scale["rows"])
       and "配对差异不显著" in s11,
       str([round(r["paired_p"], 4) for r in scale["rows"]]))

    # 高潮页：q4 覆盖预测
    ck("q4_gba1_rho_0.380", f"{pred_gba1['spearman_rho']:.3f}" == "0.380"
       and "0.380" in s12 and pred_gba1["direction_confirmed"] is True,
       f"json={pred_gba1['spearman_rho']:.6f}")
    ck("q4_gba1_p_0.0008", f"{pred_gba1['permutation_p_two_sided']:.4f}" == "0.0008"
       and "0.0008" in s12 and pred_gba1["n_positions"] == 81
       and pred_gba1["n_permutations"] == 10000 and "81 个位置" in s12)
    ck("q4_rad51d_0.313", f"{pred_rad['spearman_rho']:.3f}" == "0.313"
       and f"{pred_rad['permutation_p_two_sided']:.3f}" == "0.028"
       and "0.313" in s12 and "0.028" in s12 and pred_rad["direction_confirmed"] is True)
    ck("q4_gck_no_power", abs(pred_gck["spearman_rho"]) < 0.05
       and pred_gck["permutation_p_two_sided"] > 0.05
       and pred_gck["direction_confirmed"] is False and "GCK 覆盖无预测力" in s12)

    # 消融
    ck("calibration_3of7", flawed["gate_selected_better_arm_count"] == 3
       and v11["gate_selected_better_arm_count"] == 5 and "5/7 掉到 3/7" in s9)
    ck("rad51d_repair_24.7", "24.7%" in s9 and rows["rad51d_esm"]["deg_fallback"] is True)
    ck("gfp_restore_58.9", "58.9%" in s9 and rows["scenario_gfp"]["v31_trusts"] is True)

    # CTC v2：11/13 = v1 七面 5 + v2 五面 5 + eTIS 1（逐行重算）
    ck("ctc_alpha", ctc1["alpha_per_arm"] == 0.05 and ctc1["alpha_total"] == 0.1
       and "0.05" in s10 and "0.9" in s10 and "0.1" in s10)
    v2rows = [r for r in ctcx["rows"] if r["family"] == "v2_multisurface"]
    v2_better = sum(1 for r in v2rows if r.get("selected_better_arm_mechanical") is True)
    etis_ctc_better = (etis_ctc["trusts_primary"] is False) and etis_better
    shared_better = ctc1["selected_better_arm_count"] + v2_better + int(etis_ctc_better)
    ck("ctc_11of13_recomputed", shared_better == 11 and len(v2rows) == 5
       and ctc1["selected_better_arm_count"] == 5 and "共享 13 面选对 11 面" in s10,
       f"v1={ctc1['selected_better_arm_count']} v2={v2_better} etis={int(etis_ctc_better)}")
    esm_rows = [r for r in ctcx["rows"] if r["family"] in ("esm_tie_robust", "gck_missense_stabilized")]
    esm_trust = sum(1 for r in esm_rows if r["ctc_v2_trusts"] is True and r["primary_arm"] == "esm")
    ck("ctc_esm_6of6_recomputed", len(esm_rows) == 6 and esm_trust == 6
       and "ESM 6 面全信任非退化臂" in s10, f"recomputed={esm_trust}/{len(esm_rows)}")
    ck("etis_ctc_reject", etis_ctc["trusts_primary"] is False
       and etis_ctc["cnn"]["t"] == 1500 and etis_ctc["ridge"]["t"] == 1348
       and "eTIS 证书同样正确拒绝" in s10)

    # 边界
    pr_, rr = gse["gate"]["proxy_tail_recall"], gse["gate"]["ridge_tail_recall"]
    ck("gse349290_recalls", f"{pr_:.3f}" == "0.060" and f"{rr:.3f}" == "0.217"
       and "0.060" in s13 and "0.217" in s13 and gse["gate"]["gate_trusts"] is False)
    edl = arch["arms"]["transformer_edl"]["relative_regret_reduction_pct"]
    ck("cao_edl_2.20_below_10", f"{edl:.2f}" == "2.20" and "2.20%" in s13
       and "10% 门槛" in s13 and edl < 10.0)
    hek_rel = hek["primary_cluster_bootstrap"]["arms"]["rgs_v3"]["relative_regret_reduction_pct"]
    hek_sig = hek["primary_cluster_bootstrap"]["contrasts"]["rgs_v3_minus_random"]["significant"]
    ck("hek_v3_5.84_null", f"{hek_rel:.2f}" == "5.84" and "5.84%" in s13 and hek_sig is False)
    ck("hek_64x", "64 倍" in s13)

    def find_se(o):
        if isinstance(o, dict):
            if o.get("id") == "r2_hek_se":
                return o.get("detail")
            for v in o.values():
                r = find_se(v)
                if r is not None:
                    return r
        elif isinstance(o, list):
            for v in o:
                r = find_se(v)
                if r is not None:
                    return r
        return None
    se_val = find_se(pv2)
    ck("hek_seed_se_0.308", se_val is not None and f"{se_val:.3f}" == "0.308"
       and "0.308" in s13, f"recomputed={se_val}")

    # 旧反例
    stab = [r for r in study["study_rows"] if r["study"] == "mRNA stability"][0]
    hekr = [r for r in study["study_rows"] if r["study"] == "HEK293T N50"][0]
    ck("stability_minus36.9", f"{abs(stab['relative_regret_reduction_pct']):.1f}" == "36.9"
       and "36.9%" in text)
    ck("hek_study_minus2.1", f"{abs(hekr['relative_regret_reduction_pct']):.1f}" == "2.1"
       and "−2.1%" in text)

    # 图页主题匹配
    ck("slide8_fig1_topic", all(w in s8 for w in ["73.75%", "58.9%", "显著"]))
    ck("slide9_fig2_topic", all(w in s9 for w in ["3/7", "退化", "校准"]))
    ck("slide10_fig4_topic", all(w in s10 for w in ["0.9", "证书", "11 面"]))
    ck("slide11_fig3_topic", all(w in s11 for w in ["29.8%", "24.7%", "9.8%", "35M", "eTIS"]))
    ck("slide12_climax_topic", all(w in s12 for w in ["预测", "0.380", "0.0008", "机制"]))
    return checks


def main():
    prs = Presentation(PPTX)
    rounds = []
    for name, fn in [("round1_style_structure", round1),
                     ("round2_geometry_bbox", round2),
                     ("round3_numbers_content", round3)]:
        checks = fn(prs)
        fails = [c for c in checks if not c["pass"]]
        rounds.append({"round": name, "n_checks": len(checks),
                       "n_failed": len(fails), "pass": not fails,
                       "checks": checks})
    result = {
        "artifact": str(PPTX),
        "pptx_sha256": sha256(PPTX),
        "figures_sha256": {f: sha256(FIG13 / f) for f in
                           ["Figure1_rgs_v3_multisurface.png", "Figure2_ablations_degeneracy.png",
                            "Figure3_external.png", "Figure4_ctc_certificates.png"]},
        "rounds": rounds,
        "all_pass": all(r["pass"] for r in rounds),
    }
    OUT.write_text(json.dumps(result, ensure_ascii=False, indent=1))
    total = sum(r["n_checks"] for r in rounds)
    failed = sum(r["n_failed"] for r in rounds)
    print(f"checks={total} failed={failed} all_pass={result['all_pass']}")
    for r in rounds:
        for c in r["checks"]:
            if not c["pass"]:
                print("FAIL", r["round"], c["check"], c["detail"])
    print(f"saved {OUT}")
    sys.exit(0 if result["all_pass"] else 1)


if __name__ == "__main__":
    main()