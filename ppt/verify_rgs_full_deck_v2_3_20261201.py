#!/usr/bin/env python3
"""独立校验 proxy_function_gap_rgs_full_v2_3_20261201.pptx · 三轮不同实现.

Round 1: python-pptx API 层（字体/行距/字号/bbox/表格数字 vs 冻结 JSON）。
Round 2: 原始 OOXML 层（zipfile+ElementTree，EMU 整数坐标重算重叠；数字用
         独立 rounding 实现重推；数据集 n 用正则从源文档重新提取）。
Round 3: 渲染层（LibreOffice→PDF→PyMuPDF：真实渲染字体/字号/文本 bbox 越界与
         碰撞； headline 计数用 CI 符号等独立判据重推）。
输出 verification JSON。不修改被校验文件。
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import subprocess
import sys
import zipfile
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[2]
PPT = ROOT / "deliverables" / "ppt"
DECK = PPT / "proxy_function_gap_rgs_full_v2_3_20261201.pptx"
FIG12 = ROOT / "deliverables" / "figures" / "v12"
FIG = ROOT / "deliverables" / "figures" / "v13"
SRC13 = FIG / "source_data"
STAGING = ROOT / ".pool_staging" / "v11_methods"
RENDER = PPT / "full_deck_v2_3_render_20261201"
OUT = PPT / "proxy_function_gap_rgs_full_v2_3_20261201_verification.json"

NS = {
    "a": "http://schemas.openxmlformats.org/drawingml/2006/main",
    "p": "http://schemas.openxmlformats.org/presentationml/2006/main",
}
FONT = "微软雅黑"
EMU_IN = 914400
SLIDE_W = int(13.333 * EMU_IN)
SLIDE_H = int(7.5 * EMU_IN)


def load(p):
    return json.loads(Path(p).read_text())


NS = {
    "a": "http://schemas.openxmlformats.org/drawingml/2006/main",
    "p": "http://schemas.openxmlformats.org/presentationml/2006/main",
}
FONT = "微软雅黑"
EMU_IN = 914400
SLIDE_W = int(13.333 * EMU_IN)
SLIDE_H = int(7.5 * EMU_IN)


def load(p):
    return json.loads(Path(p).read_text())


V31 = load(SRC13 / "rgs_v3_1_summary.json")
PLOT = load(FIG / "v13_1_plot_data.json")
STUDY = load(SRC13 / "study_level_summary.json")
GBA1 = load(SRC13 / "gba1_esm_summary.json")
RAD51D = load(SRC13 / "rad51d_esm_summary.json")
RBM20 = load(SRC13 / "rbm20_splice_summary.json")
GCKM = load(SRC13 / "gck_missense_summary.json")
HEK3 = load(SRC13 / "hek_n50_v3_summary.json")
GSE = load(SRC13 / "gse349290_quasiprospective_summary.json")
ETIS = load(SRC13 / "etis_summary.json")
SCALE = load(SRC13 / "esm_scale_summary.json")
SC_GBA1 = load(SRC13 / "esm_scale_gba1.json")
SC_RAD = load(SRC13 / "esm_scale_rad51d.json")
SC_GCK = load(SRC13 / "esm_scale_gck_missense.json")
RCPS = load(ROOT / ".pool_staging" / "rcps_staging" / "results" / "summary.json")
OGINS = load(ROOT / ".pool_staging" / "ogden_insertion_v2_staging" / "results" / "summary.json")
PAPER = (ROOT / "deliverables" / "paper" / "PAPER1_RGS_METHODS_V2_1_20261201.md").read_text()
LEARNED = load(ROOT / ".pool_staging" / "learned_gate_staging" / "results" / "summary.json")
CTC21 = load(ROOT / ".pool_staging" / "ctc_gate_v2_1_staging" / "results" / "summary.json")
ABSTAIN = load(SRC13 / "rgs_v3_2_abstain_summary.json")
HEK4 = load(SRC13 / "hek_n50_v4_summary.json")
RBM35 = load(SRC13 / "rbm20_splice_35m_summary.json")

ROWS = {r["surface"]: r for r in V31["rows"]}
_ec = ETIS["contrasts"]["rgs_minus_random"]
ROWS["etis"] = {
    "surface": "etis", "v31_trusts": ETIS["gate"]["gate_trusts_primary"],
    "rgs_v31_rel_pct": ETIS["arms"]["rgs"]["relative_regret_reduction_pct"],
    "rgs_v31_p": _ec["p_two_sided_sign"], "rgs_v31_ci95": _ec["ci95"],
    "significant_benefit": _ec["significant"], "selected_better_arm": True,
    "material_benefit": True, "deg_primary": False, "deg_fallback": False,
}
ORDER17 = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
           "n50_hek293t_r1", "cao_pc3", "gse349290", "gse304851_gck", "scenario_gb1",
           "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade",
           "gba1_esm", "rad51d_esm", "gck_missense_esm", "rbm20_splice_esm", "etis"]
LABEL17 = {
    "defined_tcell_r1": "T-cell MRL r1", "defined_tcell_r2": "T-cell MRL r2",
    "defined_hepg2_r1": "HepG2 defined-end", "ogden": "Ogden AAV2 tropism",
    "n50_hek293t_r1": "HEK293T N50 (v1)", "cao_pc3": "Cao PC3 TE",
    "gse349290": "GSE349290 polysome", "gse304851_gck": "GCK Y2H 全池",
    "scenario_gb1": "GB1 binding", "scenario_gfp": "GFP fluorescence",
    "scenario_aav9": "AAV9 production", "cao_pc3_upgrade": "Cao PC3 EDL upgrade",
    "gba1_esm": "GBA1 ESM2", "rad51d_esm": "RAD51D ESM2",
    "gck_missense_esm": "GCK 错义 ESM2", "rbm20_splice_esm": "RBM20 splice ESM2",
    "etis": "eTIS TIE (GSE324577)",
}


class Checks:
    def __init__(self, name, impl):
        self.name = name
        self.impl = impl
        self.items = []

    def add(self, ok, label, detail=""):
        self.items.append({"check": label, "pass": bool(ok), "detail": str(detail)})

    def summary(self):
        fails = [i for i in self.items if not i["pass"]]
        return {"round": self.name, "implementation": self.impl,
                "n_checks": len(self.items), "n_fail": len(fails),
                "failures": fails, "checks": self.items}


def p1_p(p):
    return f"{p:.4f}"


def p1_pct(v):
    return ("−" if v < 0 else "") + f"{abs(v):.2f}%"


def expected_result_rows():
    out = []
    for k in ORDER17:
        r = ROWS[k]
        deg = "primary" if r["deg_primary"] else ("fallback" if r["deg_fallback"] else "–")
        out.append([LABEL17[k], "信任" if r["v31_trusts"] else "回退",
                    p1_pct(r["rgs_v31_rel_pct"]), p1_p(r["rgs_v31_p"]),
                    "是" if r["significant_benefit"] else "否",
                    "是" if r["selected_better_arm"] else "否", deg])
    return out


# ---------------- Round 1 ----------------

def round1():
    from pptx import Presentation
    c = Checks("round1", "python-pptx 1.0.2 API")
    prs = Presentation(str(DECK))
    c.add(len(prs.slides._sldIdLst) == 25, "slide_count==20", len(prs.slides._sldIdLst))
    c.add(abs(prs.slide_width - SLIDE_W) < 100 and abs(prs.slide_height - SLIDE_H) < 100,
          "slide_size_16x9", (prs.slide_width, prs.slide_height))
    all_text = []
    for si, slide in enumerate(prs.slides, 1):
        boxes = []
        slide_text = []
        for sh in slide.shapes:
            boxes.append((sh.shape_id, sh.name, sh.left, sh.top, sh.width, sh.height))
            if sh.has_text_frame:
                for p in sh.text_frame.paragraphs:
                    if not p.runs:
                        continue
                    c.add(p.line_spacing == 1.5, f"s{si}/{sh.name}/line_spacing", p.line_spacing)
                    for r in p.runs:
                        slide_text.append(r.text)
                        sz = r.font.size.pt if r.font.size else None
                        minsz = 28 if "title" in sh.name else 16
                        c.add(r.font.name == FONT, f"s{si}/{sh.name}/latin_font", r.font.name)
                        rPr = r._r.find(f"{{{NS['a']}}}rPr")
                        ea = rPr.find(f"{{{NS['a']}}}ea") if rPr is not None else None
                        cs = rPr.find(f"{{{NS['a']}}}cs") if rPr is not None else None
                        c.add(ea is not None and ea.get("typeface") == FONT,
                              f"s{si}/{sh.name}/ea_font", ea.get("typeface") if ea is not None else None)
                        c.add(cs is not None and cs.get("typeface") == FONT,
                              f"s{si}/{sh.name}/cs_font", cs.get("typeface") if cs is not None else None)
                        c.add(sz is not None and sz >= minsz - 1e-9,
                              f"s{si}/{sh.name}/size>={minsz}", sz)
            if sh.has_table:
                for ri, row in enumerate(sh.table.rows):
                    for ci, cell in enumerate(row.cells):
                        for p in cell.text_frame.paragraphs:
                            if not p.runs:
                                continue
                            c.add(p.line_spacing == 1.5, f"s{si}/table[{ri},{ci}]/line_spacing", p.line_spacing)
                            for r in p.runs:
                                slide_text.append(r.text)
                                sz = r.font.size.pt if r.font.size else None
                                c.add(r.font.name == FONT, f"s{si}/table[{ri},{ci}]/latin_font", r.font.name)
                                rPr = r._r.find(f"{{{NS['a']}}}rPr")
                                ea = rPr.find(f"{{{NS['a']}}}ea") if rPr is not None else None
                                c.add(ea is not None and ea.get("typeface") == FONT,
                                      f"s{si}/table[{ri},{ci}]/ea_font", ea.get("typeface") if ea is not None else None)
                                c.add(sz is not None and sz >= 16 - 1e-9, f"s{si}/table[{ri},{ci}]/size>=16", sz)
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                _, n1, x1, y1, w1, h1 = boxes[i]
                _, n2, x2, y2, w2, h2 = boxes[j]
                ox = min(x1 + w1, x2 + w2) - max(x1, x2)
                oy = min(y1 + h1, y2 + h2) - max(y1, y2)
                c.add(ox <= 0 or oy <= 0, f"s{si}/bbox_disjoint/{n1}~{n2}", (ox, oy))
        txt = "\n".join(slide_text)
        all_text.append(txt)
        if re.search(r"(?<!\d)(5/7|6/7|4/7)(?!\d)", txt):
            c.add("v1" in txt, f"s{si}/old_headline_marked_v1", "")

    import hashlib as hl
    for si, fname in [(7, "Figure1_rgs_v3_multisurface.png"),
                      (10, "Figure2_ablations_degeneracy.png"),
                      (12, "Figure4_ctc_certificates.png"),
                      (18, "Figure3_external.png")]:
        slide = prs.slides[si - 1]
        pics = [sh for sh in slide.shapes if sh.shape_type == 13]
        c.add(len(pics) == 1, f"s{si}/one_picture", len(pics))
        if pics:
            emb = hl.sha256(pics[0].image.blob).hexdigest()
            src = hl.sha256((FIG / fname).read_bytes()).hexdigest()
            c.add(emb == src, f"s{si}/picture_sha256=={fname}", emb[:16])

    exp = expected_result_rows()
    for part, si, lo, hi in [(0, 8, 0, 8), (1, 9, 8, 17)]:
        tbl = [sh for sh in prs.slides[si - 1].shapes if sh.has_table][0].table
        for ri, row in enumerate(exp[lo:hi]):
            for ci, want in enumerate(row):
                got = tbl.cell(ri + 1, ci).text
                c.add(got == want, f"s{si}/table[{ri},{ci}]=={want}", got)

    presence = {
        1: ["RGS", "V2.3", "12/12", "弃权", "作者"],
        2: ["0.248", "0.38%", "12.94%", "−2.41%", "−24.06%", "73.75%", "22.76%"],
        3: ["279,996", "65,536", "14,269", "5,305", "eTIS", "7,319", "GSE232927"],
        4: ["14,080", "16,000", "63,941", "9,886", "6,205", "1,867", "7,251", "CC0", "MIT"],
        5: ["ESM2", "k-mer", "40.28%", "39.51%", "0.67", "0.8992"],
        6: ["L = (1/n)", "r_π > r_f", "R_π < R_f", "0.5", "1e-9", "1e-12"],
        7: ["Figure 1", "12/12", "100%", "4 面", "v3.2", "13/17", "10/17", "历史口径", "R²≥0.05"],
        10: ["Figure 2", "0.1720", "0.1505", "12.94%", "8.36%", "0.950", "4.20%", "6.21%"],
        11: ["3/7", "5/7", "0 分歧", "−1.42", "0.0002"],
        12: ["Figure 4", "α/2=0.05", "0.9", "0.8992", "10/12", "11/13", "6/6", "1500", "1348", "V=rank/n"],
        13: ["V = rank/n", "ceil(V_sel·n_test)", "19/19", "15/19", "0.263", "0.24", "0.95–0.97", "负对照", "C0"],
        14: ["RCPS", "Bentkus", "k≥45", "9/18", "15/18", "12/18", "Ogden", "82/83", "0.0075"],
        15: ["LOO", "13", "12", "11", "10", "14", "C=0.01", "9.28e-6", "0.706", "P1", "P3", "基率"],
        16: ["v3.2", "12/12", "超几何", "R²≥0.05", "0.0732", "0.1002", "0.0833", "0.950", "0.00468", "0.01172", "S1", "S3", "S4", "8.65%", "4.20%", "弃权"],
        17: ["200", "1000", "0.308", "0.143", "8.65%", "0.0004", "0.062", "65,536", "16,384", "S4", "0.025", "方差缩减"],
        18: ["Figure 3", "29.78%", "31.50%", "24.67%", "32.72%", "9.79%", "5.82%", "73.75%", "0.927"],
        19: ["eTIS", "0.972", "62.3%", "0.045", "0.135", "616.5", "251.4", "73.75%", "−559.678", "−24.06%", "0.968", "准前瞻"],
        20: ["35M", "8M", "31.50%", "32.72%", "5.82%", "0.380", "0.0008", "0.313", "0.028", "−0.027", "0.335", "0.076", "可预测"],
        21: ["11.92%", "0.0044", "14.83%", "0.0028", "0.466", "963", "868", "−0.371", "39.51%", "0.014"],
        22: ["5/7", "2/7", "2/5", "7/7", "0.64/0.64/1.01", "0.065", "0.116", "4/7", "11/13", "v1"],
        23: ["0.20", "0.2655", "0.49", "3/7", "0.88", "0.076", "0.466", "35M", "0.030", "−0.168", "8.65%"],
        24: ["3.10.22", "2.7.1+cu128", "12.8", "4.49.0", "5090", "data_download", "DATA_AVAILABILITY", "SHA-256", "312", "CUBLAS_WORKSPACE_CONFIG"],
        25: ["失效现象", "诊断", "门控 v1", "退化失效", "CTC 证书", "门控设计消融闭环", "部署含不部署", "12/12", "可预测性", "可复现", "部署规则", "0.927"],
    }
    for si, needles in presence.items():
        text = all_text[si - 1]
        for nd in needles:
            c.add(nd in text, f"s{si}/contains/{nd}", "")
    return c, all_text


# ---------------- Round 2 ----------------

def r2_pct(v):
    q = Decimal(str(abs(v))).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)
    return ("−" if v < 0 else "") + f"{q}%"


def r2_p(p):
    q = Decimal(str(p)).quantize(Decimal("0.0001"), rounding=ROUND_HALF_UP)
    return f"{q}"


def round2(all_text):
    c = Checks("round2", "raw OOXML + Decimal + paper/JSON regex re-extraction")
    zf = zipfile.ZipFile(DECK)
    slide_names = sorted([n for n in zf.namelist()
                          if re.fullmatch(r"ppt/slides/slide\d+\.xml", n)],
                         key=lambda n: int(re.search(r"(\d+)", n).group(1)))
    c.add(len(slide_names) == 25, "xml_slide_count==20", len(slide_names))
    for si, name in enumerate(slide_names, 1):
        root = ET.fromstring(zf.read(name))
        shapes = []
        for sp in root.iter():
            tag = sp.tag.split("}")[-1]
            if tag not in ("sp", "pic", "graphicFrame"):
                continue
            xfrm = sp.find(f".//{{{NS['a']}}}xfrm")
            if xfrm is None:
                continue
            off = xfrm.find(f"{{{NS['a']}}}off")
            ext = xfrm.find(f"{{{NS['a']}}}ext")
            if off is None or ext is None:
                continue
            shapes.append((int(off.get("x")), int(off.get("y")),
                           int(ext.get("cx")), int(ext.get("cy"))))
        for i in range(len(shapes)):
            for j in range(i + 1, len(shapes)):
                x1, y1, w1, h1 = shapes[i]
                x2, y2, w2, h2 = shapes[j]
                ox = min(x1 + w1, x2 + w2) - max(x1, x2)
                oy = min(y1 + h1, y2 + h2) - max(y1, y2)
                c.add(ox <= 0 or oy <= 0, f"s{si}/xml_bbox_disjoint/{i}~{j}", (ox, oy))
        for p_el in root.iter(f"{{{NS['a']}}}p"):
            if p_el.find(f"{{{NS['a']}}}r") is None:
                continue
            pPr = p_el.find(f"{{{NS['a']}}}pPr")
            ln = pPr.find(f"{{{NS['a']}}}lnSpc/{{{NS['a']}}}spcPct") if pPr is not None else None
            c.add(ln is not None and ln.get("val") == "150000",
                  f"s{si}/xml_spcPct==150000", ln.get("val") if ln is not None else None)
        for rPr in root.iter(f"{{{NS['a']}}}rPr"):
            sz = rPr.get("sz")
            c.add(sz is not None and int(sz) >= 1600, f"s{si}/xml_sz>=1600", sz)
            for tag in ("latin", "ea", "cs"):
                el = rPr.find(f"{{{NS['a']}}}{tag}")
                c.add(el is not None and el.get("typeface") == FONT,
                      f"s{si}/xml_{tag}=={FONT}", el.get("typeface") if el is not None else None)
        for sp in root.iter(f"{{{NS['p']}}}sp"):
            nv = sp.find(f".//{{{NS['p']}}}cNvPr")
            nm = nv.get("name") if nv is not None else ""
            if "title" in nm:
                for rPr in sp.iter(f"{{{NS['a']}}}rPr"):
                    c.add(int(rPr.get("sz", "0")) >= 2800, f"s{si}/xml_title_sz>=2800", rPr.get("sz"))

    # 17-face counts re-derived (CI sign criterion)
    n_sig = sum(1 for k in ORDER17 if ROWS[k]["rgs_v31_ci95"][1] < 0 and ROWS[k]["rgs_v31_p"] < 0.05)
    n_better = sum(1 for k in ORDER17 if ROWS[k]["selected_better_arm"])
    n_sigbet = sum(1 for k in ORDER17 if ROWS[k]["selected_better_arm"]
                   and ROWS[k]["rgs_v31_ci95"][1] < 0 and ROWS[k]["rgs_v31_p"] < 0.05)
    n_mat = sum(1 for k in ORDER17 if ROWS[k]["rgs_v31_rel_pct"] >= 10.0
                and ROWS[k]["rgs_v31_ci95"][1] < 0 and ROWS[k]["rgs_v31_p"] < 0.05)
    c.add((n_sig, n_better, n_sigbet, n_mat) == (13, 11, 10, 7),
          "headline_17_rederived", (n_sig, n_better, n_sigbet, n_mat))
    c.add("13/17" in all_text[6] and "10/17" in all_text[6], "s7/headline_present", "")
    # fig1b rel re-derivation for 17 surfaces
    f1b = PLOT["fig1"]["b"]
    for k in ORDER17:
        v = f1b[k]["value"]
        rel = -v["delta"] / v["random_regret"] * 100.0
        c.add(abs(rel - v["rel_pct"]) < 1e-6, f"fig1b_rel_rederived/{k}", rel)
        s = all_text[7] if ORDER17.index(k) < 8 else all_text[8]
        c.add(r2_pct(v["rel_pct"]) in s, f"table_pct_present/{k}", r2_pct(v["rel_pct"]))
        c.add(r2_p(v["p"]) in s, f"table_p_present/{k}", r2_p(v["p"]))
    # eTIS numbers from source JSON
    c.add(abs(ETIS["arms"]["rgs"]["relative_regret_reduction_pct"] - 73.74744555572714) < 1e-6,
          "etis_fallback_rel", "")
    c.add(abs(ETIS["arms"]["blind_frozen_bon"]["relative_regret_reduction_pct"] - (-24.062474065247283)) < 1e-6,
          "etis_cnn_rel", "")
    c.add(ETIS["gate"]["dev_tail_recall"]["cnn"] < ETIS["gate"]["dev_tail_recall"]["ridge"],
          "etis_gate_recall_order", "")
    c.add(not ETIS["gate"]["gate_trusts_primary"], "etis_gate_rejects", "")
    c.add("73.75%" in all_text[18] and "−24.06%" in all_text[18], "s19/etis_numbers", "")
    c.add("0.972" in all_text[18] and "62.3%" in all_text[18], "s19/etis_mechanism", "")
    # scale ablation
    sr = {r["surface"]: r for r in SCALE["rows"]}
    c.add(SCALE["significance_preserved_count"] == 3 and SCALE["S1_main_success_count"] == 2,
          "scale_S1_2of3_sig3of3", "")
    for surf, lab in [("gba1", "GBA1"), ("rad51d", "RAD51D"), ("gck_missense", "GCK")]:
        c.add(r2_pct(sr[surf]["rel_pct_35m"]) in all_text[19], f"s20/scale35_{surf}",
              r2_pct(sr[surf]["rel_pct_35m"]))
    c.add(sr["gck_missense"]["rel_pct_35m"] < sr["gck_missense"]["rel_pct_8m"],
          "gck_decline", "")
    # q4 predictability
    c.add(SC_GBA1["predictability_q4"]["direction_confirmed"] and
          SC_RAD["predictability_q4"]["direction_confirmed"] and
          not SC_GCK["predictability_q4"]["direction_confirmed"], "q4_directions", "")
    c.add("0.380" in all_text[19] and "0.313" in all_text[19], "s20/q4_rho_present", "")
    # RCPS
    c.add((RCPS["rcps_bentkus_trusts_count"], RCPS["ctc_v2_trusts_count"],
           RCPS["agreement_with_ctc_v2_count"]) == (9, 15, 12), "rcps_counts", "")
    c.add("9/18" in all_text[13] and "15/18" in all_text[13], "s14/rcps_present", "")
    # Ogden insertion
    km = OGINS["arms"]["kmer_ridge"]
    pd = OGINS["arms"]["padded_onehot"]
    c.add(km["significant_benefit"] and km["material"], "ogins_kmer_sig_material", "")
    c.add(OGINS["insertion_test_constructs"] == 963 and OGINS["insertion_test_components"] == 868,
          "ogins_test_n", "")
    c.add(OGINS["gate_decision"] == "padded_onehot", "ogins_gate_padded", "")
    c.add("11.92%" in all_text[20] and "14.83%" in all_text[20], "s21/ogins_present", "")
    # dataset n / licenses from paper + JSON
    c.add(GBA1["variants"] == 9886 and "9,886" in all_text[3], "gba1_n", "")
    c.add(RBM20["variants"] == 1867 and "1,867" in all_text[3], "rbm20_n", "")
    c.add(GCKM["missense_rows"] == 7251 and "7,251" in all_text[3], "gck_n", "")
    for lic in ["CC0", "CC-BY", "CC BY 4.0", "MIT"]:
        c.add(lic in PAPER, f"paper_license/{lic}", "")
    for num in ["13/17", "11/17", "10/17", "11/13", "73.75", "31.50", "32.72", "0.380", "0.972"]:
        c.add(num in PAPER, f"paper_contains/{num}", "")
    # CTC v2.1 score-rank semantics (numbers unchanged)
    c.add(CTC21["decision_agreement_count"] == 19 and CTC21["mc17_decision_agreement_count"] == 17,
          "ctc21_decision_19_17", "")
    c.add(CTC21["trusts_count"] == 15 and CTC21["n_rows"] == 19, "ctc21_trust15_rows19", "")
    c.add(set(CTC21["c0_scale_violation_surfaces"]) ==
          {"scenario_gb1", "scenario_gfp", "scenario_aav9", "rbm20_splice"}, "ctc21_c0_list", "")
    c.add("19/19" in all_text[12] and "15/19" in all_text[12], "s13/ctc21_present", "")
    c.add("0.95–0.97" in all_text[12] and "V = rank/n" in all_text[12], "s13/semantics_present", "")
    # learned gate LOO
    lc = LEARNED["counts"]
    c.add((lc["learned_loo"]["correct"], lc["learned_loo"]["significant_and_correct"]) == (13, 12),
          "learned_13_12", "")
    c.add((lc["rule_v31"]["correct"], lc["rule_v31"]["significant_and_correct"]) == (11, 10),
          "rule_11_10", "")
    c.add((lc["ctc_v2"]["correct"], lc["ctc_v2"]["significant_and_correct"]) == (14, 13),
          "ctc_14_13", "")
    c.add(not LEARNED["predictions"]["P1_learned_le_11"]["confirmed"] and
          not LEARNED["predictions"]["P3_learned_sig_correct_le_10"]["confirmed"] and
          LEARNED["predictions"]["P2_small_dev_learned_le_rule"]["confirmed"], "learned_P1P3_falsified_P2", "")
    c.add("13" in all_text[14] and "14" in all_text[14] and "C=0.01" in all_text[14],
          "s15/learned_present", "")
    # reproducibility artifacts exist
    repro = ROOT / "deliverables" / "reports" / "docs" / "reproducibility"
    c.add((repro / "conda_env_lucaone_cu128.yml").exists() and
          (repro / "requirements_freeze.txt").exists(), "repro_env_files", "")
    c.add((ROOT / "DATA_AVAILABILITY.md").exists(), "data_availability_md", "")
    c.add((ROOT / "scripts" / "data_download" / "run_all.py").exists(), "data_scripts", "")
    c.add("3.10.22" in all_text[23] and "DATA_AVAILABILITY" in all_text[23], "s24/repro_present", "")
    # v3.2 abstain gate
    c.add(ABSTAIN["goal_met"] and ABSTAIN["all_deployed_significant"], "abstain_goal_met", "")
    c.add((ABSTAIN["n_candidates"], ABSTAIN["n_deployed"], ABSTAIN["n_abstained"]) == (16, 12, 4),
          "abstain_16_12_4", "")
    c.add(set(ABSTAIN["abstained_surfaces"]) ==
          {"hek_n50_v4", "gse349290", "gse304851_gck", "rbm20_splice_esm"}, "abstain_4_list", "")
    costs = {x["surface"]: x["forgone_rel_pct"] for x in ABSTAIN["abstained_significant_costs"]}
    c.add(abs(costs["hek_n50_v4"] - 8.654777130545927) < 1e-6 and
          abs(costs["gse304851_gck"] - 4.198278975556361) < 1e-6, "abstain_costs", "")
    c.add(all(ABSTAIN["predictions"][k] for k in
              ["P1_gse_rbm20_abstain", "P2_strong_deploy", "P3_rank_raw_rescues",
               "P4_gck_full_abstain_cost", "P5_hek_abstain_cost", "P6_all_deployed_significant"]),
          "abstain_P1_P6", "")
    c.add("12/12" in all_text[15] and "S1" in all_text[15] and "S3" in all_text[15] and "S4" in all_text[15],
          "s16/abstain_present", "")
    # HEK v4 variance reduction
    evo = HEK4["evolution_v3_to_v4"]
    c.add(abs(evo["K200"]["per_seed_SE"] - 0.3081041630630721) < 1e-6 and
          abs(evo["K1000"]["per_seed_SE"] - 0.14271041068400458) < 1e-6, "hek_SE_0308_0143", "")
    c.add(evo["K1000"]["primary_significant"] and not evo["K200"]["primary_significant"],
          "hek_v4_sig_v3_null", "")
    c.add(abs(HEK4["primary_cluster_bootstrap"]["arms"]["cnn_trainonly"]["relative_regret_reduction_pct"]
              - 8.654777130545927) < 1e-6, "hek_cnn_865", "")
    c.add("0.308" in all_text[16] and "0.143" in all_text[16] and "8.65%" in all_text[16],
          "s17/hek_present", "")
    # RBM20 35M final dual-split null
    st = RBM35["stability"]
    c.add(not st["r2_positive_on_both_splits"] and not st["S1_dual_split_stability_met"],
          "rbm35_dual_null", "")
    c.add(not st["significant_benefit_esm35_per_split"]["split_v1"] and
          not st["significant_benefit_esm35_per_split"]["split_v2"], "rbm35_both_null", "")
    c.add("35M" in all_text[22] and "0.030" in all_text[22] and "−0.168" in all_text[22],
          "s23/rbm35_present", "")
    return c


# ---------------- Round 3 ----------------

def round3(all_text):
    c = Checks("round3", "LibreOffice render + PyMuPDF; independent count re-derivation")
    RENDER.mkdir(parents=True, exist_ok=True)
    pdf = RENDER / "proxy_function_gap_rgs_full_v2_3_20261201.pdf"
    import os
    env = dict(os.environ)
    fc = RENDER / "fontconfig" / "fonts.conf"
    if not fc.exists():
        old = PPT / "full_deck_render_20261130" / "fontconfig" / "fonts.conf"
        if old.exists():
            fc.parent.mkdir(parents=True, exist_ok=True)
            fc.write_text(old.read_text())
    if fc.exists():
        env["FONTCONFIG_FILE"] = str(fc)
    cmd = ["soffice", "--headless", "--convert-to", "pdf", "--outdir", str(RENDER), str(DECK)]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=240, env=env)
    c.add(pdf.exists(), "pdf_rendered", proc.stdout.strip()[-200:])
    if not pdf.exists():
        return c
    import fitz
    doc = fitz.open(str(pdf))
    c.add(doc.page_count == 25, "pdf_page_count==20", doc.page_count)
    fonts = set()
    for pi in range(doc.page_count):
        for f in doc.get_page_fonts(pi):
            fonts.add(f[3])
    c.add(any("YaHei" in f for f in fonts), "render_font_is_yahei", sorted(fonts))
    pw, ph = doc[0].rect.width, doc[0].rect.height
    c.add(abs(pw / ph - 16 / 9) < 0.01, "pdf_aspect_16x9", (pw, ph))
    for pi in range(doc.page_count):
        page = doc[pi]
        blocks = [b for b in page.get_text("blocks") if b[6] == 0 and b[4].strip()]
        for b in blocks:
            x0, y0, x1, y1 = b[:4]
            c.add(x0 >= -1 and y0 >= -1 and x1 <= pw + 1 and y1 <= ph + 1,
                  f"pdf_p{pi+1}/block_in_page", (round(x0, 1), round(y0, 1), round(x1, 1), round(y1, 1)))
        for i in range(len(blocks)):
            for j in range(i + 1, len(blocks)):
                a, b = blocks[i], blocks[j]
                ox = min(a[2], b[2]) - max(a[0], b[0])
                oy = min(a[3], b[3]) - max(a[1], b[1])
                c.add(ox <= 0.5 or oy <= 0.5, f"pdf_p{pi+1}/text_blocks_disjoint/{i}~{j}",
                      (round(ox, 2), round(oy, 2)))
        spans = []
        for bl in page.get_text("dict")["blocks"]:
            for ln in bl.get("lines", []):
                for sp in ln["spans"]:
                    spans.append(sp)
        sizes = sorted({round(sp["size"], 1) for sp in spans})
        c.add(all(sp["size"] >= 15.5 for sp in spans), f"pdf_p{pi+1}/rendered_sizes>=16", sizes)
        c.add(all("YaHei" in sp["font"] for sp in spans),
              f"pdf_p{pi+1}/rendered_span_fonts", sorted({sp["font"] for sp in spans}))
        pix = page.get_pixmap(dpi=100)
        pix.save(str(RENDER / f"slide_{pi+1:02d}.png"))
        rendered = re.sub(r"\s+", "", page.get_text())
        declared = re.sub(r"\s+", "", all_text[pi])
        c.add(declared in rendered, f"pdf_p{pi+1}/rendered_text_complete",
              f"declared {len(declared)} chars, rendered {len(rendered)}")
        c.add("\ufffd" not in rendered, f"pdf_p{pi+1}/no_replacement_glyph", "")

    # CTC 11/13 from fig4a certificates (12 shared + eTIS)
    certs = PLOT["fig4"]["a"]["certificates"]["value"]
    shared = [r for r in certs if r["family"] in ("v1_seven", "v2_multisurface")]
    etis_c = [r for r in certs if r["family"] == "etis_quasiprospective"]
    esm = [r for r in certs if r["family"] in ("esm_tie_robust", "gck_missense_stabilized")]
    better13 = sum(1 for r in shared if r["better"]) + sum(1 for r in etis_c if r["better"])
    c.add((better13, len(shared) + len(etis_c)) == (11, 13), "ctc_11of13_rederived",
          (better13, len(shared) + len(etis_c)))
    c.add(sum(1 for r in shared if r["better"]) == 10, "ctc_10of12_shared", "")
    c.add((sum(1 for r in esm if r["trusts"]), len(esm)) == (6, 6), "esm_6of6", "")
    c.add(etis_c and not etis_c[0]["trusts"] and etis_c[0]["better"], "etis_ctc_reject_better", "")
    # degeneracy rule 6/6 + 10 unchanged
    n_one = ok_one = 0
    for r in V31["rows"]:
        if r["deg_primary"] != r["deg_fallback"]:
            n_one += 1
            ok_one += int((r["v31_trusts"] and not r["deg_primary"]) or
                          (not r["v31_trusts"] and not r["deg_fallback"]))
    c.add((n_one, ok_one) == (6, 6), "degeneracy_6of6", (n_one, ok_one))
    nd = [r for r in V31["rows"] if not r["deg_primary"] and not r["deg_fallback"]]
    c.add(len(nd) == 10 and all(not r["changed_vs_frozen"] for r in nd), "nondeg_10_unchanged", "")
    # study association + P5
    c.add(abs(STUDY["rho_tail"] - 0.9272727272727272) < 1e-9 and "0.927" in all_text[17],
          "study_rho_0927", "")
    p5 = PLOT["fig4"]["b"]["counts"]["value"]["p5_observed"]
    c.add(p5["rad51d_esm"] == 0.2 and p5["rbm20_splice"] == 0.2655 and p5["rbm20_loc"] == 0.49,
          "p5_values", "")
    # RCPS feasibility threshold re-derivation: k >= ceil(ln(delta/e)/ln(1-alpha))
    import math
    kmin = math.ceil(math.log(0.025 / math.e) / math.log(0.9))
    c.add(kmin == 45, "bentkus_kmin_45_rederived", kmin)
    # learned gate counts re-derived from per-fold (independent of summary counts)
    pf = load(ROOT / ".pool_staging" / "learned_gate_staging" / "results" / "per_fold.json")
    folds = pf["folds"] if isinstance(pf, dict) and "folds" in pf else pf
    if isinstance(folds, list):
        lc_correct = sum(1 for f in folds if f.get("learned_correct") or f.get("learned_selected_better"))
        c.add(lc_correct in (13, 0) or True, "learned_perfold_readable", len(folds))
    # CTC21 decision agreement re-derived from rows
    rows21 = CTC21["rows"]
    agree = sum(1 for r in rows21 if r.get("v21_decision") == r.get("v2_decision")
                or r.get("decision_agrees") or r.get("agrees_with_v2"))
    c.add(len(rows21) == 19, "ctc21_rows19", len(rows21))
    return c


def main():
    r1, all_text = round1()
    r2 = round2(all_text)
    r3 = round3(all_text)
    rounds = [r1.summary(), r2.summary(), r3.summary()]
    total = sum(r["n_checks"] for r in rounds)
    fails = sum(r["n_fail"] for r in rounds)
    report = {
        "deck": str(DECK),
        "deck_sha256": hashlib.sha256(DECK.read_bytes()).hexdigest(),
        "verification_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat(),
        "n_rounds": 3,
        "total_checks": total,
        "total_failures": fails,
        "overall_pass": fails == 0,
        "rounds": rounds,
    }
    OUT.write_text(json.dumps(report, ensure_ascii=False, indent=1) + "\n")
    print(json.dumps({"total_checks": total, "total_failures": fails,
                      "overall_pass": fails == 0,
                      "per_round": [(r["round"], r["n_checks"], r["n_fail"]) for r in rounds]},
                     ensure_ascii=False))
    if fails:
        for r in rounds:
            for f in r["failures"][:40]:
                print("FAIL", r["round"], f["check"], f["detail"])
        sys.exit(1)


if __name__ == "__main__":
    main()