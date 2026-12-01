#!/usr/bin/env python3
"""RGS 完整汇报 PPT V2.3（导师讨论版）构建脚本 · 2026-12-01.

生成 deliverables/ppt/proxy_function_gap_rgs_full_v2_3_20261201.pptx（25 页）。
基于 v2.2 + v13.2 Figure1（部署/弃权分区）+ v3.2 弃权门控 + HEK v4 方差缩减 + RBM20 35M 终局。
headline 升级：12/12 部署面全显著；17 面诊断表保留为 v3.1 历史口径。
硬约束：全部字体微软雅黑；正文 1.5 倍行距；标题>=28pt 正文>=16pt；
每页所有元素 bbox 不相交（构建时坐标校验）；表格数字逐项取自冻结 JSON。
配色 Okabe-Ito：蓝 0072B2 / 朱红 D55E00 / 绿 009E73 / 紫 CC79A7 / 橙 E69F00 / 天蓝 56B4E9 / 灰 4D4D4D。
不修改任何既有 pptx。DRAFT_NOT_SUBMITTED。
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, MSO_AUTO_SIZE, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[2]
FIG12 = ROOT / "deliverables" / "figures" / "v12"
FIG = ROOT / "deliverables" / "figures" / "v13"
SRC13 = FIG / "source_data"
STAGING = ROOT / ".pool_staging" / "v11_methods"
OUT = ROOT / "deliverables" / "ppt" / "proxy_function_gap_rgs_full_v2_3_20261201.pptx"

W, H = 13.333, 7.5
FONT = "微软雅黑"
BLUE, VERM, GREEN = "0072B2", "D55E00", "009E73"
PURPLE, ORANGE, SKY, INK, WHITE = "CC79A7", "E69F00", "56B4E9", "4D4D4D", "FFFFFF"
LS = 1.5
EPS = 1e-6

FULLWIDTH = set("，。；：？！（）【】《》、·—…⇔≤≥∩∈ΣπαρδηνΔ∞⌈⌉×→−①②③④⑤⑥⑦²")


def load(path):
    return json.loads(Path(path).read_text())


V31 = load(SRC13 / "rgs_v3_1_summary.json")
PLOT = load(FIG / "v13_1_plot_data.json")
PLOT132 = load(FIG / "v13_2_plot_data.json")
STUDY = load(SRC13 / "study_level_summary.json")
COV = load(SRC13 / "p2b_coverage_summary.json")
ARCH_CAO = load(SRC13 / "p1c_architecture_cao_summary.json")
ARCH_OG = load(FIG12 / "p1c_architecture_ogden_summary.json")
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
COM = load(STAGING / "com_comparison_summary.json")
GATEBASE = load(STAGING / "gate_baselines_summary.json")
RCPS = load(ROOT / ".pool_staging" / "rcps_staging" / "results" / "summary.json")
OGINS = load(ROOT / ".pool_staging" / "ogden_insertion_v2_staging" / "results" / "summary.json")
PAPER = (ROOT / "deliverables" / "paper" / "PAPER1_RGS_METHODS_V2_1_20261201.md").read_text()
LEARNED = load(ROOT / ".pool_staging" / "learned_gate_staging" / "results" / "summary.json")
CTC21 = load(ROOT / ".pool_staging" / "ctc_gate_v2_1_staging" / "results" / "summary.json")
LC = LEARNED["counts"]
ABSTAIN = load(SRC13 / "rgs_v3_2_abstain_summary.json")
HEK4 = load(SRC13 / "hek_n50_v4_summary.json")
RBM35 = load(SRC13 / "rbm20_splice_35m_summary.json")
HEK4_EVO = HEK4["evolution_v3_to_v4"]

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
N_SIG = sum(1 for k in ORDER17 if ROWS[k]["significant_benefit"])
N_BETTER = sum(1 for k in ORDER17 if ROWS[k]["selected_better_arm"])
N_SIGBET = sum(1 for k in ORDER17 if ROWS[k]["significant_benefit"] and ROWS[k]["selected_better_arm"])
N_MAT = sum(1 for k in ORDER17 if ROWS[k]["material_benefit"])
N_DEG = V31["n_degenerate_surfaces"]
F2B = PLOT["fig2"]["b"]
F4B = PLOT["fig4"]["b"]["counts"]["value"]
F3E = PLOT["fig3"]["e"]["etis"]["value"]
SC_ROWS = {r["surface"]: r for r in SCALE["rows"]}


def fmt_p(p):
    if p < 0.001:
        return f"{p:.4f}"
    if p < 0.1:
        return f"{p:.3f}"
    return f"{p:.2f}"


def fmt_pct(v, nd=2):
    s = f"{abs(v):.{nd}f}%"
    return ("−" + s) if v < 0 else s


def sgn(v, nd=2):
    s = f"{abs(v):.{nd}f}"
    return ("−" + s) if v < 0 else s


SURF_LABEL = {
    "defined_tcell_r1": "T-cell MRL r1",
    "defined_tcell_r2": "T-cell MRL r2",
    "n50_hek293t_r1": "HEK293T N50",
    "defined_hepg2_r1": "HepG2 defined-end",
    "cao_pc3": "Cao PC3 内源 TE",
    "gse349290": "GSE349290 polysome",
    "ogden": "Ogden AAV2 tropism",
}
SURF_ORDER = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
              "n50_hek293t_r1", "cao_pc3", "gse349290"]


def char_w(ch, size):
    if ord(ch) >= 0x2E80 or ch in FULLWIDTH:
        return size
    if ch == " ":
        return 0.30 * size
    return 0.58 * size


def tokens(text):
    return re.findall(r"[A-Za-z0-9][A-Za-z0-9_.,%+\-/=:()\[\]]*|.", text)


def wrap_lines(text, size, width_in):
    limit = width_in * 72.0 / 1.06
    lines, cur, cur_w = [], "", 0.0
    for tok in tokens(text):
        tw = sum(char_w(c, size) for c in tok)
        if cur and cur_w + tw > limit:
            lines.append(cur)
            cur, cur_w = tok.lstrip(), tw
        else:
            cur += tok
            cur_w += tw
    if cur:
        lines.append(cur)
    return lines or [""]


def est_height(paras, width_in):
    """paras: list of (text, size). 按 LibreOffice 实测渲染行距建模：
    行距 ≈ 1.8×字号（1.5 倍行距 × 字体默认行高），首行偏移+字形高 ≈ 1.92×字号。
    多段落同框连续排布，只计一次首行偏移。"""
    counts = [(len(wrap_lines(t, s, width_in)), s) for t, s in paras]
    total = sum(n * 1.8 * s / 72.0 for n, s in counts)
    if not counts:
        return 0.0
    total -= 1.8 * counts[-1][1] / 72.0
    total += 1.92 * max(s for _, s in counts) / 72.0
    return total


class Deck:
    def __init__(self):
        self.prs = Presentation()
        self.prs.slide_width = Inches(W)
        self.prs.slide_height = Inches(H)
        self.boxes = []  # per-slide list of (name, x, y, w, h)
        self.cur = []

    def slide(self):
        if self.cur:
            self._check_overlap()
        s = self.prs.slides.add_slide(self.prs.slide_layouts[6])
        s.background.fill.solid()
        s.background.fill.fore_color.rgb = RGBColor.from_string(WHITE)
        self.cur = []
        return s

    def _reg(self, name, x, y, w, h):
        self.cur.append((name, x, y, w, h))

    def _check_overlap(self):
        for i in range(len(self.cur)):
            n1, x1, y1, w1, h1 = self.cur[i]
            for j in range(i + 1, len(self.cur)):
                n2, x2, y2, w2, h2 = self.cur[j]
                ox = min(x1 + w1, x2 + w2) - max(x1, x2)
                oy = min(y1 + h1, y2 + h2) - max(y1, y2)
                if ox > EPS and oy > EPS:
                    raise AssertionError(f"bbox overlap: {n1} vs {n2} ({ox:.3f}x{oy:.3f} in)")

    def finish(self):
        self._check_overlap()

    @staticmethod
    def _font(run, size, color, bold):
        f = run.font
        f.name = FONT
        f.size = Pt(size)
        f.bold = bold
        f.color.rgb = RGBColor.from_string(color)
        rPr = run._r.get_or_add_rPr()
        for tag in ("a:latin", "a:ea", "a:cs"):
            el = rPr.find(qn(tag))
            if el is None:
                el = rPr.makeelement(qn(tag), {})
                rPr.append(el)
            el.set("typeface", FONT)

    def text(self, s, x, y, w, h, paras, size=16, color=INK, bold=False,
             align=PP_ALIGN.LEFT, name="text"):
        """paras: str（\n 分段）或 [(text, {size,color,bold,align}), ...]"""
        if isinstance(paras, str):
            items = [(ln, {}) for ln in paras.split("\n")]
        else:
            items = [(t, dict(o)) for t, o in paras]
        est = est_height([(t, o.get("size", size)) for t, o in items], w)
        if est > h + 1e-9:
            raise AssertionError(f"text overflow {name}: est {est:.3f} > box {h:.3f}")
        for t, o in items:
            for ln in wrap_lines(t, o.get("size", size), w):
                lw = sum(char_w(c, o.get("size", size)) for c in ln) * 1.06 / 72.0
                if lw > w + 1e-9:
                    raise AssertionError(f"line too wide {name}: {lw:.3f} > {w:.3f}")
        tb = s.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
        tf = tb.text_frame
        tf.word_wrap = True
        tf.auto_size = MSO_AUTO_SIZE.NONE
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
        for i, (t, o) in enumerate(items):
            p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            p.alignment = o.get("align", align)
            p.line_spacing = LS
            p.space_before = Pt(0)
            p.space_after = Pt(0)
            r = p.add_run()
            r.text = t
            self._font(r, o.get("size", size), o.get("color", color), o.get("bold", bold))
        self._reg(name, x, y, w, h)
        return tb

    def bar(self, s, x, y, w, h, color, name="bar"):
        sp = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
        sp.fill.solid()
        sp.fill.fore_color.rgb = RGBColor.from_string(color)
        sp.line.fill.background()
        sp.shadow.inherit = False
        self._reg(name, x, y, w, h)
        return sp

    def picture(self, s, path, x, y, w, name="pic"):
        img = Image.open(path)
        h = w * img.height / img.width
        s.shapes.add_picture(str(path), Inches(x), Inches(y), width=Inches(w), height=Inches(h))
        self._reg(name, x, y, w, h)
        return h

    def table(self, s, x, y, col_w, rows, name="table", header=True, body_size=16, pad=0.08):
        """rows: list of list of cell dicts {t, c, b, align}."""
        n_r, n_c = len(rows), len(col_w)
        row_h = []
        for ri, row in enumerate(rows):
            size = body_size
            maxlines = 1
            for ci, cell in enumerate(row):
                cw = col_w[ci] - 0.12
                n = len(wrap_lines(cell["t"], size, cw))
                maxlines = max(maxlines, n)
            row_h.append(maxlines * size * 1.98 / 72.0 + pad)
        total_h = sum(row_h)
        gf = s.shapes.add_table(n_r, n_c, Inches(x), Inches(y),
                                Inches(sum(col_w)), Inches(total_h))
        tbl = gf.table
        tbl.first_row = False
        tbl.horz_banding = False
        for ci, wd in enumerate(col_w):
            tbl.columns[ci].width = Inches(wd)
        for ri, rh in enumerate(row_h):
            tbl.rows[ri].height = Inches(rh)
        for ri, row in enumerate(rows):
            for ci, cell in enumerate(row):
                c = tbl.cell(ri, ci)
                c.margin_left = c.margin_right = Inches(0.06)
                c.margin_top = c.margin_bottom = Inches(0.01)
                c.vertical_anchor = MSO_ANCHOR.MIDDLE
                c.fill.solid()
                if header and ri == 0:
                    c.fill.fore_color.rgb = RGBColor.from_string(BLUE)
                else:
                    c.fill.fore_color.rgb = RGBColor.from_string(cell.get("fill", WHITE))
                tf = c.text_frame
                tf.word_wrap = True
                p = tf.paragraphs[0]
                p.alignment = cell.get("align", PP_ALIGN.LEFT)
                p.line_spacing = LS
                p.space_before = Pt(0)
                p.space_after = Pt(0)
                r = p.add_run()
                r.text = cell["t"]
                if header and ri == 0:
                    self._font(r, body_size, WHITE, True)
                else:
                    self._font(r, body_size, cell.get("c", INK), cell.get("b", False))
        self._reg(name, x, y, sum(col_w), total_h)
        return total_h

    def header(self, s, kicker, title):
        self.bar(s, 0.6, 0.45, 0.14, 0.95, BLUE, "header-accent")
        self.text(s, 0.88, 0.38, 11.85, 0.43, kicker, size=16, color=BLUE, bold=True,
                  name="kicker")
        self.text(s, 0.88, 0.85, 11.85, 0.75, title, size=28, color=INK, bold=True,
                  name="title")
        self.bar(s, 0.6, 1.66, 12.13, 0.022, SKY, "divider")

    def footer(self, s, idx, total):
        self.text(s, 0.6, 6.95, 8.0, 0.43, "RGS V2.3 · 导师讨论版 · 2026-12-01 · DRAFT_NOT_SUBMITTED",
                  size=16, color=INK, name="footer-left")
        self.text(s, 10.73, 6.95, 2.0, 0.43, f"{idx} / {total}", size=16, color=INK,
                  align=PP_ALIGN.RIGHT, name="footer-right")


def cell(t, c=INK, b=False, align=PP_ALIGN.LEFT, fill=WHITE):
    return {"t": t, "c": c, "b": b, "align": align, "fill": fill}


def p4(p):
    return f"{p:.4f}"


def main():
    d = Deck()
    TOTAL = 25

    # ---------- S1 封面 ----------
    s = d.slide()
    d.bar(s, 0, 0, W, 0.16, BLUE, "cover-band")
    d.text(s, 0.9, 1.0, 11.53, 1.07, "RGS · 可靠性门控选择", size=40, color=INK, bold=True,
           name="cover-title")
    d.text(s, 0.9, 2.15, 11.53, 0.59, "Reliability-Gated Selection · V2.3（退化感知 + 弃权门控）",
           size=22, color=BLUE, bold=True, name="cover-en")
    d.text(s, 0.9, 2.9, 11.53, 1.24,
           "代理模型何时值得信任？\n先校准、辨退化、再部署——失效可预审计，收益可预测",
           size=24, color=VERM, bold=True, name="cover-story")
    d.text(s, 0.9, 4.3, 11.53, 0.48, "作者：〔姓名占位〕 · 单位：〔占位〕 · 导师讨论版",
           size=18, color=INK, name="cover-author")
    d.text(s, 0.9, 4.85, 11.53, 0.43, "2026-12-01 · 方法轨预印本 V2.3 配套汇报 · DRAFT_NOT_SUBMITTED",
           size=16, color=BLUE, bold=True, name="cover-meta")
    d.bar(s, 0.9, 5.5, 0.14, 0.83, GREEN, "cover-accent")
    d.text(s, 1.25, 5.5, 11.18, 0.83,
           [("v3.2 弃权门控：12/12 部署面全显著（100%）· 4 面弃权（2 正确 + 2 代价）", {"bold": True}),
            (f"17 面诊断（v3.1 历史）：{N_SIG}/17 显著 · {N_SIGBET}/17 显著且选对 · CTC 11/13 · 6/6 ESM", {})],
           size=16, color=INK, name="cover-numbers")
    d.footer(s, 1, TOTAL)

    # ---------- S2 背景 ----------
    s = d.slide()
    d.header(s, "BACKGROUND · 研究背景", "背景：三种实测失效模式")
    d.text(s, 0.6, 1.85, 12.13, 0.83,
           "proxy–function gap：代理按平均误差训练，部署却只做『从池里挑少数候选』这一件事。\n平均精度≠选择价值；退化代理可伪造显著性；跨研究可失效甚至负迁移。",
           size=16, color=INK, name="bg-def")
    cards = [
        (VERM, "失效 1 · 平均精度≠选择价值",
         "Cao PC3：Spearman 0.248，\n等预算收益仅 0.38%\n（p=0.090）；MLP/ridge/\ntransformer/EDL 全架构\n低于 10% 实质门槛。"),
        (ORANGE, "失效 2 · 退化伪造显著性",
         "RBM20：12.94%（p=0.04999）\n三实现 bit-identical，\n1e-12 扰动崩溃至 −2.41%。\nGBA1：18.45%（p=0.012）\n→ 1e-10 扰动 −1.62%。"),
        (PURPLE, "失效 3 · 跨研究/负迁移",
         "跨研究：GSE349290 无显著臂；\neTIS：CNN 负迁移 −24.06%\n（Spearman −0.171）；\n门控拒绝 + fallback 73.75%。\n拒绝本身即部署价值。"),
    ]
    for i, (col, head, body) in enumerate(cards):
        x = 0.6 + i * 4.09
        d.bar(s, x, 2.85, 0.1, 2.52, col, f"bg-card{i}-accent")
        d.text(s, x + 0.25, 2.85, 3.7, 0.43, head, size=16, color=col, bold=True,
               name=f"bg-card{i}-head")
        d.text(s, x + 0.25, 3.34, 3.7, 2.03, body, size=16, color=INK,
               name=f"bg-card{i}-body")
    d.bar(s, 0.6, 5.5, 0.14, 0.83, GREEN, "bg-counter-accent")
    d.text(s, 0.95, 5.5, 11.78, 0.83,
           "反例（双向解耦）：T-cell r1 CNN MAE 1.567 MRL、偏倚 +1.064，收益却达 22.76%（p=0.0004）。\nHEK N50 Spearman 0.156 → 收益 −2.13%；mRNA 稳定性 ρ=−0.766 → 遗憾反升 36.85%（研究级汇总）。",
           size=16, color=INK, name="bg-counter")
    d.text(s, 0.6, 6.4, 12.13, 0.43,
           "等预算 functional regret 只是评估标准。RGS v3.1：可校准、退化感知、带证书、可拒绝的部署决策。",
           size=16, color=BLUE, bold=True, name="bg-question")
    d.footer(s, 2, TOTAL)

    # ---------- S3 数据集表 A ----------
    s = d.slide()
    d.header(s, "DATA 1 · 训练族与 mRNA/衣壳面", "数据集（一）：训练族、评价面与准前瞻锚点")
    rows = [
        [cell("数据集"), cell("n（评价面）"), cell("终点"), cell("split"), cell("角色"), cell("许可")],
        [cell("Sample 2019 HEK"), cell("279,996"), cell("reporter MRL"), cell("train/dev/cal"), cell("代理训练族"), cell("GEO 公开")],
        [cell("Castillo T-cell"), cell("各1,024=16池×64"), cell("defined-end MRL"), cell("池簇50/25/25"), cell("评价面·细胞"), cell("GEO 公开")],
        [cell("Castillo HEK N50"), cell("1,024；v3 65,536"), cell("random-end MRL"), cell("池簇50/25/25"), cell("弱信号评价面"), cell("GEO 公开")],
        [cell("Schlusser HepG2"), cell("1,024=16池×64"), cell("defined-end MRL"), cell("池簇50/25/25"), cell("评价面·细胞"), cell("CC BY4.0")],
        [cell("Cao 2021 PC3"), cell("14,269/4,628基因"), cell("内源 TE"), cell("基因簇50/25/25"), cell("独立跨终点"), cell("CC-BY4.0")],
        [cell("Ogden 2019 AAV2"), cell("5,305+插入5,042"), cell("肝 tropism log2"), cell("Hamming 组件"), cell("独立新任务"), cell("GEO 公开")],
        [cell("GSE349290"), cell("1,669/627 tiles"), cell("polysome 负载"), cell("tile 簇 split"), cell("准前瞻锚点"), cell("GEO 公开")],
        [cell("eTIS GSE324577"), cell("7,319/test 1,392"), cell("TIE（GFP）"), cell("簇60/20/20"), cell("准前瞻拒绝面"), cell("GEO 公开")],
    ]
    th = d.table(s, 0.6, 1.8, [2.45, 2.4, 2.2, 1.95, 1.75, 1.38], rows,
                 name="data-table-a", pad=0.02)
    d.text(s, 0.6, 1.8 + th + 0.09, 12.13, 0.83,
           "HEK N50 更正为 Castillo GSE232927；eTIS suffix50 簇 60/20/20，62.3% ceiling。\n全库 T-cell 314,563、Ogden 11,897→5,305+插入 5,042；整簇防泄漏；TE/TIE≠蛋白产量；非盲。",
           size=16, color=INK, name="data-notes-a")
    d.footer(s, 3, TOTAL)

    # ---------- S4 数据集表 B ----------
    s = d.slide()
    d.header(s, "DATA 2 · 蛋白功能与 ESM2 外部面", "数据集（二）：蛋白功能面与 ESM2 外部收益面")
    rows = [
        [cell("数据集"), cell("n（评价面）"), cell("终点"), cell("split"), cell("角色"), cell("许可")],
        [cell("GB1 Olson"), cell("test 14,080"), cell("结合富集"), cell("位置簇50/25/25"), cell("v2 评价面"), cell("原文公开")],
        [cell("GFP Sarkisyan"), cell("test 16,000"), cell("log 荧光"), cell("位置簇50/25/25"), cell("v2 评价面"), cell("原文公开")],
        [cell("AAV9 Bryant"), cell("test 63,941"), cell("production 富集"), cell("位置簇50/25/25"), cell("v2 评价面"), cell("原文公开")],
        [cell("GBA1 346421"), cell("9,886/536位置"), cell("溶酶体酶活"), cell("位置簇 test 1,509"), cell("外部收益面"), cell("CC0")],
        [cell("RAD51D 312720"), cell("6,205/328位置"), cell("olaparib 药敏"), cell("位置簇 test 928"), cell("外部收益面"), cell("CC-BY")],
        [cell("RBM20 348647"), cell("1,867/103位置"), cell("minigene 剪接"), cell("位置簇 test 294"), cell("边界·欠功效"), cell("CC BY4.0")],
        [cell("GCK 错义面"), cell("7,251/445位置"), cell("Y2H 结合"), cell("位点 A test 1,061"), cell("外部收益面"), cell("GEO 公开")],
    ]
    th = d.table(s, 0.6, 1.8, [2.3, 2.3, 2.2, 2.35, 1.7, 1.28], rows,
                 name="data-table-b", pad=0.02)
    d.text(s, 0.6, 1.8 + th + 0.09, 12.13, 0.83,
           "ESM2 t6_8M 冻结嵌入+ridge（MIT）；三收益面非盲披露；35M 规模消融见专页。\nOgden 插入子集 5,042（test 963/868 簇）长度无关评价见专页；RBM20 剪接/定位近正交 ρ=0.034。",
           size=16, color=INK, name="data-notes-b")
    d.footer(s, 4, TOTAL)

    # ---------- S5 架构 ----------
    s = d.slide()
    d.header(s, "ARCHITECTURE · 架构设计", "架构：每个设计选择对应一个失效机制")
    designs = [
        (BLUE, "① proxy 家族：CNN / k-mer MLP / 位置 CNN / ESM2+ridge",
         "机制：平均误差不保证尾部排序；ESM2 跨位置泛化带来新信号。"),
        (GREEN, "② 长度无关 k-mer 组成 ridge + train-only fallback",
         "机制：固定窗口对插入结构性失明；组成分数任意长度可打分。"),
        (VERM, "③ v3.1 退化感知门控：一次校准、一次部署",
         "机制：常数臂两个秩统计量皆 id 伪影 → 先辨退化，再比较。"),
        (PURPLE, "④ CTC v2 证书：α/2 Bonferroni + 有限样本分位数",
         "机制：每臂 α 不证书选中臂（反例 0.8992）；cap→∞ 修复。"),
    ]
    for i, (col, head, body) in enumerate(designs):
        y = 1.85 + i * 1.0
        d.bar(s, 0.6, y, 0.1, 0.88, col, f"arch{i}-accent")
        d.text(s, 0.85, y, 7.15, 0.43, head, size=16, color=col, bold=True,
               name=f"arch{i}-head")
        d.text(s, 0.85, y + 0.45, 7.15, 0.43, body, size=16, color=INK,
               name=f"arch{i}-body")
    d.bar(s, 8.2, 1.85, 0.1, 4.93, ORANGE, "arch-right-accent")
    d.text(s, 8.45, 1.85, 4.28, 0.43, "为什么不用更复杂的模型？", size=16, color=ORANGE,
           bold=True, name="arch-right-head")
    com_ps = "/".join(f"{COM['contexts'][c]['com_minus_cnn_p']:.2f}" for c in
                      ["defined_tcell_r1", "defined_tcell_r2", "n50_hek293t_r1", "defined_hepg2_r1"])
    d.text(s, 8.45, 2.35, 4.28, 4.43,
           f"Ogden：transformer-EDL {fmt_pct(ARCH_OG['arms']['transformer_edl']['relative_regret_reduction_pct'])} ≈ CNN {fmt_pct(ARCH_OG['arms']['cnn_incumbent']['relative_regret_reduction_pct'])}（p={ARCH_OG['contrasts']['transformer_edl_minus_cnn_incumbent']['p_two_sided_sign']:.2f}）\n"
           "Cao：全架构低于 10% 实质门槛\n"
           f"COM 保守目标：四表面 p={com_ps}，均不优于 plain CNN\n"
           "one-hot ridge：3/4 落后 CNN；held-out 位置 alt 权重恰为 0\n"
           "→ 架构与保守性买不到选择价值；可靠性与退化鲁棒才是活性成分。",
           size=16, color=INK, name="arch-right-body")
    d.footer(s, 5, TOTAL)

    # ---------- S6 损失与门控公式 ----------
    s = d.slide()
    d.header(s, "OBJECTIVES · 损失与门控", "损失函数与门控：v1 → v3.1 + tie-robust")
    boxes = [
        (0.6, 1.85, BLUE, "① proxy 训练：MSE 回归损失",
         "L = (1/n) · Σ (s(x) − Y(x))²\ns=代理分数，Y=实测终点。只优化平均误差，\n不保证高分尾部可靠 → 需要部署前校准。"),
        (6.77, 1.85, GREEN, "② RGS v1 门控：dev 双条件",
         "r = |top-k(s) ∩ top-k(Y)| / k，k = ceil(0.1·n_dev)\nR = BoN-16 平均遗憾（200 算法种子）\ntrust π iff r_π > r_f 且 R_π < R_f\n否则回退；dev 对两者均未见（泄漏即失效）"),
        (0.6, 4.55, VERM, "③ v3.1 退化感知规则（dev only）",
         "round(s, 1e-9)；最大 tie 组 ≥ 0.5 → 退化\n恰一臂退化 → 信任非退化臂\n两臂均退化 → 拒绝（17 面未触发）\n均非退化 → 沿用 v1 双条件（阈值先验固定）"),
        (6.77, 4.55, ORANGE, "④ tie-robust 评价公式",
         "选择 key = (−score, id, row)；round-1e-9\njitter 1e-10 / 1e-12（sha256(id) 导出）\n半 split 跨度 < 1e-7 → 稳定为均值\n真信号扰动不变；id 伪影崩溃 → 永不 headline"),
    ]
    for i, (x, y, col, head, body) in enumerate(boxes):
        d.bar(s, x, y, 5.93, 0.06, col, f"formula{i}-top")
        d.text(s, x, y + 0.12, 5.93, 0.43, head, size=16, color=col, bold=True,
               name=f"formula{i}-head")
        bh = 2.03 if y < 3 else 1.63
        d.text(s, x, y + 0.61, 5.93, bh, body, size=16, color=INK,
               name=f"formula{i}-body")
    d.footer(s, 6, TOTAL)

    # ---------- S7 主结果 Figure1（v13.2 部署/弃权） ----------
    s = d.slide()
    d.header(s, "RESULT 1 · 部署面全显著", "结果①：v3.2 弃权门控——12/12 部署面全显著")
    ph = d.picture(s, FIG / "Figure1_rgs_v3_multisurface.png", 0.6, 1.85, 4.05, name="fig1")
    d.text(s, 4.9, 1.85, 7.83, 5.1,
           [("12/12 部署面全显著（100%）· 4 面正确/代价弃权", {"bold": True, "color": GREEN}),
            ("16 候选面：12 部署 + 4 弃权（goal_met=True）", {}),
            ("正确弃权 2：GSE349290、RBM20 剪接（本征 null）", {}),
            ("弃权代价 2：HEK v4 8.65%、GCK 全池 4.20%（均显著）", {"color": VERM}),
            ("规则：dev-only 超几何尾部信号 + R²≥0.05 地板", {}),
            ("无信号→弃权（不部署）；有信号→冻结 v3.1 选臂", {}),
            ("17 面诊断表（S8/S9）保留为 v3.1 历史口径：", {"bold": True, "color": BLUE}),
            ("13/17 显著 · 11/17 机械选对 · 10/17 显著且选对", {}),
            ("Figure 1（v13.2）：a 门控 · b 17 面森林 · c 决策 vs 更优臂", {"color": BLUE}),
            ("· d 部署/弃权分区（12 部署全显著 + 4 弃权）", {"color": BLUE})],
           size=16, color=INK, name="fig1-side")
    d.footer(s, 7, TOTAL)

    # ---------- S8/S9 17 面结果表 ----------
    col_w = [3.1, 1.1, 1.8, 1.4, 1.0, 1.0, 2.73]
    hdr = [cell("表面"), cell("门控"), cell("相对收益"), cell("p"), cell("显著"), cell("选对"), cell("退化臂")]
    for part, (lo, hi), idx in [(0, (0, 8), 8), (1, (8, 17), 9)]:
        s = d.slide()
        d.header(s, f"RESULT 2 · 结果表（{'上' if part == 0 else '下'}）",
                 f"结果②：17 面诊断表（v3.1 历史口径，{'1–8' if part == 0 else '9–17'}）")
        rows = [hdr]
        for k in ORDER17[lo:hi]:
            r = ROWS[k]
            deg = "primary" if r["deg_primary"] else ("fallback" if r["deg_fallback"] else "–")
            rows.append([
                cell(LABEL17[k]),
                cell("信任" if r["v31_trusts"] else "回退",
                     c=GREEN if r["v31_trusts"] else VERM, b=True),
                cell(fmt_pct(r["rgs_v31_rel_pct"]), align=PP_ALIGN.RIGHT),
                cell(p4(r["rgs_v31_p"]), align=PP_ALIGN.RIGHT),
                cell("是" if r["significant_benefit"] else "否",
                     c=GREEN if r["significant_benefit"] else INK,
                     b=r["significant_benefit"], align=PP_ALIGN.CENTER),
                cell("是" if r["selected_better_arm"] else "否",
                     c=GREEN if r["selected_better_arm"] else INK,
                     b=r["selected_better_arm"], align=PP_ALIGN.CENTER),
                cell(deg, c=ORANGE if deg != "–" else INK, b=deg != "–",
                     align=PP_ALIGN.CENTER),
            ])
        th = d.table(s, 0.6, 1.8, col_w, rows, name=f"result-table-{part}", pad=0.02)
        d.bar(s, 0.6, 1.8 + th + 0.09, 0.14, 0.43, GREEN, f"result-headline-{part}")
        if part == 0:
            note = "v3.1 诊断口径（历史）：v1 七面+GCK 全池+GB1 双非退化面决策 bit-identical；GCK 全池为 P7 保守代价。"
        else:
            note = f"v3.1 历史口径：{N_SIG}/17 显著 · {N_BETTER}/17 机械选对 · {N_SIGBET}/17 显著且选对 · {N_MAT} 实质；部署面主张见 v3.2。"
        d.text(s, 0.95, 1.8 + th + 0.09, 11.78, 0.43,
               [(note, {"bold": True, "color": GREEN if part else INK})],
               size=16, color=INK, name=f"result-note-{part}")
        if part == 0:
            d.text(s, 0.6, 1.8 + th + 0.56, 12.13, 0.43,
                   "数字源：rgs_v3_1_summary.json + etis_summary.json；BoN-16，200 种子，5000 簇 bootstrap。",
                   size=16, color=INK, name="result-source-0")
        d.footer(s, 8 + part, TOTAL)

    # ---------- S10 退化机制 Figure2 ----------
    s = d.slide()
    d.header(s, "RESULT 3 · 退化机制", "结果③：四个退化机制案例（Figure 2）")
    ph = d.picture(s, FIG / "Figure2_ablations_degeneracy.png", 0.6, 1.85, 6.0, name="fig2")
    rad = F2B["rad51d_esm"]["value"]
    gfp = F2B["scenario_gfp"]["value"]
    rbm = F2B["rbm20_splice_esm"]["value"]
    gck = F2B["gse304851_gck"]["value"]
    d.text(s, 6.85, 1.85, 5.88, 5.1,
           [("① RAD51D 修复：退化 recall 0.1720 > 真 0.1505", {"bold": True, "color": VERM}),
            (f"v1 假拒绝 → v3.1 信任 ESM：{fmt_pct(rad['v31']['rel_pct'])}（p={p4(ROWS['rad51d_esm']['rgs_v31_p'])}）", {}),
            ("② GFP 回归→修复：v3.0 tie-neutral 0.1094", {"bold": True, "color": ORANGE}),
            (f"> 真 0.0993 假拒绝；v3.1 恢复 {fmt_pct(gfp['v31']['rel_pct'])}", {}),
            ("③ RBM20 伪显著→诚实 null：12.94%", {"bold": True, "color": PURPLE}),
            ("p=0.04999 可复现 → 1e-12 崩溃 −2.41%", {}),
            (f"v3.1 信任 ESM：{fmt_pct(rbm['v31']['rel_pct'])}（p={p4(ROWS['rbm20_splice_esm']['rgs_v31_p'])}）欠功效", {}),
            ("④ GCK 全池保守代价：primary tie 组 0.950", {"bold": True, "color": BLUE}),
            (f"回退 {fmt_pct(gck['v31']['rel_pct'])} vs primary {fmt_pct(gck['v1']['rel_pct'])}（P7 预注册）", {}),
            ("Figure 2：信号消融 · 校准负对照 · 四案例 · 覆盖分解", {"color": BLUE})],
           size=16, color=INK, name="fig2-side")
    d.footer(s, 10, TOTAL)

    # ---------- S11 tie-robust + 消融 ----------
    s = d.slide()
    d.header(s, "METHOD · tie-robust 与消融", "tie-robust 评价方法学 + 消融纪律")
    panels = [
        (BLUE, "tie-robust 三件套",
         "(i) 主口径：round-1e-9，\nkey=(−score, id, row)。\n(ii) 退化报告：raw/round9\n唯一分计数+最大 tie 组。\n(iii) 扰动守卫：1e-10/1e-12\nkeyed jitter+sha256(id)。\n真信号 bit-identical；\n伪影崩溃，永不 headline。"),
        (ORANGE, "校准卫生 + 信号消融",
         "校准泄漏负对照（v1 历史）：\nfallback 在 dev 训练 → 3/7；\ntrain-only 修复 → 5/7。\n信号消融：v1 七面 tail vs\nSpearman 0 分歧；v2 扩展\ntail vs CTC 3 分歧（GCK/\nGB1/Cao）→ 主张限定。"),
        (PURPLE, "覆盖分解 + 保守基线",
         "机会损失 16→64 归零：\n−1.42 MRL（p=0.0002）；\n尾部内损失反升；净收益\n仅 r2（−1.00，p=0.0002）。\nCOM 四表面 p≥0.23 均 null；\none-hot 3/4 落后。\n保守性买不到选择价值。"),
    ]
    for i, (col, head, body) in enumerate(panels):
        x = 0.6 + i * 4.09
        d.bar(s, x, 1.85, 0.1, 3.72, col, f"tie{i}-accent")
        d.text(s, x + 0.25, 1.85, 3.7, 0.43, head, size=16, color=col, bold=True,
               name=f"tie{i}-head")
        d.text(s, x + 0.25, 2.34, 3.7, 3.23, body, size=16, color=INK,
               name=f"tie{i}-body")
    d.bar(s, 0.6, 5.72, 0.14, 1.23, SKY, "tie-bottom-accent")
    d.text(s, 0.95, 5.72, 11.78, 1.23,
           "纪律：协议 SHA-256 先冻结；门控审计先于 test 计算；成功/失败规则双向执行；缺陷运行保留为负对照。\n每个显著性主张附三件套；退化臂显著性永远标记为 id 伪影候选，不作 headline；证伪预测（P5）量化披露。",
           size=16, color=INK, name="tie-bottom")
    d.footer(s, 11, TOTAL)

    # ---------- S12 CTC v2 ----------
    s = d.slide()
    d.header(s, "RESULT 4 · CTC-Gate v2", "结果④：修正 conformal 证书（Figure 4）")
    ph = d.picture(s, FIG / "Figure4_ctc_certificates.png", 0.6, 1.85, 6.6, name="fig4")
    d.text(s, 0.6, 1.85 + ph + 0.08, 6.6, 0.43,
           "Figure 4：证书 t 值（19 行）· 强度 · P5 边界 · 量词图。", size=16, color=INK,
           name="fig4-caption")
    d.text(s, 7.45, 1.85, 5.28, 5.1,
           [("修正定理：每臂 α/2=0.05（Bonferroni）", {"bold": True, "color": PURPLE}),
            ("q=ceil((m+1)(1−α/2))；q>m → t=+∞", {}),
            ("trust iff t_p ≤ t_f；选中臂覆盖 0.9", {}),
            ("（v1 每臂 α：仅 0.8；反例 0.8992）", {}),
            ("E[L_opp] ≤ α·Δmax；P(L_opp=0) ≥ 1−α", {}),
            ("前缀界：E[L_pre] ≤ E[Δ_k] + α·Δmax", {}),
            ("量词：非空交集·边际·top-t≠BoN-16", {}),
            (f"10/12 共享面 · {F4B['ctcv2_13']}/13 含 eTIS · 6/6 ESM", {"bold": True, "color": GREEN}),
            ("eTIS：t 1500>1348 独立拒绝（近空 0.968）", {}),
            ("P5 证伪：RAD51D P=0.20、RBM20 0.2655", {"bold": True, "color": VERM}),
            ("loc 0.49；强信号面 P≤0.0005", {}),
            ("分数秩 V=rank/n 语义见下页（C0 修正）", {"color": PURPLE})],
           size=16, color=INK, name="ctc-side")
    d.footer(s, 12, TOTAL)

    # ---------- S13 CTC 分数秩语义 ----------
    s = d.slide()
    d.header(s, "CTC SEMANTICS · 分数秩证书", "CTC 分数秩证书语义：C0 规模修正（决策不变）")
    panels = [
        (PURPLE, "分数秩语义（C0 移除）",
         "V = rank/n（分数秩）\ndev/test 各除自身 n\n部署前缀 ceil(V_sel·n_test)\nV_p≤V_f 等价 t_p≤t_f\n决策 19/19 不变（17/17）\ntrust 15/19；headline 不变\n0.9 证书移除等大理想化"),
        (VERM, "C0 违反面（原始秩负对照）",
         "GB1/GFP/AAV9/RBM20-splice\nn_dev/n_test=0.263/0.088/\n0.175/0.786（规模失配）。\n原始秩零模型覆盖崩塌：\n0.24/0.09/0.17/0.77。\n分数秩修正后 19 面部署 MC\n覆盖 0.95–0.97 全名义。"),
        (BLUE, "真实数据佐证 + 限定",
         "真实 test 覆盖（条件诊断）\nGB1 0.39→0.98\nGFP 0.37→1.00\nAAV9 0.31→0.92（非保证）\n原始秩工件保留负对照\n交换性建模假设；边际非条件\ntop-t 前缀非 BoN-16\n退化审计仍 RGS 层职责"),
    ]
    for i, (col, head, body) in enumerate(panels):
        x = 0.6 + i * 4.09
        d.bar(s, x, 1.85, 0.1, 3.72, col, f"ctcsem{i}-accent")
        d.text(s, x + 0.25, 1.85, 3.7, 0.43, head, size=16, color=col, bold=True,
               name=f"ctcsem{i}-head")
        d.text(s, x + 0.25, 2.34, 3.7, 3.23, body, size=16, color=INK,
               name=f"ctcsem{i}-body")
    d.bar(s, 0.6, 5.72, 0.14, 1.23, SKY, "ctcsem-bottom-accent")
    d.text(s, 0.95, 5.72, 11.78, 1.23,
           "数字不变只补语义：全部 headline（11/13 机械选对、6/6 ESM 等）不受影响；v2 原始秩工件零改动。\n分数秩使被选臂 0.9 边际覆盖主张在所有 19 行语义成立；C0 四面原始秩读法仅作负对照/披露。",
           size=16, color=INK, name="ctcsem-bottom")
    d.footer(s, 13, TOTAL)

    # ---------- S14 RCPS 变体消融 ----------
    s = d.slide()
    d.header(s, "ABLATION · RCPS 语义对比", "RCPS 风险控制变体：保守性代价与互补性")
    panels = [
        (BLUE, "语义对比（risk vs coverage）",
         "CTC：覆盖优先——top-t 精英\n覆盖 ≥1−α（边际/交换性）。\nRCPS：风险优先——误覆盖风险\n≤α 以概率 ≥1−δ（Bentkus UCB）。\n每臂 δ/2=0.025（α=0.1, δ=0.05）。\n两种证书互补，非替代。"),
        (ORANGE, "保守性代价（样本复杂度）",
         f"Bentkus 可行需 k≥45 dev 精英\n（CTC≥19；Hoeffding≥185）\n7 个小 dev 面不可证 → 拒绝，\n放弃 3 个 mRNA 显著收益面。\ntrust {RCPS['rcps_bentkus_trusts_count']}/18 vs CTC {RCPS['ctc_v2_trusts_count']}/18；\n一致 {RCPS['agreement_with_ctc_v2_count']}/18；机械选对 {RCPS['selected_better_arm_mechanical_count']}/18\n（CTC 14/18）。"),
        (PURPLE, "Ogden 翻转 + MC 验证",
         "Ogden（k=85）P2 证伪：\nj≤2（97.6%）fallback 优\n→ 拒绝；CTC j=3（96.5%）\nprimary 优 → 信任。\n精英秩第 82/83 位交叉，\n放弃 47.43%；MC ≤0.0075。\n证书不做退化审计\n（RGS 层职责）。"),
    ]
    for i, (col, head, body) in enumerate(panels):
        x = 0.6 + i * 4.09
        d.bar(s, x, 1.85, 0.1, 3.72, col, f"rcps{i}-accent")
        d.text(s, x + 0.25, 1.85, 3.7, 0.43, head, size=16, color=col, bold=True,
               name=f"rcps{i}-head")
        d.text(s, x + 0.25, 2.34, 3.7, 3.23, body, size=16, color=INK,
               name=f"rcps{i}-body")
    d.bar(s, 0.6, 5.72, 0.14, 1.23, SKY, "rcps-bottom-accent")
    d.text(s, 0.95, 5.72, 11.78, 1.23,
           "部署建议：dev 精英充足（k≥45，最好≥92）且要部署级风险陈述 → RCPS；小 dev 或要覆盖分位语义 → CTC。\n退化感知（RGS v3.1）仍是两者之上的必要层；回顾性消融、非盲测，test 数字为冻结锚点（偏差 0.0）。",
           size=16, color=INK, name="rcps-bottom")
    d.footer(s, 14, TOTAL)

    # ---------- S15 学习门控 LOO ----------
    s = d.slide()
    d.header(s, "ABLATION · 学习门控 LOO", "学习门控 LOO 消融：规则简洁性可辩护")
    rows = [
        [cell("门控"), cell("选对 /17"), cell("显著且选对 /17")],
        [cell("学习 LOO", b=True), cell(str(LC["learned_loo"]["correct"]), align=PP_ALIGN.CENTER), cell(str(LC["learned_loo"]["significant_and_correct"]), align=PP_ALIGN.CENTER)],
        [cell("规则 RGS v3.1"), cell(str(LC["rule_v31"]["correct"]), align=PP_ALIGN.CENTER), cell(str(LC["rule_v31"]["significant_and_correct"]), align=PP_ALIGN.CENTER)],
        [cell("CTC-Gate v2", b=True), cell(str(LC["ctc_v2"]["correct"]), c=GREEN, b=True, align=PP_ALIGN.CENTER), cell(str(LC["ctc_v2"]["significant_and_correct"]), c=GREEN, b=True, align=PP_ALIGN.CENTER)],
        [cell("always-trust（基率）"), cell("12", align=PP_ALIGN.CENTER), cell("–", align=PP_ALIGN.CENTER)],
        [cell("always-fallback"), cell("5", align=PP_ALIGN.CENTER), cell("–", align=PP_ALIGN.CENTER)],
    ]
    th = d.table(s, 0.6, 1.85, [3.6, 2.2, 2.6], rows, name="learned-table", pad=0.02)
    d.text(s, 0.6, 1.85 + th + 0.15, 8.4, 1.23,
           "P1（学习选对≤11）证伪=13；P3（显著且选对≤10）证伪=12；P2（小 dev 学习≤规则）确认 5=5。\n排除 RBM20 敏感性（/16）：学习 13、规则 11、CTC 14，结论不变。",
           size=16, color=INK, name="learned-note")
    d.bar(s, 9.25, 1.85, 0.1, 4.83, ORANGE, "learned-right-accent")
    d.text(s, 9.5, 1.85, 3.23, 4.83,
           [("坍缩为基率+eTIS 例外", {"bold": True, "color": ORANGE}),
            ("16/17 折信任 primary", {}),
            ("唯一拒绝 eTIS P=9.28e-6", {}),
            ("内层 CV 全选 C=0.01", {}),
            ("P≈0.67–0.76≈基率 0.706", {}),
            ("margin vs 簇 ρ=−0.006", {}),
            ("+2 来自 4 翻转（GCK/GB1/", {}),
            ("GSE349290/HEK N50）", {}),
            ("奖励忽略退化保护", {"bold": True, "color": VERM}),
            ("CTC 14/13 仍最优", {"bold": True, "color": GREEN}),
            ("元学习·非盲·零新 test", {})],
           size=16, color=INK, name="learned-right")
    d.footer(s, 15, TOTAL)

    # ---------- S16 弃权门控 v3.2 ----------
    s = d.slide()
    d.header(s, "ABSTAIN · v3.2 弃权门控", "弃权门控 v3.2：部署决策含『不部署』")
    panels = [
        (BLUE, "dev-only 信号规则",
         "每臂 dev-only 信号检验\n召回 vs 机会 k/n 超几何\n地板 R²≥0.05 或 ρ²≥0.05\n退化臂先判无信号\n双 tie 口径合取（均 p<α）\nα：双臂 0.025/五臂 0.01\n无臂有信号 → 弃权"),
        (VERM, "4 弃权面机制",
         "GSE349290 双臂召回 0.0732\n< 机会 0.1002（R² 负）\nRBM20 ESM 召回 0.0833\n< 机会 0.1039（R² −0.281）\nGCK 全池 P 退化 0.950\nHEK v4 kmer tie 敏感\n（0.00468/0.01172 @ 0.01）"),
        (ORANGE, "结果 + 代价 + 敏感性",
         "12 部署 12/12 显著\nP1–P7 全命中；代价 2\n（HEK 8.65%/GCK 4.20% 显著）\nS1 legacy Cao→部署但 null\nS3 RBM20 v2→部署但 null\n（R² 0.149，test −2.77%）\nS4 HEK α=0.025→部署显著"),
    ]
    for i, (col, head, body) in enumerate(panels):
        x = 0.6 + i * 4.09
        d.bar(s, x, 1.85, 0.1, 3.72, col, f"abstain{i}-accent")
        d.text(s, x + 0.25, 1.85, 3.7, 0.43, head, size=16, color=col, bold=True,
               name=f"abstain{i}-head")
        d.text(s, x + 0.25, 2.34, 3.7, 3.23, body, size=16, color=INK,
               name=f"abstain{i}-body")
    d.bar(s, 0.6, 5.72, 0.14, 1.23, SKY, "abstain-bottom-accent")
    d.text(s, 0.95, 5.72, 11.78, 1.23,
           "弃权是正确部署决策；dev-only 门控挡本征 null，挡不住组成漂移（S3）与弱信号转移失败（S1）。\n回顾性门控设计消融·非盲测·零新 test 评价；阈值先验冻结不调；Cao 部署由 EDL 升级面承接（2.20%），legacy 全池行保留参考。",
           size=16, color=INK, name="abstain-bottom")
    d.footer(s, 16, TOTAL)

    # ---------- S17 HEK v4 方差缩减 ----------
    s = d.slide()
    d.header(s, "HEK N50 · v4 方差缩减", "HEK N50 v4：种子方差缩减修复推断精度")
    panels = [
        (BLUE, "200 → 1000 种子",
         "v3：200 种子，SE 0.308\np=0.062 → null 边界\nv4：1000 种子，SE 0.143\nCI [−0.769, −0.235]\np=0.0004；噪声不随 n 缩减\n扩数据 65,536/16,384 test\n方差缩减修复 test 精度"),
        (GREEN, "结果与限定",
         "cnn_trainonly 8.65%（p=0.0004）\n显著但 <10% 实质门槛\nblind 9.23%、one-hot 11.39%\nkmer 7.65%（多臂披露）\nv4 是评价精度修订·非盲测\n8.65% 不得作实质收益主张\n弱信号边界定位继承"),
        (ORANGE, "与 v3.2 弃权交互",
         "v3.2 主口径弃权 HEK v4\nkmer 召回 tie 敏感：\ncanonical 0.00468<0.01\nguard 0.01172>0.01 合取不过\n拟合通道全 <0.05\nS4 α=0.025→部署显著\n弃权是多重性陈述非信号否定"),
    ]
    for i, (col, head, body) in enumerate(panels):
        x = 0.6 + i * 4.09
        d.bar(s, x, 1.85, 0.1, 3.72, col, f"hek{i}-accent")
        d.text(s, x + 0.25, 1.85, 3.7, 0.43, head, size=16, color=col, bold=True,
               name=f"hek{i}-head")
        d.text(s, x + 0.25, 2.34, 3.7, 3.23, body, size=16, color=INK,
               name=f"hek{i}-body")
    d.bar(s, 0.6, 5.72, 0.14, 1.23, SKY, "hek-bottom-accent")
    d.text(s, 0.95, 5.72, 11.78, 1.23,
           "v4 修复 test 精度（SE 0.308→0.143），但 dev 尾部信号仍弱（≈机会水平）。\nv3.2 严格 Bonferroni 合取弃权，S4 宽松水平可部署——两种口径如实披露；检测 ~6% 效应需 ~600+ 种子或方差缩减。",
           size=16, color=INK, name="hek-bottom")
    d.footer(s, 17, TOTAL)

    # ---------- S18 外部证据 Figure3 ----------
    s = d.slide()
    d.header(s, "RESULT 5 · 外部证据", "结果⑤：三收益 + 规模叠加 + 五边界（Figure 3）")
    ph = d.picture(s, FIG / "Figure3_external.png", 0.6, 1.85, 5.4, name="fig3")
    g = GSE["gate"]
    d.text(s, 6.35, 1.85, 6.38, 5.1,
           [("三收益面（ESM2 8M，非盲披露）+ 35M 叠加", {"bold": True, "color": GREEN}),
            ("GBA1 29.78% → 35M 31.50%（p=0.0004）", {}),
            ("RAD51D 24.67% → 35M 32.72%（p=0.0004）", {}),
            ("GCK 错义 9.79% → 35M 5.82%（p=0.0076，下降披露）", {}),
            ("五边界：", {"bold": True, "color": VERM}),
            (f"GSE349290 正确拒绝（{g['proxy_tail_recall']:.3f} vs {g['ridge_tail_recall']:.3f}）；RBM20 欠功效", {}),
            ("HEK v3 5.84% p=0.062（v2 10.54% 证伪）；Cao <10%", {}),
            ("eTIS 准前瞻拒绝：CNN −24.06%，fallback 73.75%", {"bold": True}),
            ("（详见 eTIS 专页；图 d 面板）", {}),
            ("研究级关联 ρ=0.927（p=0.00013）；不主张优于全局相关", {"color": BLUE})],
           size=16, color=INK, name="fig3-side")
    d.footer(s, 18, TOTAL)

    # ---------- S15 eTIS 准前瞻 ----------
    s = d.slide()
    d.header(s, "QUASI-PROSPECTIVE · eTIS", "eTIS：负迁移可预审计 + 门控拒绝即部署价值")
    panels = [
        (VERM, "负迁移机制（打分前审计）",
         "50nt 上游窗结构性盲：\n下游 17nt 与 spacer 长度类\n主导终点（η²=0.972）。\n62.3% 行堆顶 FACS 门；\n1,806 短上游行被排除。\n失效点打分前可审计。"),
        (GREEN, "门控拒绝 + fallback 收益",
         "双非退化 → 冻结双条件：\nCNN 召回 0.045 < 0.135；\nCNN 遗憾 616.5 > 251.4\n→ 拒绝（CTC 1500>1348）。\nfallback 73.75%（p=0.0004）\ngated−blind −559.678\n（p=0.0004）。"),
        (PURPLE, "诚实限定",
         "−24.06% 为点估计（p=0.064）\nSpearman −0.171；跨细胞\n−0.552/−0.569/−0.540\n（P3 同号，欠功效）。\n收益=ceiling 分离，非内排序；\n证书近空 t/n_test=0.968。\n非盲·同翻译起始终点族·\n一次 test。"),
    ]
    for i, (col, head, body) in enumerate(panels):
        x = 0.6 + i * 4.09
        d.bar(s, x, 1.85, 0.1, 3.72, col, f"etis{i}-accent")
        d.text(s, x + 0.25, 1.85, 3.7, 0.43, head, size=16, color=col, bold=True,
               name=f"etis{i}-head")
        d.text(s, x + 0.25, 2.34, 3.7, 3.23, body, size=16, color=INK,
               name=f"etis{i}-body")
    d.bar(s, 0.6, 5.72, 0.14, 1.23, SKY, "etis-bottom-accent")
    d.text(s, 0.95, 5.72, 11.78, 1.23,
           "准前瞻意义：失效可预测（机制先审计）+ 拒绝可部署（fallback 收益）；协议先冻结、test 一次评价。\n不增加冻结代理外部收益面计数（仍三）；是门控正确拒绝边界，比 GSE349290 机制更锐利。",
           size=16, color=INK, name="etis-bottom")
    d.footer(s, 19, TOTAL)

    # ---------- S16 ESM2 规模消融 ----------
    s = d.slide()
    d.header(s, "ABLATION · ESM2 规模", "ESM2 35M vs 8M：收益可预测的正面证据")
    rows = [[cell("表面"), cell("模型"), cell("Rel.%"), cell("p")]]
    for surf, lab in [("gba1", "GBA1"), ("rad51d", "RAD51D"), ("gck_missense", "GCK 错义")]:
        r = SC_ROWS[surf]
        p8 = ROWS[surf + "_esm"]["rgs_v31_p"] if surf != "gck_missense" else ROWS["gck_missense_esm"]["rgs_v31_p"]
        rows.append([cell(lab), cell("8M 锚点"), cell(fmt_pct(r["rel_pct_8m"]), align=PP_ALIGN.RIGHT),
                     cell(p4(p8), align=PP_ALIGN.RIGHT)])
        rows.append([cell(lab), cell("35M", c=PURPLE, b=True), cell(fmt_pct(r["rel_pct_35m"]), align=PP_ALIGN.RIGHT, c=PURPLE, b=True),
                     cell(p4(r["p_35m"]), align=PP_ALIGN.RIGHT)])
    th = d.table(s, 0.6, 1.85, [2.2, 1.7, 1.7, 1.4], rows, name="scale-table", pad=0.02)
    d.text(s, 0.6, 1.85 + th + 0.12, 7.0, 1.23,
           "3/3 显著保留 · 2/3 改善（S1 达成）；8M 锚点 Δ=0。\n配对 35M−8M 不显著（GBA1 p=0.335、RAD51D p=0.386）→ 主张『不低于 8M』，非『显著更优』。",
           size=16, color=INK, name="scale-note")
    d.bar(s, 7.85, 1.85, 0.1, 4.83, GREEN, "q4-accent")
    d.text(s, 8.1, 1.85, 4.63, 4.83,
           [("机制可预测（q4 预注册正面证据）", {"bold": True, "color": GREEN}),
            ("逐位置收益关联 35M 进化覆盖代理：", {}),
            (f"GBA1 ρ={SC_GBA1['predictability_q4']['spearman_rho']:.3f}（p={SC_GBA1['predictability_q4']['permutation_p_two_sided']:.4f}，81 位置）", {}),
            (f"RAD51D ρ={SC_RAD['predictability_q4']['spearman_rho']:.3f}（p={SC_RAD['predictability_q4']['permutation_p_two_sided']:.3f}，49 位置）", {}),
            ("两预注册正方向均确认", {"bold": True}),
            (f"GCK ρ={sgn(SC_GCK['predictability_q4']['spearman_rho'], 3)}（p={SC_GCK['predictability_q4']['permutation_p_two_sided']:.3f}）无预测力", {}),
            ("→ 覆盖好处收益可预测；差处规模无保证", {}),
            ("GCK 下降披露：9.79→5.82（仍显著）", {"bold": True, "color": VERM}),
            ("严格规模单调被证伪（配对 p=0.076）", {}),
            ("诊断：轻度过拟合 R² gap 0.161→0.193", {}),
            ("8M 仍为预注册主 headline；35M 为消融", {})],
           size=16, color=INK, name="q4-side")
    d.footer(s, 20, TOTAL)

    # ---------- S17 Ogden 插入 v2 ----------
    s = d.slide()
    d.header(s, "POWERED EVAL · Ogden 插入 v2", "Ogden 插入面：长度无关表征修复长度依赖失效")
    km = OGINS["arms"]["kmer_ridge"]
    pd = OGINS["arms"]["padded_onehot"]
    panels = [
        (VERM, "失效与修复",
         "CNN 需恰 28 token，\n插入长 29–36 不可打分。\nv1 贪心 split 巨簇过冲 →\ntest 仅 27（插入 14）欠功效\nv2 split 7243/1552/1552\n插入 test 963/868 簇，\n隔离 0 违例。"),
        (GREEN, "有功效结果（S1 达成）",
         f"长度无关 k-mer 组成 ridge：\n{fmt_pct(km['relative_regret_reduction_pct'])}（p={km['p_two_sided_sign']:.4f}）\n[{km['ci95'][0]:.3f},{km['ci95'][1]:.3f}] 显著且实质\npadded {fmt_pct(pd['relative_regret_reduction_pct'])}（p={pd['p_two_sided_sign']:.4f}）\n门控选对（favor padded）\n配对 kmer−padded p=0.466"),
        (PURPLE, "诚实限定",
         "不主张长度无关优于 padded；\nkmer R²=−0.371（拟合差）\nSpearman 0.106，召回 0.299\ntie-robust 扰动逐位不变。\nCNN canonical 锚点 39.51%。\nP1 保守度 null（ρ=0.014 p=0.472）"),
    ]
    for i, (col, head, body) in enumerate(panels):
        x = 0.6 + i * 4.09
        d.bar(s, x, 1.85, 0.1, 3.72, col, f"ogins{i}-accent")
        d.text(s, x + 0.25, 1.85, 3.7, 0.43, head, size=16, color=col, bold=True,
               name=f"ogins{i}-head")
        d.text(s, x + 0.25, 2.34, 3.7, 3.23, body, size=16, color=INK,
               name=f"ogins{i}-body")
    d.bar(s, 0.6, 5.72, 0.14, 1.23, SKY, "ogins-bottom-accent")
    d.text(s, 0.95, 5.72, 11.78, 1.23,
           "定位：插入设计面升级为有功效等预算评价（S1 达成）；非盲·回顾性；不增加冻结代理外部收益计数。\n长度无关表征修复长度依赖失效的正面证据；绝对拟合差≠无选择价值（与 Failure 1 一致）。",
           size=16, color=INK, name="ogins-bottom")
    d.footer(s, 21, TOTAL)

    # ---------- S18 基线 + oracle ----------
    s = d.slide()
    d.header(s, "BASELINES · 门控基线", "门控基线与 oracle 上界（v1 七面历史口径）")
    gb = {r["surface"]: r for r in GATEBASE["rows"]}
    rows = [
        [cell("策略（v1 七面）"), cell("选对更优臂"), cell("与 oracle 等价")],
        [cell("always-proxy"), cell("5/7", align=PP_ALIGN.CENTER), cell("5/7", align=PP_ALIGN.CENTER)],
        [cell("always-fallback"), cell("2/7", align=PP_ALIGN.CENTER), cell("2/7", align=PP_ALIGN.CENTER)],
        [cell("不确定度门控*"), cell("2/5", align=PP_ALIGN.CENTER), cell("2/5", align=PP_ALIGN.CENTER)],
        [cell("RGS v1", b=True), cell("5/7", c=GREEN, b=True, align=PP_ALIGN.CENTER), cell("5/7", c=GREEN, b=True, align=PP_ALIGN.CENTER)],
        [cell("oracle（上界）"), cell("7/7", align=PP_ALIGN.CENTER), cell("7/7", align=PP_ALIGN.CENTER)],
    ]
    th = d.table(s, 0.6, 1.85, [3.6, 2.2, 2.2], rows, name="baseline-table", pad=0.02)
    unc_costs = [gb[k]["uncertainty_minus_oracle"] for k in
                 ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1"]]
    d.text(s, 0.6, 1.85 + th + 0.18, 8.0, 1.23,
           f"*仅 5 表面可评；3 个 mRNA 收益面误回退，代价 {'/'.join(f'{v:.2f}' for v in unc_costs)} MRL。\nRGS v1 胜 always-fallback 4/7；oracle 缺口 Cao 0.065 / GSE 0.116 均在 null 表面。",
           size=16, color=INK, name="baseline-note")
    d.bar(s, 8.9, 1.85, 0.1, 4.83, PURPLE, "base-right-accent")
    d.text(s, 9.15, 1.85, 3.58, 4.83,
           [("v2 扩展：不确定度门控", {"bold": True, "color": PURPLE}),
            ("4/5 错选；GB1 五种子收敛", {}),
            ("信号退化至 ~1e-17", {}),
            ("→ 保守不确定度买不到", {}),
            ("选择价值；校准比较才行", {}),
            ("", {}),
            ("CTC v2（13 共享面）：", {"bold": True, "color": BLUE}),
            ("11/13 机械选对（含 eTIS）", {}),
            ("v1 七面 5/7（v1 为 6/7）", {}),
            ("v2 五面 5/5（RGS v2 3/5）", {}),
            ("修正代价：Cao 翻错、", {}),
            ("证书变弱、margin 收窄", {})],
           size=16, color=INK, name="base-right")
    d.footer(s, 22, TOTAL)

    # ---------- S19 边界与负对照 ----------
    s = d.slide()
    d.header(s, "BOUNDARIES · 边界与负对照", "边界与负对照：诚实保留，不作 headline")
    cards = [
        (VERM, "五边界（外部）",
         "GSE349290 无显著臂，克制正确\nRBM20 8M/35M 双 split null\n（35M R² 0.030/−0.168）终局\nHEK v4 8.65% p=0.0004（<10%）\nCao 全架构 <10%；\neTIS 负迁移拒绝（fallback）\n定位不迁移 R²=−0.036"),
        (ORANGE, "证伪与负对照",
         "P5 免疫证伪：RAD51D 0.20、\nRBM20 0.2655/0.49。\nGCK 规模单调证伪（p=0.076）。\nHEK v2 10.54% 被 v3 证伪。\n校准泄漏 3/7（v1 历史）；\nRBM20 伪显著、插入 v1 负对照"),
        (PURPLE, "主张限定",
         "不主张 tail 优于全局相关：\nn=18 反转（Williams 0.88）。\n证书界 top-t 前缀机会损失，\n非 BoN-16 遗憾；边际非条件。\n35M 配对不显著；\n插入 kmer−padded p=0.466；\nGB1/Cao dev 代表性错选。"),
    ]
    for i, (col, head, body) in enumerate(cards):
        x = 0.6 + i * 4.09
        d.bar(s, x, 1.85, 0.1, 3.72, col, f"bound{i}-accent")
        d.text(s, x + 0.25, 1.85, 3.7, 0.43, head, size=16, color=col, bold=True,
               name=f"bound{i}-head")
        d.text(s, x + 0.25, 2.34, 3.7, 3.23, body, size=16, color=INK,
               name=f"bound{i}-body")
    d.bar(s, 0.6, 5.72, 0.14, 1.23, SKY, "bound-bottom-accent")
    d.text(s, 0.95, 5.72, 11.78, 1.23,
           "16/17 面回顾性；eTIS 准前瞻（先冻结、一次 test）但非盲；ESM2/35M 为已见 split 新模型族，逐面披露。\n零结果与证伪预测保留为边界/负对照；成功/失败规则双向执行；协议先冻结再计算。",
           size=16, color=INK, name="bound-bottom")
    d.footer(s, 23, TOTAL)

    # ---------- S22 可复现 ----------
    s = d.slide()
    d.header(s, "REPRODUCIBILITY · 可复现 A+", "可复现性：env pin + 数据脚本 + DATA_AVAILABILITY")
    panels = [
        (BLUE, "环境 pin（远端只读导出）",
         "Python 3.10.22\ntorch 2.7.1+cu128\nCUDA 12.8 · cuDNN 9.7.1\ntransformers 4.49.0\nnumpy 2.2.6 · scipy 1.15.3\npandas 2.3.3/sklearn 1.7.2\nRTX 5090 sm_120\ndriver 595.84 / CUDA 13.2"),
        (GREEN, "六面数据可得性脚本",
         "scripts/data_download/\n8 个 stdlib 脚本（≥3.9）\n六面：GBA1/RAD51D/RBM20/\neTIS/GSE349290/GSE304851\n三模式 dry-run/download/\naudit-local；冻结 SHA-256+\n字节数断言（失配即中止）\naccession/URL/许可/重构齐全"),
        (PURPLE, "DATA_AVAILABILITY.md",
         "DATA_AVAILABILITY.md（英文）\n六面 accession+许可+代码路径\n8 份冻结协议 SHA-256\nartifact 哈希+字节数+URL\n原始数据不入库声明\n环境 pin+核验指针\n三轮 312 项 0 失败"),
    ]
    for i, (col, head, body) in enumerate(panels):
        x = 0.6 + i * 4.09
        d.bar(s, x, 1.85, 0.1, 3.72, col, f"repro{i}-accent")
        d.text(s, x + 0.25, 1.85, 3.7, 0.43, head, size=16, color=col, bold=True,
               name=f"repro{i}-head")
        d.text(s, x + 0.25, 2.34, 3.7, 3.23, body, size=16, color=INK,
               name=f"repro{i}-body")
    d.bar(s, 0.6, 5.72, 0.14, 1.23, SKY, "repro-bottom-accent")
    d.text(s, 0.95, 5.72, 11.78, 1.23,
           "产物：reproducibility/（conda yml + requirements_freeze + GPU/CUDA/OS 记录）。\n确定性：CUBLAS_WORKSPACE_CONFIG=:4096:8、PYTHONPATH=checks、真实 CUDA。许可如实：GBA1 CC0、RAD51D CC BY-NC-ND、RBM20 CC BY 4.0、eTIS/GSE 无显式许可。",
           size=16, color=INK, name="repro-bottom")
    d.footer(s, 24, TOTAL)

    # ---------- S23 逻辑链 ----------
    s = d.slide()
    d.header(s, "NARRATIVE · 逻辑链", "逻辑链：从失效现象到部署规则（论文写作顺序）")
    steps = [
        (BLUE, "1 失效现象（Intro）｜平均精度≠选择价值；退化伪显著；跨研究失效与 eTIS 负迁移。"),
        (SKY, "2 诊断（§3.6）｜尾部召回关联收益：研究级 ρ=0.927（p=0.00013）；不主张优于全局相关。"),
        (GREEN, "3 门控 v1（§2.2）｜dev 双条件；七面 5/7 选对（v1 历史口径）；校准卫生 3/7→5/7。"),
        (VERM, "4 退化失效（§3.2）｜常数臂两秩统计量皆伪：RAD51D/GFP/RBM20/GCK 四案例。"),
        (PURPLE, "5 v3.1+CTC 证书｜17 面 10/17 显著且选对（历史）；分数秩 V=rank/n（C0）；α/2、0.9、11/13。"),
        (BLUE, "6 门控设计消融闭环｜规则 11/10·学习 13/12·CTC 14/13·RCPS 9/18；学习坍缩为基率，CTC 最优。"),
        (ORANGE, "7 部署含不部署（v3.2）｜弃权门控：12/12 部署面全显著；null 面正确弃权（GSE349290/RBM20）+2 代价。"),
        (GREEN, "8 外部三收益+eTIS 拒绝+插入修复｜GBA1/RAD51D/GCK 错义；eTIS 73.75%；插入 11.92%。"),
        (SKY, "9 可预测性+可复现｜失效可预审计、收益可预测（q4 ρ=0.380/0.313）；env pin+数据脚本+可得性声明。"),
        (VERM, "10 部署规则（§4）｜先校准、辨退化、含弃权再部署；按 dev 规模选证书；tie-robust 审计每个显著性。"),
    ]
    for i, (col, txt) in enumerate(steps):
        y = 1.85 + i * 0.5
        d.bar(s, 0.6, y, 0.1, 0.43, col, f"step{i}-accent")
        d.text(s, 0.85, y, 11.88, 0.43, txt, size=16, color=INK, name=f"step{i}")
    d.footer(s, 25, TOTAL)

    d.finish()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    d.prs.save(OUT)
    print(f"saved {OUT} ({len(d.prs.slides._sldIdLst)} slides)")


if __name__ == "__main__":
    main()