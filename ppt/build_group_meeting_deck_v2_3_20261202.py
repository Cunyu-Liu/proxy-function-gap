#!/usr/bin/env python3
"""大组会汇报版 PPT v2.3（听众完全不了解项目）。2026-12-02。

按独立审计（NARRATIVE_EVIDENCE_AUDIT_20261202 / GATE_INCREMENT_AUDIT_20261202）修正：
headline 双数字（12/12 显著 vs 随机 · 7/12 实质 ≥10%）；恢复回顾性/非盲测披露与 S1/S3
（legacy Cao 计入则 13/14）；新增强基线/门控价值页（oracle 匹配 10/12、胜强回退 5/12、
GB1 真实选错代价 30.77pp、4 面 ns、结构性说明）；tail 改关联-only+校准纪律；
10% 门槛披露为项目内部锚；去无限定绝对化表述。

16 页逻辑链：封面 -> 背景 -> 问题(平均准≠选得好) -> 新问题(退化伪影)
-> 我们的问题 -> RGS v3.1 方法图 -> 数据任务表 -> 主结果(双数字+回顾性/S1/S3 披露)
-> 门控价值与强基线(新增) -> 为什么有效(校准纪律+退化鲁棒+信号消融)
-> CTC 证书 -> 外部验证(回顾性) -> 收益可预测(被检验含证伪)
-> 弃权页 -> 诚实边界 -> 总结。

硬约束：微软雅黑、1.5 倍行距、标题>=28pt 正文>=18pt、形状 bbox 无重叠、
Okabe-Ito 配色。数字对照 v13/v13.1 冻结 JSON 与 .pool_staging 只读副本。
不修改 v1/v2/v2.1/v2.2 任何文件。数字溯源冻结 JSON（gate_increment / rgs_v3_2 summary）。
"""
from __future__ import annotations

from pathlib import Path

from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[2]

import json as _json


def _load(rel):
    return _json.loads((ROOT / rel).read_text())


_GA = _load(".pool_staging/gate_increment_staging/results/summary.json")["aggregates"]
_GPS = _load(".pool_staging/gate_increment_staging/results/per_surface.json")
_ABR = {r["surface"]: r for r in _load("deliverables/figures/v13/source_data/rgs_v3_2_abstain_summary.json")["rows"]}
_GB = _GPS["scenario_gb1"]
assert _GA["n_deployed_gated_equals_oracle"] == 10
assert _GA["n_deployed_gated_sig_better_always_fallback"] == 5
assert _GA["n_deployed_gated_sig_better_always_proxy"] == 1
assert _GA["n_deployed_gated_sig_worse_always_proxy"] == 1
assert _GA["n_deployed_gated_sig_better_both_blind"] == 0
assert round(_GB["arms"]["always_proxy"]["relative_regret_reduction_pct"], 2) == 34.19
assert round(_GB["arms"]["always_fallback"]["relative_regret_reduction_pct"], 2) == 3.42
assert round(_GB["arms"]["always_proxy"]["relative_regret_reduction_pct"]
             - _GB["arms"]["always_fallback"]["relative_regret_reduction_pct"], 2) == 30.77
assert round(_GB["contrasts"]["gated_minus_always_proxy"]["p"], 4) == 0.0008
assert round(_GPS["etis_tie"]["arms"]["always_proxy"]["relative_regret_reduction_pct"], 2) == -24.06
assert round(_GPS["etis_tie"]["arms"]["gated"]["relative_regret_reduction_pct"], 2) == 73.75
_DEPLOY = _load("deliverables/figures/v13/source_data/rgs_v3_2_abstain_summary.json")["deployed_surfaces"]
assert len(_DEPLOY) == 12 and all(_ABR[k]["test_significant"] for k in _DEPLOY)
assert sum(1 for k in _DEPLOY if _ABR[k]["test_rel_pct"] >= 10) == 7
FIG13 = ROOT / "deliverables" / "figures" / "v13"  # v13.1 已覆盖同名 Figure1/3/4
OUT = ROOT / "deliverables" / "ppt" / "proxy_function_gap_group_meeting_v2_3_20261202.pptx"

W, H = 13.333, 7.5
FONT = "微软雅黑"
LINE_SPACING = 1.5

BLUE = "0072B2"
VERM = "D55E00"
GREEN = "009E73"
PINK = "CC79A7"
ORANGE = "E69F00"
SKY = "56B4E9"
GRAY = "4D4D4D"
WHITE = "FFFFFF"


def rgb(hexstr: str) -> RGBColor:
    return RGBColor.from_string(hexstr)


def _style_run(run, size, color, bold):
    run.font.name = FONT
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.color.rgb = rgb(color)
    rpr = run._r.get_or_add_rPr()
    ea = rpr.find(qn("a:ea"))
    if ea is None:
        ea = rpr.makeelement(qn("a:ea"), {})
        rpr.append(ea)
    ea.set("typeface", FONT)


def _fill_tf(tf, text, size, color, bold, align, anchor=None):
    tf.word_wrap = True
    if anchor is not None:
        tf.vertical_anchor = anchor
    for i, ln in enumerate(text.split("\n")):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align
        p.line_spacing = LINE_SPACING
        r = p.add_run()
        r.text = ln
        _style_run(r, size, color, bold)


def txt(slide, x, y, w, h, text, size=18, color=GRAY, bold=False,
        align=PP_ALIGN.LEFT):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    _fill_tf(tf, text, size, color, bold, align)
    return tb


def box(slide, x, y, w, h, text, size=18, fill=BLUE, color=WHITE, bold=True,
        shape=MSO_SHAPE.ROUNDED_RECTANGLE, align=PP_ALIGN.CENTER):
    sp = slide.shapes.add_shape(shape, Inches(x), Inches(y), Inches(w), Inches(h))
    sp.fill.solid()
    sp.fill.fore_color.rgb = rgb(fill)
    sp.line.fill.background()
    tf = sp.text_frame
    tf.margin_left = Inches(0.1)
    tf.margin_right = Inches(0.1)
    tf.margin_top = Inches(0.05)
    tf.margin_bottom = Inches(0.05)
    _fill_tf(tf, text, size, color, bold, align, anchor=MSO_ANCHOR.MIDDLE)
    return sp


def rect(slide, x, y, w, h, color):
    sp = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y),
                                Inches(w), Inches(h))
    sp.fill.solid()
    sp.fill.fore_color.rgb = rgb(color)
    sp.line.fill.background()
    return sp


def arrow(slide, x, y, w, h, direction="right", color=GRAY):
    shp = MSO_SHAPE.RIGHT_ARROW if direction == "right" else MSO_SHAPE.DOWN_ARROW
    sp = slide.shapes.add_shape(shp, Inches(x), Inches(y), Inches(w), Inches(h))
    sp.fill.solid()
    sp.fill.fore_color.rgb = rgb(color)
    sp.line.fill.background()
    return sp


def picture(slide, path, x, y, w):
    img = Image.open(path)
    ar = img.height / img.width
    return slide.shapes.add_picture(str(path), Inches(x), Inches(y),
                                    width=Inches(w), height=Inches(w * ar))


def new_slide(prs):
    return prs.slides.add_slide(prs.slide_layouts[6])


def header(slide, title, page_no):
    rect(slide, 0.55, 0.52, 0.14, 0.6, BLUE)
    txt(slide, 0.85, 0.42, 11.9, 0.8, title, size=28, color=BLUE, bold=True)
    rect(slide, 0.85, 1.32, 11.63, 0.022, SKY)
    txt(slide, 12.35, 7.02, 0.63, 0.46, str(page_no), size=18, color=GRAY,
        align=PP_ALIGN.RIGHT)


def table(slide, x, y, col_widths, row_h, rows, header_row=True,
          body_size=18, header_size=18):
    n_r, n_c = len(rows), len(col_widths)
    gf = slide.shapes.add_table(n_r, n_c, Inches(x), Inches(y),
                                Inches(sum(col_widths)), Inches(row_h * n_r))
    tbl = gf.table
    for j, cw in enumerate(col_widths):
        tbl.columns[j].width = Inches(cw)
    for i in range(n_r):
        tbl.rows[i].height = Inches(row_h)
        for j in range(n_c):
            cell = tbl.cell(i, j)
            cell.margin_left = Inches(0.08)
            cell.margin_right = Inches(0.08)
            cell.margin_top = Inches(0.02)
            cell.margin_bottom = Inches(0.02)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.fill.solid()
            is_head = header_row and i == 0
            cell.fill.fore_color.rgb = rgb(BLUE if is_head else WHITE)
            _fill_tf(cell.text_frame, rows[i][j],
                     header_size if is_head else body_size,
                     WHITE if is_head else GRAY, is_head, PP_ALIGN.LEFT)
    return gf


def main():
    prs = Presentation()
    prs.slide_width = Inches(W)
    prs.slide_height = Inches(H)

    # ---------- 1 封面 ----------
    s = new_slide(prs)
    rect(s, 0, 0, W, 0.16, BLUE)
    txt(s, 0.9, 1.35, 11.5, 1.05, "RGS：可靠性门控选择", size=40, color=GRAY, bold=True)
    txt(s, 0.9, 2.45, 11.5, 0.6, "Reliability-Gated Selection · v3.2", size=24,
        color=BLUE, bold=True)
    txt(s, 0.9, 3.3, 11.5, 1.1,
        "先验证代理模型的高分区是否可信——包括它是否在「装样子」——\n再决定用它、回退、还是不部署：可信的地方放心用，不可信的地方及时停。",
        size=20, color=GRAY)
    box(s, 0.9, 5.0, 3.7, 1.1, "16 个候选任务", size=20, fill=BLUE)
    box(s, 4.85, 5.0, 3.7, 1.1, "12/12 显著（vs 随机）\n7/12 实质（≥10%）", size=18, fill=GREEN)
    box(s, 8.8, 5.0, 3.7, 1.1, "先写预测，再检验", size=20, fill=ORANGE)
    txt(s, 0.9, 6.6, 11.5, 0.5, "Proxy–Function Gap 课题 · 大组会汇报 · 2026-12-02 · 回顾性评价 · 非盲测",
        size=18, color=GRAY)

    # ---------- 2 背景 ----------
    s = new_slide(prs)
    header(s, "背景：AI 设计生物序列，靠代理模型打分挑候选", 2)
    txt(s, 0.85, 1.75, 6.7, 4.2,
        "mRNA 疫苗：设计 5′UTR 序列，让蛋白表达更高\n\n"
        "蛋白质工程：挑结合更强、更稳定的突变体\n\n"
        "基因治疗：设计 AAV 衣壳，让载体更精准到达目标器官",
        size=20, color=GRAY)
    txt(s, 0.85, 6.15, 6.7, 1.0,
        "代理模型：用已有实验数据训练的预测模型，代替昂贵实验给候选打分。",
        size=18, color=BLUE, bold=True)
    flow = [
        ("海量候选序列\n实验测不过来", SKY),
        ("代理模型打分\n便宜、快速", BLUE),
        ("挑分数最高的少数候选", GREEN),
        ("湿实验验证\n昂贵、耗时", ORANGE),
    ]
    fy = 1.75
    for i, (t, c) in enumerate(flow):
        box(s, 8.0, fy, 4.6, 1.05, t, size=18, fill=c)
        fy += 1.05
        if i < 3:
            arrow(s, 10.05, fy + 0.03, 0.5, 0.24, "down", GRAY)
            fy += 0.3

    # ---------- 3 问题：平均准≠选得好 ----------
    s = new_slide(prs)
    header(s, "问题：平均预测准 ≠ 选得好", 3)
    txt(s, 0.85, 1.75, 6.9, 4.7,
        "训练时追求：平均预测误差小\n"
        "部署时要求：挑出真正最好的候选\n"
        "两者可以脱节——整体相关与\n"
        "头部选择价值可以脱节，\n"
        "甚至相关方向相反。\n\n"
        "真实案例（10 项研究汇总）：\n"
        "mRNA 稳定性任务，代理分数与\n"
        "实测终点负相关（ρ=−0.766），\n"
        "按它挑选遗憾比随机高 36.9%。",
        size=20, color=GRAY)
    txt(s, 8.0, 1.95, 4.7, 1.4, "−36.9%", size=54, color=VERM, bold=True)
    txt(s, 8.0, 3.45, 4.7, 0.5, "mRNA 稳定性：代理选择 vs 随机", size=18, color=GRAY)
    txt(s, 8.0, 4.1, 4.7, 1.05, "−2.1%", size=40, color=GRAY, bold=True)
    txt(s, 8.0, 5.3, 4.7, 0.95, "HEK293T N50：代理选择略差于随机（不显著）", size=18, color=GRAY)

    # ---------- 4 新问题：可复现地显著≠真实 ----------
    s = new_slide(prs)
    header(s, "新问题：「可复现地显著」可能是伪影", 4)
    txt(s, 0.85, 1.75, 6.9, 4.7,
        "有些代理对所有候选打出几乎相同的分数\n"
        "——叫「退化代理」，不携带排序信息\n"
        "挑中谁由平分排序规则决定，而非生物信号\n\n"
        "RBM20 剪接任务：简单模型分数近乎常数\n"
        "表面收益 12.94%（p≈0.05）\n"
        "三个独立实现逐位一致\n"
        "看起来「可复现地显著」。",
        size=20, color=GRAY)
    txt(s, 8.0, 1.95, 4.7, 1.25, "12.94%", size=48, color=VERM, bold=True)
    arrow(s, 10.1, 3.3, 0.5, 0.5, "down", GRAY)
    txt(s, 8.0, 3.95, 4.7, 1.25, "−2.41%", size=48, color=GRAY, bold=True)
    txt(s, 8.0, 5.35, 4.7, 0.95,
        "给分数加一万亿分之一（1e-12）扰动\n「收益」立刻塌缩",
        size=18, color=GRAY)
    txt(s, 8.0, 6.4, 4.7, 0.5, "可复现 ≠ 真实", size=20, color=VERM, bold=True)

    # ---------- 5 我们的问题 ----------
    s = new_slide(prs)
    header(s, "我们的问题：什么时候该信任代理模型？", 5)
    box(s, 3.4, 1.8, 6.5, 0.9, "同一个代理，换一个任务就可能失效", size=20, fill=GRAY)
    arrow(s, 3.35, 2.85, 0.5, 0.55, "down", GRAY)
    arrow(s, 9.45, 2.85, 0.5, 0.55, "down", GRAY)
    box(s, 0.8, 3.55, 5.6, 1.9,
        "信任代理\n头部排序可信 → 用代理挑候选\n多个表面拿到显著收益",
        size=18, fill=GREEN)
    box(s, 6.9, 3.55, 5.6, 1.9,
        "回退简单模型\n头部不可信 → 加性模型保底\n避免无效表面的损失",
        size=18, fill=VERM)
    txt(s, 0.85, 5.9, 11.6, 1.0,
        "关键：信任与否要在双方都没见过的数据上校准，还要识破「装样子」的代理。",
        size=20, color=BLUE, bold=True)

    # ---------- 6 方法 RGS v3.1 ----------
    s = new_slide(prs)
    header(s, "方法 RGS v3.1：校准 + 退化检测 → 门控", 6)
    box(s, 0.55, 1.8, 3.7, 2.9,
        "① dev 校准\n+ 退化检测\n\n最大平分组 ≥ 一半\n→ 退化，无排序信息",
        size=18, fill=BLUE)
    arrow(s, 4.32, 3.0, 0.42, 0.5, "right", GRAY)
    box(s, 4.8, 1.8, 3.7, 2.9,
        "② 门控\n一方退化 → 信任另一方\n双方退化 → 拒绝\n都非退化 → 双条件：\n头部召回更高 且 遗憾更低\n→ 信任代理，否则回退",
        size=18, fill=ORANGE)
    arrow(s, 8.57, 3.0, 0.42, 0.5, "right", GRAY)
    box(s, 9.05, 1.8, 3.7, 2.9,
        "③ 冻结测试集\n只评一次\n不回头调参",
        size=18, fill=GREEN)
    txt(s, 0.85, 5.0, 11.6, 1.0,
        "头部召回：真实最好的前 10% 候选，有多少被选择器排进自己的前 10%。\n"
        "等预算遗憾：同样只挑 B 个候选，与随机挑相比少损失多少；遗憾 = 池内最好 − 所选。",
        size=18, color=GRAY)
    txt(s, 0.85, 6.1, 11.6, 0.5,
        "头部召回与整体拟合是互补信号：也有 3 个任务靠整体拟合指标过关。",
        size=18, color=BLUE, bold=True)

    # ---------- 7 数据与任务 ----------
    s = new_slide(prs)
    header(s, "数据与任务：17 个表面，含 2026 新数据", 7)
    rows = [
        ["任务组", "表面", "生物终点"],
        ["mRNA 翻译", "T-cell r1/r2 · HEK N50 · HepG2", "翻译效率（MRL）"],
        ["病毒载体", "Ogden AAV2 · AAV9", "肝靶向性 / 产量"],
        ["蛋白功能", "GB1 · GFP", "结合 / 荧光"],
        ["内源翻译", "Cao PC3（含架构升级）", "翻译效率（TE）"],
        ["2026 新数据", "GBA1 · RAD51D · GCK 错义 · RBM20", "酶活 / 耐药 / 互作 / 剪接"],
        ["2026 准前瞻", "eTIS（GSE324577）", "翻译起始效率（TIE）"],
        ["外部边界", "GSE349290 · GCK 全池", "核糖体负载 / Y2H"],
    ]
    table(s, 0.6, 1.7, [2.6, 5.0, 4.5], 0.55, rows)
    txt(s, 0.85, 6.3, 11.6, 0.5,
        "共 17 个表面；2026 新数据 5 个：3 收益面 + RBM20 边界 + eTIS 负迁移边界。",
        size=18, color=GRAY)

    # ---------- 8 主结果 ----------
    s = new_slide(prs)
    header(s, "主结果：12/12 显著（vs 随机），7/12 实质", 8)
    picture(s, FIG13 / "Figure1_rgs_v3_multisurface.png", 0.55, 1.5, 4.4)
    txt(s, 5.25, 1.6, 7.5, 5.2,
        "16 个候选任务：12 个部署，4 个弃权\n"
        "12/12 显著收益——相对随机挑选；\n"
        "其中 7 个实质（遗憾降低 ≥10%）\n\n"
        "最高收益：eTIS 回退臂 73.75%\n"
        "GFP 荧光 58.9% · AAV2 肝靶向 47.4%\n"
        "GBA1 酶活 29.8%\n\n"
        "回顾性评价 · 非盲测；显著性相对随机挑选\n"
        "S1：旧 Cao 全池计入 → 13/14，并非全显著\n"
        "S3：RBM20 新划分 → 会部署但无收益（组成漂移）",
        size=18, color=GRAY)

    # ---------- 9 门控价值与强基线（新增，审计修正） ----------
    s = new_slide(prs)
    header(s, "门控的价值：选对臂、拒绝有害、退化保护", 9)
    box(s, 0.55, 1.7, 4.0, 2.2,
        "选对臂\n10/12 任务与事后知识\n上界一致；5 个任务\n显著胜过「总用回退」",
        size=18, fill=GREEN)
    box(s, 4.75, 1.7, 4.0, 2.2,
        "拒绝有害\neTIS 代理 −24%（不显著）\n门控拒绝 → 回退\n+73.75%（显著）",
        size=18, fill=VERM)
    box(s, 8.95, 1.7, 3.85, 2.2,
        "退化保护\nGCK 全池的代理优势\n是平分伪影\n门控拒绝正当",
        size=18, fill=BLUE)
    box(s, 0.55, 4.1, 6.0, 2.0,
        "真实代价：GB1 一次选错臂\n代理 34.19% vs 回退 3.42%\n损失 30.77 个百分点（p=0.0008）\n另有 4 任务胜随机显著、胜回退不显著",
        size=18, fill=ORANGE, align=PP_ALIGN.LEFT)
    box(s, 6.85, 4.1, 5.95, 2.0,
        "结构性事实：门控每次只能在两臂中选一个，\n「同时胜过两个无脑策略」定义上不可能（0/12）。\n门控不是超级策略，是选择器。",
        size=18, fill=GRAY, align=PP_ALIGN.LEFT)
    txt(s, 0.85, 6.25, 11.6, 0.55,
        "10% 门槛=项目内部约定（历史最弱正例 17.7% 之下）；跨任务严格校正敏感性 7/17，如实披露。",
        size=18, color=BLUE, bold=True)

    # ---------- 10 为什么有效 ----------
    s = new_slide(prs)
    header(s, "为什么有效：校准纪律 + 退化鲁棒", 10)
    picture(s, FIG13 / "Figure2_ablations_degeneracy.png", 0.55, 1.6, 6.4)
    txt(s, 7.25, 1.6, 5.5, 5.2,
        "活性成分一：校准纪律\n"
        "让回退模型偷看校准集，\n"
        "选对率 5/7 掉到 3/7\n\n"
        "活性成分二：退化鲁棒\n"
        "RBM20 伪影 → 诚实零结果\n"
        "RAD51D 修复 → 24.7% · GFP 58.9%\n\n"
        "用哪个信号不是关键：信号消融\n"
        "0 分歧；尾部召回关联强，\n"
        "但不优于整体相关（关联-only）",
        size=18, color=GRAY)

    # ---------- 10 CTC 证书 ----------
    s = new_slide(prs)
    header(s, "理论证书：CTC-Gate v2，0.9 覆盖保证", 11)
    picture(s, FIG13 / "Figure4_ctc_certificates.png", 0.55, 1.6, 7.5)
    txt(s, 8.35, 1.6, 4.4, 5.2,
        "CTC-Gate v2：分布无关证书\n\n"
        "· 每臂按 α/2 = 0.05 校准\n"
        "· 选中臂覆盖保证 0.9\n"
        "· 机会损失 ≤ 0.1 × 全距\n\n"
        "共享 13 面选对 11 面\n"
        "ESM 6 面全信任非退化臂\n"
        "eTIS 证书同样正确拒绝\n"
        "证书针对头部前缀覆盖，\n"
        "不是最终收益的保证（边际）",
        size=18, color=GRAY)

    # ---------- 11 外部验证 ----------
    s = new_slide(prs)
    header(s, "外部验证：收益面、规模消融与负迁移", 12)
    picture(s, FIG13 / "Figure3_external.png", 0.55, 1.5, 5.8)
    txt(s, 6.65, 1.6, 6.1, 5.2,
        "3 个 2026 新数据回顾性收益（非盲）：\n"
        "· GBA1 酶活 29.8%\n"
        "· RAD51D 抗药适应度 24.7%\n"
        "· GCK 错义互作 9.8%\n\n"
        "35M 更大模型配对消融：\n"
        "2/3 面提升（31.5% / 32.7%）\n"
        "GCK 下降但仍显著；配对差异不显著\n"
        "→ 不主张更大必然更好\n\n"
        "面板 e：eTIS 负迁移（点估计，不显著）\n"
        "门控正确拒绝，回退 73.75%",
        size=18, color=GRAY)

    # ---------- 12 收益可预测（高潮页） ----------
    s = new_slide(prs)
    header(s, "收益可预测：先写预测，再检验", 13)
    txt(s, 0.85, 1.75, 6.9, 4.4,
        "机制：更大模型的优势来自进化覆盖\n"
        "——进化中见得多的位置，预测得更准\n\n"
        "推出预测：覆盖越好的位置，\n"
        "模型放大带来的收益应该越大\n"
        "先写预测，再检验：\n"
        "GBA1：覆盖 vs 逐位置收益 ρ = 0.380\n"
        "p = 0.0008（81 个位置，万次置换）\n"
        "RAD51D：ρ = 0.313（p = 0.028）同获确认",
        size=18, color=GRAY)
    txt(s, 8.0, 1.95, 4.7, 1.15, "ρ = 0.380", size=44, color=BLUE, bold=True)
    txt(s, 8.0, 3.25, 4.7, 0.5, "p = 0.0008 · GBA1 逐位置收益", size=18, color=GRAY)
    box(s, 8.0, 4.0, 4.7, 1.9,
        "边界同样清楚：GCK 覆盖无预测力\n放大确实没帮上忙\n——预测在哪里成立、在哪里失效，都有数",
        size=18, fill=GRAY, align=PP_ALIGN.LEFT)
    txt(s, 0.85, 6.35, 11.6, 0.55,
        "能解释 → 能预测 → 被检验——包括被证伪的部分。",
        size=20, color=BLUE, bold=True)

    # ---------- 13 门控还会说不部署 ----------
    s = new_slide(prs)
    header(s, "门控还会说「不部署」：4 个弃权任务", 14)
    txt(s, 0.85, 1.6, 11.6, 0.5,
        "更进一步：先在 dev 上问「有没有任何模型携带信号」——没有，就不部署。",
        size=18, color=BLUE, bold=True)
    box(s, 0.55, 2.3, 6.0, 3.3,
        "2 个正确拒绝——本来就没有信号\n\n"
        "GSE349290：两个模型头部命中率低于随机水平\n"
        "RBM20 剪接：同样没有可部署的信号\n"
        "不部署，就是正确决策",
        size=18, fill=GREEN, align=PP_ALIGN.LEFT)
    box(s, 6.85, 2.3, 6.0, 3.3,
        "2 个保守放弃——代价透明\n\n"
        "GCK 全池：放弃 4.20% 的显著收益\n"
        "（其信号是参考检测，不是错义排序）\n"
        "HEK 扩数据：放弃 8.65% 的显著收益\n"
        "（信号对平分排序不鲁棒，标准从严）",
        size=18, fill=ORANGE, align=PP_ALIGN.LEFT)
    txt(s, 0.85, 5.8, 11.4, 1.1,
        "可信的 AI 不是每个任务都硬上，\n而是知道何时不该上。",
        size=22, color=BLUE, bold=True)

    # ---------- 14 诚实边界：RBM20 三代终局 ----------
    s = new_slide(prs)
    header(s, "诚实边界：RBM20 三代终局", 15)
    box(s, 0.55, 1.8, 6.3, 4.3,
        "RBM20 剪接：三代尝试，确认本征边界\n\n"
        "第一代 8M 模型：8.36%（不显著）\n"
        "第二代新划分：−2.77%（不显著）\n"
        "→ 信号依赖数据划分组成，不转移\n"
        "第三代 35M 大模型，两个划分最后一试：\n"
        "5.51% / −1.25%，均不显著\n\n"
        "触发停止规则：这个任务不再换模型",
        size=18, fill=GRAY, align=PP_ALIGN.LEFT)
    box(s, 7.15, 1.8, 5.6, 2.0,
        "Cao 内源 TE\n所测 4 架构最好 2.20%\n低于 10% 内部门槛（范式相对）",
        size=18, fill=BLUE, align=PP_ALIGN.LEFT)
    box(s, 7.15, 4.1, 5.6, 2.0,
        "eTIS 负迁移（点估计，不显著）\nCNN 只看上游 50nt，信号在下游 17nt\n门控正确拒绝，回退 73.75%",
        size=18, fill=VERM, align=PP_ALIGN.LEFT)
    txt(s, 0.85, 6.3, 11.6, 0.6,
        "在所测模型与范式内，有些极限跨不过去——知道何时停，本身就是结果。",
        size=20, color=BLUE, bold=True)

    # ---------- 15 总结 ----------
    s = new_slide(prs)
    header(s, "总结：一条完整的证据链", 16)
    chips = [
        ("平均准\n≠选得好", GRAY),
        ("可复现\n≠真实", VERM),
        ("校准·退化\n·弃权", ORANGE),
        ("12/12 显著\n7/12 实质", GREEN),
        ("预测被检验\n含被证伪", PINK),
    ]
    cx = 0.6
    for i, (t, c) in enumerate(chips):
        box(s, cx, 1.9, 2.2, 1.2, t, size=18, fill=c)
        cx += 2.2
        if i < 4:
            arrow(s, cx + 0.02, 2.3, 0.24, 0.4, "right", GRAY)
            cx += 0.28
    txt(s, 0.85, 3.6, 11.6, 0.55, "下一步", size=22, color=BLUE, bold=True)
    txt(s, 0.85, 4.15, 11.6, 1.35,
        "· 方法论文投稿顶会方法轨（NeurIPS / ICML 主轨为目标）\n"
        "· 扩大外部收益面；把弃权规则用到更多新任务\n"
        "· 代码、门控与等预算评测工具随论文发布",
        size=18, color=GRAY)
    txt(s, 0.85, 5.6, 11.6, 0.5,
        "口径：回顾性评价 · 非盲测；显著性相对随机挑选；旧 Cao 计入则 13/14。",
        size=18, color=GRAY)
    txt(s, 0.85, 6.2, 11.6, 0.7,
        "可信的 AI 不是每个任务都硬上，而是知道何时不该上。",
        size=22, color=BLUE, bold=True)

    prs.save(OUT)
    print(f"saved {OUT} ({len(prs.slides._sldIdLst)} slides)")


if __name__ == "__main__":
    main()