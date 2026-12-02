#!/usr/bin/env python3
"""大组会 PPT v3（彻底重做：听众视角、图文化）。2026-12-02。

用户反馈旧版文字太多图太少、外行看不懂。本版设计硬契约：
- 共 11 页；每页恰 1 张新画简化幻灯片图（matplotlib PNG，占版面 >=65%）；
- 标题 <=20 字（28pt）；短介绍 <=3 句、合计 <=80 字（18pt）；
- 禁止表格堆数字、审计/决策记录/核验计数/协议哈希/过程分析页；
- 图内文字 >=16pt（投影可读）、单图单信息；Okabe-Ito 配色；
- 微软雅黑、1.5 倍行距、形状 bbox 无重叠。

叙事：封面 -> 问题 -> 意义 -> 方法 -> 数据 -> 主结果 -> 强基线 -> 外部
-> 弃权 -> 机制 -> 结论。全部数字只读自冻结 JSON（零新 test 评价）。
不修改任何旧版文件。
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[2]
FIGDIR = ROOT / "deliverables" / "ppt" / "group_deck_v3_figures_20261202"
OUT = ROOT / "deliverables" / "ppt" / "proxy_function_gap_group_meeting_v3_20261202.pptx"
MANIFEST = FIGDIR / "manifest.json"

# ---------------- 冻结数字（只读） ----------------

def _load(rel):
    return json.loads((ROOT / rel).read_text())


_ABR_SRC = _load("deliverables/figures/v13/source_data/rgs_v3_2_abstain_summary.json")
_ABR = {r["surface"]: r for r in _ABR_SRC["rows"]}
_DEPLOY = _ABR_SRC["deployed_surfaces"]
_GA = _load(".pool_staging/gate_increment_staging/results/summary.json")["aggregates"]
_GPS = _load(".pool_staging/gate_increment_staging/results/per_surface.json")
_STUDY = {r["study"]: r for r in _load(".pool_staging/v11_methods/study_level_summary.json")["study_rows"]}
_PRED_GBA1 = _load(".pool_staging/esm_scale_staging/results/predictability_gba1.json")
_PRED_RAD = _load(".pool_staging/esm_scale_staging/results/predictability_rad51d.json")
_PRED_GCK = _load(".pool_staging/esm_scale_staging/results/predictability_gck_missense.json")

assert _ABR_SRC["n_candidates"] == 16 and _ABR_SRC["n_deployed"] == 12
assert _ABR_SRC["n_abstained"] == 4 and _ABR_SRC["all_deployed_significant"]
assert len(_DEPLOY) == 12 and all(_ABR[k]["test_significant"] for k in _DEPLOY)
assert sum(1 for k in _DEPLOY if _ABR[k]["test_rel_pct"] >= 10) == 7
assert _GA["n_deployed_gated_equals_oracle"] == 10
assert _GA["n_deployed_gated_sig_better_always_fallback"] == 5
assert _GA["n_deployed_gated_sig_better_always_proxy"] == 1
assert _GA["n_deployed_gated_sig_worse_always_proxy"] == 1
_GB = _GPS["scenario_gb1"]
_GB_PROXY = round(_GB["arms"]["always_proxy"]["relative_regret_reduction_pct"], 2)
_GB_FALL = round(_GB["arms"]["always_fallback"]["relative_regret_reduction_pct"], 2)
_GB_COST = round(_GB_PROXY - _GB_FALL, 2)
assert (_GB_PROXY, _GB_FALL, _GB_COST) == (34.19, 3.42, 30.77)
assert round(_GB["contrasts"]["gated_minus_always_proxy"]["p"], 4) == 0.0008
_ETIS_PROXY = round(_GPS["etis_tie"]["arms"]["always_proxy"]["relative_regret_reduction_pct"], 2)
_ETIS_GATED = round(_GPS["etis_tie"]["arms"]["gated"]["relative_regret_reduction_pct"], 2)
assert (_ETIS_PROXY, _ETIS_GATED) == (-24.06, 73.75)
_MS = _STUDY["mRNA stability"]
assert round(_MS["global_spearman"], 3) == -0.766
assert round(_MS["relative_regret_reduction_pct"], 1) == -36.9
assert round(_PRED_GBA1["spearman_rho"], 3) == 0.380
assert round(_PRED_GBA1["permutation_p_two_sided"], 4) == 0.0008
assert _PRED_GBA1["n_positions"] == 81
assert round(_PRED_RAD["spearman_rho"], 3) == 0.313
assert round(_PRED_RAD["permutation_p_two_sided"], 3) == 0.028
assert round(_PRED_GCK["spearman_rho"], 3) == -0.027
assert round(_PRED_GCK["permutation_p_two_sided"], 3) == 0.824

# 主结果条形（冻结 rel%，降序）
BARS = sorted(((k, _ABR[k]["test_rel_pct"]) for k in _DEPLOY), key=lambda kv: -kv[1])
BAR_LABEL = {
    "etis_tie": "eTIS 翻译起始（回退臂）",
    "scenario_gfp": "GFP 荧光",
    "ogden": "AAV2 肝靶向",
    "gba1_esm": "GBA1 酶活",
    "rad51d_esm": "RAD51D 适应度",
    "defined_tcell_r1": "T-cell 翻译 r1",
    "defined_hepg2_r1": "HepG2 翻译",
    "gck_missense_esm": "GCK 错义互作",
    "defined_tcell_r2": "T-cell 翻译 r2",
    "scenario_gb1": "GB1 结合",
    "cao_pc3_upgrade": "Cao 内源翻译",
    "scenario_aav9": "AAV9 产量",
}
SHORT = {
    "etis_tie": "eTIS", "scenario_gfp": "GFP", "ogden": "AAV2",
    "gba1_esm": "GBA1", "rad51d_esm": "RAD51D", "defined_tcell_r1": "T-cell r1",
    "defined_hepg2_r1": "HepG2", "gck_missense_esm": "GCK 错义",
    "defined_tcell_r2": "T-cell r2", "scenario_gb1": "GB1",
    "cao_pc3_upgrade": "Cao", "scenario_aav9": "AAV9",
}
EXTERNAL = [
    ("GBA1 酶活", "GSE346421", _ABR["gba1_esm"]["test_rel_pct"], _ABR["gba1_esm"]["test_p"]),
    ("RAD51D 适应度", "GSE312720", _ABR["rad51d_esm"]["test_rel_pct"], _ABR["rad51d_esm"]["test_p"]),
    ("GCK 错义互作", "GSE304851", _ABR["gck_missense_esm"]["test_rel_pct"], _ABR["gck_missense_esm"]["test_p"]),
]
ABSTAIN = [
    ("GSE349290", "本征无信号", "不部署就是正确决策", "correct"),
    ("RBM20 剪接", "本征无信号", "不部署就是正确决策", "correct"),
    ("GCK 全池", "放弃 4.20% 显著收益", "信号不鲁棒，标准从严", "cost"),
    ("HEK 扩数据", "放弃 8.65% 显著收益", "信号不鲁棒，标准从严", "cost"),
]
assert round(_ABR["gse304851_gck"]["test_rel_pct"], 2) == 4.20
assert round(_ABR["hek_n50_v4"]["test_rel_pct"], 2) == 8.65

# ---------------- 样式 ----------------

FONT = "微软雅黑"
LINE_SPACING = 1.5
W, H = 13.333, 7.5
IMG_X, IMG_Y, IMG_W, IMG_H = 0.55, 1.85, 12.23, 5.4
assert IMG_W * IMG_H / (W * H) >= 0.65

BLUE, VERM, GREEN, PINK = "#0072B2", "#D55E00", "#009E73", "#CC79A7"
ORANGE, SKY, GRAY, WHITE = "#E69F00", "#56B4E9", "#4D4D4D", "#FFFFFF"
YELLOW = "#F0E442"

for f in ("msyh_regular.ttf", "msyh_bold.ttf"):
    fm.fontManager.addfont(str(Path.home() / "Library" / "Fonts" / f))
plt.rcParams.update({
    "font.family": "Microsoft YaHei",
    "axes.unicode_minus": False,
    "figure.dpi": 200,
    "savefig.dpi": 200,
})

FIG_W, FIG_H = IMG_W, IMG_H  # 1:1 物理尺寸嵌入，图内 pt 即投影 pt


def _new_fig():
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    fig.patch.set_facecolor(WHITE)
    return fig


def _canvas(fig, xlim=100, ylim=100):
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, xlim)
    ax.set_ylim(0, ylim)
    ax.axis("off")
    return ax


def _rbox(ax, x, y, w, h, fc, ec="none", lw=0, r=1.2, alpha=1.0, z=1):
    p = FancyBboxPatch((x, y), w, h,
                       boxstyle=f"round,pad=0,rounding_size={r}",
                       facecolor=fc, edgecolor=ec, linewidth=lw,
                       alpha=alpha, zorder=z, mutation_aspect=1)
    ax.add_patch(p)
    return p


def _txt(ax, x, y, s, size=18, color=GRAY, bold=False, ha="left", va="center", z=5):
    return ax.text(x, y, s, fontsize=size, color=color,
                   fontweight="bold" if bold else "normal",
                   ha=ha, va=va, zorder=z, linespacing=1.35)


def _arrow(ax, x0, y0, x1, y1, color=GRAY, lw=2.5, ms=18, z=4):
    a = FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                        mutation_scale=ms, color=color, linewidth=lw, zorder=z)
    ax.add_patch(a)
    return a


def _save(fig, name, manifest):
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    active = list(fig.texts)
    for ax in fig.axes:
        active += list(ax.texts) + [ax.title, ax.xaxis.label, ax.yaxis.label]
        for axis in (ax.xaxis, ax.yaxis):
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                active += [tick.label1, tick.label2]
    texts = []
    sizes = []
    for t in active:
        s = t.get_text()
        if s and s.strip() and t.get_visible():
            sizes.append(float(t.get_fontsize()))
            texts.append(s)
    assert min(sizes) >= 16, (name, min(sizes))
    path = FIGDIR / name
    fig.savefig(path, dpi=200, facecolor=WHITE)
    plt.close(fig)
    manifest[name] = {"min_fontsize_pt": min(sizes), "n_texts": len(texts), "texts": texts}
    return path


# ---------------- 11 张幻灯片图 ----------------

def fig01_cover(m):
    fig = _new_fig()
    ax = _canvas(fig)
    _txt(ax, 4, 66, "RGS", size=110, color=BLUE, bold=True)
    _txt(ax, 4.5, 45, "Reliability-Gated Selection", size=22, color=GRAY)
    _txt(ax, 4.5, 36, "可靠性门控选择", size=26, color=GRAY, bold=True)
    _txt(ax, 4.5, 22, "Proxy–Function Gap 课题 · 大组会汇报 · 2026-12-02", size=16, color=GRAY)
    _txt(ax, 4.5, 14, "回顾性评价 · 非盲测", size=16, color=VERM, bold=True)
    # 右侧决策小母题
    _rbox(ax, 60, 74, 30, 12, SKY, r=2)
    _txt(ax, 75, 80, "AI 代理打分", size=20, color=WHITE, bold=True, ha="center")
    _arrow(ax, 75, 74, 75, 64)
    _rbox(ax, 60, 50, 30, 14, BLUE, r=2)
    _txt(ax, 75, 57, "先量一量可信度", size=20, color=WHITE, bold=True, ha="center")
    for (x, label, c) in ((52, "信代理", GREEN), (70.5, "用回退", ORANGE), (89, "不部署", GRAY)):
        _arrow(ax, 75, 50, x + 4.5, 40)
        _rbox(ax, x, 28, 9.5, 12, c, r=1.5)
        _txt(ax, x + 4.75, 34, label, size=17, color=WHITE, bold=True, ha="center")
    _txt(ax, 75, 18, "可信才部署，不可信及时停", size=17, color=BLUE, ha="center")
    return _save(fig, "slide01_cover.png", m)


def fig02_problem(m):
    fig = _new_fig()
    rng = np.random.default_rng(42)
    n = 300
    x = rng.uniform(0, 10, n)
    y = 8.0 - 0.75 * x + rng.normal(0, 1.6, n)  # 示意：负相关（同 mRNA 稳定性方向）
    top = np.argsort(-x)[:16]
    ax = fig.add_axes([0.07, 0.17, 0.50, 0.70])
    ax.scatter(x, y, s=26, color=SKY, alpha=0.75, linewidths=0, zorder=2)
    ax.scatter(x[top], y[top], s=110, facecolors="none", edgecolors=VERM,
               linewidths=2.2, zorder=3)
    ax.axhline(y.mean(), color=GRAY, ls="--", lw=2, zorder=1)
    ax.axhline(y[top].mean(), color=VERM, ls="-", lw=2.5, zorder=1)
    ax.set_xticks(np.arange(0, 11, 2))
    ax.set_yticks(np.arange(-4, 11, 2))
    ax.set_xlabel("代理分数（AI 打分）", fontsize=18, color=GRAY)
    ax.set_ylabel("真实功能（实验测量）", fontsize=18, color=GRAY)
    ax.tick_params(labelsize=16, colors=GRAY)
    for sp in ax.spines.values():
        sp.set_color(GRAY)
    ax.set_title("示意散点：分数最高的候选，功能反而差", fontsize=18, color=GRAY, pad=10)
    ax.text(0.98, 0.97, "灰虚线 = 随机挑选的平均水平", transform=ax.transAxes,
            fontsize=16, color=GRAY, ha="right", va="top")
    ax.text(0.98, 0.06, "红实线 = 按代理挑 16 个的平均水平", transform=ax.transAxes,
            fontsize=16, color=VERM, ha="right", va="bottom")
    fx = fig.add_axes([0, 0, 1, 1]); fx.axis("off"); fx.set_xlim(0, 100); fx.set_ylim(0, 100)
    _txt(fx, 62, 78, "−36.9%", size=54, color=VERM, bold=True)
    _txt(fx, 62, 62, "按代理挑的候选\n比随机挑还差", size=22, color=GRAY, bold=True)
    _txt(fx, 62, 44, "真实案例：mRNA 稳定性任务\n代理分数与实测负相关（ρ = −0.766）", size=17, color=GRAY)
    _txt(fx, 62, 28, "平均预测准 ≠ 选得好", size=22, color=BLUE, bold=True)
    _txt(fx, 62, 16, "散点为示意；数字来自冻结实验汇总", size=16, color=GRAY)
    m["slide02_problem.png"] = {}
    return _save(fig, "slide02_problem.png", m)


def fig03_impact(m):
    fig = _new_fig()
    ax = _canvas(fig)
    cards = [
        (3, "mRNA 疫苗", "让蛋白表达更高", BLUE),
        (36, "蛋白质工程", "挑结合更强的突变体", GREEN),
        (69, "基因治疗", "让载体精准到达器官", PINK),
    ]
    for x, title, sub, c in cards:
        _rbox(ax, x, 30, 28, 58, WHITE, ec=c, lw=2.5, r=2)
        cx = x + 14
        if title == "mRNA 疫苗":
            ax.add_patch(Circle((cx, 70), 8.5, facecolor=SKY, edgecolor=BLUE, lw=2, zorder=3))
            xs = np.linspace(cx - 6, cx + 6, 60)
            ax.plot(xs, 70 + 2.2 * np.sin((xs - cx) * 1.4), color=WHITE, lw=2.5, zorder=4)
        elif title == "蛋白质工程":
            ax.add_patch(Polygon([[cx - 7, 63], [cx - 2, 76], [cx + 3, 68], [cx + 7, 77],
                                  [cx + 8, 64], [cx, 61]], closed=True,
                                 facecolor=GREEN, edgecolor="none", zorder=3))
            ax.add_patch(Circle((cx + 5.5, 75.5), 1.8, facecolor=YELLOW, edgecolor="none", zorder=4))
        else:
            hexa = [[cx + 8 * np.cos(a), 70 + 8 * np.sin(a)]
                    for a in np.linspace(np.pi / 6, 2 * np.pi + np.pi / 6, 7)]
            ax.add_patch(Polygon(hexa, closed=True, facecolor=PINK, edgecolor=BLUE, lw=2, zorder=3))
            ax.add_patch(Circle((cx, 70), 3, facecolor=WHITE, edgecolor="none", zorder=4))
        _txt(ax, cx, 51, title, size=22, color=c, bold=True, ha="center")
        _txt(ax, cx, 41, sub, size=17, color=GRAY, ha="center")
    _rbox(ax, 3, 8, 94, 14, "#F2F2F2", r=2)
    _txt(ax, 12, 15, "海量候选序列", size=18, color=GRAY, bold=True, ha="center")
    _arrow(ax, 22, 15, 30, 15)
    _txt(ax, 41, 15, "AI 打分初筛", size=18, color=BLUE, bold=True, ha="center")
    _arrow(ax, 51, 15, 59, 15)
    _txt(ax, 73, 15, "少量湿实验验证", size=18, color=VERM, bold=True, ha="center")
    _txt(ax, 93, 15, "省钱省时", size=17, color=GRAY, ha="center")
    return _save(fig, "slide03_impact.png", m)


def fig04_method(m):
    fig = _new_fig()
    ax = _canvas(fig)
    _rbox(ax, 3, 30, 26, 44, BLUE, r=2)
    _txt(ax, 16, 64, "留出数据上量一量", size=21, color=WHITE, bold=True, ha="center")
    _txt(ax, 16, 52, "① 高分区是否可信", size=18, color=WHITE, ha="center")
    _txt(ax, 16, 43, "② 是否「装样子」", size=18, color=WHITE, ha="center")
    _txt(ax, 16, 35, "（分数几乎全相同）", size=16, color=WHITE, ha="center")
    _arrow(ax, 29, 52, 37, 52, lw=3)
    ax.add_patch(Polygon([[46, 66], [56, 52], [46, 38], [36, 52]], closed=True,
                         facecolor=ORANGE, edgecolor="none", zorder=3))
    _txt(ax, 46, 52, "门控", size=21, color=WHITE, bold=True, ha="center")
    branches = [
        (74, "信代理", "用 AI 打分挑候选", GREEN, 78),
        (50, "用简单回退", "保底小模型顶上", ORANGE, 52),
        (26, "不部署", "没有可信信号就停", GRAY, 26),
    ]
    for y, t1, t2, c, y0 in branches:
        _arrow(ax, 56, 52, 66, y, lw=2.5)
        _rbox(ax, 66, y - 9, 31, 18, c, r=2)
        _txt(ax, 81.5, y + 3.5, t1, size=20, color=WHITE, bold=True, ha="center")
        _txt(ax, 81.5, y - 4, t2, size=16, color=WHITE, ha="center")
    _txt(ax, 16, 20, "双方都没见过的数据", size=16, color=GRAY, ha="center")
    _txt(ax, 16, 13, "只评一次，不回头调参", size=16, color=GRAY, ha="center")
    return _save(fig, "slide04_method.png", m)


def fig05_data(m):
    fig = _new_fig()
    ax = _canvas(fig)
    groups = [
        (1.5, 20.5, "mRNA 翻译", BLUE,
         ["T-cell r1", "T-cell r2", "HepG2", "HEK 扩数据", "Cao 内源"]),
        (23.5, 14.5, "病毒载体", SKY, ["AAV2 肝靶向", "AAV9 产量"]),
        (39.5, 14.5, "蛋白功能", GREEN, ["GB1 结合", "GFP 荧光"]),
        (55.5, 26, "2026 新数据 ×5", ORANGE,
         ["GBA1 酶活", "RAD51D 适应度", "GCK 错义", "RBM20 剪接", "eTIS 起始"]),
        (83, 15.5, "外部边界", PINK, ["GSE349290", "GCK 全池"]),
    ]
    for x, w, title, c, chips in groups:
        _rbox(ax, x, 16, w, 72, WHITE, ec=c, lw=2.5, r=1.5)
        _rbox(ax, x, 78, w, 10, c, r=1.5)
        _txt(ax, x + w / 2, 83, title, size=17, color=WHITE, bold=True, ha="center")
        n = len(chips)
        step = 60 / n
        for i, chip in enumerate(chips):
            cy = 74 - (i + 0.5) * step
            _rbox(ax, x + 1.2, cy - step * 0.36, w - 2.4, step * 0.72, "#F2F2F2", r=1)
            _txt(ax, x + w / 2, cy, chip, size=16, color=GRAY, ha="center")
    _txt(ax, 50, 8, "共 16 个候选任务面；橙色为 2026 年新数据集（5 个）", size=17,
         color=GRAY, ha="center")
    return _save(fig, "slide05_data.png", m)


def fig06_main(m):
    fig = _new_fig()
    ax = fig.add_axes([0.24, 0.19, 0.60, 0.69])
    labels = [BAR_LABEL[k] for k, _ in BARS][::-1]
    vals = [v for _, v in BARS][::-1]
    colors = [GREEN if v >= 10 else SKY for v in vals]
    ypos = np.arange(len(vals))
    ax.barh(ypos, vals, color=colors, height=0.68, zorder=2)
    ax.set_yticks(ypos)
    ax.set_yticklabels(labels, fontsize=16, color=GRAY)
    ax.set_xlim(0, 86)
    ax.set_ylim(-0.6, 12.8)
    ax.set_xlabel("相对随机挑选的遗憾降低（%）", fontsize=17, color=GRAY)
    ax.tick_params(axis="x", labelsize=16, colors=GRAY)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(GRAY)
    for i, v in enumerate(vals):
        ax.text(v + 1.2, i, f"{v:.2f}%", va="center", fontsize=16,
                color=GREEN if v >= 10 else GRAY, fontweight="bold")
    ax.axvline(10, color=VERM, ls="--", lw=2, zorder=1)
    ax.text(10.8, 12.4, "实质门槛 10%（项目内部约定）", fontsize=16, color=VERM, va="center")
    fx = fig.add_axes([0, 0, 1, 1]); fx.axis("off"); fx.set_xlim(0, 100); fx.set_ylim(0, 100)
    _txt(fx, 24, 94, "12/12 显著优于随机挑选（等预算）", size=20, color=BLUE, bold=True)
    _txt(fx, 70, 94, "绿色 = 实质收益 ≥10%（7 个）", size=16, color=GREEN, ha="left")
    _txt(fx, 24, 3.5, "回顾性评价 · 非盲测；显著 = 冻结置信区间排除 0 且 p<0.05", size=16, color=GRAY)
    return _save(fig, "slide06_main.png", m)


def fig07_baseline(m):
    fig = _new_fig()
    ax = _canvas(fig)
    order = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
             "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade",
             "gba1_esm", "rad51d_esm", "gck_missense_esm", "etis_tie"]
    _txt(ax, 3, 92, "12 个部署任务：门控选臂 vs 事后最优臂", size=19, color=GRAY, bold=True)
    for i, k in enumerate(order):
        col, row = i % 4, i // 4
        cx, cy = 8 + col * 12.5, 74 - row * 22
        if k == "scenario_gb1":
            c, mark = VERM, "×"
        elif k == "cao_pc3_upgrade":
            c, mark = ORANGE, "!"
        else:
            c, mark = GREEN, "√"
        ax.add_patch(Circle((cx, cy), 5.2, facecolor=c, edgecolor="none", zorder=3))
        _txt(ax, cx, cy, mark, size=22, color=WHITE, bold=True, ha="center")
        _txt(ax, cx, cy - 9.5, SHORT[k], size=16, color=GRAY, ha="center")
    _txt(ax, 3, 8, "√ 选对臂（10）    × 选错·显著代价（1）    ! 选错·不显著（1）",
         size=16, color=GRAY)
    _txt(ax, 57, 88, "10/12", size=48, color=GREEN, bold=True)
    _txt(ax, 74, 86, "与事后知识上界一致", size=18, color=GRAY)
    _rbox(ax, 56, 52, 42, 24, VERM, r=1.5)
    _txt(ax, 77, 70, "GB1 一次选错臂（真实代价）", size=18, color=WHITE, bold=True, ha="center")
    _txt(ax, 77, 62.5, f"代理 {_GB_PROXY}%  vs  回退 {_GB_FALL}%", size=18, color=WHITE, ha="center")
    _txt(ax, 77, 56, f"代价 {_GB_COST} 个百分点（p=0.0008）", size=17, color=WHITE, ha="center")
    _rbox(ax, 56, 33, 42, 14, GREEN, r=1.5)
    _txt(ax, 77, 43, "eTIS：拒绝有害代理", size=18, color=WHITE, bold=True, ha="center")
    _txt(ax, 77, 37, f"−24.06%（不显著）→ +73.75%", size=17, color=WHITE, ha="center")
    _txt(ax, 56, 22, "胜「总用回退」5/12 · 胜「总用代理」1/12（eTIS）", size=16, color=GRAY)
    _txt(ax, 56, 14, "门控是选择器：每次只能选一个臂，不是超级策略", size=16, color=GRAY)
    return _save(fig, "slide07_baseline.png", m)


def fig08_external(m):
    fig = _new_fig()
    ax = fig.add_axes([0.10, 0.24, 0.80, 0.60])
    names = [e[0] for e in EXTERNAL]
    vals = [e[2] for e in EXTERNAL]
    xpos = np.arange(3)
    ax.bar(xpos, vals, width=0.5, color=[BLUE, GREEN, ORANGE], zorder=2)
    ax.set_xticks(xpos)
    ax.set_xticklabels([f"{n}\n{g}" for n, g, _, _ in EXTERNAL], fontsize=18, color=GRAY)
    ax.set_ylim(0, 38)
    ax.set_ylabel("相对随机挑选的遗憾降低（%）", fontsize=17, color=GRAY)
    ax.tick_params(axis="y", labelsize=16, colors=GRAY)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(GRAY)
    for i, (_, _, v, p) in enumerate(EXTERNAL):
        ax.text(i, v + 1.0, f"{v:.2f}%", ha="center", fontsize=24, color=GRAY, fontweight="bold")
        ax.text(i, v + 5.2, f"p={p:.4f} 显著", ha="center", fontsize=16, color=GREEN)
    fx = fig.add_axes([0, 0, 1, 1]); fx.axis("off"); fx.set_xlim(0, 100); fx.set_ylim(0, 100)
    _txt(fx, 10, 93, "三个 2026 年新数据集 · 全部显著收益", size=20, color=BLUE, bold=True)
    _txt(fx, 10, 4, "回顾性评价 · 非盲测；前瞻性验证是下一步", size=16, color=GRAY)
    return _save(fig, "slide08_external.png", m)


def fig09_abstain(m):
    fig = _new_fig()
    ax = _canvas(fig)
    _txt(ax, 50, 92, "4 个弃权任务：2 个正确拒绝 + 2 个保守代价", size=20, color=BLUE,
         bold=True, ha="center")
    pos = [(3, 47), (52, 47), (3, 5), (52, 5)]
    for (name, l1, l2, kind), (x, y) in zip(ABSTAIN, pos):
        c = GREEN if kind == "correct" else ORANGE
        _rbox(ax, x, y, 45, 36, WHITE, ec=c, lw=2.5, r=1.5)
        ax.add_patch(Circle((x + 7, y + 28), 4.2, facecolor=c, edgecolor="none", zorder=3))
        _txt(ax, x + 7, y + 28, "√" if kind == "correct" else "!", size=20,
             color=WHITE, bold=True, ha="center")
        _txt(ax, x + 14, y + 28, name, size=20, color=c, bold=True)
        _txt(ax, x + 4, y + 17, l1, size=18, color=GRAY, bold=True)
        _txt(ax, x + 4, y + 8, l2, size=16, color=GRAY)
    return _save(fig, "slide09_abstain.png", m)


def fig10_mechanism(m):
    fig = _new_fig()
    pp = _PRED_GBA1["per_position"]
    x = np.array([p["wt_masked_logprob_35m"] for p in pp])
    y = np.array([p["regret_reduction"] for p in pp])
    ax = fig.add_axes([0.10, 0.17, 0.43, 0.68])
    ax.scatter(x, y, s=34, color=SKY, alpha=0.85, linewidths=0, zorder=2)
    b, a = np.polyfit(x, y, 1)
    xs = np.linspace(x.min(), x.max(), 50)
    ax.plot(xs, a + b * xs, color=BLUE, lw=2.5, zorder=3)
    ax.axhline(0, color=GRAY, lw=1, ls=":", zorder=1)
    ax.set_xticks(np.arange(-4, 1))
    ax.set_yticks(np.arange(-0.06, 0.03, 0.02))
    ax.set_xlabel("进化覆盖（低 → 高）", fontsize=17, color=GRAY)
    ax.set_ylabel("模型放大的逐位置收益", fontsize=17, color=GRAY)
    ax.tick_params(labelsize=16, colors=GRAY)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(GRAY)
    ax.set_title("GBA1：81 个位置的真实数据", fontsize=18, color=GRAY, pad=8)
    fx = fig.add_axes([0, 0, 1, 1]); fx.axis("off"); fx.set_xlim(0, 100); fx.set_ylim(0, 100)
    _txt(fx, 58, 88, "ρ = 0.380", size=40, color=BLUE, bold=True)
    _txt(fx, 58, 76, "p = 0.0008（万次置换检验）", size=18, color=GRAY)
    _txt(fx, 58, 67, "预测先写后验：覆盖越好，收益越大", size=17, color=GRAY)
    _rbox(fx, 57, 44, 41, 16, GREEN, r=1.5)
    _txt(fx, 77.5, 55, "RAD51D 同获确认", size=18, color=WHITE, bold=True, ha="center")
    _txt(fx, 77.5, 48.5, "ρ = 0.313，p = 0.028", size=17, color=WHITE, ha="center")
    _rbox(fx, 57, 22, 41, 16, GRAY, r=1.5)
    _txt(fx, 77.5, 33, "GCK 被证伪（如实记录）", size=18, color=WHITE, bold=True, ha="center")
    _txt(fx, 77.5, 26.5, "ρ = −0.027：放大确实没帮上忙", size=16, color=WHITE, ha="center")
    _txt(fx, 58, 10, "能解释 → 能预测 → 被检验（含证伪）", size=17, color=BLUE, bold=True)
    return _save(fig, "slide10_mechanism.png", m)


def fig11_conclusion(m):
    fig = _new_fig()
    ax = _canvas(fig)
    steps = [
        (2, "问题", "分数高\n≠ 功能好", GRAY),
        (26.5, "方法", "先量再信\n信 · 回退 · 弃权", BLUE),
        (51, "结果", "12/12 显著\n7/12 实质 ≥10%", GREEN),
        (75.5, "边界", "4 弃权 · GB1 代价\n回顾性 · 非盲测", ORANGE),
    ]
    for x, head, body, c in steps:
        _rbox(ax, x, 40, 22.5, 40, c, r=2)
        _txt(ax, x + 11.25, 72, head, size=20, color=WHITE, bold=True, ha="center")
        _txt(ax, x + 11.25, 55, body, size=18, color=WHITE, ha="center")
    for x in (24.5, 49, 73.5):
        _arrow(ax, x, 60, x + 2, 60, lw=3, ms=20)
    _txt(ax, 50, 24, "可信的 AI，知道何时不该上。", size=30, color=BLUE, bold=True, ha="center")
    _txt(ax, 50, 12, "每一步都有冻结数据与预注册检验支撑", size=17, color=GRAY, ha="center")
    return _save(fig, "slide11_conclusion.png", m)


# ---------------- PPT 组装 ----------------

SLIDES = [
    ("RGS：AI打分选候选，什么时候该信它？",
     "先在留出数据上量代理的高分区可不可信，再决定部署、回退或不部署。",
     "slide01_cover.png"),
    ("问题：分数高 ≠ 功能好",
     "平均预测准 ≠ 选得好。真实案例：按代理分数挑的候选，比随机挑还差 36.9%。",
     "slide02_problem.png"),
    ("意义：三大生物设计场景",
     "实验测不过来，AI 打分先筛候选；打分可信，疫苗、蛋白、基因治疗都受益。",
     "slide03_impact.png"),
    ("方法：先量一量，再决定信不信",
     "在双方都没见过的数据上校准，三条路：信代理、用简单回退、干脆不部署。",
     "slide04_method.png"),
    ("数据：16 个候选任务全景",
     "覆盖翻译、载体、蛋白功能等生物任务，其中 5 个来自 2026 年新数据集。",
     "slide05_data.png"),
    ("主结果：12 个部署任务全部真实收益",
     "12/12 显著优于随机挑选，其中 7 个任务遗憾降低 ≥10%。回顾性评价，非盲测。",
     "slide06_main.png"),
    ("强基线：多数选对臂，个别付代价",
     "10/12 任务与事后知识上界一致；GB1 选错一次，代价 30.77 个百分点，如实披露。",
     "slide07_baseline.png"),
    ("外部验证：新数据上也真帮上忙",
     "三个 2026 年新数据集全部显著收益；均为回顾性评价，前瞻验证是下一步。",
     "slide08_external.png"),
    ("弃权：知道何时不该上",
     "两个任务本征无信号，不部署就是正确决策；两个保守放弃小收益，代价如实披露。",
     "slide09_abstain.png"),
    ("机制：能解释，还能预测",
     "进化覆盖越好，放大模型收益越大；预测先写后验，两面确认、一面证伪都如实。",
     "slide10_mechanism.png"),
    ("结论：一条完整的证据链",
     "问题、方法、结果、边界，每一步都有冻结数据与预注册检验支撑。",
     "slide11_conclusion.png"),
]


def _check_slide_contract(title, intro):
    assert len(title) <= 20, (title, len(title))
    body = "".join(intro.split())
    assert len(body) <= 80, (intro, len(body))
    assert sum(intro.count(c) for c in "。！？") <= 3, intro
    assert "100%" not in title + intro
    for w in ("审计", "决策记录", "核验", "协议哈希"):
        assert w not in title + intro, w


def _style_run(run, size, color, bold):
    run.font.name = FONT
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.color.rgb = RGBColor.from_string(color.lstrip("#"))
    rpr = run._r.get_or_add_rPr()
    ea = rpr.find(qn("a:ea"))
    if ea is None:
        ea = rpr.makeelement(qn("a:ea"), {})
        rpr.append(ea)
    ea.set("typeface", FONT)


def _ppt_txt(slide, x, y, w, h, text, size, color, bold=False, align=PP_ALIGN.LEFT):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    p = tf.paragraphs[0]
    p.alignment = align
    p.line_spacing = LINE_SPACING
    r = p.add_run()
    r.text = text
    _style_run(r, size, color, bold)
    return tb


def main():
    FIGDIR.mkdir(parents=True, exist_ok=True)
    m = {}
    builders = [fig01_cover, fig02_problem, fig03_impact, fig04_method, fig05_data,
                fig06_main, fig07_baseline, fig08_external, fig09_abstain,
                fig10_mechanism, fig11_conclusion]
    for b in builders:
        b(m)
    # 图内文字守卫：禁词与数字口径
    for name, info in m.items():
        joined = "\n".join(info["texts"])
        assert "100%" not in joined, name
        for w in ("审计", "决策记录", "核验计数", "协议哈希"):
            assert w not in joined, (name, w)

    prs = Presentation()
    prs.slide_width = Inches(W)
    prs.slide_height = Inches(H)
    slide_meta = []
    for i, (title, intro, png) in enumerate(SLIDES, 1):
        _check_slide_contract(title, intro)
        s = prs.slides.add_slide(prs.slide_layouts[6])
        _ppt_txt(s, 0.55, 0.30, 11.5, 0.62, title, 28, BLUE, bold=True)
        _ppt_txt(s, 12.35, 0.35, 0.60, 0.50, str(i), 18, GRAY, align=PP_ALIGN.RIGHT)
        _ppt_txt(s, 0.55, 0.98, 12.23, 0.78, intro, 18, GRAY)
        path = FIGDIR / png
        img = Image.open(path)
        assert abs(img.height / img.width - IMG_H / IMG_W) < 1e-3
        s.shapes.add_picture(str(path), Inches(IMG_X), Inches(IMG_Y),
                             width=Inches(IMG_W), height=Inches(IMG_H))
        slide_meta.append({"slide": i, "title": title, "intro": intro,
                           "title_chars": len(title),
                           "intro_chars": len("".join(intro.split())),
                           "intro_sentences": sum(intro.count(c) for c in "。！？"),
                           "figure": png,
                           "image_area_frac": IMG_W * IMG_H / (W * H)})
    prs.save(OUT)
    manifest = {
        "deck": str(OUT), "n_slides": len(SLIDES),
        "layout": {"slide_w_in": W, "slide_h_in": H,
                   "image": {"x": IMG_X, "y": IMG_Y, "w": IMG_W, "h": IMG_H,
                             "area_frac": IMG_W * IMG_H / (W * H)}},
        "slides": slide_meta, "figures": m,
        "numbers": {
            "deployed_rel_pct": {k: round(v, 2) for k, v in BARS},
            "n_deployed": 12, "n_significant": 12, "n_material": 7,
            "oracle_match": 10, "sig_better_fallback": 5, "sig_better_proxy": 1,
            "gb1_proxy_pct": _GB_PROXY, "gb1_fallback_pct": _GB_FALL,
            "gb1_cost_pp": _GB_COST, "gb1_p": 0.0008,
            "etis_proxy_pct": _ETIS_PROXY, "etis_gated_pct": _ETIS_GATED,
            "external": [{"name": n, "gse": g, "rel_pct": round(v, 2), "p": round(p, 4)}
                         for n, g, v, p in EXTERNAL],
            "abstain_costs": {"gck_full": 4.20, "hek_v4": 8.65},
            "mrna_stability": {"rho": -0.766, "rel_pct": -36.9},
            "mechanism": {"gba1": {"rho": 0.380, "p": 0.0008, "n": 81},
                          "rad51d": {"rho": 0.313, "p": 0.028},
                          "gck": {"rho": -0.027, "p": 0.824}},
        },
        "nature": "回顾性评价 · 非盲测；零新 test 评价，数字只读自冻结 JSON",
    }
    MANIFEST.write_text(json.dumps(manifest, ensure_ascii=False, indent=1))
    print(f"saved {OUT} ({len(prs.slides._sldIdLst)} slides)")
    print(f"figures + manifest -> {FIGDIR}")
    for sm in slide_meta:
        print(f"  S{sm['slide']:02d} title={sm['title_chars']}字 intro={sm['intro_chars']}字 "
              f"img={sm['image_area_frac']:.1%} {sm['figure']}")


if __name__ == "__main__":
    main()