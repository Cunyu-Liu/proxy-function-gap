#!/usr/bin/env python3
"""大组会 PPT v4（顶刊配图重做）。2026-12-03。

用户反馈：图太丑/不够多/不够好看/老旧/配色丑。本版按 plot-is-all-you-need 图库
参考 + scientific-figure-making house style 全部新画 12 张图：
- 字体 Arial/Helvetica/微软雅黑 栈；主蓝 #0F4D92/#3775BA、增益绿带 #DDF3DE/#AADCA9/#8BCF8B、
  对照红粉 #F6CFCB/#E9A6A1/#B64342、中性 #CFCECE/#767676/#4D4D4D、金 #FFD700 仅封面一处；
- 去顶/右边框、无框图例、显式轴限、图内文字 >=16pt、柱黑边 1.5-3、数值直接标注、
  dpi>=300（密集图 600）、PNG+PDF+SVG 三件套；
- 每页恰 1 张大图（>=65% 版面）、标题 <=20 字 28pt、介绍 <=3 句 <=80 字 18pt、
  微软雅黑、1.5 行距、bbox 无重叠。

参考图（gallery）与部件清单见每张图函数头注与 manifest。
全部数字只读自冻结 JSON / 冻结 npz（零新 test 评价）；问题页散点为真实冻结逐候选数据。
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
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Patch, Polygon, Rectangle
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[2]
FIGDIR = ROOT / "deliverables" / "figures" / "slide_group_v4_20261203"
OUT = ROOT / "deliverables" / "ppt" / "proxy_function_gap_group_meeting_v4_20261203.pptx"
MANIFEST = FIGDIR / "manifest.json"

# ---------------- 冻结数据（只读） ----------------

def _load(rel):
    return json.loads((ROOT / rel).read_text())


_ABR_SRC = _load("deliverables/figures/v13/source_data/rgs_v3_2_abstain_summary.json")
_ABR = {r["surface"]: r for r in _ABR_SRC["rows"]}
_DEPLOY = _ABR_SRC["deployed_surfaces"]
_ABSTAIN = _ABR_SRC["abstained_surfaces"]
_V13B = _load("deliverables/figures/v13/v13_3_plot_data.json")["fig1"]["b"]
_GA = _load(".pool_staging/gate_increment_staging/results/summary.json")["aggregates"]
_GPS = _load(".pool_staging/gate_increment_staging/results/per_surface.json")
_STUDY = {r["study"]: r for r in _load(".pool_staging/v11_methods/study_level_summary.json")["study_rows"]}
_PRED = {n: _load(f".pool_staging/esm_scale_staging/results/predictability_{n}.json")
         for n in ("gba1", "rad51d", "gck_missense")}
_PROS = _load(".pool_staging/prospective_firsteval_staging/results/summary.json")
_NPZ = np.load(ROOT / ".pool_staging/prospective_firsteval_staging/results/scores_all.npz")

# ---- headline 断言（逐点对照冻结 JSON） ----
assert _ABR_SRC["n_candidates"] == 16 and _ABR_SRC["n_deployed"] == 12
assert _ABR_SRC["n_abstained"] == 4 and _ABR_SRC["all_deployed_significant"]
assert len(_DEPLOY) == 12 and all(_ABR[k]["test_significant"] for k in _DEPLOY)
assert sum(1 for k in _DEPLOY if _ABR[k]["test_rel_pct"] >= 10) == 7
assert _GA["n_deployed_gated_equals_oracle"] == 10
assert _GA["n_deployed_gated_sig_better_always_fallback"] == 5
assert _GA["n_deployed_gated_sig_better_always_proxy"] == 1
assert _GA["n_deployed_gated_sig_worse_always_proxy"] == 1
assert _GA["gated_sig_worse_always_proxy_surfaces"] == ["scenario_gb1"]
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
assert round(_PRED["gba1"]["spearman_rho"], 3) == 0.380
assert round(_PRED["gba1"]["permutation_p_two_sided"], 4) == 0.0008
assert _PRED["gba1"]["n_positions"] == 81
assert round(_PRED["rad51d"]["spearman_rho"], 3) == 0.313
assert round(_PRED["rad51d"]["permutation_p_two_sided"], 3) == 0.028
assert _PRED["rad51d"]["n_positions"] == 49
assert round(_PRED["gck_missense"]["spearman_rho"], 3) == -0.027
assert round(_PRED["gck_missense"]["permutation_p_two_sided"], 3) == 0.824
assert _PRED["gck_missense"]["n_positions"] == 66
assert round(_ABR["gse304851_gck"]["test_rel_pct"], 2) == 4.20
assert round(_ABR["hek_n50_v4"]["test_rel_pct"], 2) == 8.65

# ---- 森林图数据：rel% 点估计 + 冻结 CI 换算到 % 尺度 ----
FOREST = []  # (surface, label, rel, ci_lo, ci_hi, p, decision, material)
SHORT = {
    "etis_tie": "eTIS 起始", "scenario_gfp": "GFP 荧光", "ogden": "AAV2 肝靶向",
    "gba1_esm": "GBA1 酶活", "rad51d_esm": "RAD51D 适应度", "defined_tcell_r1": "T-cell r1",
    "defined_hepg2_r1": "HepG2 翻译", "gck_missense_esm": "GCK 错义",
    "defined_tcell_r2": "T-cell r2", "scenario_gb1": "GB1 结合",
    "cao_pc3_upgrade": "Cao 内源", "scenario_aav9": "AAV9 产量",
    "hek_n50_v4": "HEK 扩数据", "rbm20_splice_esm": "RBM20 剪接",
    "gse304851_gck": "GCK 全池", "gse349290": "GSE349290",
}


def _v13_key(k):
    return "etis" if k == "etis_tie" else k


for k in _DEPLOY + _ABSTAIN:
    r = _ABR[k]
    rel = r["test_rel_pct"]
    if k == "hek_n50_v4":  # v13 面板用旧名 n50_hek293t_r1；v4 面随机遗憾由冻结 delta/rel 反推
        R = -r["test_delta"] / (rel / 100.0)
        ci = sorted(-np.array(r["test_ci95"]) / R * 100.0)
    else:
        fv = _V13B[_v13_key(k)]["value"]
        R = fv["random_regret"]
        assert abs(-r["test_delta"] / R * 100.0 - rel) < 1e-6, k
        ci = sorted(-np.array(r["test_ci95"]) / R * 100.0)
        assert np.allclose(ci, fv["ci_pct"], atol=1e-6), (k, ci, fv["ci_pct"])
    sig_rule = (r["test_ci95"][1] < 0) and (r["test_p"] < 0.05)
    assert sig_rule == r["test_significant"], k
    FOREST.append({"surface": k, "label": SHORT[k], "rel": rel,
                   "ci": [float(ci[0]), float(ci[1])], "p": r["test_p"],
                   "decision": r["decision"], "material": rel >= 10})
FOREST.sort(key=lambda d: (d["decision"] != "deploy", -d["rel"]))
assert len(FOREST) == 16

# ---- 强基线点阵分类 ----
MATCH, WRONG_SIG, WRONG_NS = [], [], []
for k in _DEPLOY:
    e = _GPS[k]
    if e["gated_arm"] == e["oracle_arm"]:
        MATCH.append(k)
    elif e["contrasts"]["gated_minus_oracle"]["sig_worse_a_vs_b"]:
        WRONG_SIG.append(k)
    else:
        WRONG_NS.append(k)
assert len(MATCH) == 10 and WRONG_SIG == ["scenario_gb1"] and WRONG_NS == ["cao_pc3_upgrade"]
BF = [k for k in _DEPLOY if _GPS[k]["contrasts"]["gated_minus_always_fallback"]["sig_improve_a_over_b"]]
BP = [k for k in _DEPLOY if _GPS[k]["contrasts"]["gated_minus_always_proxy"]["sig_improve_a_over_b"]]
assert len(BF) == 5 and BP == ["etis_tie"]

# ---- 外部排序横条（含 analysis-prospective 新面） ----
EXTERNAL = [
    ("GBA1 酶活", "GSE346421 · 回顾性", _ABR["gba1_esm"]["test_rel_pct"], _ABR["gba1_esm"]["test_p"]),
    ("RAD51D 适应度", "GSE312720 · 回顾性", _ABR["rad51d_esm"]["test_rel_pct"], _ABR["rad51d_esm"]["test_p"]),
    ("TIE 翻译起始（新面）", "GSE324577 · 分析前瞻首评",
     _PROS["arms"]["gated"]["relative_regret_reduction_pct"],
     _PROS["contrasts"]["gated_minus_random"]["p_two_sided_sign"]),
    ("GCK 错义互作", "GSE304851 · 回顾性", _ABR["gck_missense_esm"]["test_rel_pct"], _ABR["gck_missense_esm"]["test_p"]),
]
EXTERNAL.sort(key=lambda e: -e[2])
assert [round(e[2], 2) for e in EXTERNAL] == [29.78, 24.67, 16.88, 9.79]
assert all(e[3] < 0.05 for e in EXTERNAL)
assert _PROS["gated_significant"] and _PROS["gated_material_S1"] and _PROS["n_test"] == 822

# ---- 问题页：真实冻结逐候选散点（分析前瞻首评测试集） ----
_te = _NPZ["split"] == "test"
assert int(_te.sum()) == 822
LAB = _NPZ["label"][_te]
CNN = _NPZ["s_cnn_raw"][_te]
RID = _NPZ["s_ridge_raw"][_te]
K = 83  # 冻结 k_decile
TOP_CNN = np.argsort(-CNN)[:K]
TOP_RID = np.argsort(-RID)[:K]
assert (CNN == CNN[TOP_CNN[-1]]).sum() == 1  # 边界无并列 -> 高亮集合即冻结前10%选择
assert (RID == RID[TOP_RID[-1]]).sum() == 1
MEAN_ALL = float(LAB.mean())
MEAN_CNN = float(LAB[TOP_CNN].mean())
MEAN_RID = float(LAB[TOP_RID].mean())
CNN_RHO = _PROS["arms"]["cnn"]["global_spearman"]
RID_RHO = _PROS["arms"]["ridge"]["global_spearman"]
CNN_REL = _PROS["arms"]["cnn"]["relative_regret_reduction_pct"]
CNN_P = _PROS["contrasts"]["cnn_minus_random"]["p_two_sided_sign"]
CNN_RECALL = _PROS["arms"]["cnn"]["tail_recall_decile"]
RID_RECALL = _PROS["arms"]["ridge"]["tail_recall_decile"]
PROS_REL = _PROS["arms"]["gated"]["relative_regret_reduction_pct"]
assert round(CNN_RHO, 3) == -0.128 and round(RID_RHO, 3) == 0.729
assert round(CNN_REL, 2) == -5.18 and CNN_P > 0.05
assert round(CNN_RECALL * 100, 1) == 6.0 and round(RID_RECALL * 100, 1) == 34.9
assert round(PROS_REL, 2) == 16.88

# ---------------- house style ----------------

BLUE, BLUE2 = "#0F4D92", "#3775BA"
G1, G2, G3 = "#DDF3DE", "#AADCA9", "#8BCF8B"
R1, R2, RS = "#F6CFCB", "#E9A6A1", "#B64342"
N1, N2, N3 = "#CFCECE", "#767676", "#4D4D4D"
GOLD = "#FFD700"
WHITE = "#FFFFFF"

FONT = "微软雅黑"
LINE_SPACING = 1.5
W, H = 13.333, 7.5
IMG_X, IMG_Y, IMG_W, IMG_H = 0.55, 1.85, 12.23, 5.4
assert IMG_W * IMG_H / (W * H) >= 0.65
FIG_W, FIG_H = IMG_W, IMG_H  # 1:1 物理尺寸嵌入，图内 pt 即投影 pt

for f in ("msyh_regular.ttf", "msyh_bold.ttf"):
    fm.fontManager.addfont(str(Path.home() / "Library" / "Fonts" / f))
plt.rcParams.update({
    "font.family": ["Arial", "Helvetica", "Microsoft YaHei", "DejaVu Sans", "sans-serif"],
    "font.size": 16,
    "axes.unicode_minus": False,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 2.0,
    "legend.frameon": False,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})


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


def _rbox(ax, x, y, w, h, fc, ec="none", lw=0, r=1.2, alpha=1.0, z=1, hatch=None):
    p = FancyBboxPatch((x, y), w, h,
                       boxstyle=f"round,pad=0,rounding_size={r}",
                       facecolor=fc, edgecolor=ec, linewidth=lw,
                       alpha=alpha, zorder=z, mutation_aspect=1)
    if hatch:
        p.set_hatch(hatch)
    ax.add_patch(p)
    return p


def _txt(ax, x, y, s, size=18, color=N3, bold=False, ha="left", va="center", z=5, **kw):
    return ax.text(x, y, s, fontsize=size, color=color,
                   fontweight="bold" if bold else "normal",
                   ha=ha, va=va, zorder=z, linespacing=1.3, **kw)


def _arrow(ax, x0, y0, x1, y1, color=N2, lw=2.5, ms=18, z=4):
    a = FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                        mutation_scale=ms, color=color, linewidth=lw, zorder=z)
    ax.add_patch(a)
    return a


def _clean_ax(ax, tick=16):
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(N3)
    ax.tick_params(labelsize=tick, colors=N3, width=1.5, length=4)


def _save(fig, name, manifest, dpi=300, reference="", parts=None):
    """渲染审计：字号 >=16、文字不互叠、不出界；PNG+PDF+SVG 三件套。"""
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    active = list(fig.texts)
    for lg in fig.legends:
        active += list(lg.texts)
    for ax in fig.axes:
        active += list(ax.texts) + [ax.title, ax.xaxis.label, ax.yaxis.label]
        lg = ax.get_legend()
        if lg is not None:
            active += list(lg.texts)
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = axis.get_view_interval()
            for t in axis.get_major_ticks() + axis.get_minor_ticks():
                if lo <= t.get_loc() <= hi:
                    active += [t.label1, t.label2]
    texts, sizes, boxes = [], [], []
    for t in active:
        s = t.get_text()
        if s and s.strip() and t.get_visible():
            sizes.append(float(t.get_fontsize()))
            texts.append(s)
            boxes.append(t.get_window_extent(rend))
    assert min(sizes) >= 16, (name, min(sizes))
    fw, fh = fig.bbox.width, fig.bbox.height
    for s, b in zip(texts, boxes):
        assert b.x0 >= -1 and b.y0 >= -1 and b.x1 <= fw + 1 and b.y1 <= fh + 1, \
            (name, "out_of_bounds", s, (b.x0, b.y0, b.x1, b.y1), (fw, fh))
    overlaps = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            inter = boxes[i].intersection(boxes[i], boxes[j])
            if inter is not None and inter.width > 2 and inter.height > 2:
                overlaps.append((texts[i], texts[j], inter.width, inter.height))
    assert not overlaps, (name, "text_overlap", overlaps)
    base = FIGDIR / Path(name).stem
    fig.savefig(f"{base}.png", dpi=dpi, facecolor=WHITE)
    fig.savefig(f"{base}.pdf", facecolor=WHITE)
    fig.savefig(f"{base}.svg", facecolor=WHITE)
    plt.close(fig)
    manifest[name] = {"min_fontsize_pt": min(sizes), "n_texts": len(texts),
                      "texts": texts, "dpi": dpi, "reference": reference,
                      "parts": parts or [], "render_audit": "pass(no overlap, in bounds, >=16pt)",
                      "files": [f"{base.stem}.png", f"{base.stem}.pdf", f"{base.stem}.svg"]}
    return f"{base}.png"


# ---------------- 12 张幻灯片图 ----------------

def fig01_cover(m):
    """封面。部件：左侧大字标题+金色细线（house 高亮仅此一处）；右侧决策母题
    （蓝输入->蓝门控->蓝主/绿回退/灰弃权三分支）；底部四枚headline数字芯片。"""
    fig = _new_fig()
    ax = _canvas(fig)
    _txt(ax, 4, 64, "RGS", size=96, color=BLUE, bold=True)
    ax.add_patch(Rectangle((4.5, 55.5), 15, 1.1, facecolor=GOLD, edgecolor="none", zorder=3))
    _txt(ax, 4.5, 48, "Reliability-Gated Selection", size=20, color=N3)
    _txt(ax, 4.5, 38, "可靠性门控选择", size=26, color=N3, bold=True)
    _txt(ax, 4.5, 28, "Proxy–Function Gap 课题 · 大组会 · 2026-12-03", size=16, color=N2)
    _txt(ax, 4.5, 20, "回顾性评价 · 非盲测", size=16, color=RS, bold=True)
    _rbox(ax, 58, 74, 36, 12, BLUE2, r=1.5)
    _txt(ax, 76, 80, "AI 代理打分", size=20, color=WHITE, bold=True, ha="center")
    _arrow(ax, 76, 74, 76, 66, color=N2, lw=3)
    _rbox(ax, 58, 52, 36, 13, BLUE, r=1.5)
    _txt(ax, 76, 58.5, "可靠性门控：先量可信度", size=18, color=WHITE, bold=True, ha="center")
    for x, label, c, tc in ((52, "信代理", BLUE, WHITE), (67.5, "用回退", G3, N3), (83, "不部署", N2, WHITE)):
        _arrow(ax, 76, 52, x + 6.5, 41, color=N2, lw=2.5)
        _rbox(ax, x, 28, 13, 12, c, r=1.5)
        _txt(ax, x + 6.5, 34, label, size=18, color=tc, bold=True, ha="center")
    chips = [(4, "12/12", "部署显著", G3), (27, "7/12", "实质收益≥10%", G3),
             (50, "10/12", "匹配事后上界", G3), (73, "4", "弃权任务面", N2)]
    for x, num, lab, ec in chips:
        _rbox(ax, x, 5, 22, 13, G1 if ec == G3 else "#F2F2F2", ec=ec, lw=2, r=1.2)
        _txt(ax, x + 11, 12.8, num, size=22, color=BLUE, bold=True, ha="center")
        _txt(ax, x + 11, 7.6, lab, size=16, color=N3, ha="center")
    return _save(fig, "slide01_cover.png", m, reference="house-style 封面（自绘）",
                 parts=["三分支母题←方法页同构", "headline芯片←冻结summary计数"])


def fig02_problem(m):
    """问题页。参考 pred-vs-obs-model-grid：双面板 pred-vs-obs 散点、每面板右下角/
    右上角圆角指标框、主角面板红框；红框突出 CNN 选错的前10%点。真实冻结数据：
    分析前瞻首评测试集 n=822（scores_all.npz），指标全部来自冻结 summary.json。
    右侧卡：mRNA 稳定性真实案例（study_level_summary.json）。"""
    fig = _new_fig()
    ya, yb = -80, 1880
    axa = fig.add_axes([0.085, 0.17, 0.285, 0.70])
    axb = fig.add_axes([0.425, 0.17, 0.285, 0.70])
    for ax, scores, top, hi_c, hi_fc, mean_sel, title, frame in (
            (axa, CNN, TOP_CNN, RS, "none", MEAN_CNN, "(a) CNN 代理：高分选错", RS),
            (axb, RID, TOP_RID, G3, G3, MEAN_RID, "(b) 简单回退：选得准", N3)):
        ax.scatter(scores, LAB, s=16, color=BLUE2, alpha=0.5, linewidths=0, zorder=2)
        if hi_fc == "none":
            ax.scatter(scores[top], LAB[top], s=80, facecolors="none", edgecolors=hi_c,
                       linewidths=1.8, zorder=4)
        else:
            ax.scatter(scores[top], LAB[top], s=55, facecolors=hi_fc, edgecolors="black",
                       linewidths=0.8, zorder=4)
        ax.axhline(MEAN_ALL, color=N2, ls="--", lw=2, zorder=3)
        ax.axhline(mean_sel, color=hi_c if hi_fc == "none" else G3, lw=2.5, zorder=3)
        ax.set_xlim(scores.min() - 0.05 * np.ptp(scores), scores.max() + 0.05 * np.ptp(scores))
        ax.set_ylim(ya, yb)
        ax.set_title(title, fontsize=18, color=N3, fontweight="bold", pad=8)
        ax.tick_params(labelsize=16, colors=N3)
        for sp in ax.spines.values():
            sp.set_color(frame)
            sp.set_linewidth(2.5 if frame == RS else 2.0)
        ax.set_xlabel("代理分数（MRL 单位）" if ax is axa else "回退分数（ridge）",
                      fontsize=16, color=N3)
    axa.set_ylabel("实测 TIE（GFP 强度）", fontsize=17, color=N3)
    axa.text(0.02, 0.155, f"全体均值 {MEAN_ALL:.1f}", transform=axa.transAxes,
             fontsize=16, color=N2, va="bottom",
             bbox=dict(boxstyle="round,pad=0.2", fc=WHITE, ec="none", alpha=0.85))
    axa.text(0.02, 0.03, f"CNN 前10%均值 {MEAN_CNN:.1f}", transform=axa.transAxes,
             fontsize=16, color=RS, va="bottom",
             bbox=dict(boxstyle="round,pad=0.25", fc=WHITE, ec="none", alpha=0.85))
    axb.text(0.02, 0.155, f"全体均值 {MEAN_ALL:.1f}", transform=axb.transAxes,
             fontsize=16, color=N2, va="bottom",
             bbox=dict(boxstyle="round,pad=0.2", fc=WHITE, ec="none", alpha=0.85))
    axb.text(0.02, 0.29, f"回退前10%均值 {MEAN_RID:.1f}", transform=axb.transAxes,
             fontsize=16, color=N3, va="bottom",
             bbox=dict(boxstyle="round,pad=0.25", fc=WHITE, ec="none", alpha=0.85))
    axa.text(0.97, 0.97, f"ρ = {CNN_RHO:.3f}\n前10%命中 {CNN_RECALL*100:.1f}%\nvs随机 {CNN_REL:.2f}%（不显著）".replace("-", "−"),
             transform=axa.transAxes, ha="right", va="top", fontsize=16, color=N3,
             linespacing=1.35, zorder=6,
             bbox=dict(boxstyle="round,pad=0.35", fc=R1, ec=RS, lw=1.5))
    axb.text(0.03, 0.97, f"ρ = +{RID_RHO:.3f}\n前10%命中 {RID_RECALL*100:.1f}%\n门控收益 +{PROS_REL:.2f}%（显著）",
             transform=axb.transAxes, ha="left", va="top", fontsize=16, color=N3,
             linespacing=1.35, zorder=6,
             bbox=dict(boxstyle="round,pad=0.35", fc=G1, ec=G3, lw=1.5))
    fx = _canvas(fig)
    _rbox(fx, 73.5, 8, 25.5, 86, WHITE, ec=N1, lw=1.5, r=1.5)
    _txt(fx, 76, 88, "真实案例 · mRNA 稳定性", size=18, color=N3, bold=True)
    _txt(fx, 76, 74, "−36.9%", size=46, color=RS, bold=True)
    _txt(fx, 76, 62, "按代理挑，比随机还差", size=18, color=N3, bold=True)
    _txt(fx, 76, 53, "ρ = −0.766（负相关）", size=16, color=N2)
    _txt(fx, 76, 41, "平均预测准 ≠ 选得好", size=18, color=BLUE, bold=True)
    _txt(fx, 76, 28, "散点为真实冻结数据：\n分析前瞻首评测试集 n=822", size=16, color=N2)
    _txt(fx, 75.5, 14, "TIE = 翻译起始效率（GFP）", size=16, color=N2)
    return _save(fig, "slide02_problem.png", m, reference="pred-vs-obs-model-grid",
                 parts=["双面板pred-vs-obs+指标圆角框←参考图", "主角面板红框←参考图",
                        "红框突出选错点←任务要求", "配色←house蓝点/绿回退/红警示"])


def fig03_impact(m):
    """意义页。三应用卡（蓝/绿/红粉边）+底部流程带；几何小图标示意。"""
    fig = _new_fig()
    ax = _canvas(fig)
    cards = [
        (3, "mRNA 疫苗", "让蛋白表达更高", BLUE),
        (36, "蛋白质工程", "挑结合更强的突变体", G3),
        (69, "基因治疗", "让载体精准到达器官", RS),
    ]
    for x, title, sub, c in cards:
        _rbox(ax, x, 30, 28, 58, WHITE, ec=c, lw=2.5, r=1.5)
        cx = x + 14
        if title == "mRNA 疫苗":
            ax.add_patch(Circle((cx, 70), 8.5, facecolor=G1, edgecolor=BLUE, lw=2, zorder=3))
            xs = np.linspace(cx - 6, cx + 6, 60)
            ax.plot(xs, 70 + 2.2 * np.sin((xs - cx) * 1.4), color=BLUE, lw=2.5, zorder=4)
        elif title == "蛋白质工程":
            ax.add_patch(Polygon([[cx - 7, 63], [cx - 2, 76], [cx + 3, 68], [cx + 7, 77],
                                  [cx + 8, 64], [cx, 61]], closed=True,
                                 facecolor=G2, edgecolor=G3, lw=1.5, zorder=3))
            ax.add_patch(Circle((cx + 5.5, 75.5), 1.8, facecolor=GOLD, edgecolor="none", zorder=4))
        else:
            hexa = [[cx + 8 * np.cos(a), 70 + 8 * np.sin(a)]
                    for a in np.linspace(np.pi / 6, 2 * np.pi + np.pi / 6, 7)]
            ax.add_patch(Polygon(hexa, closed=True, facecolor=R1, edgecolor=RS, lw=2, zorder=3))
            ax.add_patch(Circle((cx, 70), 3, facecolor=WHITE, edgecolor="none", zorder=4))
        _txt(ax, cx, 51, title, size=22, color=N3, bold=True, ha="center")
        _txt(ax, cx, 41, sub, size=17, color=N2, ha="center")
    _rbox(ax, 3, 8, 94, 14, "#F2F2F2", ec=N1, lw=1.5, r=1.5)
    _txt(ax, 12, 15, "海量候选序列", size=18, color=N3, bold=True, ha="center")
    _arrow(ax, 22, 15, 30, 15)
    _txt(ax, 41, 15, "AI 打分初筛", size=18, color=BLUE, bold=True, ha="center")
    _arrow(ax, 51, 15, 59, 15)
    _txt(ax, 73, 15, "少量湿实验验证", size=18, color=RS, bold=True, ha="center")
    _txt(ax, 93, 15, "省钱省时", size=17, color=N3, ha="center")
    return _save(fig, "slide03_impact.png", m, reference="house-style 卡片（自绘，图标为示意）",
                 parts=["三卡+流程带←v3布局换house配色", "图标示意"])


def fig04_data(m):
    """数据全景。16 面按 5 家族分列；部署=绿底黑边芯片，弃权=灰底斜纹（print-safe hatch）。"""
    fig = _new_fig()
    ax = _canvas(fig)
    groups = [
        (1.5, 20.5, "mRNA 翻译", BLUE, WHITE,
         [("T-cell r1", "deploy"), ("T-cell r2", "deploy"), ("HepG2 翻译", "deploy"),
          ("HEK 扩数据", "abstain"), ("Cao 内源", "deploy")]),
        (23.5, 14.5, "病毒载体", BLUE2, WHITE,
         [("AAV2 肝靶向", "deploy"), ("AAV9 产量", "deploy")]),
        (39.5, 14.5, "蛋白功能", G3, N3,
         [("GB1 结合", "deploy"), ("GFP 荧光", "deploy")]),
        (55.5, 26, "2026 新数据 ×5", N3, WHITE,
         [("GBA1 酶活", "deploy"), ("RAD51D 适应度", "deploy"), ("GCK 错义", "deploy"),
          ("RBM20 剪接", "abstain"), ("eTIS 起始", "deploy")]),
        (83, 15.5, "外部边界", N2, WHITE,
         [("GSE349290", "abstain"), ("GCK 全池", "abstain")]),
    ]
    n_dep = n_abs = 0
    for x, w, title, c, tc, chips in groups:
        _rbox(ax, x, 16, w, 72, WHITE, ec=c, lw=2.5, r=1.5)
        _rbox(ax, x, 78, w, 10, c, r=1.5)
        _txt(ax, x + w / 2, 83, title, size=17, color=tc, bold=True, ha="center")
        n = len(chips)
        step = 60 / n
        for i, (chip, dec) in enumerate(chips):
            cy = 74 - (i + 0.5) * step
            if dec == "deploy":
                _rbox(ax, x + 1.2, cy - step * 0.36, w - 2.4, step * 0.72, G1,
                      ec="black", lw=1.5, r=1)
                n_dep += 1
            else:
                _rbox(ax, x + 1.2, cy - step * 0.36, w - 2.4, step * 0.72, N1,
                      ec=N2, lw=1.5, r=1, hatch="//")
                n_abs += 1
            _txt(ax, x + w / 2, cy, chip, size=16, color=N3, ha="center")
    assert (n_dep, n_abs) == (12, 4)
    _txt(ax, 50, 8, "共 16 个候选任务面：绿底 = 部署（12），灰底斜纹 = 弃权（4）", size=17,
         color=N3, ha="center")
    return _save(fig, "slide04_data.png", m, dpi=600,
                 reference="stacked-bars-two-part-rank（分类芯片+hatch print-safe）",
                 parts=["家族分列←v3布局", "黑边芯片+hatch←house/common-patterns"])


def fig05_method(m):
    """方法页。clean 三分支流程：蓝主（信代理）/绿回退/灰弃权；左侧校准箱+门控菱形。"""
    fig = _new_fig()
    ax = _canvas(fig)
    _rbox(ax, 3, 30, 26, 44, BLUE, r=1.5)
    _txt(ax, 16, 64, "留出数据上量一量", size=21, color=WHITE, bold=True, ha="center")
    _txt(ax, 16, 52, "① 高分区是否可信", size=18, color=WHITE, ha="center")
    _txt(ax, 16, 43, "② 分数是否退化", size=18, color=WHITE, ha="center")
    _txt(ax, 16, 35, "（几乎全相同）", size=16, color=WHITE, ha="center")
    _arrow(ax, 29, 52, 37, 52, lw=3)
    ax.add_patch(Polygon([[46, 66], [56, 52], [46, 38], [36, 52]], closed=True,
                         facecolor=BLUE2, edgecolor="none", zorder=3))
    _txt(ax, 46, 52, "门控", size=21, color=WHITE, bold=True, ha="center")
    branches = [
        (78, "信代理", "用代理挑候选", BLUE, WHITE),
        (52, "用简单回退", "保底小模型顶上", G3, N3),
        (26, "不部署", "没有可信信号就停", N2, WHITE),
    ]
    for y, t1, t2, c, tc in branches:
        _arrow(ax, 56, 52, 66, y, lw=2.5)
        _rbox(ax, 66, y - 9, 31, 18, c, r=1.5)
        _txt(ax, 81.5, y + 3.5, t1, size=20, color=tc, bold=True, ha="center")
        _txt(ax, 81.5, y - 4, t2, size=16, color=tc, ha="center")
    _txt(ax, 16, 20, "双方都没见过的数据", size=16, color=N2, ha="center")
    _txt(ax, 16, 13, "只评一次，不回头调参", size=16, color=N2, ha="center")
    return _save(fig, "slide05_method.png", m, reference="house-style 流程（自绘）",
                 parts=["三分支蓝主/绿回退/灰弃权←任务要求", "菱形门控←v3母题换色"])


def fig06_main(m):
    """主结果页。参考 oa-tech-pone-0258309-f05 点区间森林：16 行（12 部署+4 弃权），
    显著实心绿（≥10% 深绿）/弃权显著空心绿/不显著空心灰/负面空心红；冻结 bootstrap
    百分位 CI 横杆；数值直接标在区间右侧；10% 实质门槛虚线；图例集中下方。"""
    fig = _new_fig()
    ax = fig.add_axes([0.185, 0.25, 0.665, 0.685])
    n = len(FOREST)
    ypos = np.arange(n)[::-1]
    for i, d in enumerate(FOREST):
        y = ypos[i]
        rel, (lo, hi) = d["rel"], d["ci"]
        if d["decision"] == "deploy":
            fc, ec, filled = (G3 if d["material"] else G2), "black", True
        elif rel < 0:
            fc, ec, filled = WHITE, RS, False
        elif d["p"] < 0.05 and d["ci"][1] < 0:
            fc, ec, filled = WHITE, G3, False
        else:
            fc, ec, filled = WHITE, N2, False
        ax.plot([lo, hi], [y, y], color=N3, lw=2.2, zorder=2)
        ax.plot([lo, lo], [y - 0.14, y + 0.14], color=N3, lw=2.2, zorder=2)
        ax.plot([hi, hi], [y - 0.14, y + 0.14], color=N3, lw=2.2, zorder=2)
        ax.scatter([rel], [y], s=130, facecolors=fc if filled else WHITE,
                   edgecolors=ec, linewidths=1.3 if filled else 2.5, zorder=4)
        vt = f"{rel:+.2f}%".replace("-", "−")
        ax.text(max(rel, hi) + 2.0, y, vt, va="center", fontsize=16, fontweight="bold",
                color=RS if rel < 0 else (N3 if d["decision"] == "deploy" else N2), zorder=5)
    ax.axvline(0, color=N1, lw=1.5, zorder=1)
    ax.axvline(10, color=RS, ls="--", lw=2, zorder=1)
    ax.text(10.8, n - 1.4, "实质门槛 10%", fontsize=16, color=RS, va="center")
    ax.axhline(3.5, color=N1, lw=1.5, ls=(0, (4, 3)), zorder=1)
    ax.text(-13.5, 3.5, "弃权", fontsize=16, color=N2, va="center", ha="left")
    ax.set_yticks(ypos)
    ax.set_yticklabels([d["label"] for d in FOREST], fontsize=16,
                       color=N3)
    for lab, d in zip(ax.get_yticklabels(), FOREST):
        lab.set_color(N3 if d["decision"] == "deploy" else N2)
    ax.set_xlim(-14, 102)
    ax.set_ylim(-0.7, n - 0.3)
    ax.set_xticks(np.arange(0, 81, 10))
    ax.set_xlabel("相对随机挑选的遗憾降低（%）", fontsize=17, color=N3)
    _clean_ax(ax)
    ax.tick_params(axis="y", length=0)
    handles = [
        Line2D([], [], marker="o", ls="", mfc=G3, mec="black", ms=11, label="实质≥10%"),
        Line2D([], [], marker="o", ls="", mfc=G2, mec="black", ms=11, label="显著·<10%"),
        Line2D([], [], marker="o", ls="", mfc=WHITE, mec=G3, mew=2.5, ms=11, label="弃权·放弃显著"),
        Line2D([], [], marker="o", ls="", mfc=WHITE, mec=N2, mew=2.5, ms=11, label="弃权·不显著"),
        Line2D([], [], marker="o", ls="", mfc=WHITE, mec=RS, mew=2.5, ms=11, label="负面·不显著"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.52, 0.045),
               ncol=5, fontsize=16, frameon=False, handlelength=1.4, columnspacing=1.4)
    fig.text(0.185, 0.965, "12/12 部署显著 · 7/12 实质收益≥10%", fontsize=20,
             color=BLUE, fontweight="bold", va="center")
    fig.text(0.5, 0.002, "CI 为冻结 bootstrap 百分位 95% 区间（可不对称）；显著 = 区间排除 0 且 p<0.05；回顾性 · 非盲测",
             fontsize=16, color=N2, ha="center", va="bottom")
    return _save(fig, "slide06_main.png", m, dpi=600, reference="oa-tech-pone-0258309-f05",
                 parts=["横向点区间阵列+底部集中图例←参考图", "显著深浅/空心编码←参考图+任务要求",
                        "数值直接标注←house", "10%门槛虚线←项目口径"])


def fig07_baseline(m):
    """强基线页。左：12 面点阵（√绿10 / ×红GB1 / !粉Cao）；右：GB1 红卡（真实代价）
    + eTIS 绿卡（拒绝有害代理）+ 10/12 大数字与胜基线计数。"""
    fig = _new_fig()
    ax = _canvas(fig)
    order = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
             "scenario_gb1", "scenario_gfp", "scenario_aav9", "cao_pc3_upgrade",
             "gba1_esm", "rad51d_esm", "gck_missense_esm", "etis_tie"]
    _txt(ax, 3, 92, "12 个部署任务：门控选臂 vs 事后最优臂", size=19, color=N3, bold=True)
    for i, k in enumerate(order):
        col, row = i % 4, i // 4
        cx, cy = 8 + col * 12.5, 74 - row * 22
        if k in WRONG_SIG:
            c, mark, tc = RS, "×", WHITE
        elif k in WRONG_NS:
            c, mark, tc = R2, "!", N3
        else:
            c, mark, tc = G3, "√", N3
        ax.add_patch(Circle((cx, cy), 5.2, facecolor=c, edgecolor="black", lw=1.5, zorder=3))
        _txt(ax, cx, cy, mark, size=22, color=tc, bold=True, ha="center")
        _txt(ax, cx, cy - 9.5, SHORT[k], size=16, color=N3, ha="center")
    _txt(ax, 3, 8, "√ 选对臂（10）    × 选错·显著代价（1）    ! 选错·不显著（1）",
         size=16, color=N3)
    _txt(ax, 57, 88, "10/12", size=48, color=BLUE, bold=True)
    _txt(ax, 74, 86, "与事后知识上界一致", size=18, color=N3)
    _rbox(ax, 56, 52, 42, 24, RS, r=1.5)
    _txt(ax, 77, 70, "GB1 一次选错臂（真实代价）", size=18, color=WHITE, bold=True, ha="center")
    _txt(ax, 77, 62.5, f"代理 {_GB_PROXY}%  vs  回退 {_GB_FALL}%", size=18, color=WHITE, ha="center")
    _txt(ax, 77, 56, f"代价 {_GB_COST} 个百分点（p=0.0008）", size=17, color=WHITE, ha="center")
    _rbox(ax, 56, 33, 42, 14, G3, r=1.5)
    _txt(ax, 77, 43, "eTIS：拒绝有害代理", size=18, color=N3, bold=True, ha="center")
    _txt(ax, 77, 37, f"{_ETIS_PROXY}%（不显著）→ +{_ETIS_GATED}%".replace("-", "−"), size=17, color=N3, ha="center")
    _txt(ax, 56, 22, "胜「总用回退」5/12 · 胜「总用代理」1/12（eTIS）", size=16, color=N3)
    _txt(ax, 56, 14, "门控是选择器：每次只能选一个臂，不是超级策略", size=16, color=N2)
    return _save(fig, "slide07_baseline.png", m, reference="oa-geo-hess-30-629-2026-f07（逐行点阵）+house卡片",
                 parts=["点阵√×!编码←v3母题换house色+黑边", "GB1红卡/eTIS绿卡←任务要求"])


def fig08_external(m):
    """外部页。参考 ranked-bars-rose-ring：降序横条、绿带按排名取色、柱尾直接标数、
    浅灰虚线引到右边界、粗体轴标题；右侧 4/4 显著徽章与口径说明。含分析前瞻新面。"""
    fig = _new_fig()
    ax = fig.add_axes([0.235, 0.18, 0.545, 0.66])
    n = len(EXTERNAL)
    y = np.arange(n)[::-1]
    vals = [e[2] for e in EXTERNAL]
    xmax = 38.0
    cmap = LinearSegmentedColormap.from_list("greenband", [G3, G2, G1])
    colors = [cmap(i / (n - 1)) for i in range(n)]
    ax.barh(y, vals, height=0.62, color=colors, edgecolor="black", linewidth=2, zorder=3)
    for yi, (name, tag, v, p) in zip(y, EXTERNAL):
        ax.text(v + 0.7, yi, f"+{v:.2f}%", va="center", ha="left", fontsize=20,
                fontweight="bold", color=N3, zorder=4)
        ax.plot([v + 5.5, xmax], [yi, yi], ls=(0, (4, 3)), lw=0.8, color=N1, zorder=1)
        ax.text(v - 0.6, yi, f"p={p:.4f}", va="center", ha="right", fontsize=16, color=N3, zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{e[0]}\n{e[1]}" for e in EXTERNAL], fontsize=16, color=N3)
    for lab in ax.get_yticklabels():
        lab.set_linespacing(1.25)
    ax.set_xlim(0, xmax)
    ax.set_ylim(-0.7, n - 0.3)
    ax.set_xticks(np.arange(0, 31, 10))
    ax.set_xlabel("相对随机挑选的遗憾降低（%）", fontsize=17, color=N3, fontweight="bold")
    ax.axvline(10, color=RS, ls="--", lw=2, zorder=2)
    ax.text(10.5, n - 0.42, "实质门槛 10%", fontsize=16, color=RS, va="center")
    _clean_ax(ax)
    ax.tick_params(axis="y", length=0)
    fx = _canvas(fig)
    _txt(fx, 80, 88, "4/4", size=48, color=BLUE, bold=True)
    _txt(fx, 80, 76, "全部显著收益", size=18, color=N3, bold=True)
    _rbox(fx, 79, 48, 20, 20, G1, ec=G3, lw=2, r=1.2)
    _txt(fx, 89, 62, "TIE 新面", size=18, color=N3, bold=True, ha="center")
    _txt(fx, 89, 55, "预注册后首评\n（分析前瞻）", size=16, color=N3, ha="center")
    _txt(fx, 79, 38, "其余三面为回顾性评价", size=16, color=N2)
    _txt(fx, 79, 30, "非盲测；湿实验前瞻", size=16, color=N2)
    _txt(fx, 79, 22, "是下一步", size=16, color=N2)
    fig.text(0.235, 0.94, "三个 2026 新数据集 + 一个预注册新任务面", fontsize=20,
             color=BLUE, fontweight="bold", va="center")
    return _save(fig, "slide08_external.png", m, reference="ranked-bars-rose-ring",
                 parts=["降序横条+柱尾标数+灰虚线引导←参考图", "绿带排名取色←house绿带",
                        "黑边2←house", "玫瑰环略去（仅4项）"])


def fig09_abstain(m):
    """弃权页。参考 alluvial-stages-outlined：三阶段冲积（16候选→部署12/弃权4→
    实质7/显著<10% 5/正确拒绝2/保守代价2），黑描边竖条+半透明飘带+横向虚线刻度；
    全部为冻结计数。右侧四张弃权面小卡。"""
    fig = _new_fig()
    ax = fig.add_axes([0.035, 0.13, 0.53, 0.76])
    stages = [["候选任务"], ["部署", "弃权"], ["实质≥10%", "显著<10%", "正确拒绝", "保守代价"]]
    sizes = [np.array([16.0]), np.array([12.0, 4.0]), np.array([7.0, 5.0, 2.0, 2.0])]
    dark = [[BLUE], [BLUE, N2], [G3, G2, G1, R2]]
    pale = [[BLUE2], [BLUE2, N1], [G2, G1, G1, R1]]
    moves = [np.array([[12.0, 4.0]]),
             np.array([[7.0, 5.0, 0.0, 0.0], [0.0, 0.0, 2.0, 2.0]])]
    GAP, BAR_W = 1.2, 0.07
    totals = [sz.sum() + GAP * (len(sz) - 1) for sz in sizes]
    total = max(totals)

    def tops(sz):
        t = sz.sum() + GAP * (len(sz) - 1)
        return t - np.concatenate([[0], np.cumsum(sz[:-1] + GAP)])

    u = np.linspace(0, 1, 60)
    ease = 3 * u ** 2 - 2 * u ** 3
    for s, mv in enumerate(moves):
        ta, tb = tops(sizes[s]), tops(sizes[s + 1])
        out_used = np.zeros(len(sizes[s]))
        in_used = np.zeros(len(sizes[s + 1]))
        for i in range(len(sizes[s])):
            for j in range(len(sizes[s + 1])):
                if mv[i, j] <= 0:
                    continue
                ya, yb = ta[i] - out_used[i], tb[j] - in_used[j]
                upper = ya + (yb - ya) * ease
                ax.fill_between(s + BAR_W / 2 + (1 - BAR_W) * u, upper - mv[i, j], upper,
                                color=pale[s][i], alpha=0.75, lw=0, zorder=2)
                out_used[i] += mv[i, j]
                in_used[j] += mv[i, j]
    for s, sz in enumerate(sizes):
        for k, (t, h) in enumerate(zip(tops(sz), sz)):
            ax.add_patch(Rectangle((s - BAR_W / 2, t - h), BAR_W, h,
                                   fc=dark[s][k], ec="black", lw=2, zorder=4))
            tc = WHITE if dark[s][k] in (BLUE, BLUE2, N2, RS) else N3
            ax.text(s, t - h / 2, f"{int(h)}", ha="center", va="center", fontsize=18,
                    fontweight="bold", color=tc, zorder=5)
    for frac in (0.25, 0.5, 0.75, 1.0):
        ax.axhline(total * frac, color="black", lw=0.7, ls=(0, (4, 3)), zorder=3)
    ax.set_xlim(-0.3, 2.3)
    ax.set_ylim(-1.6, total + 1.2)
    ax.set_xticks(range(3))
    ax.set_xticklabels(["16 候选任务", "门控决策", "结局"], fontsize=17, color=N3)
    ax.set_yticks([])
    ax.tick_params(bottom=False, pad=8)
    for sp in ax.spines.values():
        sp.set_visible(False)
    fx = _canvas(fig)
    _txt(fx, 60, 92, "4 个弃权面：2 正确拒绝 + 2 保守代价", size=19, color=BLUE, bold=True)
    cards = [
        (60, 66, "GSE349290", "本征无信号 · 拒绝正确", G3, "√"),
        (80, 66, "RBM20 剪接", "本征无信号 · 拒绝正确", G3, "√"),
        (60, 36, "GCK 全池", "放弃 4.20% 显著收益", R2, "!"),
        (80, 36, "HEK 扩数据", "放弃 8.65% 显著收益", R2, "!"),
    ]
    for x, y, name, sub, c, mark in cards:
        _rbox(fx, x, y, 18.5, 22, WHITE, ec=c, lw=2.5, r=1.2)
        ax_ = fx
        ax_.add_patch(Circle((x + 3.2, y + 16.5), 2.2, facecolor=c, edgecolor="black", lw=1.2, zorder=3))
        _txt(fx, x + 3.2, y + 16.5, mark, size=16, color=N3, bold=True, ha="center")
        _txt(fx, x + 6.4, y + 16.5, name, size=17, color=N3, bold=True)
        _txt(fx, x + 1.5, y + 8, sub, size=16, color=N2)
    _txt(fx, 60, 26, "信号不鲁棒时标准从严：", size=16, color=N3)
    _txt(fx, 60, 18, "放弃的小收益如实标注，不掩饰", size=16, color=N2)
    return _save(fig, "slide09_abstain.png", m, reference="alluvial-stages-outlined",
                 parts=["黑描边竖条+半透明S飘带+横虚线刻度←参考图", "节点计数直接标数←house",
                        "四卡←v3母题换house色", "计数全部来自冻结summary"])


def fig10_mechanism(m):
    """机制页。参考 oa-bio-plos-pbio-3000391-f05：三面板相关散点+拟合线+零线，
    每面板圆角统计框（确认绿/证伪红）。真实冻结 per-position 数据（81/49/66 位置）。"""
    fig = _new_fig()
    specs = [
        ("gba1", "GBA1 酶活（81 位置）", 0.075, True),
        ("rad51d", "RAD51D 适应度（49 位置）", 0.395, True),
        ("gck_missense", "GCK 错义（66 位置）", 0.715, False),
    ]
    for name, title, x0, confirmed in specs:
        p = _PRED[name]
        pp = p["per_position"]
        x = np.array([q["wt_masked_logprob_35m"] for q in pp])
        y = np.array([q["regret_reduction"] for q in pp])
        ax = fig.add_axes([x0, 0.21, 0.255, 0.60])
        ax.scatter(x, y, s=34, color=BLUE2, alpha=0.85, edgecolors="black", linewidths=0.4, zorder=3)
        b, a = np.polyfit(x, y, 1)
        xs = np.linspace(x.min(), x.max(), 50)
        ax.plot(xs, a + b * xs, color=BLUE, lw=2.5, zorder=4)
        ax.axhline(0, color=N2, lw=1.2, ls=":", zorder=2)
        mx, my = 0.08 * np.ptp(x), 0.10 * np.ptp(y)
        ax.set_xlim(x.min() - mx, x.max() + mx)
        ax.set_ylim(y.min() - my, y.max() + my)
        ax.set_title(title, fontsize=18, color=N3, fontweight="bold", pad=8)
        ax.set_xlabel("进化覆盖（低 → 高）", fontsize=16, color=N3)
        ax.tick_params(labelsize=16, colors=N3)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color(N3)
        rho, pv = p["spearman_rho"], p["permutation_p_two_sided"]
        box_fc, box_ec = (G1, G3) if confirmed else (R1, RS)
        verdict = "方向确认 ✓" if confirmed else "证伪 ✗（如实记录）"
        loc = (0.97, 0.05, "bottom") if confirmed else (0.97, 0.95, "top")
        ax.text(loc[0], loc[1], f"ρ = {rho:+.3f} · p = {pv:.4f}\n{verdict}".replace("-", "−"),
                transform=ax.transAxes, ha="right", va=loc[2], fontsize=16, color=N3,
                linespacing=1.35, zorder=6,
                bbox=dict(boxstyle="round,pad=0.35", fc=box_fc, ec=box_ec, lw=1.5))
    fig.axes[0].set_ylabel("逐位置收益（遗憾降低）", fontsize=17, color=N3)
    fig.text(0.5, 0.045, "预测先写后验：覆盖越好收益越大；两面确认、一面证伪都如实记录（万次置换检验）",
             fontsize=16, color=N2, ha="center", va="bottom")
    return _save(fig, "slide10_mechanism.png", m, reference="oa-bio-plos-pbio-3000391-f05",
                 parts=["分面散点+拟合线+零线+统计框←参考图", "确认绿/证伪红←house语义色",
                        "数据←冻结predictability_*.json per_position"])


def fig11_boundary(m):
    """边界页。四张披露卡（2×2）+下一步带；全部口径来自冻结 disclosures。"""
    fig = _new_fig()
    ax = _canvas(fig)
    cards = [
        (3, 50, "回顾性 · 非盲测", N2,
         "16 面均为冻结数据上的回顾评价；\n统计显著 ≠ 前瞻有效。"),
        (52, 50, "GB1 代价已披露", RS,
         "一次选错臂：30.77 个百分点\n（p=0.0008），不掩饰。"),
        (3, 22, "HEK v4 是精度修订", R2,
         "扩数据非盲测；8.65% 低于 10%\n实质门槛，仍然弃权。"),
        (52, 22, "分析前瞻 ≠ 湿实验前瞻", BLUE2,
         "TIE 新面为预注册后首评；\n真正盲测要等新实验数据。"),
    ]
    for x, y, title, c, body in cards:
        _rbox(ax, x, y, 45, 24, WHITE, ec=c, lw=2.5, r=1.2)
        _rbox(ax, x, y + 17, 45, 7, c, r=1.2)
        _txt(ax, x + 22.5, y + 20.5, title, size=18, color=WHITE if c != R2 else N3,
             bold=True, ha="center")
        _txt(ax, x + 2.5, y + 8.5, body, size=16, color=N3)
    _rbox(ax, 3, 5, 94, 12, G1, ec=G3, lw=2, r=1.2)
    _txt(ax, 50, 11, "下一步：湿实验前瞻验证 · 扩充任务面 · 提升门控分辨率", size=18,
         color=BLUE, bold=True, ha="center")
    return _save(fig, "slide11_boundary.png", m, reference="house-style 披露卡（自绘）",
                 parts=["2×2卡+行动带←house卡片语汇", "口径←冻结disclosures原文"])


def fig12_logic(m):
    """逻辑链页。蛇形流程：上排 问题→方法→主结果，下排 强基线→外部→边界（右→左），
    节点内嵌冻结 headline 数字；中部口号。"""
    fig = _new_fig()
    ax = _canvas(fig)
    top = [
        (2, "问题", "分数高 ≠ 功能好\n−36.9% · ρ=−0.766", N3, WHITE),
        (36, "方法", "校准 + 门控\n信 · 回退 · 弃权", BLUE, WHITE),
        (70, "主结果", "12/12 显著\n7/12 实质≥10%", G3, N3),
    ]
    bot = [
        (70, "强基线", "10/12 匹配上界\nGB1 代价 30.77pp", BLUE2, WHITE),
        (36, "外部+新面", "4/4 显著\nTIE 新面 16.88%", G2, N3),
        (2, "边界", "4 弃权 · 回顾性\n非盲测", R2, N3),
    ]
    for x, head, body, c, tc in top:
        _rbox(ax, x, 56, 28, 30, c, r=1.5)
        _txt(ax, x + 14, 78, head, size=20, color=tc, bold=True, ha="center")
        _txt(ax, x + 14, 66, body, size=17, color=tc, ha="center")
    for x, head, body, c, tc in bot:
        _rbox(ax, x, 12, 28, 30, c, r=1.5)
        _txt(ax, x + 14, 34, head, size=20, color=tc, bold=True, ha="center")
        _txt(ax, x + 14, 22, body, size=17, color=tc, ha="center")
    _arrow(ax, 30, 71, 36, 71, lw=3, ms=20)
    _arrow(ax, 64, 71, 70, 71, lw=3, ms=20)
    _arrow(ax, 84, 56, 84, 42, lw=3, ms=20)
    _arrow(ax, 70, 27, 64, 27, lw=3, ms=20)
    _arrow(ax, 36, 27, 30, 27, lw=3, ms=20)
    _txt(ax, 50, 49, "可信的 AI，知道何时不该上。", size=24, color=BLUE, bold=True, ha="center")
    return _save(fig, "slide12_logic.png", m, reference="house-style 蛇形流程（自绘）",
                 parts=["蛇形六节点←任务要求", "节点数字←冻结headline"])


# ---------------- PPT 组装 ----------------

SLIDES = [
    ("RGS：什么时候该信 AI 打分？",
     "先量代理可信度，再决定部署、回退或弃权。全部数字来自冻结实验。",
     "slide01_cover.png"),
    ("问题：分数高 ≠ 功能好",
     "真实数据：CNN 代理挑的前 10% 候选，实测反而更差。mRNA 稳定性任务按代理挑比随机差 36.9%。",
     "slide02_problem.png"),
    ("意义：三大生物设计场景",
     "实验测不过来，AI 打分先筛候选。打分可信，疫苗、蛋白与基因治疗都受益。",
     "slide03_impact.png"),
    ("数据：16 个候选任务全景",
     "覆盖翻译、载体与蛋白功能等任务，5 个来自 2026 年新数据集。12 个部署、4 个弃权。",
     "slide04_data.png"),
    ("方法：先量一量，再决定信不信",
     "在双方都没见过的数据上校准。三条路：信代理、用简单回退、干脆不部署。",
     "slide05_method.png"),
    ("主结果：12 个部署全部显著",
     "12/12 显著优于随机，7 个收益≥10%。弃权 4 个中 2 个本征无信号。回顾性评价，非盲测。",
     "slide06_main.png"),
    ("强基线：多数选对，个别付代价",
     "10/12 与事后最优臂一致。GB1 选错一次，代价 30.77 个百分点，如实披露。",
     "slide07_baseline.png"),
    ("外部与新面：收益经得起换数据",
     "三个新数据集加一个预注册新面全部显著。TIE 新面收益 16.88%，为分析前瞻首评。",
     "slide08_external.png"),
    ("弃权：知道何时不该上",
     "两个任务本征无信号，拒绝就是正确决策。两个保守放弃小收益，代价如实标注。",
     "slide09_abstain.png"),
    ("机制：能解释，还能预测",
     "进化覆盖越好，放大模型收益越大。预测先写后验：两面确认、一面证伪都如实。",
     "slide10_mechanism.png"),
    ("边界：把局限说在前面",
     "全部为回顾性评价，非盲测。GB1 代价与 HEK 修订已披露；湿实验前瞻是下一步。",
     "slide11_boundary.png"),
    ("结论：一条完整的证据链",
     "问题、方法、结果、边界，每一步都有冻结数据支撑。可信的 AI，知道何时不该上。",
     "slide12_logic.png"),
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
    builders = [fig01_cover, fig02_problem, fig03_impact, fig04_data, fig05_method,
                fig06_main, fig07_baseline, fig08_external, fig09_abstain,
                fig10_mechanism, fig11_boundary, fig12_logic]
    for b in builders:
        b(m)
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
        _ppt_txt(s, 12.35, 0.35, 0.60, 0.50, str(i), 18, N2, align=PP_ALIGN.RIGHT)
        _ppt_txt(s, 0.55, 0.98, 12.23, 0.78, intro, 18, N3)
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
        "house_style": {"font_stack": ["Arial", "Helvetica", "Microsoft YaHei"],
                        "palette": {"blue": [BLUE, BLUE2], "green": [G1, G2, G3],
                                    "red": [R1, R2, RS], "neutral": [N1, N2, N3],
                                    "gold_sparingly": GOLD},
                        "min_figure_fontsize_pt": 16, "dpi": "300（密集图600）",
                        "exports": ["png", "pdf", "svg"]},
        "layout": {"slide_w_in": W, "slide_h_in": H,
                   "image": {"x": IMG_X, "y": IMG_Y, "w": IMG_W, "h": IMG_H,
                             "area_frac": IMG_W * IMG_H / (W * H)}},
        "slides": slide_meta, "figures": m,
        "numbers": {
            "deployed_rel_pct": {d["surface"]: round(d["rel"], 2) for d in FOREST if d["decision"] == "deploy"},
            "forest_ci_pct": {d["surface"]: [round(c, 2) for c in d["ci"]] for d in FOREST},
            "n_deployed": 12, "n_significant": 12, "n_material": 7,
            "oracle_match": 10, "sig_better_fallback": 5, "sig_better_proxy": 1,
            "gb1_proxy_pct": _GB_PROXY, "gb1_fallback_pct": _GB_FALL,
            "gb1_cost_pp": _GB_COST, "gb1_p": 0.0008,
            "etis_proxy_pct": _ETIS_PROXY, "etis_gated_pct": _ETIS_GATED,
            "external": [{"name": n, "tag": t, "rel_pct": round(v, 2), "p": round(p, 4)}
                         for n, t, v, p in EXTERNAL],
            "prospective": {"surface": _PROS["surface"], "n_test": 822,
                            "gated_rel_pct": round(PROS_REL, 2),
                            "cnn_rel_pct": round(CNN_REL, 2), "cnn_p": round(CNN_P, 4),
                            "cnn_rho": round(CNN_RHO, 3), "ridge_rho": round(RID_RHO, 3),
                            "cnn_tail_recall_pct": round(CNN_RECALL * 100, 1),
                            "ridge_tail_recall_pct": round(RID_RECALL * 100, 1),
                            "mean_tie_all": round(MEAN_ALL, 1),
                            "mean_tie_cnn_top83": round(MEAN_CNN, 1),
                            "mean_tie_ridge_top83": round(MEAN_RID, 1)},
            "abstain_costs": {"gck_full": 4.20, "hek_v4": 8.65},
            "mrna_stability": {"rho": -0.766, "rel_pct": -36.9},
            "mechanism": {"gba1": {"rho": 0.380, "p": 0.0008, "n": 81},
                          "rad51d": {"rho": 0.313, "p": 0.028, "n": 49},
                          "gck": {"rho": -0.027, "p": 0.824, "n": 66}},
        },
        "nature": "回顾性评价 · 非盲测；零新 test 评价，数字只读自冻结 JSON/npz；TIE 新面为分析前瞻首评",
    }
    MANIFEST.write_text(json.dumps(manifest, ensure_ascii=False, indent=1))
    print(f"saved {OUT} ({len(prs.slides._sldIdLst)} slides)")
    print(f"figures + manifest -> {FIGDIR}")
    for sm in slide_meta:
        print(f"  S{sm['slide']:02d} title={sm['title_chars']}字 intro={sm['intro_chars']}字 "
              f"img={sm['image_area_frac']:.1%} {sm['figure']}")


if __name__ == "__main__":
    main()