#!/usr/bin/env python3
"""导师讨论版 PPT v4（顶刊配图重绘）。2026-12-03。

设计硬契约（与组会版 v3 / 导师版 v3 同契约）：
  * 14 页，每页恰 1 张大图，图面积 >= 65% 版面（12.23 x 5.45 in = 66.65 in^2 / 100 in^2）；
  * 每页正文 <= 3 句、<= 80 汉字（正文指标题/页码以外的文字框；标题另计）；
  * 禁过程/审计/决策流水页：全部页面为科学内容或论文逻辑链；
  * 全部图为新画幻灯片图（deliverables/figures/slide_full_v4_20261203/），
    图内一切文字 >= 16pt（图按放置尺寸渲染，名义 pt = 版面实际 pt）；
  * 微软雅黑（PPT 文本）；标题 >= 28pt、正文 18pt、1.5 倍行距；形状 bbox 零重叠。

v4 视觉升级（取代旧 Okabe-Ito，统一 house style，来自 scientific-figure-making /
plot-is-all-you-need 图库）：
  * 字体栈 Helvetica/Arial + Microsoft YaHei（中文回退）；
  * 语义色：主方法蓝 #0F4D92/#3775BA；增益绿带 #DDF3DE/#AADCA9/#8BCF8B；
    对照/负面红粉 #F6CFCB/#E9A6A1/#B64342；中性 #CFCECE/#767676/#4D4D4D；金 #FFD700 点缀；
  * 去顶/右边框、无框图例、显式 y 限、柱黑边 1.5–2.5、数值直接标注、
    dedicated legend panel、small-multiples、hatch 打印安全；
  * PNG dpi>=300（密集图 600）+ 矢量 PDF/SVG 三格式同名输出；
  * 参考图（gallery）：oa-tech-pone-0258309-f05（主结果森林）、
    pred-vs-obs-model-grid（问题图）、alluvial-stages-outlined（方法部署流向）、
    oa-bio-plos-pbio-3000391-f05（可预测性分面散点）、ranked-bars-rose-ring（强基线排序条）、
    violin-median-badges / stacked-bars-two-part-rank（消融/边界柱式）。

14 页：封面 / 问题 / 数据地图 / 架构与损失 / 方法三分支+冲积 / 主结果森林 /
强基线 / 消融两面板 / CTC 证书 / 外部收益+prospective / eTIS 拒有害 / 边界 /
可预测性 / 逻辑链。

数字全部冻结 JSON 溯源（.pool_staging 只读副本 + deliverables/figures/v13/source_data），
构建时断言 headline；每张图用到的数字、最小字号、dpi 与文字审计结果写入
slide_full_v4_plot_data.json 供三轮校验。不修改任何旧文件。
模拟数据仅用于两处示意图（问题散点、CTC 秩线），图内均标「示意」。
"""
from __future__ import annotations

import json
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from matplotlib.ticker import MaxNLocator
from matplotlib.text import Text
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[2]
FIGDIR = ROOT / "deliverables" / "figures" / "slide_full_v4_20261203"
OUT = ROOT / "deliverables" / "ppt" / "proxy_function_gap_full_v4_20261203.pptx"
FONTDIR = Path.home() / "Library" / "Fonts"

# ---------------------------------------------------------------- frozen loads
def _load(rel):
    return json.loads((ROOT / rel).read_text())

SD = "deliverables/figures/v13/source_data/"
ABR = _load(".pool_staging/rgs_v3_2_abstain_staging/results/summary.json")
ABR_ROWS = {r["surface"]: r for r in ABR["rows"]}
DEV = _load(".pool_staging/rgs_v3_2_abstain_staging/results/dev_stats.json")["surfaces"]
GI = _load(".pool_staging/gate_increment_staging/results/summary.json")["aggregates"]
GPS = _load(".pool_staging/gate_increment_staging/results/per_surface.json")
GA31 = _load(SD + "rgs_v3_1_gate_audit.json")["surfaces"]
FLAW = _load(SD + "rgs_v1_flawed_summary.json")
FIX = _load(SD + "rgs_v1_1_summary.json")
ESM = _load(SD + "esm_scale_summary.json")
ESM_ROWS = {r["surface"]: r for r in ESM["rows"]}
PRED = {k: _load(f".pool_staging/esm_scale_staging/results/predictability_{k}.json")
        for k in ("gba1", "rad51d", "gck_missense")}
MC = _load(".pool_staging/ctc_gate_v2_1_staging/results/round3_results.json")["mc_cross"]
CAO = _load(SD + "independent_cao_pc3_summary.json")
ARCH = _load(SD + "p1c_architecture_cao_summary.json")
ETIS = _load(SD + "etis_summary.json")
ETIS_PROTO = _load(SD + "etis_frozen_protocol.json")
ETIS_GATE = _load(SD + "etis_gate_audit.json")
GBA1 = _load(SD + "gba1_esm_summary.json")
RAD51D = _load(SD + "rad51d_esm_summary.json")
GCKM = _load(SD + "gck_missense_summary.json")
RBM20 = _load(SD + "rbm20_splice_summary.json")
GSE = _load(SD + "gse349290_quasiprospective_summary.json")
HEK = _load(SD + "hek_n50_v4_summary.json")
TCELL = _load(SD + "rgs_v3_1_defined_tcell_r1.json")
PROS = _load(".pool_staging/prospective_firsteval_staging/results/summary.json")
GB1REP = _load(".pool_staging/gb1_repeated_split_staging/results/summary.json")

# ---------------------------------------------------------------- headline asserts
DEPLOY = ABR["deployed_surfaces"]
ABSTAIN = ABR["abstained_surfaces"]
assert ABR["n_candidates"] == 16 and ABR["n_deployed"] == 12 and ABR["n_abstained"] == 4
assert len(DEPLOY) == 12 and all(ABR_ROWS[k]["test_significant"] for k in DEPLOY)
N_MATERIAL = sum(1 for k in DEPLOY if ABR_ROWS[k]["test_rel_pct"] >= 10)
assert N_MATERIAL == 7 and ABR["goal_met"] is True
assert GI["n_deployed_gated_equals_oracle"] == 10
assert GI["n_deployed_gated_sig_better_always_fallback"] == 5
assert GI["n_deployed_gated_sig_better_always_proxy"] == 1
assert GI["n_deployed_gated_sig_worse_always_proxy"] == 1
assert GI["n_deployed_gated_sig_better_both_blind"] == 0
_GB = GPS["scenario_gb1"]["arms"]
GB1_PROXY = _GB["always_proxy"]["relative_regret_reduction_pct"]
GB1_FALL = _GB["always_fallback"]["relative_regret_reduction_pct"]
GB1_COST = GB1_PROXY - GB1_FALL
assert round(GB1_PROXY, 2) == 34.19 and round(GB1_FALL, 2) == 3.42
assert round(GB1_COST, 2) == 30.77
assert round(GPS["scenario_gb1"]["contrasts"]["gated_minus_always_proxy"]["p"], 4) == 0.0008
_ET = GPS["etis_tie"]["arms"]
ETIS_PROXY = _ET["always_proxy"]["relative_regret_reduction_pct"]
ETIS_GATED = _ET["gated"]["relative_regret_reduction_pct"]
assert round(ETIS_PROXY, 2) == -24.06 and round(ETIS_GATED, 2) == 73.75
assert FLAW["gate_selected_better_arm_count"] == 3 and FLAW["n_surfaces"] == 7
assert FIX["gate_selected_better_arm_count"] == 5 and FIX["n_surfaces"] == 7
_RAD = GA31["rad51d_esm"]
RAD_PSEUDO = _RAD["frozen_recall_fallback"]
RAD_TRUE = _RAD["frozen_recall_primary"]
RAD_REG_PSEUDO = _RAD["dev_regret_fallback"]
RAD_REG_TRUE = _RAD["dev_regret_primary"]
assert round(RAD_PSEUDO, 4) == 0.1720 and round(RAD_TRUE, 4) == 0.1505
assert _RAD["degeneracy_fallback"]["degenerate"] is True
assert _RAD["degeneracy_fallback"]["max_tie_frac9"] == 1.0
assert _RAD["gate_v31_trusts"] is True
assert round(ABR_ROWS["rad51d_esm"]["test_rel_pct"], 2) == 24.67
MC_VALS = {k: v["frac_coverage"] for k, v in MC["rows"].items()}
assert len(MC_VALS) == 19
MC_MIN, MC_MAX = min(MC_VALS.values()), max(MC_VALS.values())
assert round(MC_MIN, 4) == 0.9495 and round(MC_MAX, 4) == 0.9700
assert MC["B"] == 2000
assert round(PRED["gba1"]["spearman_rho"], 3) == 0.380
assert round(PRED["gba1"]["permutation_p_two_sided"], 4) == 0.0008
assert round(PRED["rad51d"]["spearman_rho"], 3) == 0.313
assert round(PRED["rad51d"]["permutation_p_two_sided"], 3) == 0.028
assert round(PRED["gck_missense"]["spearman_rho"], 3) == -0.027
assert PRED["gba1"]["direction_confirmed"] and PRED["rad51d"]["direction_confirmed"]
assert not PRED["gck_missense"]["direction_confirmed"]
CAO_REL = CAO["primary"]["relative_regret_reduction_pct"]
CAO_RHO = CAO["unified_tail_diagnostic"]["global_spearman"]
assert round(CAO_REL, 2) == 0.38 and round(CAO_RHO, 3) == 0.248
ARCH_VALS = {a: ARCH["arms"][a]["relative_regret_reduction_pct"]
             for a in ("frozen_incumbent", "transformer_mse", "transformer_edl")}
assert round(ARCH_VALS["transformer_edl"], 2) == 2.20
assert round(ARCH_VALS["transformer_mse"], 2) == 1.60
assert round(ARCH_VALS["frozen_incumbent"], 2) == 0.21
assert round(ESM_ROWS["gba1"]["rel_pct_8m"], 2) == 29.78
assert round(ESM_ROWS["gba1"]["rel_pct_35m"], 2) == 31.50
assert round(ESM_ROWS["rad51d"]["rel_pct_8m"], 2) == 24.67
assert round(ESM_ROWS["rad51d"]["rel_pct_35m"], 2) == 32.72
assert round(ESM_ROWS["gck_missense"]["rel_pct_8m"], 2) == 9.79
assert round(ESM_ROWS["gck_missense"]["rel_pct_35m"], 2) == 5.82
assert all(ESM_ROWS[k]["paired_p"] > 0.05 for k in ESM_ROWS)
HEK_TOTAL = sum(v["n"] for v in HEK["per_pool_deltas"].values()) * 4
assert HEK_TOTAL == 65536 and HEK["test_constructs"] == 16384
GBA1_POS = sum(GBA1["positions"].values())
RAD_POS = sum(RAD51D["positions"].values())
GCK_A = GCKM["calibers"]["A_primary"]["split"]
GCK_MIS = GCK_A["train_variants"] + GCK_A["dev_variants"] + GCK_A["test_variants"]
assert GBA1["variants"] == 9886 and GBA1_POS == 536
assert RAD51D["variants"] == 6205 and RAD_POS == 328
assert GCK_MIS == 7251 and GCKM["positions"] == 445
assert RBM20["variants"] == 1867 and GSE["constructs"] == 1669
def _find_key(o, key):
    if isinstance(o, dict):
        if key in o:
            return o[key]
        for v in o.values():
            r = _find_key(v, key)
            if r is not None:
                return r
    return None
ETIS_ELIG = _find_key(ETIS_PROTO, "n_eligible_expected")
assert ETIS_ELIG == 7319
# v4 新增冻结面
PROS_GATED = PROS["arms"]["gated"]["relative_regret_reduction_pct"]
PROS_CNN = PROS["arms"]["cnn"]["relative_regret_reduction_pct"]
assert PROS["surface"] == "etis_hek_library4_sub1" and PROS["n_test"] == 822
assert round(PROS_GATED, 2) == 16.88 and round(PROS_CNN, 2) == -5.18
assert PROS["gated_significant"] is True and PROS["selected_arm"] == "ridge"
assert round(PROS["contrasts"]["gated_minus_random"]["p_two_sided_sign"], 4) == 0.0004
assert round(PROS["contrasts"]["cnn_minus_random"]["p_two_sided_sign"], 3) == 0.119
assert GB1REP["K"] == 20 and GB1REP["gb1"]["n_reject_votes"] == 20
assert GB1REP["gb1"]["n_trust_votes"] == 0
EG_CNN_REC = ETIS_GATE["dev_tail_recall"]["cnn"]
EG_RIDGE_REC = ETIS_GATE["dev_tail_recall"]["ridge"]
EG_CNN_REG = ETIS_GATE["dev_bon16_regret"]["cnn"]
EG_RIDGE_REG = ETIS_GATE["dev_bon16_regret"]["ridge"]
assert round(EG_CNN_REC, 4) == 0.0449 and round(EG_RIDGE_REC, 4) == 0.1346
assert round(EG_CNN_REG, 1) == 616.5 and round(EG_RIDGE_REG, 1) == 251.4
assert ETIS_GATE["gate_trusts_primary"] is False
assert ETIS_GATE["recorded_before_test_evaluation"] is True

# 冲积图真实计数（全部由冻结 rows 推出）
DEP_PRIMARY = [k for k in DEPLOY if ABR_ROWS[k]["frozen_selected_arm"] == "primary"]
DEP_FALLBACK = [k for k in DEPLOY if ABR_ROWS[k]["frozen_selected_arm"] != "primary"]
MAT = [k for k in DEPLOY if ABR_ROWS[k]["test_rel_pct"] >= 10]
SMALL = [k for k in DEPLOY if ABR_ROWS[k]["test_rel_pct"] < 10]
AB_NS = [k for k in ABSTAIN if not ABR_ROWS[k]["test_significant"]]
AB_SIG = [k for k in ABSTAIN if ABR_ROWS[k]["test_significant"]]
assert len(DEP_PRIMARY) == 10 and len(DEP_FALLBACK) == 2
assert set(DEP_FALLBACK) == {"scenario_gb1", "etis_tie"}
assert len(MAT) == 7 and len([k for k in MAT if k in DEP_PRIMARY]) == 6
assert len(SMALL) == 5 and len([k for k in SMALL if k in DEP_PRIMARY]) == 4
assert len(AB_NS) == 2 and len(AB_SIG) == 2

# 森林图：冻结 delta CI 线性换算到 rel% 标尺（scale = rel_pct / -delta）
FOREST = {}
_CI_OUT = []
for k in DEPLOY:
    r = ABR_ROWS[k]
    sc = r["test_rel_pct"] / (-r["test_delta"])
    lo, hi = -r["test_ci95"][1] * sc, -r["test_ci95"][0] * sc
    assert lo > 0, k
    FOREST[k] = {"rel": r["test_rel_pct"], "lo": lo, "hi": hi,
                 "arm": r["frozen_selected_arm"]}
    if not (lo - 1e-9 <= r["test_rel_pct"] <= hi + 1e-9):
        _CI_OUT.append(k)
assert set(_CI_OUT) == {"scenario_gb1", "etis_tie"}  # 少簇偏态 bootstrap，如实呈现

NAME = {
    "etis_tie": "eTIS（回退臂）", "scenario_gfp": "GFP 荧光", "ogden": "Ogden AAV2",
    "gba1_esm": "GBA1 酶活", "rad51d_esm": "RAD51D 耐药", "defined_tcell_r1": "T-cell r1",
    "defined_hepg2_r1": "HepG2", "gck_missense_esm": "GCK 错义", "defined_tcell_r2": "T-cell r2",
    "scenario_gb1": "GB1 结合", "cao_pc3_upgrade": "Cao EDL", "scenario_aav9": "AAV9 产量",
    "hek_n50_v4": "HEK N50 v4", "gse349290": "GSE349290", "gse304851_gck": "GCK 全池",
    "rbm20_splice_esm": "RBM20 剪接",
}

# ---------------------------------------------------------------- house style
for f in ("msyh_regular.ttf", "msyh_bold.ttf"):
    font_manager.fontManager.addfont(str(FONTDIR / f))
C = {"blue": "#0F4D92", "blue2": "#3775BA",
     "g1": "#DDF3DE", "g2": "#AADCA9", "g3": "#8BCF8B",
     "r1": "#F6CFCB", "r2": "#E9A6A1", "rstrong": "#B64342",
     "neu": "#CFCECE", "gray": "#767676", "ink": "#4D4D4D", "gold": "#FFD700"}
INK, GRID = C["ink"], "#E3E3E3"
plt.rcParams.update({
    "font.family": ["Helvetica", "Arial", "Microsoft YaHei", "DejaVu Sans"],
    "font.size": 16, "axes.titlesize": 18, "axes.labelsize": 16,
    "xtick.labelsize": 16, "ytick.labelsize": 16, "legend.fontsize": 16,
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.linewidth": 1.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.unicode_minus": False, "figure.facecolor": "white",
    "savefig.facecolor": "white", "lines.linewidth": 2.0,
    "legend.frameon": False, "hatch.linewidth": 1.2,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})
FW, FH = 12.23, 5.45          # figure inches == placement inches
META = {"Software": "full-deck-v4-20261203"}
PLOT_DATA = {"contract": {"figure_inches": [FW, FH], "min_font_pt": 16,
                          "area_fraction": FW * FH / (13.333 * 7.5),
                          "dpi_min": 300, "formats": ["png", "pdf", "svg"],
                          "palette": C},
             "figures": {}}


def canvas(fig):
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, FW)
    ax.set_ylim(0, FH)
    ax.axis("off")
    return ax


def rbox(ax, x, y, w, h, text, fc, tc=None, fs=18, bold=True, ec=None,
         align="center", lw=1.8):
    tc = tc or ("white" if fc in (C["blue"], C["blue2"], C["ink"], C["rstrong"])
                else INK)
    p = FancyBboxPatch((x, y), w, h,
                       boxstyle="round,pad=0.02,rounding_size=0.09",
                       fc=fc, ec=ec or fc, lw=lw, zorder=2)
    ax.add_patch(p)
    tx = x + w / 2 if align == "center" else x + 0.15
    ax.text(tx, y + h / 2, text, ha=align, va="center", fontsize=fs,
            color=tc, fontweight="bold" if bold else "normal",
            linespacing=1.35, zorder=3)


def arr(ax, x1, y1, x2, y2, color=INK, lw=2.2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                 mutation_scale=20, lw=lw, color=color, zorder=1))


def panel(fig, rect, title=None, grid_axis="y"):
    ax = fig.add_axes(rect)
    if grid_axis:
        ax.grid(axis=grid_axis, color=GRID, lw=0.6, zorder=0)
        ax.set_axisbelow(True)
    ax.tick_params(length=4, width=1.2)
    if title:
        ax.set_title(title, fontsize=18, fontweight="bold", pad=10)
    return ax


def barlabel(ax, bars, fmt="{:.2f}", fs=16, dy=None):
    for b in bars:
        v = b.get_height()
        off = dy if dy is not None else ax.get_ylim()[1] * 0.02
        ax.text(b.get_x() + b.get_width() / 2, v + off, fmt.format(v),
                ha="center", va="bottom", fontsize=fs, fontweight="bold", zorder=5)


def _text_audit(fig, key):
    """渲染级文字审计：字号 >=16pt、文字互不重叠、不出图界。"""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    items = [(t, t.get_window_extent(ren)) for t in fig.findobj(Text)
             if t.get_text().strip() and t.get_visible()]
    sizes = [t.get_fontsize() for t, _ in items]
    assert sizes and min(sizes) >= 16, (key, "font", min(sizes))
    W, H = fig.bbox.width, fig.bbox.height
    for t, e in items:
        assert e.x0 >= -2 and e.y0 >= -2 and e.x1 <= W + 2 and e.y1 <= H + 2, \
            (key, "out_of_bounds", t.get_text()[:24], (e.x0, e.y0, e.x1, e.y1))
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            a, b = items[i][1], items[j][1]
            ix = min(a.x1, b.x1) - max(a.x0, b.x0)
            iy = min(a.y1, b.y1) - max(a.y0, b.y0)
            assert not (ix > 2 and iy > 2), \
                (key, "text_overlap", items[i][0].get_text()[:20],
                 items[j][0].get_text()[:20], round(ix, 1), round(iy, 1))
    return min(sizes)


def save(fig, key, fname, numbers, dpi=300, reference="", schematic=False):
    import logging

    class _GlyphGuard(logging.Handler):
        def __init__(self):
            super().__init__()
            self.bad = []

        def emit(self, record):
            msg = record.getMessage()
            if "does not have a glyph" in msg or "missing from" in msg:
                self.bad.append(msg)

    guard = _GlyphGuard()
    for lname in ("matplotlib.mathtext", "matplotlib.font_manager"):
        logging.getLogger(lname).addHandler(guard)
    try:
        minfs = _text_audit(fig, key)
        base = FIGDIR / fname
        fig.savefig(base.with_suffix(".png"), dpi=dpi, metadata=META)
        fig.savefig(base.with_suffix(".pdf"),
                    metadata={"Creator": "full-deck-v4-20261203"})
        fig.savefig(base.with_suffix(".svg"))
    finally:
        for lname in ("matplotlib.mathtext", "matplotlib.font_manager"):
            logging.getLogger(lname).removeHandler(guard)
    assert not guard.bad, (key, "missing_glyph", guard.bad[:3])
    plt.close(fig)
    PLOT_DATA["figures"][key] = {
        "file": fname, "min_font_pt": minfs, "dpi": dpi,
        "formats": ["png", "pdf", "svg"], "reference": reference,
        "schematic": schematic, "text_audit": "pass", "numbers": numbers}
    return base.with_suffix(".png")


def newfig():
    return plt.figure(figsize=(FW, FH))


# ---------------------------------------------------------------- F01 cover
def fig01():
    fig = newfig()
    ax = canvas(fig)
    flow = [("海量候选序列", C["blue2"], 3.95), ("代理模型打分", C["blue"], 2.85),
            ("挑 B=16 做湿实验", C["ink"], 1.75)]
    for t, c, y in flow:
        rbox(ax, 0.35, y, 3.3, 0.85, t, c, fs=19)
    arr(ax, 2.0, 3.95, 2.0, 3.72)
    arr(ax, 2.0, 2.85, 2.0, 2.62)
    arr(ax, 3.67, 3.28, 4.55, 3.28)
    rbox(ax, 4.6, 2.15, 2.9, 2.2, "dev 校准门控\nRGS v3.2", C["blue"], fs=22)
    outs = [("信任代理", C["g3"], 4.15), ("回退简单模型", C["blue2"], 2.95),
            ("不部署（弃权）", C["neu"], 1.75)]
    for t, c, y in outs:
        rbox(ax, 8.3, y, 3.55, 0.85, t, c, fs=19)
        arr(ax, 7.52, 3.25, 8.28, y + 0.42)
    chips = [("12/12 显著 vs 随机", C["g3"], 0.35),
             ("7/12 实质 ≥10%", C["blue"], 4.45),
             ("4 面弃权 · 代价披露", C["r2"], 8.3)]
    for t, c, x in chips:
        rbox(ax, x, 0.3, 3.6, 0.85, t, c, fs=20)
    return save(fig, "s01", "slide01_cover.png",
                {"n_deployed": 12, "n_significant": 12, "n_material": 7,
                 "n_abstained": 4, "budget_B": 16},
                reference="house-style flow (v3 layout, new palette)")


# ---------------------------------------------------------------- F02 problem
def fig02():
    fig = newfig()
    axa = panel(fig, [0.075, 0.20, 0.38, 0.62], "代理分数 vs 实测功能（示意）",
                grid_axis=None)
    rng = np.random.default_rng(20261203)
    x = rng.uniform(0, 1, 160)
    y = np.where(x < 0.9, 0.62 * x + rng.normal(0, 0.10, 160),
                 rng.uniform(0.02, 0.34, 160))
    y = np.clip(y, 0, 1)
    err = np.abs(y - x)
    cmap = LinearSegmentedColormap.from_list("err", [C["blue2"], C["r1"], C["rstrong"]])
    axa.plot([0, 1], [0, 1], color=INK, lw=1.6, zorder=2)
    axa.plot([0, 1], [0.15, 1.15], color=C["gray"], lw=1.0, ls=(0, (4, 3)), zorder=1)
    axa.plot([0, 1], [-0.15, 0.85], color=C["gray"], lw=1.0, ls=(0, (4, 3)), zorder=1)
    axa.axvspan(0.9, 1.0, color=C["r1"], alpha=0.45, zorder=0)
    axa.scatter(x, y, c=err, cmap=cmap, vmin=0, vmax=0.6, s=34,
                edgecolor="black", linewidth=0.5, alpha=0.9, zorder=3)
    i = int(np.argmax(x))
    axa.scatter([x[i]], [y[i]], marker="*", s=420, color=C["gold"],
                edgecolor="black", linewidth=1.0, zorder=5)
    axa.annotate("代理最高分\n实测很差", (x[i], y[i]), (0.40, 0.66),
                 fontsize=16, color=C["rstrong"], fontweight="bold",
                 arrowprops=dict(arrowstyle="-|>", color=C["rstrong"], lw=1.6))
    axa.set_xlabel("代理分数")
    axa.set_ylabel("实测功能")
    axa.set_xlim(0, 1.02)
    axa.set_ylim(0, 1.02)
    axa.xaxis.set_major_locator(MaxNLocator(nbins=5, prune="both"))
    axa.yaxis.set_major_locator(MaxNLocator(nbins=5, prune="both"))
    axb = panel(fig, [0.565, 0.20, 0.40, 0.62], "同一代理家族，换任务就失效")
    vals = [TCELL["arms"]["rgs_v31"]["relative_regret_reduction_pct"], CAO_REL]
    bars = axb.bar(["T-cell r1\n（训练家族）", "Cao PC3\n（内源 TE）"], vals,
                   color=[C["blue"], C["rstrong"]], width=0.52,
                   edgecolor="black", linewidth=1.8, zorder=3)
    barlabel(axb, bars, "{:.2f}%", fs=18, dy=0.7)
    axb.text(1, 9.0, f"全局 ρ={CAO_RHO:.3f} 看似可用\np={CAO['primary']['p_two_sided_sign']:.3f}（ns）",
             ha="center", fontsize=16, color=INK)
    axb.set_ylabel("等预算遗憾降低 %")
    axb.set_ylim(0, 27)
    axc = canvas(fig)
    axc.text(FW / 2, 0.28, "平均拟合说「部署」，等预算选择价值说「不」——训练目标与部署目标脱节。",
             ha="center", fontsize=16, color=INK)
    return save(fig, "s02", "slide02_problem.png",
                {"tcell_r1_rel_pct": vals[0], "cao_pc3_rel_pct": CAO_REL,
                 "cao_global_spearman": CAO_RHO,
                 "cao_p": CAO["primary"]["p_two_sided_sign"],
                 "schematic_seed": 20261203},
                reference="pred-vs-obs-model-grid", schematic=True)


# ---------------------------------------------------------------- F03 data map
def fig03():
    fig = newfig()
    ax = canvas(fig)
    rows = [
        ("mRNA 翻译\n（训练家族）", C["blue"], [
            ("T-cell r1/r2 · Sample", "dev 256 × 2（GSE114002）"),
            ("HepG2 · Leppek", "dev 256（GSE173083）"),
            ("HEK N50 v4 · Castillo", f"{HEK_TOTAL:,} 条（GSE232927）")]),
        ("内源翻译", C["blue2"], [
            ("Cao PC3 升级（EDL）", f"dev {DEV['cao_pc3_upgrade']['arms']['primary']['n']:,}"),
            ("Cao 全池（legacy 参考）", f"dev {DEV['cao_pc3']['arms']['primary']['n']:,}"),
            ("终点：翻译效率 TE", "不是蛋白产量 / MRL")]),
        ("病毒载体", C["g3"], [
            ("Ogden AAV2 肝靶向", f"dev {DEV['ogden']['arms']['primary']['n']}（GSE139657）"),
            ("AAV9 产量", f"dev {DEV['scenario_aav9']['arms']['primary']['n']:,}"),
            ("终点：靶向性 / 产量", "不是临床疗效")]),
        ("蛋白功能", C["r2"], [
            ("GB1 结合富集", f"dev {DEV['scenario_gb1']['arms']['primary']['n']:,}"),
            ("GFP 荧光", f"dev {DEV['scenario_gfp']['arms']['primary']['n']:,}"),
            ("RBM20 剪接（2026）", f"{RBM20['variants']:,} 变异")]),
        ("2026 外部\n收益面", C["rstrong"], [
            ("GBA1 酶活 · GSE346421", f"{GBA1['variants']:,} 变异 / {GBA1_POS} 位置"),
            ("RAD51D 耐药 · GSE312720", f"{RAD51D['variants']:,} 变异 / {RAD_POS} 位置"),
            ("GCK 错义 · GSE304851", f"{GCK_MIS:,} 错义 / {GCKM['positions']} 位置")]),
        ("2026 边界 /\n准前瞻", C["ink"], [
            ("eTIS · GSE324577", f"合格 {ETIS_ELIG:,}（test {ETIS['n_test']:,}）"),
            ("GSE349290 核糖体负载", f"{GSE['constructs']:,} 构建"),
            ("GCK 全池（参考机制）", f"dev {DEV['gse304851_gck']['arms']['fallback']['n']:,}")]),
    ]
    y = FH - 0.28
    for fam, c, chips in rows:
        h = 0.74
        y -= h
        rbox(ax, 0.25, y, 1.95, h - 0.06, fam, c, fs=16)
        cx = 2.35
        for t1, t2 in chips:
            rbox(ax, cx, y, 3.22, h - 0.06, f"{t1}\n{t2}", "white", tc=INK,
                 fs=16, bold=False, ec=c, lw=1.6)
            cx += 3.32
        y -= 0.055
    ax.text(FW / 2, 0.16, "内部面为 dev 规模（簇 50/25/25 划分）；外部面为公开库规模；16 候选 + 1 legacy 参考。",
            ha="center", fontsize=16, color=INK)
    nums = {"hek_total": HEK_TOTAL, "gba1_variants": GBA1["variants"],
            "gba1_positions": GBA1_POS, "rad51d_variants": RAD51D["variants"],
            "rad51d_positions": RAD_POS, "gck_missense": GCK_MIS,
            "gck_positions": GCKM["positions"], "rbm20_variants": RBM20["variants"],
            "gse_constructs": GSE["constructs"], "etis_eligible": ETIS_ELIG,
            "etis_n_test": ETIS["n_test"],
            "dev_n": {k: DEV[k]["arms"]["primary"]["n"] for k in
                      ("cao_pc3_upgrade", "cao_pc3", "ogden", "scenario_aav9",
                       "scenario_gb1", "scenario_gfp")}}
    return save(fig, "s03", "slide03_data_map.png", nums, dpi=600,
                reference="house-style chip map (v3 layout, new palette)")


# ---------------------------------------------------------------- F04 architecture
def fig04():
    fig = newfig()
    ax = canvas(fig)
    lanes = [
        (C["blue"], 4.05, ["序列（固定窗口）", "CNN 代理（冻结）", "代理分数"],
         "为什么：复用已训练的历史代理\n训练损失：MSE（平均误差）"),
        (C["blue2"], 2.65, ["k-mer / one-hot 特征", "岭回归（train-only）", "回退分数"],
         "为什么：简单加性、防校准泄漏\n闭式解，正则只在 train 内选"),
        (C["ink"], 1.25, ["dev 校准统计", "规则门控（不训练）", "信任 / 回退 / 弃权"],
         "为什么：可审计、预注册\n无梯度、无损失、不看 test"),
    ]
    for c, y, boxes, why in lanes:
        x = 0.3
        for i, t in enumerate(boxes):
            rbox(ax, x, y, 2.35, 0.95, t, c if i == 1 else "white",
                 tc="white" if i == 1 else INK, fs=17, ec=c, lw=1.8)
            if i < 2:
                arr(ax, x + 2.37, y + 0.475, x + 2.73, y + 0.475)
            x += 2.75
        ax.text(8.85, y + 0.475, why, ha="left", va="center", fontsize=16, color=INK)
    ax.text(1.95, 0.42, r"$L_{\mathrm{proxy}}=\frac{1}{n}\sum(\hat{y}-y)^{2}$",
            ha="center", fontsize=18, color=INK)
    ax.text(6.15, 0.42, r"$\mathrm{ridge:}\ w=(X^{T}X+\lambda I)^{-1}X^{T}y$",
            ha="center", fontsize=18, color=INK)
    ax.text(10.05, 0.42, "门控 = dev 规则，无训练损失",
            ha="center", fontsize=18, color=INK)
    return save(fig, "s04", "slide04_architecture.png",
                {"proxy_loss": "MSE", "fallback": "train-only ridge",
                 "gate": "rule, no training loss"},
                reference="house-style three-lane schematic")# ---------------------------------------------------------------- F05 method + alluvial
def _pale(rgb, f=0.55):
    import matplotlib.colors as mc
    r, g, b = mc.to_rgb(rgb)
    return (r * (1 - f) + f, g * (1 - f) + f, b * (1 - f) + f)


def fig05():
    fig = newfig()
    ax = canvas(fig)
    rules = [
        (0.3, C["rstrong"], "① 退化审计（先行）\n最大平分组 ≥0.5 → 臂不可信"),
        (4.35, C["blue"], "② 双条件校准\n召回且遗憾双优 → 信任代理"),
        (8.4, C["gray"], "③ 弃权门控（dev-only）\n无臂携带信号 → 不部署"),
    ]
    for x, c, t in rules:
        rbox(ax, x, 4.35, 3.55, 0.95, t, "white", tc=INK, fs=16, bold=False,
             ec=c, lw=2.2)
    arr(ax, 3.87, 4.82, 4.33, 4.82)
    arr(ax, 7.92, 4.82, 8.38, 4.82)
    # ---- alluvial（真实冻结计数：16 → 10/2/4 → 7/5/2/2）
    ala = fig.add_axes([0.055, 0.16, 0.70, 0.53])
    ala.set_xlim(-0.45, 2.45)
    stages = [
        [("候选", 16, C["gray"])],
        [("信任代理", 10, C["blue"]), ("部署回退", 2, C["blue2"]), ("弃权", 4, C["neu"])],
        [("实质 ≥10%", 7, C["g3"]), ("显著 <10%", 5, C["g2"]),
         ("正确弃权", 2, C["neu"]), ("保守代价", 2, C["r2"])],
    ]
    moves = [np.array([[10.0, 2.0, 4.0]]),
             np.array([[6.0, 4.0, 0.0, 0.0], [1.0, 1.0, 0.0, 0.0],
                       [0.0, 0.0, 2.0, 2.0]])]
    GAP, BAR_W = 0.9, 0.09
    total = 16 + GAP * 3
    sizes = [[c[1] for c in s] for s in stages]

    def tops(sz):
        sz = np.asarray(sz, dtype=float)
        block = sz.sum() + GAP * (len(sz) - 1)
        off = (total - block) / 2
        return total - off - np.concatenate([[0], np.cumsum(sz[:-1] + GAP)])

    u = np.linspace(0, 1, 60)
    ease = 3 * u ** 2 - 2 * u ** 3
    for s, m in enumerate(moves):
        ta, tb = tops(sizes[s]), tops(sizes[s + 1])
        out_used = np.zeros(len(sizes[s]))
        in_used = np.zeros(len(sizes[s + 1]))
        for i in range(len(sizes[s])):
            for j in range(len(sizes[s + 1])):
                if m[i, j] <= 0:
                    continue
                ya, yb = ta[i] - out_used[i], tb[j] - in_used[j]
                upper = ya + (yb - ya) * ease
                ala.fill_between(s + BAR_W / 2 + (1 - BAR_W) * u, upper - m[i, j],
                                 upper, color=_pale(stages[s][i][2]), alpha=0.8,
                                 lw=0, zorder=2)
                out_used[i] += m[i, j]
                in_used[j] += m[i, j]
    for s, st in enumerate(stages):
        tp = tops(sizes[s])
        for (name, n, col), t in zip(st, tp):
            ala.add_patch(Rectangle((s - BAR_W / 2, t - n), BAR_W, n,
                                    fc=col, ec="black", lw=1.6, zorder=4))
            tc = "white" if col in (C["blue"], C["blue2"], C["gray"]) else INK
            ala.text(s, t - n / 2, str(n), ha="center", va="center",
                     fontsize=16, fontweight="bold", color=tc, zorder=5)
    for frac in (0.25, 0.5, 0.75, 1.0):
        ala.axhline(total * frac, color="black", lw=0.7, ls=(0, (4, 3)), zorder=3)
    ala.set_ylim(-2.0, total + 0.6)
    ala.set_yticks([])
    ala.set_xticks([0, 1, 2])
    ala.set_xticklabels(["16 候选", "dev 门控决策", "test 结局（冻结）"],
                        fontsize=16, fontweight="bold")
    ala.tick_params(bottom=False, pad=8)
    for sp in ala.spines.values():
        sp.set_visible(False)
    # ---- dedicated legend panel
    lg = fig.add_axes([0.79, 0.16, 0.185, 0.53])
    lg.set_xlim(0, 1)
    lg.set_ylim(0, 1)
    lg.axis("off")
    lg.text(0.0, 1.0, "决策 → 结局", fontsize=17, fontweight="bold", va="top")
    entries = [("信任代理 10", C["blue"]), ("部署回退 2", C["blue2"]),
               ("弃权 4", C["neu"]), ("实质 ≥10% · 7", C["g3"]),
               ("显著 <10% · 5", C["g2"]), ("正确弃权 2", C["neu"]),
               ("保守代价 2", C["r2"])]
    for i, (lab, col) in enumerate(entries):
        y = 0.86 - i * 0.125
        lg.add_patch(Rectangle((0.0, y - 0.028), 0.10, 0.056, fc=col,
                               ec="black", lw=1.0))
        lg.text(0.16, y, lab, fontsize=16, va="center")
    ax.text(FW / 2, 0.12, "全部决策在 dev 冻结，test 只评一次；弃权是正确部署决策，是正结果。",
            ha="center", fontsize=16, color=INK)
    return save(fig, "s05", "slide05_method.png",
                {"n_candidates": 16, "trust_primary": 10, "deploy_fallback": 2,
                 "abstain": 4, "material": 7, "small_gain": 5,
                 "correct_abstain": 2, "conservative_cost": 2,
                 "flows": {"primary->material": 6, "primary->small": 4,
                           "fallback->material": 1, "fallback->small": 1,
                           "abstain->correct": 2, "abstain->cost": 2},
                 "degeneracy_threshold": 0.5, "fit_floor": 0.05},
                reference="alluvial-stages-outlined")


# ---------------------------------------------------------------- F06 forest
def fig06():
    fig = newfig()
    ax = panel(fig, [0.155, 0.175, 0.665, 0.745], grid_axis="x")
    order = sorted(DEPLOY, key=lambda k: ABR_ROWS[k]["test_rel_pct"], reverse=True)
    ypos = np.arange(len(order))[::-1]
    for y, k in zip(ypos, order):
        f = FOREST[k]
        col = C["blue"] if f["rel"] >= 10 else C["blue2"]
        mk = "o" if f["arm"] == "primary" else "^"
        ax.plot([f["lo"], f["hi"]], [y, y], color=col, lw=2.4, zorder=3)
        ax.plot([f["lo"], f["lo"]], [y - 0.12, y + 0.12], color=col, lw=1.6, zorder=3)
        ax.plot([f["hi"], f["hi"]], [y - 0.12, y + 0.12], color=col, lw=1.6, zorder=3)
        ax.scatter([f["rel"]], [y], marker=mk, s=140, color=col,
                   edgecolor="black", linewidth=1.2, zorder=4)
        ax.text(f["hi"] + 1.3, y, f"{f['rel']:.2f}", va="center", fontsize=16,
                fontweight="bold", zorder=5)
    ax.axvline(10, color=C["rstrong"], ls="--", lw=1.8, zorder=2)
    ax.text(10.5, 11.55, "实质门槛 10%", fontsize=16, color=C["rstrong"], va="bottom")
    ax.axvline(0, color=C["gray"], lw=1.2, zorder=2)
    ax.set_yticks(ypos)
    ax.set_yticklabels([NAME[k] for k in order], fontsize=16)
    ax.set_xlabel("等预算遗憾降低 %（vs RandomN，冻结 contrast）", fontsize=16)
    ax.set_xlim(0, 88)
    ax.set_xticks([0, 20, 40, 60, 80])
    ax.set_ylim(-0.7, 12.0)
    ax.tick_params(axis="y", length=0)
    # ---- dedicated legend panel
    lg = fig.add_axes([0.845, 0.175, 0.145, 0.745])
    lg.set_xlim(0, 1)
    lg.set_ylim(0, 1)
    lg.axis("off")
    lg.text(0.0, 0.98, "图例", fontsize=17, fontweight="bold", va="top")
    lg.scatter([0.08], [0.86], marker="o", s=120, color=C["blue"],
               edgecolor="black", linewidth=1.0)
    lg.text(0.22, 0.86, "信任代理臂", fontsize=16, va="center")
    lg.scatter([0.08], [0.74], marker="^", s=120, color=C["blue"],
               edgecolor="black", linewidth=1.0)
    lg.text(0.22, 0.74, "回退臂", fontsize=16, va="center")
    lg.plot([0.02, 0.14], [0.62, 0.62], color=C["blue"], lw=4)
    lg.text(0.22, 0.62, "实质 ≥10%", fontsize=16, va="center")
    lg.plot([0.02, 0.14], [0.50, 0.50], color=C["blue2"], lw=4)
    lg.text(0.22, 0.50, "显著 <10%", fontsize=16, va="center")
    lg.plot([0.02, 0.14], [0.38, 0.38], color=C["gray"], lw=2.4)
    lg.plot([0.02, 0.02], [0.36, 0.40], color=C["gray"], lw=1.6)
    lg.plot([0.14, 0.14], [0.36, 0.40], color=C["gray"], lw=1.6)
    lg.text(0.22, 0.38, "95% CI", fontsize=16, va="center")
    lg.plot([0.02, 0.14], [0.26, 0.26], color=C["rstrong"], lw=1.8, ls="--")
    lg.text(0.22, 0.26, "10% 门槛", fontsize=16, va="center")
    axc = canvas(fig)
    axc.text(FW / 2, 0.075,
             "区间为冻结 95% CI（换算至 rel%）；GB1/eTIS 点估计偏出区间（少簇偏态 bootstrap），如实呈现。",
             ha="center", fontsize=16, color=INK)
    nums = {NAME[k]: {"rel_pct": FOREST[k]["rel"], "ci95_rel": [FOREST[k]["lo"], FOREST[k]["hi"]],
                      "arm": FOREST[k]["arm"]} for k in order}
    nums.update({"n_significant": 12, "n_material": 7, "threshold_pct": 10,
                 "baseline": "RandomN (weak)", "ci_outside_point": _CI_OUT})
    return save(fig, "s06", "slide06_main_result.png", nums, dpi=600,
                reference="oa-tech-pone-0258309-f05")


# ---------------------------------------------------------------- F07 strong baseline
def fig07():
    fig = newfig()
    ax = canvas(fig)
    rows = [
        ("oracle 匹配", 10, C["blue"]),
        ("显著胜总回退", 5, C["g3"]),
        ("显著胜总代理（eTIS）", 1, C["g3"]),
        ("显著差于总代理（GB1）", 1, C["rstrong"]),
        ("同时胜两盲（结构性）", 0, C["neu"]),
    ]
    y = 4.75
    for label, n, c in rows:
        ax.text(0.25, y, label, ha="left", va="center", fontsize=16,
                fontweight="bold", color=INK)
        for i in range(12):
            cx = 3.55 + i * 0.30
            if i < n:
                ax.add_patch(plt.Circle((cx, y), 0.115, fc=c, ec="black",
                                        lw=1.0, zorder=3))
            else:
                ax.add_patch(plt.Circle((cx, y), 0.115, fc="white", ec=C["neu"],
                                        lw=1.4, zorder=3))
        ax.text(7.15, y, f"{n}/12", ha="left", va="center", fontsize=18,
                fontweight="bold", color=c if c != C["neu"] else C["gray"])
        y -= 0.82
    axb = panel(fig, [0.68, 0.26, 0.29, 0.56], "GB1：一次真实选错臂")
    bars = axb.bar(["总用代理", "门控\n（回退）"], [GB1_PROXY, GB1_FALL],
                   color=[C["blue2"], C["blue"]], width=0.5,
                   edgecolor="black", linewidth=1.8, zorder=3)
    barlabel(axb, bars, "{:.2f}%", fs=17, dy=0.9)
    axb.annotate("", (1.32, GB1_PROXY), (1.32, GB1_FALL),
                 arrowprops=dict(arrowstyle="<->", color=C["rstrong"], lw=2.0))
    axb.text(1.52, 18.5, f"代价 {GB1_COST:.2f}pp\np=0.0008", fontsize=16,
             color=C["rstrong"], va="center")
    axb.set_ylabel("遗憾降低 %")
    axb.set_ylim(0, 40)
    axb.set_xlim(-0.6, 2.9)
    ax.text(8.15, 0.60, "GB1 重划分 20/20 拒代理", ha="left", fontsize=16,
            fontweight="bold", color=INK)
    for i in range(20):
        ax.add_patch(Rectangle((8.15 + i * 0.19, 0.20), 0.15, 0.15,
                               fc=C["rstrong"], ec="black", lw=0.8, zorder=3))
    ax.text(0.3, 0.42, "oracle 不可部署；门控价值 = 选对臂 + 拒有害 + 退化保护。",
            ha="left", fontsize=16, color=INK)
    return save(fig, "s07", "slide07_strong_baseline.png",
                {"oracle_match": 10, "beat_fallback": 5, "beat_proxy": 1,
                 "worse_proxy": 1, "beat_both": 0,
                 "gb1_proxy_pct": GB1_PROXY, "gb1_fallback_pct": GB1_FALL,
                 "gb1_cost_pp": GB1_COST,
                 "gb1_p": GPS["scenario_gb1"]["contrasts"]["gated_minus_always_proxy"]["p"],
                 "gb1_repeated_reject_votes": GB1REP["gb1"]["n_reject_votes"],
                 "gb1_repeated_K": GB1REP["K"]},
                reference="ranked-bars-rose-ring (dot-matrix variant)")


# ---------------------------------------------------------------- F08 ablation
def fig08():
    fig = newfig()
    axa = panel(fig, [0.07, 0.235, 0.36, 0.58], "校准卫生：回退偷看 dev")
    bars = axa.bar(["泄漏版", "train-only 修复"],
                   [FLAW["gate_selected_better_arm_count"],
                    FIX["gate_selected_better_arm_count"]],
                   color=[C["rstrong"], C["g3"]], width=0.5,
                   edgecolor="black", linewidth=1.8, hatch=["///", None], zorder=3)
    for b, v in zip(bars, [3, 5]):
        axa.text(b.get_x() + b.get_width() / 2, v + 0.18, f"{v}/7",
                 ha="center", fontsize=19, fontweight="bold")
    axa.set_ylabel("选对更优臂（7 面）")
    axa.set_ylim(0, 7.6)
    axa.set_yticks(range(0, 8))
    axb = panel(fig, [0.52, 0.445, 0.20, 0.375], "dev 头部召回")
    bars = axb.bar(["回退", "主臂"], [RAD_PSEUDO, RAD_TRUE],
                   color=[C["r2"], C["blue"]], width=0.5, edgecolor="black",
                   linewidth=1.5, hatch=["///", None], zorder=3)
    barlabel(axb, bars, "{:.3f}", fs=16, dy=0.004)
    axb.set_ylim(0, 0.22)
    axc = panel(fig, [0.775, 0.445, 0.20, 0.375], "dev 遗憾（低好）")
    bars = axc.bar(["回退", "主臂"], [RAD_REG_PSEUDO, RAD_REG_TRUE],
                   color=[C["r2"], C["blue"]], width=0.5, edgecolor="black",
                   linewidth=1.5, zorder=3)
    barlabel(axc, bars, "{:.3f}", fs=16, dy=0.02)
    axc.set_ylim(0, 1.0)
    axd = canvas(fig)
    axd.text(8.95, 1.62, "平分组占比 1.0 → 退化审计识破伪召回\n修复后收益 24.67%（p=0.0088）",
             ha="center", va="center", fontsize=16, color=INK, linespacing=1.4)
    axd.text(FW / 2, 0.30, "活性成分 = 校准纪律 + 退化鲁棒；信号消融 v1 七面 0 分歧（用哪个信号不是关键）。",
             ha="center", fontsize=16, color=INK)
    return save(fig, "s08", "slide08_ablation.png",
                {"leaky_better_arm": 3, "trainonly_better_arm": 5, "n_surfaces": 7,
                 "rad51d_pseudo_recall": RAD_PSEUDO, "rad51d_true_recall": RAD_TRUE,
                 "rad51d_pseudo_regret": RAD_REG_PSEUDO, "rad51d_true_regret": RAD_REG_TRUE,
                 "rad51d_fallback_tie_frac": _RAD["degeneracy_fallback"]["max_tie_frac9"],
                 "rad51d_repaired_rel_pct": ABR_ROWS["rad51d_esm"]["test_rel_pct"],
                 "rad51d_p": ABR_ROWS["rad51d_esm"]["test_p"]},
                reference="stacked-bars-two-part-rank / violin-median-badges (bar idioms)")


# ---------------------------------------------------------------- F09 certificate
def fig09():
    fig = newfig()
    ax = canvas(fig)
    ax.text(0.35, 5.0, "CTC：dev 精英分数秩 → 部署前缀（示意）", fontsize=18,
            fontweight="bold", color=INK)
    x0, x1, yl = 0.55, 5.9, 3.9
    ax.plot([x0, x1], [yl, yl], color=INK, lw=1.6)
    rng = np.random.default_rng(7)
    ranks = np.sort(rng.uniform(0.02, 0.99, 14))
    for r in ranks:
        ax.plot([x0 + r * (x1 - x0)], [yl], "o", ms=7, color=C["blue"])
    vq = 0.93
    ax.plot([x0 + vq * (x1 - x0)], [yl], "v", ms=13, color=C["rstrong"])
    ax.text(x0 + vq * (x1 - x0), yl + 0.22, "V(q)", ha="center", fontsize=16,
            color=C["rstrong"], fontweight="bold")
    ax.text(x0, yl + 0.22, "0", fontsize=16)
    ax.text(x1, yl + 0.22, "1", fontsize=16)
    ax.text(0.55, 3.35, "dev 精英分数秩 V=rank/n（v2.1，移除等大池理想化）",
            fontsize=16, color=INK)
    yt = 2.3
    ax.add_patch(FancyBboxPatch((x0, yt), x1 - x0, 0.5,
                                boxstyle="round,pad=0.01,rounding_size=0.05",
                                fc="white", ec=INK, lw=1.6))
    ax.add_patch(Rectangle((x0, yt), vq * (x1 - x0), 0.5, fc=C["g3"],
                           alpha=0.6, zorder=3))
    arr(ax, x0 + vq * (x1 - x0), yl - 0.12, x0 + vq * (x1 - x0), yt + 0.62,
        color=C["rstrong"])
    ax.text(0.55, 1.72, "部署前缀 t = ceil(V(q)·n_test)：被选臂 top-t 覆盖 ≥ 0.9",
            fontsize=16, color=INK)
    ax.text(0.55, 1.05, "每臂 α/2 校准 + 有限样本分位数；边际、前缀语义",
            fontsize=16, color=INK)
    axb = panel(fig, [0.585, 0.215, 0.385, 0.60], "独立流 MC 覆盖近名义", grid_axis=None)
    xs = np.arange(1, 20)
    ys = [MC_VALS[k] for k in MC["rows"]]
    axb.scatter(xs, ys, s=52, color=C["blue"], edgecolor="black", linewidth=0.6, zorder=3)
    axb.axhline(0.9, color=C["rstrong"], ls="--", lw=1.8)
    axb.text(19.3, 0.903, "名义 0.9", fontsize=16, color=C["rstrong"], ha="right")
    axb.text(1.0, 0.985, f"{MC_MIN:.4f}–{MC_MAX:.4f}\nB=2000 × 19 面", fontsize=17,
             fontweight="bold", color=C["blue"])
    axb.set_xlabel("19 个证书面")
    axb.set_ylabel("分数秩部署覆盖")
    axb.set_xlim(0, 20)
    axb.set_ylim(0.88, 1.005)
    return save(fig, "s09", "slide09_certificate.png",
                {"nominal_coverage": 0.9, "mc_min": MC_MIN, "mc_max": MC_MAX,
                 "mc_B": MC["B"], "n_rows": 19,
                 "mc_values": MC_VALS, "schematic_seed": 7},
                reference="house-style schematic + dot strip", schematic=True)


# ---------------------------------------------------------------- F10 external
def fig10():
    fig = newfig()
    axa = panel(fig, [0.065, 0.215, 0.46, 0.60], "2026 外部三收益面（非盲测）")
    keys = ["gba1", "rad51d", "gck_missense"]
    labels = ["GBA1 酶活", "RAD51D 耐药", "GCK 错义"]
    v8 = [ESM_ROWS[k]["rel_pct_8m"] for k in keys]
    v35 = [ESM_ROWS[k]["rel_pct_35m"] for k in keys]
    xx = np.arange(3)
    b1 = axa.bar(xx - 0.19, v8, 0.36, color=C["blue"], label="ESM2 8M",
                 edgecolor="black", linewidth=1.6, zorder=3)
    b2 = axa.bar(xx + 0.19, v35, 0.36, color=C["blue2"], label="ESM2 35M",
                 edgecolor="black", linewidth=1.6, zorder=3)
    barlabel(axa, b1, "{:.1f}", fs=16, dy=0.7)
    barlabel(axa, b2, "{:.1f}", fs=16, dy=0.7)
    axa.set_xticks(xx)
    axa.set_xticklabels(labels, fontsize=16)
    axa.set_ylabel("遗憾降低 %")
    axa.set_ylim(0, 40)
    axa.legend(loc="upper right", fontsize=16)
    axa.text(0.02, 35.5, "配对差异均 ns\n不主张更大必更好", fontsize=16, color=INK)
    axb = panel(fig, [0.60, 0.215, 0.365, 0.60], "首个 analysis-prospective 面")
    bars = axb.bar(["冻结 CNN", "门控→回退"], [PROS_CNN, PROS_GATED],
                   color=[C["rstrong"], C["g3"]], width=0.5,
                   edgecolor="black", linewidth=1.8, zorder=3)
    for b, v in zip(bars, [PROS_CNN, PROS_GATED]):
        axb.text(b.get_x() + b.get_width() / 2, v + (0.7 if v >= 0 else -1.0),
                 f"{v:.2f}%", ha="center", va="bottom" if v >= 0 else "top",
                 fontsize=17, fontweight="bold")
    axb.axhline(0, color=INK, lw=1.4)
    axb.text(0, -12.0, "p=0.119 ns", ha="center", fontsize=16, color=C["rstrong"])
    axb.text(1, 21.6, "p=0.0004", ha="center", fontsize=16, color=INK)
    axb.text(0.5, 24.4, "GSE324577 HEK · test 822 · 协议先冻结", ha="center",
             fontsize=16, color=INK)
    axb.set_ylabel("遗憾降低 %")
    axb.set_ylim(-14, 28)
    axc = canvas(fig)
    axc.text(FW / 2, 0.30, "35M 显著性 3/3 保持、GCK 下降如实披露；prospective 为分析级前瞻（协议先冻结，非盲测）。",
             ha="center", fontsize=16, color=INK)
    return save(fig, "s10", "slide10_external.png",
                {"esm_8m": dict(zip(keys, v8)), "esm_35m": dict(zip(keys, v35)),
                 "paired_p": {k: ESM_ROWS[k]["paired_p"] for k in keys},
                 "prospective_gated_pct": PROS_GATED, "prospective_cnn_pct": PROS_CNN,
                 "prospective_gated_p": PROS["contrasts"]["gated_minus_random"]["p_two_sided_sign"],
                 "prospective_cnn_p": PROS["contrasts"]["cnn_minus_random"]["p_two_sided_sign"],
                 "prospective_n_test": PROS["n_test"], "prospective_surface": PROS["surface"]},
                reference="small-multiples grouped bars (house style)")# ---------------------------------------------------------------- F11 eTIS
def fig11():
    fig = newfig()
    axa = panel(fig, [0.07, 0.215, 0.42, 0.60], "eTIS：拒绝有害代理（准前瞻首评）")
    bars = axa.bar(["冻结 CNN 代理", "门控→ridge 回退"], [ETIS_PROXY, ETIS_GATED],
                   color=[C["rstrong"], C["g3"]], width=0.5,
                   edgecolor="black", linewidth=2.0, zorder=3)
    for b, v in zip(bars, [ETIS_PROXY, ETIS_GATED]):
        axa.text(b.get_x() + b.get_width() / 2, v + (3 if v >= 0 else -3),
                 f"{v:.2f}%", ha="center", va="bottom" if v >= 0 else "top",
                 fontsize=18, fontweight="bold")
    axa.axhline(0, color=INK, lw=1.4)
    axa.text(0, -50, "p=0.064 ns", ha="center", fontsize=16, color=C["rstrong"])
    axa.text(1, 92, "p=0.0004", ha="center", fontsize=16, color=INK)
    axa.text(-0.55, 95, "门控在 dev 已拒绝", ha="left", fontsize=16,
             color=C["rstrong"], fontweight="bold")
    axa.set_ylabel("遗憾降低 %")
    axa.set_ylim(-58, 100)
    axa.set_xlim(-0.6, 1.6)
    axb = panel(fig, [0.575, 0.445, 0.185, 0.375], "dev 头部召回")
    bars = axb.bar(["CNN", "ridge"], [EG_CNN_REC, EG_RIDGE_REC],
                   color=[C["r2"], C["blue2"]], width=0.5,
                   edgecolor="black", linewidth=1.5, zorder=3)
    barlabel(axb, bars, "{:.3f}", fs=16, dy=0.003)
    axb.set_ylim(0, 0.18)
    axc = panel(fig, [0.80, 0.445, 0.175, 0.375], "dev Bon16 遗憾")
    bars = axc.bar(["CNN", "ridge"], [EG_CNN_REG, EG_RIDGE_REG],
                   color=[C["r2"], C["blue2"]], width=0.5,
                   edgecolor="black", linewidth=1.5, zorder=3)
    barlabel(axc, bars, "{:.0f}", fs=16, dy=15)
    axc.set_ylim(0, 780)
    axd = canvas(fig)
    axd.text(8.9, 1.62, "双条件校准在 dev 选中 ridge\ntest 只评一次（非盲测披露）",
             ha="center", va="center", fontsize=16, color=INK, linespacing=1.4)
    axd.text(FW / 2, 0.30, "有害代理不是门控失败——拒绝有害代理正是门控的价值；天花板删失限定见边界页。",
             ha="center", fontsize=16, color=INK)
    return save(fig, "s11", "slide11_etis.png",
                {"etis_proxy_pct": ETIS_PROXY, "etis_gated_pct": ETIS_GATED,
                 "etis_proxy_p": ETIS["contrasts"]["blind_frozen_minus_random"]["p_two_sided_sign"],
                 "etis_gated_p": GPS["etis_tie"]["contrasts"]["gated_minus_random"]["p"],
                 "dev_recall_cnn": EG_CNN_REC, "dev_recall_ridge": EG_RIDGE_REC,
                 "dev_regret_cnn": EG_CNN_REG, "dev_regret_ridge": EG_RIDGE_REG},
                reference="small-multiples + semantic bars (house style)")


# ---------------------------------------------------------------- F12 boundary
def fig12():
    fig = newfig()
    axa = panel(fig, [0.175, 0.235, 0.34, 0.575], "4 个弃权面（冻结数字）", grid_axis="x")
    keys = ["gse349290", "rbm20_splice_esm", "gse304851_gck", "hek_n50_v4"]
    vals = [ABR_ROWS[k]["test_rel_pct"] for k in keys]
    tags = ["正确弃权（ns）", "正确弃权（ns）", "保守代价（显著）", "保守代价（显著）"]
    cols = [C["g3"], C["g3"], C["r2"], C["r2"]]
    ypos = np.arange(4)[::-1]
    axa.barh(ypos, vals, color=cols, height=0.58, edgecolor="black",
             linewidth=1.5, zorder=3)
    for y, v in zip(ypos, vals):
        axa.text(max(v, 0) + 0.25, y, f"{v:.2f}%", va="center", ha="left",
                 fontsize=16, fontweight="bold")
    axa.set_yticks(ypos)
    axa.set_yticklabels([f"{NAME[k]}\n{t}" for k, t in zip(keys, tags)], fontsize=16)
    axa.axvline(0, color=INK, lw=1.2)
    axa.set_xlabel("冻结 rel.%（代价/边界披露）")
    axa.set_xlim(-1.8, 12.8)
    axa.tick_params(axis="y", length=0)
    axb = panel(fig, [0.615, 0.235, 0.35, 0.575], "Cao 架构极限（范式相对）")
    names = ["旧代理", "transformer\nMSE", "transformer\nEDL"]
    vv = [ARCH_VALS["frozen_incumbent"], ARCH_VALS["transformer_mse"],
          ARCH_VALS["transformer_edl"]]
    bars = axb.bar(names, vv, color=[C["neu"], C["blue2"], C["blue"]], width=0.5,
                   edgecolor="black", linewidth=1.5, zorder=3)
    barlabel(axb, bars, "{:.2f}%", fs=16, dy=0.25)
    axb.axhline(10, color=C["rstrong"], ls="--", lw=1.8)
    axb.text(2.42, 10.25, "实质门槛 10%", fontsize=16, color=C["rstrong"], ha="right")
    axb.set_ylabel("遗憾降低 %")
    axb.set_ylim(0, 11.5)
    axc = canvas(fig)
    axc.text(FW / 2, 0.42, "RBM20 三代终局：v2 −2.77% / 35M 双划分均 null（本征边界，不再尝试）。",
             ha="center", fontsize=16, color=INK)
    axc.text(FW / 2, 0.10, "敏感性披露：S1 旧 Cao 计入则 13/14；S3 RBM20 新划分部署但 null（组成漂移）。",
             ha="center", fontsize=16, color=INK)
    return save(fig, "s12", "slide12_boundary.png",
                {"abstain_rel_pct": {NAME[k]: ABR_ROWS[k]["test_rel_pct"] for k in keys},
                 "abstain_p": {NAME[k]: ABR_ROWS[k]["test_p"] for k in keys},
                 "cao_arch_pct": ARCH_VALS, "rbm20_v2_rel_pct": -2.77,
                 "s1_count_if_legacy": "13/14"},
                reference="ranked horizontal bars (house style)")


# ---------------------------------------------------------------- F13 predictability
def fig13():
    fig = newfig()
    specs = [("gba1", C["blue"], 0.075, "GBA1"),
             ("rad51d", C["blue2"], 0.385, "RAD51D"),
             ("gck_missense", C["rstrong"], 0.695, "GCK 错义")]
    nums = {}
    for key, c, x0, label in specs:
        d = PRED[key]
        ax = panel(fig, [x0, 0.215, 0.26, 0.575], grid_axis=None)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4, prune="both"))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4, prune="both"))
        px = np.array([p["wt_masked_logprob_35m"] for p in d["per_position"]])
        py = np.array([p["regret_reduction"] for p in d["per_position"]])
        ax.scatter(px, py, s=36, color=c, alpha=0.9, edgecolor="black",
                   linewidth=0.5, zorder=3)
        k, b = np.polyfit(px, py, 1)
        xs = np.linspace(px.min(), px.max(), 50)
        ax.plot(xs, k * xs + b, color=INK, lw=2.0, zorder=4)
        ax.axhline(0, color=C["gray"], lw=1.2, ls=(0, (2, 3)), zorder=2)
        rho, p = d["spearman_rho"], d["permutation_p_two_sided"]
        ok = d["direction_confirmed"]
        ax.set_title(label, fontsize=18, fontweight="bold",
                     color=c if ok else C["rstrong"], pad=8)
        ax.text(0.97, 0.97,
                f"ρ={rho:.3f}\np={p:.4f}\n{d['n_positions']} 位置 · "
                + ("确认" if ok else "未确认"),
                transform=ax.transAxes, ha="right", va="top", fontsize=16,
                color=INK, linespacing=1.35,
                bbox=dict(boxstyle="round,pad=0.35", fc="white",
                          ec=c if ok else C["rstrong"], lw=1.8), zorder=5)
        ax.set_xlabel("进化覆盖（35M WT log-prob）", fontsize=16)
        nums[key] = {"rho": rho, "p": p, "n_positions": d["n_positions"],
                     "confirmed": ok}
    fig.axes[0].set_ylabel("逐位置遗憾降低", fontsize=16)
    axc = canvas(fig)
    axc.text(FW / 2, 0.28, "覆盖越好的位置收益越大：GBA1/RAD51D 确认；GCK 无预测力，与规模下降一致。",
             ha="center", fontsize=16, color=INK)
    return save(fig, "s13", "slide13_predictability.png", nums,
                reference="oa-bio-plos-pbio-3000391-f05 + pred-vs-obs metric badges")


# ---------------------------------------------------------------- F14 logic chain
def fig14():
    fig = newfig()
    ax = canvas(fig)
    top = [("① 问题", "平均准≠选得好\n可复现≠真实"),
           ("② 方法", "校准 + 退化\n+ 弃权门控"),
           ("③ 证书", "CTC 0.9 覆盖\n量词纪律"),
           ("④ 主结果", "12/12 显著\n7/12 实质")]
    bot = [("⑤ 强基线", "oracle 10/12\nGB1 代价披露"),
           ("⑥ 外部", "3 收益面 + prospective\neTIS 拒有害"),
           ("⑦ 可预测性", "q4 覆盖预测\n被检验含证伪"),
           ("⑧ 边界局限", "弃权代价 · S1/S3\n非盲测 · 内部锚")]
    cols = [C["rstrong"], C["blue"], C["blue2"], C["g3"],
            C["blue"], C["blue2"], C["g3"], C["ink"]]
    for i, (t, sub) in enumerate(top):
        x = 0.3 + i * 3.05
        rbox(ax, x, 3.55, 2.75, 1.5, f"{t}\n{sub}", "white", tc=INK, fs=17,
             ec=cols[i], lw=2.2)
        if i < 3:
            arr(ax, x + 2.77, 4.3, x + 3.03, 4.3)
    arr(ax, 11.0, 3.53, 11.0, 3.05)
    for i, (t, sub) in enumerate(bot):
        x = 9.15 - i * 3.0
        rbox(ax, x, 1.5, 2.75, 1.5, f"{t}\n{sub}", "white", tc=INK, fs=17,
             ec=cols[4 + i], lw=2.2)
        if i < 3:
            arr(ax, x - 0.02, 2.25, x - 0.28, 2.25)
    arr(ax, 1.67, 1.48, 1.67, 1.02)
    rbox(ax, 3.6, 0.22, 5.4, 0.78, "目标：顶会方法轨（NeurIPS / ICML 主轨）", C["blue"], fs=18)
    arr(ax, 1.67, 1.0, 3.58, 0.61)
    return save(fig, "s14", "slide14_logic_chain.png",
                {"order": ["问题", "方法", "证书", "主结果", "强基线", "外部",
                           "可预测性", "边界局限"], "venue": "NeurIPS/ICML methods track"},
                reference="house-style logic chain (v3 layout, new palette)")


# ---------------------------------------------------------------- pptx
W, H = 13.333, 7.5
FONT = "微软雅黑"
LINE_SPACING = 1.5
BLUE, GRAY = C["blue"], C["ink"]
FIG_X, FIG_Y = 0.55, 1.12

TITLES = [
    "Proxy–Function Gap：何时信任代理模型？",
    "问题：平均准 ≠ 选得好",
    "数据与任务：17 个冻结表面",
    "架构与损失：为什么是这个组合",
    "方法：三分支门控与部署流向",
    "主结果：12/12 显著，7/12 实质",
    "强基线：门控价值与真实代价",
    "消融：校准卫生 + 退化鲁棒",
    "证书：CTC 0.9 覆盖保证",
    "外部：3 收益面 + 首个 analysis-prospective",
    "eTIS：拒绝有害代理",
    "边界：4 弃权面 + 架构极限",
    "可预测性：进化覆盖预测收益",
    "逻辑链：论文写作顺序",
]
BODIES = [
    "RGS v3.2 可靠性门控选择 · 导师讨论版 v4 · 2026-12-03\n回顾性评价 · 非盲测 · 数字冻结 JSON 溯源",
    "训练追求平均误差小，部署要求挑出真正最好的候选。\n同一个代理换个任务就可能失效——两者可以脱节。",
    "17 个冻结表面覆盖翻译、载体、蛋白功能与 2026 新数据。\n内部面按簇 50/25/25 划分，外部面用公开库。",
    "代理用 MSE 训练；回退是 train-only 岭回归，防校准泄漏。\n门控是 dev 上的规则，不训练损失、可审计。",
    "先退化审计，再双条件校准，最后问有没有臂携带信号。\n16 候选：10 信任代理、2 回退、4 弃权；弃权是正结果。",
    "12/12 部署面显著胜随机挑选（弱基线），7/12 达 ≥10% 实质门槛。\n区间为冻结 95% CI；10% 为项目内部锚，非盲测。",
    "oracle 匹配 10/12，显著胜总回退 5/12；oracle 不可部署。\nGB1 选错代价 30.77pp（p=0.0008），20 次重划分一致。",
    "让回退偷看校准集，选对率 5/7 掉到 3/7。\n退化审计识破 RAD51D 伪召回，修复后收益 24.67%。",
    "CTC 按每臂 α/2 校准，给被选臂头部前缀 0.9 覆盖证书。\n19 面独立流 MC 覆盖 0.9495–0.9700，近名义。",
    "三个 2026 外部收益面，35M 配对提升不显著。\n新 analysis-prospective 面：门控 +16.88%，CNN 有害。",
    "eTIS 冻结 CNN 代理有害（−24.06%，ns）。\n门控在 dev 已拒绝，回退 +73.75%（p=0.0004）；准前瞻首评。",
    "4 面弃权：2 面本征无信号是正确决策，2 面保守代价如实披露。\nCao 所测架构均低于 10% 门槛（范式相对）。",
    "进化覆盖预测规模收益：GBA1 与 RAD51D 确认，GCK 无预测力。\n预测被检验，包括被证伪的部分。",
    "论文按问题→方法→证书→结果→强基线→外部→可预测性→边界展开。\n全部数字冻结溯源，负面结果如实携带。",
]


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


def txt(slide, x, y, w, h, text, size, color, bold=False, align=PP_ALIGN.LEFT):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    for i, ln in enumerate(text.split("\n")):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align
        p.line_spacing = LINE_SPACING
        r = p.add_run()
        r.text = ln
        _style_run(r, size, color, bold)
    return tb


def rect(slide, x, y, w, h, color):
    sp = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y),
                                Inches(w), Inches(h))
    sp.fill.solid()
    sp.fill.fore_color.rgb = RGBColor.from_string(color.lstrip("#"))
    sp.line.fill.background()
    return sp


def build_deck(paths):
    prs = Presentation()
    prs.slide_width = Inches(W)
    prs.slide_height = Inches(H)
    for i in range(14):
        s = prs.slides.add_slide(prs.slide_layouts[6])
        rect(s, FIG_X, 0.36, 0.14, 0.56, BLUE)
        txt(s, 0.85, 0.30, 11.4, 0.72, TITLES[i], 32 if i == 0 else 28, BLUE,
            bold=True)
        txt(s, 12.45, 0.36, 0.5, 0.5, str(i + 1), 18, GRAY, align=PP_ALIGN.RIGHT)
        img = Image.open(paths[i])
        ar = img.height / img.width
        s.shapes.add_picture(str(paths[i]), Inches(FIG_X), Inches(FIG_Y),
                             width=Inches(FW), height=Inches(FW * ar))
        txt(s, 0.85, 6.58, 11.63, 0.80, BODIES[i], 18, GRAY)
    cp = prs.core_properties
    cp.title = "Proxy–Function Gap · RGS v3.2 · 导师讨论版 v4（顶刊配图）"
    cp.author = "Proxy–Function Gap 课题"
    cp.created = datetime(2026, 12, 3, 0, 0, 0)
    cp.modified = datetime(2026, 12, 3, 0, 0, 0)
    cp.last_modified_by = "full-deck-v4-20261203"
    prs.save(OUT)
    _normalize_zip(OUT)
    return len(prs.slides._sldIdLst)


def _normalize_zip(path):
    """Rewrite zip entries with a fixed timestamp so rebuilds are byte-identical."""
    import zipfile
    with zipfile.ZipFile(path) as z:
        entries = [(n, z.read(n)) for n in z.namelist()]
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        for n, data in entries:
            zi = zipfile.ZipInfo(n, date_time=(2026, 12, 3, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            zi.external_attr = 0o600 << 16
            z.writestr(zi, data)


def main():
    import re
    for b in BODIES:
        cjk = sum(1 for ch in b if "\u4e00" <= ch <= "\u9fff")
        nsent = max(1, len([p for p in re.split(r"[。！？!?]", b) if p.strip()]))
        assert cjk <= 80 and nsent <= 3, (b, cjk, nsent)
    FIGDIR.mkdir(parents=True, exist_ok=True)
    builders = [fig01, fig02, fig03, fig04, fig05, fig06, fig07,
                fig08, fig09, fig10, fig11, fig12, fig13, fig14]
    paths = [b() for b in builders]
    (FIGDIR / "slide_full_v4_plot_data.json").write_text(
        json.dumps(PLOT_DATA, ensure_ascii=False, indent=1, sort_keys=True))
    n = build_deck(paths)
    print(f"saved {OUT} ({n} slides); figures in {FIGDIR}")


if __name__ == "__main__":
    main()