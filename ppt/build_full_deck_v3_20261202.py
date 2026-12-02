#!/usr/bin/env python3
"""导师讨论版 PPT v3（彻底重做：图文化、简洁）。2026-12-02。

设计硬契约（与组会版 v3 同契约）：
  * 13 页，每页恰 1 张大图，图面积 >= 65% 版面（12.23 x 5.45 in = 66.65 in^2 / 100 in^2）；
  * 每页正文 <= 3 句、<= 80 汉字（正文指标题/页码以外的文字框；标题另计）；
  * 禁过程/审计/决策流水页：全部页面为科学内容或论文逻辑链；
  * 全部图为新画简化幻灯片图（deliverables/figures/slide_v3_20261202/），
    图内一切文字 >= 16pt（图按放置尺寸渲染，名义 pt = 版面实际 pt）；
  * Okabe-Ito 配色；微软雅黑；标题 >= 28pt、正文 18pt、1.5 倍行距；形状 bbox 零重叠。

13 页：封面 / 问题图 / 数据任务地图 / 架构与损失 / 方法一图 / 主结果 /
强基线 / 消融两面板 / CTC 证书 / 外部收益+eTIS / 边界 / 可预测性 q4 散点 / 逻辑链。

数字全部冻结 JSON 溯源（.pool_staging 只读副本 + deliverables/figures/v13/source_data），
构建时断言 headline；每张图用到的数字与最小字号写入 slide_v3_plot_data.json 供三轮校验。
不修改任何旧文件（v13 图、旧 deck、旧脚本一律只读）。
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
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.ticker import MaxNLocator
from matplotlib.text import Text
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[2]
FIGDIR = ROOT / "deliverables" / "figures" / "slide_v3_20261202"
OUT = ROOT / "deliverables" / "ppt" / "proxy_function_gap_full_v3_20261202.pptx"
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
GBA1 = _load(SD + "gba1_esm_summary.json")
RAD51D = _load(SD + "rad51d_esm_summary.json")
GCKM = _load(SD + "gck_missense_summary.json")
RBM20 = _load(SD + "rbm20_splice_summary.json")
GSE = _load(SD + "gse349290_quasiprospective_summary.json")
HEK = _load(SD + "hek_n50_v4_summary.json")
TCELL = _load(SD + "rgs_v3_1_defined_tcell_r1.json")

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
assert round(RAD_PSEUDO, 4) == 0.1720 and round(RAD_TRUE, 4) == 0.1505
assert _RAD["degeneracy_fallback"]["degenerate"] is True
assert _RAD["gate_v31_trusts"] is True
assert round(ABR_ROWS["rad51d_esm"]["test_rel_pct"], 2) == 24.67
MC_VALS = {k: v["frac_coverage"] for k, v in MC["rows"].items()}
assert len(MC_VALS) == 19
MC_MIN, MC_MAX = min(MC_VALS.values()), max(MC_VALS.values())
assert round(MC_MIN, 4) == 0.9495 and round(MC_MAX, 4) == 0.9700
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
ETIS_ELIG = ETIS_PROTO["data"]["n_eligible_expected"] if "data" in ETIS_PROTO else None
if ETIS_ELIG is None:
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

NAME = {
    "etis_tie": "eTIS（回退臂）", "scenario_gfp": "GFP 荧光", "ogden": "Ogden AAV2",
    "gba1_esm": "GBA1 酶活", "rad51d_esm": "RAD51D 耐药", "defined_tcell_r1": "T-cell r1",
    "defined_hepg2_r1": "HepG2", "gck_missense_esm": "GCK 错义", "defined_tcell_r2": "T-cell r2",
    "scenario_gb1": "GB1 结合", "cao_pc3_upgrade": "Cao EDL", "scenario_aav9": "AAV9 产量",
    "hek_n50_v4": "HEK N50 v4", "gse349290": "GSE349290", "gse304851_gck": "GCK 全池",
    "rbm20_splice_esm": "RBM20 剪接",
}

# ---------------------------------------------------------------- style
for f in ("msyh_regular.ttf", "msyh_bold.ttf"):
    font_manager.fontManager.addfont(str(FONTDIR / f))
OI = {"blue": "#0072B2", "verm": "#D55E00", "green": "#009E73",
      "purple": "#CC79A7", "orange": "#E69F00", "sky": "#56B4E9"}
INK = "#4D4D4D"
GRID = "#D9D9D9"
plt.rcParams.update({
    "font.family": "Microsoft YaHei",
    "font.size": 16, "axes.titlesize": 18, "axes.labelsize": 16,
    "xtick.labelsize": 16, "ytick.labelsize": 16, "legend.fontsize": 16,
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.linewidth": 1.0,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.unicode_minus": False, "figure.facecolor": "white",
    "savefig.facecolor": "white", "lines.linewidth": 1.6,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})
FW, FH = 12.23, 5.45          # figure inches == placement inches
DPI = 200
META = {"Software": "full-deck-v3-20261202"}
PLOT_DATA = {"contract": {"figure_inches": [FW, FH], "min_font_pt": 16,
                          "area_fraction": FW * FH / (13.333 * 7.5)},
             "figures": {}}


def canvas(fig):
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, FW)
    ax.set_ylim(0, FH)
    ax.axis("off")
    return ax


def rbox(ax, x, y, w, h, text, fc, tc="white", fs=18, bold=True, ec=None,
         align="center", lw=1.5):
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


def panel(fig, rect, title=None):
    ax = fig.add_axes(rect)
    ax.grid(color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(length=4, width=1.0)
    if title:
        ax.set_title(title, fontsize=18, fontweight="bold", pad=10)
    return ax


def save(fig, key, fname, numbers):
    sizes = [t.get_fontsize() for t in fig.findobj(Text) if t.get_text().strip()]
    assert sizes and min(sizes) >= 16, (key, min(sizes))
    path = FIGDIR / fname
    fig.savefig(path, dpi=DPI, metadata=META)
    plt.close(fig)
    PLOT_DATA["figures"][key] = {"file": fname, "min_font_pt": min(sizes),
                                 "numbers": numbers}
    return path


def newfig():
    return plt.figure(figsize=(FW, FH))


# ---------------------------------------------------------------- F01 cover
def fig01():
    fig = newfig()
    ax = canvas(fig)
    flow = [("海量候选序列", OI["sky"], 3.95), ("代理模型打分", OI["blue"], 2.85),
            ("挑 B=16 做湿实验", INK, 1.75)]
    for t, c, y in flow:
        rbox(ax, 0.35, y, 3.3, 0.85, t, c, fs=19)
    arr(ax, 2.0, 3.95, 2.0, 3.72)
    arr(ax, 2.0, 2.85, 2.0, 2.62)
    arr(ax, 3.67, 3.28, 4.55, 3.28)
    rbox(ax, 4.6, 2.15, 2.9, 2.2, "dev 校准门控\nRGS v3.2", OI["orange"], fs=22)
    outs = [("信任代理", OI["green"], 4.15), ("回退简单模型", OI["blue"], 2.95),
            ("不部署（弃权）", INK, 1.75)]
    for t, c, y in outs:
        rbox(ax, 8.3, y, 3.55, 0.85, t, c, fs=19)
        arr(ax, 7.52, 3.25, 8.28, y + 0.42)
    chips = [("12/12 显著 vs 随机", OI["green"], 0.35),
             ("7/12 实质 ≥10%", OI["blue"], 4.45),
             ("4 面弃权 · 代价披露", OI["orange"], 8.3)]
    for t, c, x in chips:
        rbox(ax, x, 0.3, 3.6, 0.85, t, c, fs=20)
    return save(fig, "s01", "slide01_cover.png",
                {"n_deployed": 12, "n_significant": 12, "n_material": 7,
                 "n_abstained": 4, "budget_B": 16})


# ---------------------------------------------------------------- F02 problem
def fig02():
    fig = newfig()
    axa = panel(fig, [0.075, 0.20, 0.38, 0.62], "平均准 ≠ 选得好（示意）")
    rng = np.random.default_rng(20261202)
    x = rng.uniform(0, 1, 140)
    y = np.where(x < 0.9, 0.62 * x + rng.normal(0, 0.10, 140),
                 rng.uniform(0.02, 0.34, 140))
    y = np.clip(y, 0, 1)
    axa.scatter(x[x < 0.9], y[x < 0.9], s=26, color=OI["sky"], alpha=0.85, zorder=3)
    axa.scatter(x[x >= 0.9], y[x >= 0.9], s=34, color=OI["verm"], zorder=4)
    axa.axvspan(0.9, 1.0, color=OI["verm"], alpha=0.10, zorder=1)
    i = int(np.argmax(x))
    axa.scatter([x[i]], [y[i]], marker="*", s=330, color=OI["verm"],
                edgecolor="white", zorder=5)
    axa.annotate("代理最高分\n实测很差", (x[i], y[i]), (0.42, 0.62),
                 fontsize=16, color=OI["verm"],
                 arrowprops=dict(arrowstyle="-|>", color=OI["verm"], lw=1.6))
    axa.set_xlabel("代理分数")
    axa.set_ylabel("实测功能")
    axa.set_xlim(0, 1.02)
    axa.set_ylim(0, 1.02)
    axa.xaxis.set_major_locator(MaxNLocator(nbins=5, prune="both"))
    axa.yaxis.set_major_locator(MaxNLocator(nbins=5, prune="both"))
    axb = panel(fig, [0.565, 0.20, 0.40, 0.62], "同一代理家族，换任务就失效")
    vals = [TCELL["arms"]["rgs_v31"]["relative_regret_reduction_pct"], CAO_REL]
    bars = axb.bar(["T-cell r1\n（训练家族）", "Cao PC3\n（内源 TE）"], vals,
                   color=[OI["blue"], OI["verm"]], width=0.52, zorder=3)
    for b, v in zip(bars, vals):
        axb.text(b.get_x() + b.get_width() / 2, v + 0.7, f"{v:.2f}%",
                 ha="center", fontsize=18, fontweight="bold")
    axb.text(1, 8.6, f"全局 ρ={CAO_RHO:.3f} 看似可用\np={CAO['primary']['p_two_sided_sign']:.3f}（ns）",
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
                 "schematic_seed": 20261202})


# ---------------------------------------------------------------- F03 data map
def fig03():
    fig = newfig()
    ax = canvas(fig)
    rows = [
        ("mRNA 翻译\n（训练家族）", OI["blue"], [
            ("T-cell r1/r2 · Sample", f"dev 256 × 2（GSE114002）"),
            ("HepG2 · Leppek", f"dev 256（GSE173083）"),
            ("HEK N50 v4 · Castillo", f"{HEK_TOTAL:,} 条（GSE232927）")]),
        ("内源翻译", OI["sky"], [
            ("Cao PC3 升级（EDL）", f"dev {DEV['cao_pc3_upgrade']['arms']['primary']['n']:,}"),
            ("Cao 全池（legacy 参考）", f"dev {DEV['cao_pc3']['arms']['primary']['n']:,}"),
            ("终点：翻译效率 TE", "不是蛋白产量 / MRL")]),
        ("病毒载体", OI["green"], [
            ("Ogden AAV2 肝靶向", f"dev {DEV['ogden']['arms']['primary']['n']}（GSE139657）"),
            ("AAV9 产量", f"dev {DEV['scenario_aav9']['arms']['primary']['n']:,}"),
            ("终点：靶向性 / 产量", "不是临床疗效")]),
        ("蛋白功能", OI["purple"], [
            ("GB1 结合富集", f"dev {DEV['scenario_gb1']['arms']['primary']['n']:,}"),
            ("GFP 荧光", f"dev {DEV['scenario_gfp']['arms']['primary']['n']:,}"),
            ("RBM20 剪接（2026）", f"{RBM20['variants']:,} 变异")]),
        ("2026 外部\n收益面", OI["orange"], [
            ("GBA1 酶活 · GSE346421", f"{GBA1['variants']:,} 变异 / {GBA1_POS} 位置"),
            ("RAD51D 耐药 · GSE312720", f"{RAD51D['variants']:,} 变异 / {RAD_POS} 位置"),
            ("GCK 错义 · GSE304851", f"{GCK_MIS:,} 错义 / {GCKM['positions']} 位置")]),
        ("2026 边界 /\n准前瞻", INK, [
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
    return save(fig, "s03", "slide03_data_map.png", nums)


# ---------------------------------------------------------------- F04 architecture
def fig04():
    fig = newfig()
    ax = canvas(fig)
    lanes = [
        (OI["blue"], 4.05, ["序列（固定窗口）", "CNN 代理（冻结）", "代理分数"],
         "为什么：复用已训练的历史代理\n训练损失：MSE（平均误差）"),
        (OI["green"], 2.65, ["k-mer / one-hot 特征", "岭回归（train-only）", "回退分数"],
         "为什么：简单加性、防校准泄漏\n闭式解，正则只在 train 内选"),
        (OI["orange"], 1.25, ["dev 校准统计", "规则门控（不训练）", "信任 / 回退 / 弃权"],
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
    ax.text(FW / 2, 0.42,
            r"$L_{\mathrm{proxy}}=\frac{1}{n}\sum(\hat{y}-y)^{2}$    "
            r"ridge: $w=(X^{T}X+\lambda I)^{-1}X^{T}y$    门控 = dev 规则，无训练损失",
            ha="center", fontsize=18, color=INK)
    return save(fig, "s04", "slide04_architecture.png",
                {"proxy_loss": "MSE", "fallback": "train-only ridge",
                 "gate": "rule, no training loss"})


# ---------------------------------------------------------------- F05 method
def fig05():
    fig = newfig()
    ax = canvas(fig)
    stages = [
        (0.3, OI["blue"], "① 退化审计（先行）\n最大平分组 ≥0.5 → 该臂统计不可信\n单臂退化 → 信任非退化臂"),
        (4.4, OI["green"], "② 双条件校准（双非退化）\n头部召回 r_π > r_f\n且遗憾 R_π < R_f → 信任代理"),
        (8.5, OI["orange"], "③ 弃权门控（v3.2，dev-only）\n超几何召回 p<α（双 tie 合取）\n或 R²/ρ²≥0.05；无信号 → 弃权"),
    ]
    for x, c, t in stages:
        rbox(ax, x, 3.15, 3.5, 1.95, t, "white", tc=INK, fs=16, bold=False,
             ec=c, lw=2.2)
    arr(ax, 3.82, 4.12, 4.38, 4.12)
    arr(ax, 7.92, 4.12, 8.48, 4.12)
    outs = [(1.0, OI["green"], "部署 · 信任代理"), (5.0, OI["blue"], "部署 · 回退"),
            (9.0, INK, "弃权 · 不部署")]
    for x, c, t in outs:
        rbox(ax, x, 1.35, 2.9, 0.95, t, c, fs=19)
    arr(ax, 2.05, 3.13, 2.45, 2.32)
    arr(ax, 6.15, 3.13, 6.45, 2.32)
    arr(ax, 10.25, 3.13, 10.45, 2.32)
    ax.text(FW / 2, 0.55, "全部决策在 dev 上冻结，test 只评一次；弃权是正确部署决策，是正结果。",
            ha="center", fontsize=16, color=INK)
    return save(fig, "s05", "slide05_method.png",
                {"degeneracy_threshold": 0.5, "fit_floor": 0.05,
                 "recall_test": "exact hypergeometric, dual tie caliber conjunction",
                 "alpha_arm_two_arm": 0.025})


# ---------------------------------------------------------------- F06 main result
def fig06():
    fig = newfig()
    ax = panel(fig, [0.145, 0.135, 0.815, 0.775])
    order = sorted(DEPLOY, key=lambda k: ABR_ROWS[k]["test_rel_pct"], reverse=True)
    vals = [ABR_ROWS[k]["test_rel_pct"] for k in order]
    names = [NAME[k] for k in order]
    colors = [OI["green"] if v >= 10 else OI["sky"] for v in vals]
    ypos = np.arange(len(order))[::-1]
    ax.barh(ypos, vals, color=colors, height=0.62, zorder=3)
    for y, v in zip(ypos, vals):
        ax.text(v + 0.9, y, f"{v:.2f}", va="center", fontsize=16, fontweight="bold")
    ax.set_yticks(ypos)
    ax.set_yticklabels(names, fontsize=16)
    ax.axvline(10, color=OI["verm"], ls="--", lw=1.8, zorder=4)
    ax.text(10.6, -0.62, "实质门槛 10%（项目内部锚）", fontsize=16, color=OI["verm"], va="bottom")
    ax.text(80.5, -0.55, "12/12 显著 vs RandomN\n7/12 实质（≥10%）", fontsize=20,
            fontweight="bold", color=OI["blue"], ha="right", va="bottom")
    ax.set_xlabel("等预算遗憾降低 %（vs 随机挑选，冻结 contrast）", fontsize=16)
    ax.set_xlim(0, 82)
    ax.set_xticks([0, 20, 40, 60, 80])
    ax.set_ylim(-0.7, 12.1)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.grid(axis="y", visible=False)
    return save(fig, "s06", "slide06_main_result.png",
                {"surfaces": {NAME[k]: ABR_ROWS[k]["test_rel_pct"] for k in order},
                 "n_significant": 12, "n_material": 7, "threshold_pct": 10,
                 "baseline": "RandomN (weak)"})


# ---------------------------------------------------------------- F07 strong baseline
def fig07():
    fig = newfig()
    ax = canvas(fig)
    rows = [
        ("oracle 匹配 10/12", 10, OI["green"]),
        ("显著胜 always-fallback 5/12", 5, OI["blue"]),
        ("显著胜 always-proxy 1/12（eTIS）", 1, OI["green"]),
        ("显著差于 always-proxy 1/12（GB1）", 1, OI["verm"]),
        ("同时胜两盲 0/12（结构性）", 0, INK),
    ]
    y = 4.75
    for label, n, c in rows:
        ax.text(0.25, y, label, ha="left", va="center", fontsize=16,
                fontweight="bold", color=INK)
        for i in range(12):
            cx = 3.6 + i * 0.35
            if i < n:
                ax.add_patch(plt.Circle((cx, y), 0.125, fc=c, ec=c, zorder=3))
            else:
                ax.add_patch(plt.Circle((cx, y), 0.125, fc="white", ec=GRID,
                                        lw=1.4, zorder=3))
        y -= 0.82
    axb = panel(fig, [0.655, 0.235, 0.315, 0.575], "GB1：一次真实选错臂")
    bars = axb.bar(["总用代理", "门控\n（回退）"], [GB1_PROXY, GB1_FALL],
                   color=[OI["blue"], OI["orange"]], width=0.5, zorder=3)
    for b, v in zip(bars, [GB1_PROXY, GB1_FALL]):
        axb.text(b.get_x() + b.get_width() / 2, v + 0.9, f"{v:.2f}%",
                 ha="center", fontsize=17, fontweight="bold")
    axb.annotate("", (1.32, GB1_PROXY), (1.32, GB1_FALL),
                 arrowprops=dict(arrowstyle="<->", color=OI["verm"], lw=2.0))
    axb.text(1.48, 18.5, f"代价 {GB1_COST:.2f}pp\np=0.0008\n扰动稳定（真实）",
             fontsize=16, color=OI["verm"], va="center")
    axb.set_ylabel("遗憾降低 %")
    axb.set_ylim(0, 40)
    axb.set_xlim(-0.6, 3.0)
    ax.text(0.3, 0.42, "oracle = test 知识上界，不可部署；门控是两臂选择器，价值 = 选对臂 + 拒有害 + 退化保护。",
            ha="left", fontsize=16, color=INK)
    return save(fig, "s07", "slide07_strong_baseline.png",
                {"oracle_match": 10, "beat_fallback": 5, "beat_proxy": 1,
                 "worse_proxy": 1, "beat_both": 0,
                 "gb1_proxy_pct": GB1_PROXY, "gb1_fallback_pct": GB1_FALL,
                 "gb1_cost_pp": GB1_COST,
                 "gb1_p": GPS["scenario_gb1"]["contrasts"]["gated_minus_always_proxy"]["p"]})


# ---------------------------------------------------------------- F08 ablation
def fig08():
    fig = newfig()
    axa = panel(fig, [0.07, 0.215, 0.375, 0.60], "校准卫生：回退偷看 dev")
    bars = axa.bar(["泄漏版", "train-only 修复"],
                   [FLAW["gate_selected_better_arm_count"],
                    FIX["gate_selected_better_arm_count"]],
                   color=[OI["verm"], OI["green"]], width=0.5, zorder=3)
    for b, v in zip(bars, [3, 5]):
        axa.text(b.get_x() + b.get_width() / 2, v + 0.18, f"{v}/7",
                 ha="center", fontsize=19, fontweight="bold")
    axa.set_ylabel("选对更优臂（7 面）")
    axa.set_ylim(0, 7.6)
    axa.set_yticks(range(0, 8))
    axb = panel(fig, [0.565, 0.215, 0.40, 0.60], "退化修复：RAD51D")
    bars = axb.bar(["退化回退\n（伪召回）", "ESM 主臂"],
                   [RAD_PSEUDO, RAD_TRUE],
                   color=[OI["verm"], OI["blue"]], width=0.5, zorder=3,
                   hatch=["///", None], edgecolor="white")
    for b, v in zip(bars, [RAD_PSEUDO, RAD_TRUE]):
        axb.text(b.get_x() + b.get_width() / 2, v + 0.004, f"{v:.3f}",
                 ha="center", fontsize=17, fontweight="bold")
    axb.text(0.5, 0.242, "平分组占比 1.0 → 退化审计识破\n修复后收益 24.67%（p=0.0088）",
             ha="center", va="top", fontsize=16, color=INK)
    axb.set_ylabel("dev 头部召回")
    axb.set_ylim(0, 0.26)
    axc = canvas(fig)
    axc.text(FW / 2, 0.30, "活性成分 = 校准纪律 + 退化鲁棒；信号消融 v1 七面 0 分歧（用哪个信号不是关键）。",
             ha="center", fontsize=16, color=INK)
    return save(fig, "s08", "slide08_ablation.png",
                {"leaky_better_arm": 3, "trainonly_better_arm": 5, "n_surfaces": 7,
                 "rad51d_pseudo_recall": RAD_PSEUDO, "rad51d_true_recall": RAD_TRUE,
                 "rad51d_fallback_tie_frac": _RAD["degeneracy_fallback"]["max_tie_frac9"],
                 "rad51d_repaired_rel_pct": ABR_ROWS["rad51d_esm"]["test_rel_pct"],
                 "rad51d_p": ABR_ROWS["rad51d_esm"]["test_p"]})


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
        ax.plot([x0 + r * (x1 - x0)], [yl], "o", ms=7, color=OI["blue"])
    vq = 0.93
    ax.plot([x0 + vq * (x1 - x0)], [yl], "v", ms=13, color=OI["verm"])
    ax.text(x0 + vq * (x1 - x0), yl + 0.22, "V(q)", ha="center", fontsize=16,
            color=OI["verm"], fontweight="bold")
    ax.text(x0, yl + 0.22, "0", fontsize=16)
    ax.text(x1, yl + 0.22, "1", fontsize=16)
    ax.text(0.55, 3.35, "dev 精英分数秩 V=rank/n（v2.1，移除等大池理想化）",
            fontsize=16, color=INK)
    yt = 2.3
    ax.add_patch(FancyBboxPatch((x0, yt), x1 - x0, 0.5,
                                boxstyle="round,pad=0.01,rounding_size=0.05",
                                fc="white", ec=INK, lw=1.6))
    ax.add_patch(plt.Rectangle((x0, yt), vq * (x1 - x0), 0.5, fc=OI["green"],
                               alpha=0.55, zorder=3))
    arr(ax, x0 + vq * (x1 - x0), yl - 0.12, x0 + vq * (x1 - x0), yt + 0.62,
        color=OI["verm"])
    ax.text(0.55, 1.72, "部署前缀 t = ceil(V(q)·n_test)：被选臂 top-t 覆盖 ≥ 0.9",
            fontsize=16, color=INK)
    ax.text(0.55, 1.05, "每臂 α/2 校准 + 有限样本分位数；边际、前缀语义",
            fontsize=16, color=INK)
    axb = panel(fig, [0.585, 0.215, 0.385, 0.60], "独立流 MC 覆盖近名义")
    xs = np.arange(1, 20)
    ys = [MC_VALS[k] for k in MC["rows"]]
    axb.scatter(xs, ys, s=46, color=OI["blue"], zorder=3)
    axb.axhline(0.9, color=OI["verm"], ls="--", lw=1.8)
    axb.text(19.3, 0.903, "名义 0.9", fontsize=16, color=OI["verm"], ha="right")
    axb.text(1.0, 0.985, f"{MC_MIN:.4f}–{MC_MAX:.4f}\nB=2000 × 19 面", fontsize=17,
             fontweight="bold", color=OI["blue"])
    axb.set_xlabel("19 个证书面")
    axb.set_ylabel("分数秩部署覆盖")
    axb.set_xlim(0, 20)
    axb.set_ylim(0.88, 1.005)
    return save(fig, "s09", "slide09_certificate.png",
                {"nominal_coverage": 0.9, "mc_min": MC_MIN, "mc_max": MC_MAX,
                 "mc_B": MC["B"], "n_rows": 19,
                 "mc_values": MC_VALS, "schematic_seed": 7})


# ---------------------------------------------------------------- F10 external
def fig10():
    fig = newfig()
    axa = panel(fig, [0.065, 0.215, 0.44, 0.60], "2026 外部三收益面（非盲测）")
    keys = ["gba1", "rad51d", "gck_missense"]
    labels = ["GBA1 酶活", "RAD51D 耐药", "GCK 错义"]
    v8 = [ESM_ROWS[k]["rel_pct_8m"] for k in keys]
    v35 = [ESM_ROWS[k]["rel_pct_35m"] for k in keys]
    xx = np.arange(3)
    b1 = axa.bar(xx - 0.19, v8, 0.36, color=OI["blue"], label="ESM2 8M", zorder=3)
    b2 = axa.bar(xx + 0.19, v35, 0.36, color=OI["sky"], label="ESM2 35M", zorder=3)
    for bars in (b1, b2):
        for b in bars:
            axa.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.7,
                     f"{b.get_height():.1f}", ha="center", fontsize=16,
                     fontweight="bold")
    axa.set_xticks(xx)
    axa.set_xticklabels(labels, fontsize=16)
    axa.set_ylabel("遗憾降低 %")
    axa.set_ylim(0, 40)
    axa.legend(loc="upper right", fontsize=16)
    axa.text(0.02, 35.5, "配对差异均 ns\n不主张更大必更好", fontsize=16, color=INK)
    axb = panel(fig, [0.615, 0.215, 0.35, 0.60], "eTIS：拒绝有害代理")
    bars = axb.bar(["冻结 CNN 代理", "门控 → ridge 回退"],
                   [ETIS_PROXY, ETIS_GATED],
                   color=[OI["verm"], OI["green"]], width=0.5, zorder=3)
    for b, v in zip(bars, [ETIS_PROXY, ETIS_GATED]):
        axb.text(b.get_x() + b.get_width() / 2,
                 v + (3 if v >= 0 else -4), f"{v:.2f}%",
                 ha="center", fontsize=17, fontweight="bold")
    axb.axhline(0, color=INK, lw=1.2)
    axb.text(0, -38, "p=0.064 ns", ha="center", fontsize=16, color=OI["verm"])
    axb.text(1, 88.5, "p=0.0004", ha="center", fontsize=16, color=OI["green"])
    axb.set_ylabel("遗憾降低 %")
    axb.set_ylim(-42, 95)
    axc = canvas(fig)
    axc.text(FW / 2, 0.30, "35M 显著性 3/3 保持、GCK 下降如实披露；eTIS 为准前瞻首次评价（非盲测，天花板删失限定）。",
             ha="center", fontsize=16, color=INK)
    return save(fig, "s10", "slide10_external.png",
                {"esm_8m": dict(zip(keys, v8)), "esm_35m": dict(zip(keys, v35)),
                 "paired_p": {k: ESM_ROWS[k]["paired_p"] for k in keys},
                 "etis_proxy_pct": ETIS_PROXY, "etis_gated_pct": ETIS_GATED,
                 "etis_proxy_p": ETIS["contrasts"]["blind_frozen_minus_random"]["p_two_sided_sign"]})


# ---------------------------------------------------------------- F11 boundary
def fig11():
    fig = newfig()
    axa = panel(fig, [0.175, 0.235, 0.34, 0.575], "4 个弃权面（冻结数字）")
    keys = ["gse349290", "rbm20_splice_esm", "gse304851_gck", "hek_n50_v4"]
    vals = [ABR_ROWS[k]["test_rel_pct"] for k in keys]
    tags = ["正确弃权（ns）", "正确弃权（ns）", "保守代价（显著）", "保守代价（显著）"]
    cols = [OI["green"], OI["green"], OI["orange"], OI["orange"]]
    ypos = np.arange(4)[::-1]
    axa.barh(ypos, vals, color=cols, height=0.58, zorder=3)
    for y, v in zip(ypos, vals):
        axa.text(max(v, 0) + 0.25, y, f"{v:.2f}%", va="center", ha="left",
                 fontsize=16, fontweight="bold")
    axa.set_yticks(ypos)
    axa.set_yticklabels([f"{NAME[k]}\n{t}" for k, t in zip(keys, tags)], fontsize=16)
    axa.axvline(0, color=INK, lw=1.2)
    axa.set_xlabel("冻结 rel.%（代价/边界披露）")
    axa.set_xlim(-1.8, 12.8)
    axa.grid(axis="x", color=GRID, lw=0.6)
    axa.grid(axis="y", visible=False)
    axb = panel(fig, [0.615, 0.235, 0.35, 0.575], "Cao 架构极限（范式相对）")
    names = ["旧代理", "transformer\nMSE", "transformer\nEDL"]
    vv = [ARCH_VALS["frozen_incumbent"], ARCH_VALS["transformer_mse"],
          ARCH_VALS["transformer_edl"]]
    bars = axb.bar(names, vv, color=[GRID, OI["sky"], OI["blue"]], width=0.5,
                   zorder=3)
    for b, v in zip(bars, vv):
        axb.text(b.get_x() + b.get_width() / 2, v + 0.25, f"{v:.2f}%",
                 ha="center", fontsize=16, fontweight="bold")
    axb.axhline(10, color=OI["verm"], ls="--", lw=1.8)
    axb.text(2.42, 10.25, "实质门槛 10%", fontsize=16, color=OI["verm"], ha="right")
    axb.set_ylabel("遗憾降低 %")
    axb.set_ylim(0, 11.5)
    axb.tick_params(axis="x", labelsize=16)
    axc = canvas(fig)
    axc.text(FW / 2, 0.42, "RBM20 三代终局：v2 −2.77% / 35M 双划分均 null（本征边界，不再尝试）。",
             ha="center", fontsize=16, color=INK)
    axc.text(FW / 2, 0.10, "敏感性披露：S1 旧 Cao 计入则 13/14；S3 RBM20 新划分部署但 null（组成漂移）。",
             ha="center", fontsize=16, color=INK)
    return save(fig, "s11", "slide11_boundary.png",
                {"abstain_rel_pct": {NAME[k]: ABR_ROWS[k]["test_rel_pct"] for k in keys},
                 "abstain_p": {NAME[k]: ABR_ROWS[k]["test_p"] for k in keys},
                 "cao_arch_pct": ARCH_VALS, "rbm20_v2_rel_pct": -2.77,
                 "s1_count_if_legacy": "13/14"})


# ---------------------------------------------------------------- F12 predictability
def fig12():
    fig = newfig()
    specs = [("gba1", OI["blue"], 0.085, "GBA1"),
             ("rad51d", OI["green"], 0.385, "RAD51D"),
             ("gck_missense", INK, 0.715, "GCK 错义")]
    nums = {}
    for key, c, x0, label in specs:
        d = PRED[key]
        ax = panel(fig, [x0, 0.215, 0.245 if key == "gba1" else 0.265, 0.575])
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4, prune="both"))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4, prune="both"))
        px = [p["wt_masked_logprob_35m"] for p in d["per_position"]]
        py = [p["regret_reduction"] for p in d["per_position"]]
        ax.scatter(px, py, s=34, color=c, alpha=0.85, zorder=3)
        ax.axhline(0, color=GRID, lw=1.2)
        rho = d["spearman_rho"]
        p = d["permutation_p_two_sided"]
        ok = d["direction_confirmed"]
        ax.set_title(f"{label}  ρ={rho:.3f}\np={p:.4f} · {d['n_positions']} 位置"
                     + ("" if ok else "（未确认）"), fontsize=17, fontweight="bold",
                     color=c if ok else INK, pad=8)
        ax.set_xlabel("进化覆盖（35M WT log-prob）", fontsize=16)
        ax.tick_params(labelsize=16)
        nums[key] = {"rho": rho, "p": p, "n_positions": d["n_positions"],
                     "confirmed": ok}
    ax = fig.axes[0]
    ax.set_ylabel("逐位置遗憾降低", fontsize=16)
    axc = canvas(fig)
    axc.text(FW / 2, 0.28, "覆盖越好的位置，模型放大的收益越大——GBA1/RAD51D 确认；GCK 无预测力，与其规模下降一致。",
             ha="center", fontsize=16, color=INK)
    return save(fig, "s12", "slide12_predictability.png", nums)


# ---------------------------------------------------------------- F13 logic chain
def fig13():
    fig = newfig()
    ax = canvas(fig)
    top = [("① 问题", "平均准≠选得好\n可复现≠真实"),
           ("② 方法", "校准 + 退化\n+ 弃权门控"),
           ("③ 证书", "CTC 0.9 覆盖\n量词纪律"),
           ("④ 主结果", "12/12 显著\n7/12 实质")]
    bot = [("⑤ 强基线", "oracle 10/12\nGB1 代价披露"),
           ("⑥ 外部", "3 收益面\neTIS 拒有害"),
           ("⑦ 可预测性", "q4 覆盖预测\n被检验含证伪"),
           ("⑧ 边界局限", "弃权代价 · S1/S3\n非盲测 · 内部锚")]
    cols = [OI["blue"], OI["green"], OI["purple"], OI["orange"],
            OI["sky"], OI["blue"], OI["green"], INK]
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
    rbox(ax, 3.6, 0.22, 5.4, 0.78, "目标：顶会方法轨（NeurIPS / ICML 主轨）", OI["blue"], fs=18)
    arr(ax, 1.67, 1.0, 3.58, 0.61)
    return save(fig, "s13", "slide13_logic_chain.png",
                {"order": ["问题", "方法", "证书", "主结果", "强基线", "外部",
                           "可预测性", "边界局限"], "venue": "NeurIPS/ICML methods track"})


# ---------------------------------------------------------------- pptx
W, H = 13.333, 7.5
FONT = "微软雅黑"
LINE_SPACING = 1.5
BLUE, VERM, GREEN = OI["blue"], OI["verm"], OI["green"]
SKY, ORANGE, GRAY, WHITE = OI["sky"], OI["orange"], INK, "#FFFFFF"
FIG_X, FIG_Y = 0.55, 1.12

TITLES = [
    "Proxy–Function Gap：何时信任代理模型？",
    "问题：平均准 ≠ 选得好",
    "数据与任务：17 个冻结表面",
    "架构与损失：为什么是这个组合",
    "方法：校准 + 退化 + 弃权门控",
    "主结果：12/12 显著，7/12 实质",
    "强基线：门控价值与真实代价",
    "消融：校准卫生 + 退化鲁棒",
    "证书：CTC 0.9 覆盖保证",
    "外部：3 收益面 + 拒有害",
    "边界：4 弃权面 + 架构极限",
    "可预测性：进化覆盖预测收益",
    "逻辑链：论文写作顺序",
]
BODIES = [
    "RGS v3.2 可靠性门控选择 · 导师讨论版 v3 · 2026-12-02\n回顾性评价 · 非盲测 · 数字冻结 JSON 溯源",
    "训练追求平均误差小，部署要求挑出真正最好的候选。\n同一个代理换个任务就可能失效——两者可以脱节。",
    "17 个冻结表面覆盖翻译、载体、蛋白功能与 2026 新数据。\n内部面按簇 50/25/25 划分，外部面用公开库。",
    "代理用 MSE 训练；回退是 train-only 岭回归，防校准泄漏。\n门控是 dev 上的规则，不训练损失、可审计。",
    "先在 dev 做退化审计与双条件校准，再问有没有臂携带信号。\n没有信号就不部署——弃权是正结果。",
    "12/12 部署面显著，均相对随机挑选（弱基线）；7/12 达 ≥10% 实质门槛。\n10% 为项目内部锚；回顾性评价，非盲测。",
    "门控是两臂选择器：oracle 匹配 10/12，显著胜总回退 5/12。\nGB1 选错代价 30.77pp（p=0.0008，真实）；oracle 不可部署。",
    "让回退偷看校准集，选对率 5/7 掉到 3/7。\n退化审计识破 RAD51D 伪召回，修复后收益 24.67%。",
    "CTC 按每臂 α/2 校准，给被选臂头部前缀 0.9 覆盖证书。\n19 面独立流 MC 覆盖 0.9495–0.9700，近名义。",
    "三个 2026 外部收益面（非盲测）；35M 配对提升不显著。\neTIS 代理有害，门控拒绝后回退 +73.75%。",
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
    for i in range(13):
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
    cp.title = "Proxy–Function Gap · RGS v3.2 · 导师讨论版 v3"
    cp.author = "Proxy–Function Gap 课题"
    cp.created = datetime(2026, 12, 2, 0, 0, 0)
    cp.modified = datetime(2026, 12, 2, 0, 0, 0)
    cp.last_modified_by = "full-deck-v3-20261202"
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
            zi = zipfile.ZipInfo(n, date_time=(2026, 12, 2, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            zi.external_attr = 0o600 << 16
            z.writestr(zi, data)


def main():
    FIGDIR.mkdir(parents=True, exist_ok=True)
    builders = [fig01, fig02, fig03, fig04, fig05, fig06, fig07,
                fig08, fig09, fig10, fig11, fig12, fig13]
    paths = [b() for b in builders]
    (FIGDIR / "slide_v3_plot_data.json").write_text(
        json.dumps(PLOT_DATA, ensure_ascii=False, indent=1, sort_keys=True))
    n = build_deck(paths)
    print(f"saved {OUT} ({n} slides); figures in {FIGDIR}")


if __name__ == "__main__":
    main()