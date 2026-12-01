# 论文 V2.3 定稿（V2.2 原地修订）· 执行报告 · 2026-12-01

> 任务：把本轮三项新增（CTC v2.1 分数秩证书、学习门控 LOO 消融、可复现性 A+ 包）与附录 §12b 并入论文正文，原地更新 `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md/.pdf`（**文件名与版本号保持 2.2 不变**，同 V2.2 原地修订惯例；"V2.3" 仅为本修订批次与报告名），重渲染 PDF（主文≤9 页、总≤10 页），三轮核验（原 1578+131 项保留全过 + 新段落对照冻结 summary 的补充核验），不碰图/PPT/附录/远端。
> 纪律执行：全部数字溯源冻结 JSON；复核≥3 遍；非盲测不称盲测；零结果作边界；只改论文 md/pdf 与渲染/核验脚本，图件、PPT、CTC 附录、远端仓库零改动（附录 SHA `299af134…` 与 §12b 集成报告一致，本任务未触碰）。

---

## 1. 做了什么（五项任务逐条落地）

**(1) §2 Method CTC 描述改分数秩（CTC v2.1），证书句携 C0 限定。**
- §2.4：非一致性得分改为 **fractional rank V = rank/n**（dev 秩除 n_dev、test 秩除 n_test）；证书 V_(q)（第 q 小）；门控 V_p≤V_f 与原始秩 t_p≤t_f 精确等价（公共单调变换）；**部署前缀 ceil(V_sel·n_test)**；cap-to-∞ 与每臂 α/2 两项修正原文保留；新增 v2.1 语义修正句（冻结只读重跑，协议 SHA-256 `80e9900a…`，移除等大池理想化 C0，19 决策不变）。0.8992<0.9 反例、§11b 指针逐字保留。
- §2.5 定理：假设 (ii) 改为分数秩交换性（条件 (E)），括注"原始秩另需等大池——C0，已被分数秩移除，附录 §12b"；部署前缀 t = ceil(V_(q)·n_test) 显式写入；第三条量词纪律补 **§12b（C0–C3）：簇级证书平凡 11/17、大小构成偏移仍在、加权 conformal 支撑缺失 8/17**。"marginal over the dev/test draw"、"claims 0.9"、"claim only 0.8" 等守卫句原样保留。
- §3.3 证书表（Table 2，19 行）**数字与决策一字未动**（与 V2.1 逐字节一致守卫通过），新增"**Fractional-rank semantics (v2.1) and the raw-rank negative control**"段：**19/19 决策一致**（15/19 trust）、原始秩锚点逐位复现（最大偏差 0.0）、t/n_test 列语义注明为未重标度原始秩前缀份额；**原始秩 C0 负对照披露**：GB1/GFP/AAV9/RBM20-splice（n_dev/n_test = 0.263/0.088/0.175/0.786）独立流零模型 MC（2,000×19）原始秩覆盖崩塌至 **0.237/0.0795/0.167/0.768**，分数秩修正后 **0.9495–0.9700** 全 19 面在 3 倍 MC 误差内；Cao PC3/GBA1 轻度 shortfall 0.936 双向披露；真实 test 覆盖注明为 dev 条件诊断、非逐面保证。
  - 口径说明：任务文本的 GFP "0.080" 是冻结值 **0.0795** 的三位小数舍入；论文按冻结精确值 0.0795 书写（与 CTC_GATE_V2_1 报告 §4 表一致）。

**(2) 新增 §3.3e 学习门控 LOO 消融**（位于 §3.3d 与 §3.4 之间）：
- 预注册协议 SHA-256 `49847a7f…`；L2 logistic、5 个 dev-only 特征、其余 16 面冻结更优臂标签、嵌套 LOO 选正则；**跨表面元学习、非前瞻**披露、零新 test 评价；17 面分母 = §3.3 的 13 + 4 ESM 面。
- 计数（行内加粗散文，未用表格——页预算所迫，数字全保留）：**learned 13/17 选对、12/17 显著且选对 vs 规则 v3.1 11/10 vs CTC v2 14/13**；基率 always-trust 12/17、always-fallback 5/17。
- 机制：**坍缩为基率 + eTIS 例外**——16/17 折信任 primary、全折 C=0.01 最强正则、P(trust) 0.67–0.76 ≈ 基率 0.706、唯一拒绝 eTIS（P=9.28e-6，极端 regret 差 z-score）；**+2 净选对全来自翻转刻意保守拒绝**（GCK 全池退化 primary、GB1 dev 代表性不足、GSE349290 null 面"机械选对"无收益主张、丢掉 HEK 正确拒绝）——机械计数奖励忽略退化保护；CTC 仍最优；排除 RBM20 伪影面 13/11/14 不变。
- **P1/P3 证伪、P2 确认（5=5，7 个小 dev 面）如实披露**，无事后模型修改；结论：规则简洁性+退化审计+证书语义仍是更可靠设计，更强学习器未被排除。

**(3) 附录引用补 §12b**：§2.5 两处（定理假设 (ii) 与第三条量词纪律，携 C0–C3、11/17、8/17）、§5 Limitations、§6 Reproducibility 均指向 appendix Section 12b；§11b 原有指针逐字未动。附录文件本身零改动。

**(4) Reproducibility 补全**：CTC v2.1 **725+475** 项、learned-gate **109+40** 项、exchangeability **514+168** 项复核计数 + 脚本路径（`checks/v11_methods/run_ctc_gate_v2_1.py`、`run_learned_gate.py`、`run_exchangeability_audit.py`、`run_exchangeability_normrank.py`）+ 协议 SHA 前缀；**env pin**（conda export + pip freeze：Python 3.10.22 / torch 2.7.1+cu128 / transformers 4.49.0，`deliverables/reports/docs/reproducibility/`）；**`scripts/data_download/`**（dry-run 6/6 面、92 项、0 失败）；**`DATA_AVAILABILITY.md`（根目录）**指针；补充核验 JSON 文件名指针。

**(5) Limitations 补**：C0 规模口径已被 v2.1 分数秩修正，但 **C1/C2 与 (E) 仍近似**（簇级证书平凡 11/17、构成偏移、加权支撑缺失 8/17，附录 §12b）；**真实 test 覆盖是 dev 条件诊断（如 T-cell r2 0.846），非逐面保证**。

**一致性微调（随五项主修订）**：Draft status 注明 2026-12-01 原地修订；摘要 CTC 句加分数秩 (v2.1) 与"无需等大池理想化"；贡献 (2) 补 §3.3e 指针、(3) 补 fractional ranks (v2.1)；Related work 非一致性得分改 "fractional score rank (rank/n)"。

## 2. 关键数字（全部冻结 JSON 溯源）

| 数字 | 值 | 冻结源 |
|---|---|---|
| v2.1 决策一致 | 19/19（17 面子集 17/17），trust 15/19 | `.pool_staging/ctc_gate_v2_1_staging/results/summary.json`（SHA `72cb88e1…`） |
| 原始秩锚点偏差 | 最大 0.0 | 同上 `equivalence` |
| C0 四面 n_dev/n_test | 0.2631/0.0881/0.1746/0.7857（论文三位小数 0.263/0.088/0.175/0.786） | 同上 `rows` |
| MC 原始秩覆盖（C0 四面） | 0.237/0.0795/0.167/0.768 | `round3_results.json` `mc_cross.rows`（B=2000，SeedSequence 20261203+idx） |
| MC 分数秩覆盖 | 0.9495–0.9700，全 19 面 |frac−名义|≤3×0.004873 | 同上 |
| 轻度 shortfall | cao_pc3/gba1_esm 原始秩 0.936 | 同上 |
| 簇级 cap 平凡 / 加权支撑失败 | 11/17 / 8/17（有限 6 面 ogden/cao_pc3/gfp/aav9/upgrade/etis） | `.pool_staging/exchangeability_staging/results/audit.json`（SHA `1f5497f5…`），m_cl=ceil(0.1·C_dev)<19 与 absent 非空独立重推 |
| learned / rule / CTC | 13/12、11/10、14/13（/17） | `.pool_staging/learned_gate_staging/results/summary.json`（SHA `5463a1f6…`） |
| 基率 | always-trust 12/17、always-fallback 5/17 | `per_fold.json` 重计数 |
| 坍缩证据 | 16/17 信任、全折 C=0.01、P 0.67–0.76、eTIS P=9.28e-6 | `per_fold.json` |
| 四个翻转面 | gse304851_gck / scenario_gb1 / gse349290 / n50_hek293t_r1 | `per_fold.json` learned≠rule 集合 |
| 排除 RBM20 | 13/11/14（/16） | summary `secondary.excluding_rbm20` |
| P1/P3 证伪、P2 确认 | observed 13>11、12>10；[5,5] | summary `predictions` |
| T-cell r2 真实 test 分数秩覆盖 | 0.846（=11/13） | v2.1 summary `rows.defined_tcell_r2.realized_test_elite_coverage_frac` |
| 复核计数 | CTC v2.1 725+475；learned 109+40；exchangeability 514+168 | 各 `round{2,3}_results.json` |
| env pin | Python 3.10.22 / torch 2.7.1+cu128 / transformers 4.49.0 | `deliverables/reports/docs/reproducibility/{conda_env_lucaone_cu128.yml, requirements_freeze.txt}` |
| dry-run | 6/6 面、92 项、0 失败 | `scripts/data_download/results/dry_run_20261201/summary_dry_run.json` |

## 3. 渲染与页预算（含渲染器最小分页修复披露）

**最终 PDF：10 页；References 标题第 9 页；四条图注（含 Figure 4）第 9 页；主文≤9、总≤10 达标；水平无溢出。**

新增内容约 0.5 页当量，超出 V2.2 原版式余量。处理分两部分，**全部数字与披露零损失**：

1. **渲染器两处最小分页修复**（`.pool_staging/paper_v22_staging/render_v22_pdf.py`，本任务专属工具；**字体 7.6pt、行宽 118、行距 1.16、表格 6.8pt 等版式参数一律未动**）：
   - 段落起排阈值由"整段高度"改为"前 2 行高度"（段内逐行跨页续排逻辑本就存在，原阈值造成整段跳页留白最大 0.37 页）；
   - 表格允许跨页续排并**重复表头**（原原子表格造成 0.22–0.28 页跳页留白；主表跨 p3/p4、CTC 表跨 p4/p5，表头各重复一次）。
   - 旧核验脚本未做任何修改，其 `pdf_total_pages_10`、`pdf_main_le9`、`pdf_captions_le9`、`pdf_no_overflow` 原样通过。
2. **新增段落措辞压缩**（约 25% 篇幅）：§3.3e 计数表改为行内加粗散文；摘要不含学习门控句、引言不含 P1/P3 句（披露完整保留在 §3.3e 正文）；Repro 枚举收紧。**所有冻结数字、C0 负对照、非前瞻披露、脚本路径、证伪记录一项未删**。Limitations/Repro 恢复 V2.2 原段落边界（曾为旧渲染器临时拆分，后撤销）。

## 4. 三轮核验（复核≥3 遍，0 失败，确定性复跑逐字节一致）

| 核验 | 轮次与检查数 | 结果 |
|---|---|---|
| **原 V2.2 核验（保留）** | R1 434 + R2 584 + R3 560 = **1578** | **0 失败**（最终交付件上重跑；脚本未改） |
| **MBO 补充核验（保留）** | R1 53 + R2 37 + R3 41 = **131** | **0 失败** |
| **V2.3 补充核验（新）** | R1 97 + R2 254 + R3 118 = **469** | **0 失败** |
| 合计 | **2178** | **0 失败**；9 个结果 JSON 复跑逐字节一致 |

新脚本：`.pool_staging/paper_v22_staging/verify_paper_v23_supplement.py`；结果：`deliverables/reports/docs/PAPER_V2_3_SUPPLEMENT_VERIFICATION_20261201_ROUND{1,2,3}.json`。

- **R1（97 项）**：新段落逐句数字↔冻结 summary（v2.1 决策/trust/锚点偏差/C0 比值/MC 原始秩四值/分数秩区间/3MC 误差/轻度 shortfall；learned 六计数/基率/16/17/C=0.01/P 区间/eTIS P/四翻转/排除 RBM20/P1–P3；Limitations 11/17、8/17、0.846；Repro 六复核计数/脚本路径/env/dry-run/DATA_AVAILABILITY）+ 段落位置与版本守卫。
- **R2（254 项，独立实现）**：Fraction 精确分数 + 整数 ceil 重算 19 行 V/决策/部署前缀/前缀份额/dev 覆盖恒等；原始秩锚点逐行对照冻结 v2/扩展/eTIS 工件；**论文 Table 2 逐格↔v2.1 冻结行**（t_p/t_f/gate/强度）；MC 区间与 3MC 误差、raw 失败集恰为 6 预期面；per_fold 独立重计数（learned/rule/CTC/基率/翻转集合/小 dev 子集 5=5/排除 RBM20）；簇审计 11/17 与 8/17 从 audit.json 独立重推；conda yml/pip freeze 独立解析；dry-run 92 项加和复核。
- **R3（118 项，跨工件+守卫+PDF）**：协议 SHA 链（v2.1 `80e9900a…`、learned `49847a7f…` 文件哈希==summary 字段）；rebuild_summary 与 summary 逐字节一致；三套 round2/3 计数与 0 失败；**受保护段落字节守卫**（图注/References/17 面主表/19 行 CTC 表/规模表与 V2.1 逐字节一致；RCPS 剖面表↔冻结 rcps round3、插入表↔冻结插入 summary）；披露守卫（盲测句全部否定式、marginal/0.9/0.8/0.8992/§11b/§12b/条件诊断/元学习非前瞻、无"学习门控优于证书"句）；17 个路径存在性 + 附录 §11b/§12b 存在 + DATA_AVAILABILITY 六 accession；PDF 10 页/References≤9/图注≤9/无溢出 + 37 个新数字与 8 个旧 headline 在 PDF 文本中。

## 5. 产物路径

| 产物 | 路径 | SHA-256 |
|---|---|---|
| 论文 md（原地修订，版本号 2.2） | `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md` | `1abc87dfcffb6dbb02242a195978ae0d7ed47fced6e664a5ca54047c11248881` |
| 论文 PDF（10 页） | `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.pdf` | `6e68570c98a2e3004fdad13c43f1b02147060860995ee8ce25c18d908587b1a9` |
| 渲染器（两处分页修复） | `.pool_staging/paper_v22_staging/render_v22_pdf.py` | — |
| V2.3 补充核验脚本 | `.pool_staging/paper_v22_staging/verify_paper_v23_supplement.py` | — |
| 补充核验结果 ×3 | `deliverables/reports/docs/PAPER_V2_3_SUPPLEMENT_VERIFICATION_20261201_ROUND{1,2,3}.json` | 见 JSON 内 paper/pdf/source 哈希 |
| 原核验结果（重跑刷新） | `deliverables/reports/docs/PAPER_V2_2_VERIFICATION_20261201_ROUND{1,2,3}.json`、`PAPER_V2_2_MBO_SUPPLEMENT_VERIFICATION_20261201_ROUND{1,2,3}.json` | 内含最终 paper/pdf SHA |
| 本报告 | `deliverables/reports/docs/PAPER_V2_3_FINAL_20261201.md` | — |

**未动**：`deliverables/figures/`（v13.1 全部图件）、`deliverables/ppt/`（两版 v2.1）、`deliverables/paper/CTC_THEOREM_APPENDIX_20261130.md`（SHA `299af134…` 与 §12b 集成报告一致）、V2.1/V2 历史版本、远端仓库与结果目录、release index。

## 6. 诚实限定与遗留问题（交主会话）

1. **渲染器分页行为变化需知悉**：段落可跨页续排、表格跨页重复表头（版式参数不变）。这是为满足"主文≤9、总≤10"硬约束的最小工程修复；若主会话要求恢复 V2.2 原子段落/原子表格行为，则必须删减新增内容或接受超页——两者不可兼得，决策权在主会话。旧核验脚本未改且全过。
2. **页预算导致的表述取舍**（数字零损失）：摘要无学习门控句、引言无 P1/P3 句（§3.3e 正文完整披露）；§3.3e 用行内计数而非表格；Repro 未列 verify_* 伴生脚本名（run_* 主脚本与协议 SHA 在正文，verify 脚本全名见本报告与各执行报告）。
3. **GFP 原始秩 MC 覆盖**：论文用冻结精确值 **0.0795**；任务文本 "0.080" 为其三位小数舍入，两者一致。
4. **C0 已修正 ≠ 证书无条件**：C1（簇级 cap 平凡 11/17）、C2（大小构成偏移）、(E) 交换性本身仍是建模近似；加权 conformal 支撑缺失 8/17 非现成修复；真实 test 覆盖是条件诊断（T-cell r2 0.846 低于名义是边际保证下的正常实现偏差），不得反向引用为逐面保证。
5. **学习门控消融限定**：17 面元样本、线性最小学习器、跨表面元学习非前瞻；机械计数在退化/伪影/null 面奖励错误行为；RBM20 机械标签受 id 伪影污染（三方同错，不构成区分证据）；未测试带 abstain 的三门控学习器。
6. **结构性缺口不变**：真正前瞻盲测/新数据通道仍是唯一能补齐外部效度的动作；本修订全部为回顾性冻结重跑/消融，非盲测披露继承。
7. **主会话统筹项（本任务边界外）**：release index 刷新（论文 md/pdf 哈希再次变更，旧索引进一步过期）；PPT 若需反映 §3.3e/v2.1 语义需另行同步；远端仓库 git 收录（本地非 git 仓库）；venue 模板排版与作者/许可人工项；`HANDOVER_20261201.md` 的论文状态行可在主会话刷新时注明本次原地修订。
