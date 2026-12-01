# 论文 MBO 段落定稿 + CTC 附录 RCPS 并入 · 交付报告 · 2026-12-01

> 任务：(1) 论文 V2.2 原地小修订（不改版本号）——Limitations 的 "Generative pool-external MBO remains uncomparated."（含拼写错误）替换为 MBO 不可比实证段落，Related Work 对应句同步，Reproducibility 补 mbo_incomparability 脚本路径，重渲染 PDF 并三轮核验；(2) CTC 定理附录 §11 后新增 §11b，并入 RCPS 变体英文理论段落并适配上下文，更新目录/导读，重跑附录核验脚本。
> **结果：全部完成。原论文 1578 项三轮核验重跑 0 失败；新增 MBO 补充三轮核验 131 项 0 失败；附录 §11b 数字核验 111 项 0 失败（×3 遍确定性一致）；原附录证明核验脚本重跑全过且结果逐字节一致（sha `ef92d3c4…`）。**
> 纪律遵守：全部数字溯源冻结 JSON；非盲测口径如实披露；不碰图/PPT/远端/其他任务文件；版本号保持 2.2。

---

## 1. 论文修订（`deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md` / `.pdf`，原地更新）

共 5 处编辑，全部为小修订，版本号、摘要、主表、图注、参考文献均不变（原核验含"图注/参考文献/主表与 V2.1 逐字一致"守卫，重跑通过）。

### 1.1 Limitations：MBO 实证段落（替换拼写错误句）

原句 `Generative pool-external MBO remains uncomparated.` 替换为实证段落，保留 §8 段落的全部冻结数字与主张：

- **0% 测量覆盖**：Ogden 33 / COM 40 个 unique 生成候选，精确 join 全量测量库（10,347 Ogden 变体；349,633 T-cell 50-mer）返回 **0/33、0/40** 个测量终点；
- **8/8 轨迹首步离支撑**（每表面 8 条轨迹，全部第 1 步即产出无测量候选）；
- 次级邻居 18,253 / 5,888 中仅 20 / 8 有测量（**0.11% / 0.14%**）；
- **COM 保守性 ≠ 支撑约束**（"COM conservatism suppresses overestimation but is not a support constraint"）；
- measured regret 对池外候选无定义（no observed Y）、跨口径比较 apples-to-oranges、proxy-only 比较奖励外推（**13.68 vs 测量极值 6.98**）；
- **可比替代需新湿实验**（新湿实验测量 / 覆盖生成区域的全库测量 / 限制生成在测量池内——退化为固定池选择）；
- 披露：**retrospective and non-blind，evaluation-caliber boundary，not a benefit claim**。

**紧凑版说明（诚实限定）**：§8 原文 220 词全文粘贴需 +13 行，加 Related Work/Reproducibility 共 +18 行，会突破"主文 ≤9 页、总 10 页"的硬核验（`pdf_main_le9`/`pdf_total_pages_10`）。用渲染器同款换行函数逐词测算后采用 **166 词紧凑版（+10 行）**，保留全部冻结数字与任务要求五项内容，仅压缩措辞（如 "Starting from the eight highest-scoring in-pool sequences under each frozen proxy" → "(eight top in-pool seeds, five steps)"）。完整 220 词版仍在 `MBO_INCOMPARABILITY_20261201.md` §8，未改动。

### 1.2 Related Work 同步（offline MBO 段）

原断言句 "generative MBO methods produce pool-external sequences and are not comparable on a fixed-pool measured-regret surface." 替换为：

> generative MBO methods (GABO, T3PO, mRNAutilus) emit pool-external sequences that fixed-pool measured regret cannot score (0/33 Ogden; 0/40 COM T-cell; Section 5).

段首 Design-Bench/COM 句与段尾 "conservatism buys no selection value there (Section 3.6)" 结论保留不变（+0 行）。

### 1.3 Reproducibility 补脚本路径

核验计数句链末尾追加：

> and the MBO incomparability audit passed 99 + 104 checks (checks/v11_methods/run_mbo_incomparability.py, protocol SHA-256 29b3f5ef…; frozen-proxy anchors bit-identical).

99/104 对照冻结 `round2_results.json`/`round3_results.json`；协议 SHA 前缀对照本地冻结协议实算哈希；"anchors bit-identical" 对照 summary 锚点偏差 0.0。round-2/3 复核脚本路径（`verify_mbo_incomparability_round2/3.py`）见 MBO 报告 §10（论文受页数预算限制只列 run 脚本）。

### 1.4 附录指针同步（2 处，必要的口径一致性修订）

本任务给 CTC 附录加 §11b 后，论文原句"附录文件本身不变"失实，同步改为：

- §2.4 末尾：`(Section 3.3d; RCPS variant report, 2026-12-01 — now appendix Section 11b).`
- §3.3d 末尾：`The accompanying theory paragraph for Appendix Section 11 is released with the RCPS variant report and is now appendix Section 11b.`

两处均 +0 行；原核验脚本中 1 条披露守卫随之更新（`rcps_appendix_unchanged` → `rcps_appendix_incorporated`，检查同一位置的新正确陈述），**检查总数 1578 不变**，其余 1577 条原样。

### 1.5 PDF 重渲染与排版核验

`python3 .pool_staging/paper_v22_staging/render_v22_pdf.py` 重渲染：**仍 10 页**，References 标题第 9 页、Figure 4 图注第 9 页、无横向溢出；新数字（0/33、0/40、10,347、349,633、18,253、5,888、0.11%、0.14%、13.68、6.98、apples-to-oranges、29b3f5ef、run_mbo_incomparability.py、GABO/T3PO/mRNAutilus、Section 11b）全部进入 PDF；"uncomparated" 已从 md 与 PDF 消失。

## 2. CTC 附录 §11b 并入（`deliverables/paper/CTC_THEOREM_APPENDIX_20261130.md`）

### 2.1 新增 §11b（§11 与 §12 之间）

标题：**"11b. RCPS-style risk control versus CTC coverage certificates (frozen variant ablation, added 2026-12-01)"**，四部分：

1. **Status and frozen artifacts**：回顾性、非盲测、只读重跑 18 冻结证书面（7 v1 + 5 v2 + 6 ESM 行），无新模型计算/新 test 评价，18/18 CTC v2 锚点逐位（最大偏差 0.0）；协议 SHA `ca89a2d3…30fd8f83`、summary SHA `528045b9…49e3bfeb`（远端确定性重跑逐字节一致）；356 + 69 独立复核 0 失败；原 §§1–13 证明与核验记录不变。
2. **Theory paragraph**：粘贴 RCPS 报告 §9 英文段落并适配上下文——
   - δ 记号钉死为 **δ_arm=δ/2=0.025**（原文 "k≥⌈ln(δ/e)/ln(1−α)⌉" 改为 ln(δ_arm/e)，消除 δ_total/δ_arm 歧义），Bonferroni 处交叉引用 **Theorem 7.1**，交换性近似处交叉引用 **§8.4**；
   - "forfeiting three significant mRNA benefits and the Ogden headline" 补冻结数字（T-cell r1 **22.76%**、r2 **6.82%**、HepG2 **20.53%**；Ogden **47.43%**，取自 v3.1 冻结 summary）；
   - 其余逐字保留：**Bentkus 可行 k≥45**（vs CTC m≥19、Hoeffding k≥185）、语义差异（risk-first vs coverage-first；k=85 时 2.35% 严于 CTC 5% 分位、k=1117 时 7.9% 宽于）、Ogden 第 82/83 位序统计量交叉（j≤2 vs j=3 选不同臂且 risk-first 选 test 更差臂）、trust **9/18 vs 15/18**、一致 **12/18**、强信号可行面 **6/7**、MC 最大 violation **0.0075 ≤ 0.025**、互补而非替代（k≥45 最好 ≥92）、无放回依赖作建模近似披露。
3. **Ogden crossing profile**：j=0..5 六行剖面表（742/774、535/506、491/482、464/467、372/458、304/399），逐行对照冻结 round-3 机制 JSON；j=2/j=3 行同时对照 summary 的 RCPS t 与 CTC 锚点 t；test 真值 favor primary（效应 **−4.7237 vs −3.4413**）；**非单调剖面**（j=0 处 primary 又占优）与 P2 证伪披露；u(2)=0.0964≤0.1<u(3) 用精确整数二项式系数独立重推确认。
4. **Quantifier and scope discipline**（六条，与 §§5–8 同标准）：边际/top-t 前缀非 BoN-16 regret；α=0.1 风险 ≠ 每臂 0.05 覆盖（有效严格度 2.35%↔7.88% 随 k 交叉；matched-α 7/18、Hoeffding 2/18 为次级诊断）；MC B=2,000×18 配置、0.0075≤δ_arm=0.025、保守性作建模近似而非精确定理；小 k 拒绝（k∈{24,26,27,41}）是样本复杂度陈述非信号否定；两证书均不做退化审计（GCK 全池退化 primary 两者都信任，RGS 层职责不变；RBM20 两行 id 伪影比较无收益主张）；选臂有效性来自双证书 Bonferroni union bound（Theorem 7.1 纪律）而非 RCPS 本身。

### 2.2 目录/导读与一致性更新

- 头部新增 **Update 2026-12-01** 行；Companion to 补论文 V2.2 §2.4–2.5、§3.3d；
- 中文导读新增 **"2026-12-01 更新（本附录唯一内容变更）"** 段（含 α/2 重跑已作为 CTC v2 冻结运行完成的说明）；
- 新增 **Section index（目录）**（原附录无目录），§11b 加粗标注；
- §11 RCPS 段末尾 "not claimed here" 指针改为 "executed as a frozen 18-surface retrospective ablation — see Section 11b"；
- §13 遗留项 1 加更新注（α/2 重跑与 RCPS 变体均已执行，附录原 proof-only 范围不变）；
- Artifact index 补 5 行（RCPS summary/协议/round2-3 结果、§11b 核验脚本与结果）+ Reproduce 行补 §11b 核验命令。

原 §§1–13 全部标题、Theorem 7.1、Prop 7.2 反例（0.899207<0.9）等证明内容逐字未动（脚本检查确认）。

## 3. 核验汇总（全部 0 失败）

| 核验 | 轮次/检查数 | 结果 | 输出 |
|---|---|---|---|
| 论文原核验（修订后重跑） | R1 434 + R2 584 + R3 560 = **1578** | **0 失败** | `deliverables/reports/docs/PAPER_V2_2_VERIFICATION_20261201_ROUND{1,2,3}.json`（paper sha `7261ac6a…`） |
| **MBO 补充核验（新增）** | R1 53 + R2 37 + R3 41 = **131** | **0 失败** | `deliverables/reports/docs/PAPER_V2_2_MBO_SUPPLEMENT_VERIFICATION_20261201_ROUND{1,2,3}.json` |
| 附录 §11b 数字核验（新增） | **111** 项 ×3 遍重跑 | **0 失败**，输出 sha 逐字节一致（`aadf6277…`） | `deliverables/reports/docs/CTC_APPENDIX_11B_VERIFICATION_20261201.json` |
| 附录原证明核验重跑 | `verify_ctc_theorem.py`（C1–C6，内部三遍独立证明检查） | exit 0 全过；`verification_results.json` 重生成**逐字节一致**（sha `ef92d3c4…` 与冻结记录相同） | `.pool_staging/ctc_theorem_appendix/verification_results.json` |

**MBO 补充核验三轮独立性**：R1 新段落逐数字 vs 冻结 summary/协议（含 6.98 从哈希锚定本地原始副本重算）；R2 **第四套独立实现**——csv 模块手工聚合（无 pandas groupby）+ 集合成员 join（runner dict / R2 pandas merge / MBO-R3 searchsorted 之外）+ 无模型从冻结导出重算全部计数/外推/首步/终点，11,896 有限行→10,347 unique（canonical 5,305）、349,633 全 unique、canonical 最大测量终点 **6.978855**（→论文 6.98）、双锚点 39.512360407150595 / 3.607582552294141 偏差 0.0、P1/P2/P3 确认；R3 哈希链（协议 `29b3f5ef…` 三处一致、manifest 前后一致、summary `314382cd…`）+ 披露守卫 + 段落位置 + 附录 §11b 存在性与论文指针一致 + PDF 排版/新数字/旧句消失。

**§11b 核验要点**：rcps summary 全 sha 对照 `528045b94b30389cdf557ab8024dca62dc50354be1fdea6d404459dd49e3bfeb`；协议 sha 链 `ca89a2d3…`；round-3 rebuild sha 一致；k≥45/19/185/92 用精确算术独立重推；u(2)/u(3) 用 math.comb 精确二项式系数+二分独立重推（绕开 scipy）；剖面表逐行 vs 冻结机制 JSON；放弃收益数字 vs v3.1 冻结 summary；MC 全 18 面 ≤0.025 且最大在 cao_pc3；全部披露守卫。RCPS 数字本身的三轮独立复核继承上游冻结核验（356+69 项 0 失败，远端重跑逐字节一致）。

## 4. 关键数字（本报告引用口径）

- **MBO 不可比**：0% 测量覆盖（0/33 Ogden、0/40 COM）；8/8 轨迹首步离支撑（每表面）；邻居 20/18,253（0.11%）、8/5,888（0.14%）；外推 13.676845 vs 池内 5.188387（33/33 高于池内最大）、测量极值 6.978855；锚点 Δ=0.0；P1/P2/P3 全确认。
- **RCPS 变体**：trust 9/18 vs CTC 15/18；一致 12/18；机械选对 12/18（CTC 14/18）；可行面 11 内选对 9/11；Bentkus k≥45 / CTC m≥19 / Hoeffding k≥185 / matched-α k≥92；Ogden k=85、j_max=2（2.35%）、q=82、交叉剖面 491/482 vs 464/467；MC 最大 violation 0.0075≤0.025；Hoeffding 2/18、matched-α 7/18。
- 论文 headline 不变：17 表面 13/17 显著、11/17 选对、10/17 显著且选对、7 实质；CTC v2 11/13、0.9 证书、6/6 ESM。

## 5. 产物路径

**修订工件（原地更新）**：
- `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`（sha `7261ac6a2d877d1a2b592c7fb3e457976833178f2cf1a164e3287ca2eba9f208`）
- `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.pdf`（sha `9e795c66966dad6df6d70b54b80390659aa8c3ced4640e61a1648b3a81e0583e`，146,652 bytes，10 页）
- `deliverables/paper/CTC_THEOREM_APPENDIX_20261130.md`（sha `614b17b860c6a6ed0408f2eb7c3038ed7d7ef747c563231414d543a451f0c601`）

**新增核验资产**：
- 脚本：`.pool_staging/paper_v22_staging/verify_paper_v22_mbo_supplement.py`、`.pool_staging/ctc_theorem_appendix/verify_ctc_appendix_11b.py`
- 结果：`deliverables/reports/docs/PAPER_V2_2_MBO_SUPPLEMENT_VERIFICATION_20261201_ROUND{1,2,3}.json`、`deliverables/reports/docs/CTC_APPENDIX_11B_VERIFICATION_20261201.json`
- 更新：`deliverables/reports/docs/PAPER_V2_2_VERIFICATION_20261201_ROUND{1,2,3}.json`（修订后重跑）、`.pool_staging/ctc_theorem_appendix/verification_results.json`（逐字节不变）
- 脚本小改：`.pool_staging/paper_v22_staging/verify_paper_v22.py`（仅 1 条披露守卫模式 + 1 条 detail 文案，随附录指针同步；检查数不变）

**冻结源（只读，未改动）**：`.pool_staging/mbo_incomparability_staging/`（summary sha `314382cd…`、协议 sha `29b3f5ef…62a4`）、`.pool_staging/rcps_staging/`（summary sha `528045b9…bfeb`、协议 sha `ca89a2d3…8f83`）、`.pool_staging/rgs_v31_staging/results/summary.json`。

**本报告**：`deliverables/reports/docs/PAPER_MBO_APPENDIX_FINAL_20261201.md`。

## 6. 诚实限定与遗留问题

1. **Limitations 段落为 §8 的 166 词紧凑版**（原文 220 词），原因是 9 页主文硬约束；全部冻结数字与任务要求五项内容保留，措辞压缩逐处可对照（§1.1）。若 venue 模板页数宽裕，可回贴 §8 全文。
2. **GABO/T3PO/mRNAutilus 在 Related Work 中无引用编号**：原核验要求参考文献与 V2.1 逐字一致（不得新增文献），且 MBO 报告 §8 原文亦未给引用。venue 排版时需补这三篇的正式引用。
3. **6.98（测量极值）不是冻结 summary 字段**：来自哈希锚定本地原始副本的独立重算（6.978855，与 MBO 报告 §5 一致），补充核验 R1/R2 两套实现均重算确认。
4. **论文 Reproducibility 只列 run 脚本路径**（页数预算）；round-2/3 复核脚本路径在 MBO 报告 §10 与本报告 §5。
5. **远端/git 未碰**：MBO 与 RCPS 的远端脚本此前仅 git add 未 commit/push（见各报告），主会话 push 待办不变；本任务全部为本地工件。
6. **附录为 md 交付**（投稿 supplementary），无 PDF 渲染需求；原证明核验输出中的 C3 展示旗标 "anti-selector oracle coverage 0: False" 为历史既有行为（q=k 边界 cell oracle=1），重跑结果与冻结记录逐字节一致，非新失败。
7. 图 v13.1、两版 PPT、其他任务文件零改动；论文版本号保持 2.2，`DRAFT_NOT_SUBMITTED` 状态不变。
