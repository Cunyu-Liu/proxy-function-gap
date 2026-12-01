# 生成式 pool-external MBO 不可比实证（评价口径方法学边界）· 2026-12-01

> 任务：把论文中『生成式 MBO 对照不可比』从**断言**升级为**实证**（交接 §5 可选加强项落地）。在两个有冻结代理与测量标签的表面上运行简单生成式 MBO 基线（代理引导贪心单突变爬山），把全部生成候选与源库**全量测量表**精确 join，报告测量标签可得性。
> **定位结论（先说）：固定池 measured-regret 评价对池外生成候选无定义（无 Y）。Ogden 33 个 unique 生成候选 0 个有测量标签（0/33），COM 保守目标 T-cell 面 40 个生成候选 0 个有测量标签（0/40）；全部 16 条轨迹第 1 步即离开测量支撑。预注册 P1/P2/P3 全部确认。** 这是评价口径的方法学边界实证，**不是负结果 headline，不是收益主张**。
> **诚实定位：非盲测、回顾性。** 两表面与两冻结代理均已在先前冻结协议下评价过；本审计是新预注册程序（先冻结后打分、一次评价），但数据公开已久，不得称盲测/前瞻。

---

## 1. Headline

- **Ogden canonical（primary）**：8 个池内种子 × 5 步贪心爬山 = 40 步，**33 个 unique 生成候选，0 个在源库全量测量表中有测量标签（覆盖 0.0%）**；8/8 轨迹第 1 步即产出无测量候选；8/8 终点候选均无测量。次级审计（全部被 proxy 评估过的邻居）：18,253 个 unique 邻居中仅 20 个有测量（**0.11%**）。
- **COM 保守目标 defined_tcell_r1（secondary）**：40 步，**40 个 unique 生成候选，0 个有测量标签（覆盖 0.0%）**；8/8 轨迹第 1 步离开测量支撑。次级：5,888 个邻居中 8 个有测量（**0.14%**）。**保守目标（COM）并没有把生成候选约束在测量支撑内**——保守性抑制过估计，不等于支撑约束。
- **严格外推（P3）**：Ogden 生成候选最高 proxy 分 **13.676845** vs 池内最高 **5.188387**（33/33 全部高于池内最大值）；且 13.68 远超 canonical 池最大**测量**终点 6.978855（log2 tropism）——proxy 在支撑外大幅外推。COM 生成最高 9.164266 vs 池内最高 8.021834（36/40 高于池内最大值；测量 RL 封顶 10.0，不作超终点范围主张）。
- **双锚点逐位复现（Δ=0.0）**：冻结 p1b CNN 在 canonical test 的 BoN-16 锚点 **39.512360407150595%**（bon_minus_random −3.684572577619548）；冻结 COM 臂 tcell r1 平均遗憾 **3.607582552294141**。证明爬山所用代理与论文冻结代理逐位同一。
- **预注册预测**：P1（Ogden 覆盖 ≤5%）✓（0.0%）；P2（COM 覆盖 ≤5%）✓（0.0%）；P3（Ogden 严格外推）✓。
- **结论**：measured regret 需要每个候选有观测终点 Y；池外候选无 Y → 固定池 measured-regret 对其**无定义**，任何跨口径比较都是 apples-to-oranges。可比替代需新资源（见 §7）。

## 2. 四问审计（写入冻结协议）

| 问 | 内容 |
|---|---|
| 失效点 | 固定池 measured-regret（BoN-cap）评价只对**有测量终点 Y** 的候选有定义。生成式 MBO 输出池外序列；测量库只覆盖序列空间的设计子集（Ogden 10,347 unique 测量变体；Castillo tcell r1 349,633 条测量 50-mer，相对 4^50 可忽略）。论文此前仅以断言披露不可比，无标签可得性实证。 |
| 问题独立性 | 评价口径方法学边界，独立于 RGS/CTC 命名：任何固定池代理选择研究在对照生成式 MBO 时都面临同一 regret 无定义问题，与部署哪个门控/选择器无关。 |
| 机制 | 代理是覆盖全序列空间的光滑学习函数，测量只存在于设计库子集；代理引导贪心 ascent 走向 proxy 最优区域，该区域在测量支撑之外 → 生成候选无 Y，measured regret 无定义；只剩 proxy 分数比较（奖励外推），不是部署证据。 |
| 可预测性 | P1：Ogden 生成候选测量覆盖 ≤5%；P2：COM tcell r1 覆盖 ≤5%；P3：Ogden 生成最高 proxy 分严格高于全池内最高 proxy 分。三者均预注册方向性预测；任何证伪必须披露并削弱不可比主张（双向规则）。 |

## 3. 数据与工件（只读，冻结前结构审计）

| 工件 | 路径（远端 /teams/HoulabData_1788502323/liucunyu/proxy_function_gap/） | SHA-256 |
|---|---|---|
| Ogden 全库测量表 | `paper1_independent_ogden_v1/raw/GSE139657_LiverTropism.csv.gz`（11,897 行；11,896 有限 → 10,347 unique：canonical 5,305 + 插入 5,042） | `290d16ad…78ebc8` |
| Ogden 池内种子源 | `paper1_independent_ogden_v1/derived/ogden_aav2_liver_tropism_pool.tsv.gz`（5,305 条 28-mer；train 3713/dev 796/test 796） | `8af64e14…ace35` |
| Ogden 冻结代理 | `paper1_independent_ogden_v1/training/seed_{11,23,37}/best.pt`（p1b SequenceCNN 集成，只读） | `7db6af3b…`/`4555eb6e…`/`b262ad57…` |
| COM 全库测量表 | `data/raw/castillo_hair_gse232927/GSE232927_processed_defined_end_tcell_r1.csv.gz`（349,633 行，全 50-nt、全 unique、rl 全有限） | `87e42c4c…edbc09` |
| COM 池内种子源 | `data/derived/castillo_fixed_pools_v3_strict_h1_retry1/defined_tcell_r1/evaluator/labels.tsv.gz`（1,024 条，全库严格子集） | `5f1534d4…cd679` |
| COM 冻结代理 | `paper2_baselines_v1/com_training/seed_{11,23,37}/best.pt`（保守 FreshSampleCNN 集成，只读） | `18fdf025…`/`af67e88a…`/`eef94690…` |
| 冻结锚点源 | p1b `results/summary.json`（`4241665a…`）；COM `paper1_com_fixed_pool_comparison_v1/results/summary.json`（`3357a90f…`） | 运行前后复验 |

- **终点语义**：Ogden = log2 小鼠肝选择富集（tropism），**不是 production/临床**；COM tcell r1 = 测量核糖体负载 RL（log 尺度，封顶 10.0），**不是蛋白产量/临床**。
- 冻结前仅做只读结构/哈希/规模审计与冻结锚点值读取；**未做任何代理打分/爬山/覆盖计算**。

## 4. 协议冻结

- 协议：`checks/v11_methods/mbo_incomparability_frozen_protocol.json`，**SHA-256 `29b3f5ef27d27faa08d6f40e624fc4ff3d4ea4140d6c9b232ce2e53b438e62a4`**；远端 `protocol/protocol_sha256.txt` 先记录后计算，仓库与结果目录副本哈希一致。
- 种子规则（冻结）：各种子源全池用冻结集成打分，取 key (−score, sequence) 前 8（raw 分数、字典序破并列）。Ogden 8 个种子全部来自 train split（CNN 训练分布内高分区，模拟生成式 MBO 从离线数据最优点出发，如实披露）；COM 种子来自 1,024 评价池。
- 爬山（冻结）：每步枚举全部单替换邻居（Ogden 28×19=532；COM 50×3=150），冻结集成打分，key (−score, sequence) 选最优，**严格上升才移动**，否则 local_optimum 停；≤5 步；无禁忌表（严格上升禁环）；**不限制 stepping onto 已测量序列**（允许并审计，不人为压低覆盖）。
- 审计 join（冻结）：**精确字符串相等**（Ogden 大写 aa_seq；COM utr），无模糊/Hamming 匹配——测量标签只对精确测量构造存在。
- 批形状（冻结，逐位确定性）：种子源池打分 chunk 2048；邻居打分恒为整批 532/150；种子当前分取池打分通路（不做 batch-1 重打分）；A3 锚点整批 796（复现冻结 cnn_anchor 通路）；A4 锚点 1024 单 chunk（同冻结 com_predict）。
- 成功/失败双向规则：S1 = 全锚点通过 + 轨迹进程内重推逐位一致 + 两表面覆盖数如实报告；覆盖≈0 确认披露，覆盖显著（P1/P2 证伪）则削弱不可比主张并如实报告，**禁止见结果后调基线压覆盖**。
- one-shot 守卫：`results/summary.json` 存在即拒绝重评（test_evaluations=1）；输入清单运行前后复验一致。

## 5. 结果主表

| 表面 | 步数 | 停止原因 | primary 生成候选 | 有测量 | 覆盖 | 次级邻居 | 邻居有测量 | 邻居覆盖 | 终点有测量 | 第1步即无测量 |
|---|---|---|---|---|---|---|---|---|---|---|
| Ogden canonical | 40 | 8×max_steps | **33** | **0** | **0.0%** | 18,253 | 20 | 0.11% | 0/8 | 8/8 |
| COM tcell r1 | 40 | 8×max_steps | **40** | **0** | **0.0%** | 5,888 | 8 | 0.14% | 0/8 | 8/8 |

**外推诊断**：

| 表面 | 生成最高 proxy 分 | 池内最高 proxy 分 | 高于池内最大的候选数 | 严格外推 |
|---|---|---|---|---|
| Ogden | 13.676845 | 5.188387 | 33/33 | 是 |
| COM tcell r1 | 9.164266 | 8.021834 | 36/40 | 是 |

- Ogden 生成最高 proxy 分 13.68 ≫ canonical 池最大测量终点 6.978855：proxy 在支撑外预测值接近测量极值的 2 倍，描述性过外推证据（与 COM 动机一致；但 COM 保守目标同样产出 0 测量覆盖候选——**保守性 ≠ 支撑约束**）。
- 次级邻居中 20/8 个有测量者全部是种子的 Hamming-1 邻居（设计库簇结构），爬山第一步即跨出；生成候选（轨迹路径）与测量支撑零交集。

**轨迹示例（Ogden 种子 1，proxy 分单调上升，全程无测量）**：

```
seed  DEDEIATTNPVATEQYGEVSTNLQRGNR  5.188387 (train, 有测量)
s1    DEDEIATTNPVATEQYGECSTNLQRGNR  8.328262 (无测量)
s2    DEDEIATTNPVATEQYGECSTNVQRGNR 10.082780 (无测量)
s3    DEDEIATTNPVATEQYGECSTNVQMGNR 11.553508 (无测量)
s4    DEDEIATTNPVATEQYGECSTNVQMNNR 12.646871 (无测量)
s5    DESEIATTNPVATEQYGECSTNVQMNNR 13.449005 (无测量)
```

**预测确认**：P1 ✓（0.0 ≤ 0.05）；P2 ✓（0.0 ≤ 0.05）；P3 ✓（13.676845 > 5.188387）。

## 6. 锚点（证明所用代理与论文冻结代理逐位同一）

| 锚点 | 重推值 | 冻结值 | 偏差 |
|---|---|---|---|
| A3 p1b canonical test BoN-16 rel% | 39.512360407150595 | 39.512360407150595 | **0.0** |
| A3 bon_minus_random | −3.684572577619548 | −3.684572577619548 | **0.0** |
| A4 COM tcell r1 com_mean_regret | 3.607582552294141 | 3.607582552294141 | **0.0** |

A1/A2 输入与 checkpoint 哈希、A5 结构断言、A6 one-shot/清单前后复验全过；R1 进程内轨迹重推两表面逐位一致。

## 7. 结论与可比替代方案

**结论**：固定池 measured-regret 评价对池外生成候选**无定义**——它们在源库全量测量表中没有观测终点 Y（0/33、0/40，精确 join）。因此固定池选择方法（RGS/CTC/COM/one-hot ridge）与生成式 pool-external MBO（GABO/T3PO/mRNAutilus 类）之间的任何跨口径数值比较都是 apples-to-oranges；proxy 分数比较奖励外推（13.68 vs 测量极值 6.98），不是部署证据。论文披露由断言升级为实证。

**可比替代（均需新资源，非本任务范围）**：
1. **新湿实验**：对生成候选在相同终点下做前瞻测量（协议先冻结、一次评价），才是真正可比的生成式 MBO 评价；
2. **全库测量数据**：覆盖生成区域的完备测量库（如全面单突变扫描），使池外候选仍有 Y；
3. **限制生成在测量池内**：生成式方法退化为固定池选择，可在本协议下比较，但不再是 pool-external 生成。

## 8. 可粘贴进论文的英文段落

**Limitations（替换/扩展现有 "Generative pool-external MBO remains uncomparated." 句）**：

> Generative pool-external MBO is not comparable on our fixed-pool measured-regret surfaces, and we verified this empirically rather than asserting it. Starting from the eight highest-scoring in-pool sequences under each frozen proxy, we ran a proxy-guided greedy single-mutation hill-climbing baseline (five steps) on the Ogden AAV2 canonical surface and the COM conservative T-cell surface. All 33 unique Ogden candidates and all 40 unique COM candidates fall outside the measured support: exact-string joins against the full source measurement tables (10,347 measured Ogden variants; 349,633 measured T-cell 50-mers) return zero measured endpoints (0/33 and 0/40), and every trajectory leaves the measured support at its first step; even the 18,253 / 5,888 proxy-evaluated neighbors contain only 20 / 8 measured sequences (0.11% / 0.14%). Because measured regret requires an observed endpoint for every candidate, it is undefined for these pool-external outputs, and any cross-caliber comparison is apples-to-oranges. A comparable evaluation would require new wet-lab measurement of the generated candidates, a fully measured library covering the generated region, or restricting generation to the measured pool (which reduces to fixed-pool selection). The generated candidates also extrapolate far beyond the measured range (Ogden maximum proxy score 13.68 versus maximum measured endpoint 6.98), so proxy-score-only comparisons reward extrapolation rather than deployment value. This audit is retrospective and non-blind; it is an evaluation-caliber boundary demonstration, not a benefit claim.

**Related Work（接现有 offline MBO 段）**：

> Offline MBO benchmarks such as Design-Bench score fixed candidate pools with (learned) oracle labels, whereas generative MBO methods (e.g., GABO, T3PO, mRNAutilus) emit pool-external sequences. These calibers are not interchangeable: on our surfaces a simple proxy-guided hill-climbing baseline produces candidates with zero measured-label coverage in the full source libraries (0/33 Ogden; 0/40 COM T-cell), so fixed-pool measured regret cannot score them. We therefore restrict quantitative comparisons to methods evaluated under the identical fixed-pool protocol (COM-style conservative objectives and one-hot ridge) and disclose generative MBO as out-of-caliber rather than reporting an undefined or proxy-only comparison.

## 9. 三轮复核（关键步骤 ≥3 遍）

| 轮 | 实现 | 检查数 | 结果 |
|---|---|---|---|
| R1 | runner 内建：A1–A6 锚点（双冻结锚点 Δ=0.0）、结构断言、进程内轨迹重推逐位一致、输入清单前后复验、one-shot 守卫 | 锚点全过 | PASS |
| R2 | 远端独立（不 import runner）：csv 模块手工聚合（无 pandas groupby）、纯 Python sorted-key 爬山与锚点选择（无 numpy lexsort）、pandas merge(indicator) join（runner 用 dict）、新鲜 GPU 重打分池/邻居/锚点逐位比对、全部计数/预测/外推/终点/首步无测量重算 | **99** | **0 失败** |
| R3 | 本地 macOS 第三实现：sorted-key numpy searchsorted 精确 join（第三 join 方法）、**无模型**纯从冻结导出分数表重推轨迹、全部计数/预测/外推重算、哈希链、披露语义守卫、报告数字逐项对照 | **104** | **0 失败** |

- R2 首轮 1 项失败为复核脚本自身披露措辞匹配 bug（检查串与协议文本不一致），数据无问题；修复后重跑 99/0。
- 产物：远端 `verification/round2_results.json`；本地 `.pool_staging/mbo_incomparability_staging/verification/round3_results.json`。

## 10. 产物路径

**远端结果** `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_mbo_incomparability_v1/`：
- `protocol/`（冻结协议副本 + protocol_sha256.txt，SHA `29b3f5ef…62a4`）
- `derived/`：`ogden_pool_scores.tsv.gz`、`com_pool_scores.tsv.gz`、`trajectories.json`、`{ogden,com}_candidates.tsv.gz`（primary）、`{ogden,com}_neighbors.tsv.gz`（secondary）
- `results/`：`summary.json`、`input_manifest{,_after}.json`
- `verification/round2_results.json`
- `logs/`：`run.log`、`round2.log`

**远端仓库** `/home/proxy-function-gap`（分支 paper23-gates-v1，**仅 add 未 commit/push**）：
- `checks/v11_methods/mbo_incomparability_frozen_protocol.json`
- `checks/v11_methods/run_mbo_incomparability.py`
- `checks/v11_methods/verify_mbo_incomparability_round2.py`
- `checks/v11_methods/verify_mbo_incomparability_round3.py`

**本地**：
- 报告：`deliverables/reports/docs/MBO_INCOMPARABILITY_20261201.md`
- staging：`.pool_staging/mbo_incomparability_staging/`（protocol/、scripts/、data/ 原始只读副本、derived/、results/、verification/、verify_mbo_incomparability_round3.py）

## 11. 诚实限定（引用本审计必须携带）

1. **非盲测、回顾性**：两表面数据公开已久且已被先前协议评价；本审计是新预注册程序但不得称盲测/前瞻。
2. **简单基线，非 GABO/T3PO/mRNAutilus 本身**：贪心单突变爬山是生成式 MBO 的最小代表；更复杂的生成方法（梯度引导、VAE/扩散、语言模型采样）可能产出不同候选，但**任何池外输出都面临同一 Y 可得性问题**——不可比性是评价口径的性质，不是特定生成方法的性质。本审计不主张所有生成方法都产出 0 覆盖（那需要逐方法审计），只主张固定池 measured-regret 对池外候选无定义且实证上简单基线即 0 覆盖。
3. **0 覆盖是库设计性质**：测量库只测设计子集；若未来出现覆盖生成区域的全库测量数据，不可比性随之消失（§7 替代 2）。
4. **COM 保守性 ≠ 支撑约束**：COM 候选同样 0 覆盖；不得把本审计写成"COM 失败"headline——COM 在固定池协议下的对照结论（不优于 plain proxy）不变。
5. **单 COM 上下文**：仅 defined_tcell_r1；其余三上下文未审计（机制相同，预期一致，但未实证不主张）。
6. **外推数字是 proxy 分数，不是测量收益**：13.68/9.16 是代理预测值，无测量对应，不得写成收益或功能提升。
7. **终点语义**：Ogden tropism 不是 production/临床；RL 不是蛋白产量/临床。
8. **种子 train-heavy 已披露**：Ogden 8 种子全在 CNN train split（离线数据最优点出发，生成式 MBO 标准设定）；不影响标签可得性结论（join 对全库，与 split 无关）。

## 12. 遗留问题

- 论文 V2.1 Limitations 现有句 "Generative pool-external MBO remains uncomparated."（含拼写 uncomparated）可由 §8 英文段落替换/扩展；Related Work offline MBO 段可接 §8 第二段。**是否回改论文由主会话决定**（本任务不碰原工件）。
- 若审稿要求逐方法审计（GABO/T3PO 等实际生成器），需其代码/权重与新生成候选集，join 审计管线可直接复用（本协议的 join/计数/复核框架）。
- 真正可比的生成式 MBO 评价需前瞻湿实验（§7 替代 1），是结构性缺口，本审计不能替代。
- 远端仓库本任务仅 add 四个新文件，未 commit/push；主会话统筹 push 待办不变。