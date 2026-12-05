# 前瞻双信息臂实验（Go 开关，P0-1）· PROSPECTIVE_DOUBLE_ARM_20261205

> **任务**：ICML readiness P0-1 / R11 C——在**此前未评价、两臂均有判别力**的新库存上，预注册先导/评估分离，检验 utility-only+退化保护门控是否显著优于两个固定强臂（净增量开关）。
> **面**：Parkin/PRKN Edinburgh 活性（GSE335967 / MaveDB `urn:mavedb:00001281-a-2`，pSer65-Ub MAVE，CC0）。备选 ADRB2 未启用（Parkin 可得且 dev 审计通过）。
> **协议 SHA-256（先于任何功能标签访问冻结）**：`de13bbe2ae82fb1ace63436669d4d536fd4249f61201f05eab06b9edc44b4d75`
> **性质**：analysis-prospective（数据已公开、项目从未评价、冻结先于标签访问）；**非盲测、非 publication-prospective**；与 GBA1 同实验室同 FACS 管线，**非独立**（引用必须携带）。
> **执行日期**：2026-12-05（Asia/Shanghai）。远端 HEAD `a186a6a`（只读确认；本任务不 push）。

---

## 0. 结论速览（TL;DR）

- **Go 不成立（净增量开关未触发）**。预注册判定分支 = **`gate_value_limited_on_this_inventory`（门控价值受限，如实报）**。
- **功效上限分支触发（计算前已预注册披露）**：**8M 在全部 200 个余池中严格更优**（oracle_primary_fraction=0.0，0 次并列，臂间距 0.0427–0.0937 SD）——与 GBA1/RAD51D 的 35M 主导先验**方向相反**（P2 证伪）。对恒 8M 的"≥5pp∧≥0.01 SD"双门槛**结构不可达**（正确率上限 100%、损失下限 0）。
- **门控有真实代价**：G（utility-only+退化保护）选对率 **85.0%**、错选损失 **0.0126 SD**；相对恒 8M **−15pp / +0.0126 SD**，replay bootstrap CI **[+0.0087, +0.0169] 排除 0（显著更差）**。30/200 次错选全部是"先导里 35M 看似更优"的组成漂移翻转。
- **门控相对劣臂（恒 35M）显著避害**：+85pp / −0.0559 SD，CI [−0.0592, −0.0524]；但预注册避害分支还要求部署口径单 split 对比显著，**gated−esm35 部署对比 ns（p=0.1536）**→ 避害分支按冻结规则**未满足**，不做事后改判。
- **R11 D 门头消融在新库存方向反转（P4 证伪）**：目标双条件（效用+尾部召回）**95.0% / 0.0042 SD** 显著优于 utility-only **85.0% / 0.0126 SD**（G−双条件 = −10pp / +0.0084 SD，CI [+0.0051, +0.0119]）。**"删召回条件"不是普适改进**；在先导/余池漂移大的库存上，召回条件反而提供稳健性。
- **标签来源效应复制（P5 命中）**：目标先导校准 vs 源 dev 校准（同 utility-only 头）**+32.5pp / −0.0198 SD**，双门槛过、CI 排除 0。
- **组成漂移机制在生物面重现（P7 证伪）**：先导/余池两臂效用差 Spearman **−0.959**、赢家翻转 **30/200**（R11 混凝土 −0.923/105/200 的生物学对应；先导占比 200/1,324=15.1%）。
- **部署口径（seed-0 一次评估）**：gated=8M，BoN-16 regret vs RandomN **22.42%**（Δ=−0.1299，CI [−0.2471, −0.0733]，**p=0.0004**）；源校准门（选 35M）18.55%（p=0.0004）。gated−esm8 结构零（seed-0 门选 8M）。
- **精度≠选择效用再添一例**：35M 在 dev 与评估池的 R²（0.203/0.330）与 Spearman（0.314/0.384）**全面高于** 8M（0.182/0.299；0.323/0.356），dev BoN 效用也更高（−0.0106 vs −0.0190），**但测试余池 BoN-16 效用 200/200 全输给 8M**。
- **对路线的含义**：本面不支持"门控净增量"主张；按 readiness 预案，ICML 方法轨 Go 条件未满足，**MPC 分析/基准版（TMLR/NeurIPS D&B/ML4H）路线权重上升**。本面同时贡献两个机制性负结果（门头优越性库存依赖、漂移下 utility-only 反噬）与一个正结果（目标先导校准价值复制）。**不回填历史 headline（12/12、7/12、13/17 等全部不变）**。

---

## 1. 数据获取与结构审计（冻结前，只读身份列）

| 项 | 值 |
|---|---|
| 来源 | MaveDB API `urn:mavedb:00001281-a-2`（PRKN pSer65-Ub MAVE）；GEO GSE335967 |
| 许可 | **CC0**（API license 字段本次直接读取）；预印本 bioRxiv `10.64898/2026.02.09.704817` CC BY 4.0 |
| 公开日期 | MaveDB creationDate 2026-06-28 / modificationDate 2026-06-29；GEO 2026-10-02（检索报告转录） |
| 原始表 | 9,176 行，1,051,999 字节，SHA-256 `1173dd383bdefc203b2b37945816e02a636f284d8d6a6f3de55a82f40d6b77ba` |
| 参考 | UniProt **O60260**（465 aa），序列 SHA `f1c95f90cb66ef3fe563de977581980576e42b59b10fe827126dfc9ead1003d3`；MaveDB target cDNA 1,398 nt 翻译（去终止子）**与 UniProt 逐字一致**，offset=0 |
| 合格级联 | 9,176 → 排除 Ter 425 → **8,751 错义**；hgvs 不可解析 0 / 同义 0 / 歧义 0 / **参考等位基因失配 0** / 身份列（wt_aa/position/variant_aa）失配 0 / 重复 0 |
| 位置 | **463**（缺 1、298；范围 2–465） |
| 序列重构 | 逐行 `sequence = ref[:pos-1]+alt+ref[pos:]` 断言 8,751/8,751 通过；WT 重构与 UniProt 一致 |
| 非有限分数 | **0**（冻结后机械过滤计数，披露于 postfreeze_manifest） |
| 分数范围 | [−1.4023, +0.5977]（log2 活性相对 WT，与 GBA1 [−1.465, +0.510] 同量纲级；冻结后才读取） |

**位置簇 split**（salt `20261205parkin`，sha256 排序 70/15/15，与 esm_common.make_split 同式）：

| split | 位置数 | 变体数 |
|---|---:|---:|
| train | 324 | 6,117 |
| dev（源校准） | 69 | 1,310 |
| test（目标库存） | 70 | 1,324 |

可行性断言：dev≥200 ✓、test≥417（200 先导+>216 余池）✓、n≥1000 ✓。冻结前后 split 逐字一致（身份列先冻结、标签后读取，行 removal=0）。

**冻结前标签纪律**：预冻结解析仅用 `accession/hgvs_pro/wt_aa/position/variant_aa` 身份列；**一处例外如实披露**——下载后 400 字节文件头预览意外暴露第 1 行 `p.Ala120Ter` 的 score 值（该行属 Ter 排除类，不参与任何分析）；冻结前未计算任何标签统计。

## 2. 协议冻结（先于标签访问）

- 协议文件：`checks/v11_methods/prospective_double_arm_frozen_protocol.json`，SHA-256 **`de13bbe2ae82fb1ace63436669d4d536fd4249f61201f05eab06b9edc44b4d75`**；远端 `protocol/protocol_sha256.txt` 同值；运行各阶段断言哈希。
- 输入哈希链：raw CSV（协议 pin）→ variants-only 表 `08acd968…`（协议 pin）→ derived 表 `25d8cb99e37c9e20206a184662c3aadc7c1f86cbcdf2fcd303c5b96fe543f384`（postfreeze_manifest pin，身份列与 variants-only 逐字相等断言）。
- **臂**：ESM2-t12_35M（primary，480d→960d concat）/ t6_8M（fallback，320d→640d concat），冻结权重 SHA pin（与 GBA1/规模消融协议同值），fp32 真实 CUDA，`concat[h_mut(pos), h_mut(pos)−h_wt(pos)]`；ridge 闭式 float64，α∈{0.1,1,10,100,1000} train 位置 80/20 子验证（salt `_sub`），dev/test 绝不参与拟合/选参。
- **门控电池（12 策略）**：恒 35M / 恒 8M / 源{utility, dual, guarded_dual, ctc} / 目标{utility, dual, guarded_dual, ctc, **utility_guarded=G**} / oracle（不可部署上界）。G = `not deg_p and (deg_f or u_p>u_f+1e-10)`，退化=校准面板 round9 最大并列组占比≥0.5。dual/CTC 语义逐字复用 `scripts/gate_cross_task/policy.py`（R11 冻结口径）。
- **replay**：200 种子（0–199），每种子先抽源 dev 200、再抽目标先导 200（无放回、行级隔离），余池=test−先导；效用=BoN-16 全 16 元子集精确期望（round9、并列组权重分摊）；损失=(max−chosen)/余池标签 SD；正确=损失≤1e-10。
- **部署口径（一次评估）**：seed-0 replay split（先导 200 计成本，评估池 1,124 行/70 位置）；regret=池最大标签−BoN-16 选中者标签（tie-break (−score, hgvs, 行号)）；RandomN=置换首行；置换种子 20261205–20261404；位置簇 bootstrap B=5000 种子 20261206；显著=CI95 排除 0 ∧ sign-p<0.05。
- **判定规则（预注册）**：Go = G 对**两个**固定臂均过双门槛（≥5pp∧≥0.01 SD，R11 D 口径）∧ replay 种子级 bootstrap（B=10000 种子 20261205）双臂显著 ∧ 部署对比双臂显著。**功效上限分支计算前披露**：若一臂在全部 200 余池均 oracle（GBA1/RAD51D/GCK 先例），对该臂双门槛结构不可达→Go 按字面不成立，转避害分支（G 显著优于劣臂：replay CI ∧ 部署对比均显著）；否则=价值受限如实报。**test 恰一次、no-escalation、结果后零调参**。
- **四问**（全文见协议 §four_question_audit）：①失效点具体=先导组成漂移误选臂 + FACS 近 WT 压缩致双臂等价/单臂主导；②删掉方法仍值得=PRKN VUS 解读（预印本重分类 173/184 VUS）+ "花 200 标签选臂是否胜过固定强模型"的部署经济学问题；③机制=序列→折叠/自抑制界面→E3 活性→pSer65-Ub 累积，ESM 表征质量差异仅在臂优劣随组成变化时产生门控价值；④新预测=P1–P7（§7），冻结先于标签访问。

## 3. dev 非退化审计（先于任何 test 评价，代码强制顺序）

| 臂 | max tie (round9) | 退化 | dev R² | dev Spearman | dev 尾部召回 | dev BoN-16 效用 |
|---|---:|---|---:|---:|---:|---:|
| 35M | 0.000763 | 否 | 0.2027 | 0.3144 | 0.1145 | **−0.01061** |
| 8M | 0.000763 | 否 | 0.1819 | 0.3235 | 0.1145 | −0.01899 |

双臂非退化、dev ρ 均>0.2 → **P1 命中**，候选合格，未触发否决/ADRB2 换面。注意 **dev 效用方向偏 35M**（与 test 相反）——源校准失败的伏笔在此已可见（dev/test 位置组成不同）。α 选择：35M=100（子验证 MSE 0.0992）、8M=1000（0.0942）。

## 4. Replay 主表（200 种子×200 先导标签；冻结 `replay_summary.json`）

oracle_primary_fraction=**0.0**（8M 主导全部 200 余池）；oracle 并列 **0/200**；平均臂间距 **0.0685 SD**（范围 0.0427–0.0937）。

| 策略 | 选对率 | 损失 (SD) | 选 35M 率 |
|---|---:|---:|---:|
| 恒 35M（always_primary） | 0.0% | 0.0685 | 100% |
| **恒 8M（always_fallback）** | **100.0%** | **0.0000** | 0% |
| 源 utility | 52.5% | 0.0324 | 47.5% |
| 源 dual / 源 guarded_dual | 78.0% | 0.0151 | 22% |
| 源 CTC | 66.0% | 0.0233 | 34% |
| 目标 utility（无保护） | 85.0% | 0.0126 | 15% |
| **G=目标 utility_guarded** | **85.0%** | **0.0126** | 15% |
| 目标 dual / 目标 guarded_dual | **95.0%** | **0.0042** | 5% |
| 目标 CTC | 39.5% | 0.0421 | 60.5% |
| oracle（上界，不可部署） | 100.0% | 0.0000 | 0% |

退化保护在本面**全程未激活**（200 个先导面板双臂 max tie 均<0.5）→ G 与无保护 utility-only 逐位一致（guard effect=0，如实报）。

**对比（G 基准；负损失差=G 更优；CI=replay 种子级 bootstrap 10000）**：

| 对比 | Δ正确率 | Δ损失 (SD) | 双门槛 | CI95 | 显著 |
|---|---:|---:|---|---|---|
| G − 恒 35M（劣臂） | **+85.0pp** | **−0.0559** | **过** | [−0.0592, −0.0524] | G 优 |
| G − 恒 8M（主导臂） | −15.0pp | +0.0126 | 不过（结构不可达） | [+0.0087, +0.0169] | **G 显著差** |
| G − 目标 guarded_dual（门头） | −10.0pp | +0.0084 | 不过 | [+0.0051, +0.0119] | **G 显著差（R11 D 反转）** |
| G − 源 utility（标签来源） | **+32.5pp** | **−0.0198** | **过** | [−0.0257, −0.0136] | G 优 |
| G − 目标 CTC | +45.5pp | −0.0295 | 过 | [−0.0356, −0.0232] | G 优（描述性） |

**组成漂移诊断（预注册描述性）**：先导/余池臂效用差 Spearman **−0.9592**，赢家翻转 **30/200**；G 的 30 次错选**恰好全部**是翻转种子（错选方向全为误选 35M）。双条件门把翻转误选从 30 压到 10——尾部召回条件在先导漂移下提供了 utility-only 缺失的稳健性。

## 5. 部署口径（seed-0 一次评估；冻结 `deploy_summary.json`）

评估池 1,124 行 / 70 位置簇；G 选 **8M**（正确），源 guarded_dual 选 **35M**（错误）。

| 臂 | mean regret | rel% vs RandomN | CI95 |
|---|---:|---:|---|
| RandomN | 0.579563 | 0 | [0.4933, 0.6819] |
| esm35 | 0.472079 | 18.55% | [0.3666, 0.4954] |
| **esm8 = gated** | **0.449626** | **22.42%** | [0.3454, 0.4754] |
| source_gated | 0.472079 | 18.55% | [0.3666, 0.4954] |

| 对比 | Δ | CI95 | sign-p | 显著 |
|---|---:|---|---:|---|
| gated − random | −0.129937 | [−0.2471, −0.0733] | **0.0004** | ✓ |
| gated − esm35 | −0.022452 | [−0.0549, +0.0084] | 0.1536 | ✗（ns） |
| gated − esm8 | 0（结构零） | [0, 0] | 1.0 | — |
| esm35 − esm8 | +0.022452 | [−0.0084, +0.0549] | 0.1536 | ✗ |
| source_gated − random | −0.107484 | [−0.2257, −0.0537] | 0.0004 | ✓ |

**tie-robust**：两臂评估池 round9 分数 1,124/1,124 全 distinct；最小非零间隔 35M **2.79e-7** / 8M **8.36e-7**；gated 臂 raw 口径 jitter 0/1e-12/1e-10 平均 regret **逐位不变**（0.44962628370210367，22.4198%）——选择不变性证书成立，无 id 伪影。
**诊断**：评估池 R² 35M 0.3304 / 8M 0.2992；Spearman 35M 0.3843 / 8M 0.3558——**35M 全局精度更高但 BoN-16 选择效用更低**（200/200 余池），与项目"精度≠选择效用"机制一致；22.42% 高于 10% 内部实质锚（描述性；本协议 Go 判定不用该锚）。

## 6. 判定（按冻结规则，零事后调整）

| 判据 | 结果 |
|---|---|
| 双门槛 vs 恒 35M | 过（+85pp/−0.0559 SD） |
| 双门槛 vs 恒 8M | **不过**（−15pp/+0.0126 SD；且功效上限：8M 全 200 余池 oracle） |
| replay 显著 vs 双臂 | vs 35M ✓；vs 8M ✗（显著更差） |
| 部署显著 vs 双臂 | vs esm35 ✗（ns）；vs esm8 结构零 |
| **Go（净增量成立）** | **FALSE** |
| 避害分支（replay∧部署均显著优于劣臂） | **FALSE**（部署 ns，单 split 70 簇功效有限，如实报） |
| **applied_branch** | **`gate_value_limited_on_this_inventory`** |

replay 层面 G 对劣臂的避害证据真实存在（CI 排除 0），但预注册分支要求部署口径同时显著，未满足即不改判；两层证据均如实呈现，不选择性引用。

## 7. 预注册预测核验（P1–P7）

| 预测 | 内容 | 结果 |
|---|---|---|
| P1 | 双臂 dev 非退化且 ρ>0.2 | **命中**（0.314/0.323） |
| P2 | 35M 主导余池（oracle_fraction>0.5，GBA1 先验） | **证伪**（0.0，8M 主导） |
| P3 | G 过劣臂双门槛 | **命中**（+85pp/−0.0559） |
| P4 | 门头消融复制 R11 D（G≥双条件 +5pp∧+0.01 SD） | **证伪（方向反转）**（−10pp/+0.0084） |
| P5 | 标签来源效应过双门槛 | **命中**（+32.5pp/−0.0198） |
| P6 | 部署 gated−random 显著 | **命中**（p=0.0004） |
| P7 | 先导/余池漂移 ρ≥0 | **证伪**（−0.959，30/200 翻转） |

4 命中 / 3 证伪，全部如实记录；证伪不触发任何重跑或阈值修改。

## 8. 机制解释与对论文/路线的含义

1. **门控净增量主张再受一击**：继聚合符号检验（gated−proxy p=1.0）之后，首个**前瞻新库存**上 G 不仅不优于两固定强臂，还**显著差于主导臂**（+0.0126 SD）。"utility-only+退化保护"的 R11 D 优势（88.33%/0.0150 SD）**不跨库存普适**。
2. **门头优越性是库存依赖的**：R11 D 三旧面删召回条件 +22.67pp；本面**加**召回条件 +10pp。区别变量=先导/余池组成漂移强度（旧三面先导占比 13–22% 但臂间距结构不同；本面 ρ=−0.959）。**可检验的新机制假设**：utility-only 头的稳健性随先导漂移增大而下降，双条件（效用∧召回）以保守性换稳健——留待后续预注册因子实验（不本轮做）。
3. **精度≠选择效用的干净案例**：35M 全面更高的 R²/ρ/dev 效用，却 200/200 输掉测试 BoN-16——尾部排序质量与全局拟合解耦，支持论文既有机制叙事（描述性佐证，非新 headline）。
4. **目标先导校准价值复制**：+32.5pp/−0.0198 SD 是本轮唯一过双门槛的"新增标签有价值"证据（相对源 dev 校准），与 R11 D 标签来源效应同向。
5. **路线**：readiness P0-1 的 Go 开关**未触发**。按预案：不硬冲 ICML 方法轨净增量叙事；MPC 分析/基准版（失效模式+审计纪律+基准）权重上升；本面作为**第 19 评价面（analysis-prospective 第二面）**进入分析叙事，**不回填 17 面主表、12/12 与 7/12 计数不变、外部收益面仍 3**。
6. **非独立声明**：与 GBA1 同实验室同管线；且本面 8M 主导方向与 GBA1 相反，说明"同管线"先验不可迁移为臂方向预期——两面聚合时须声明非独立。

## 9. 三轮复核（≥3 遍，独立实现）

| 轮 | 路径 | 实现 | 检查数 | 失败 |
|---|---|---|---:|---:|
| R1 | 远端主跑 | 协议/输入哈希断言、序列逐行断言、dev 先于 test 顺序强制、one-shot 守卫；GPU 嵌入一次成功（无 OOM 重试） | — | 0 |
| R2 | 远端独立实现 | **math.comb 精确 BoN 权重** + 独立 decide/退化/CTC + **全 200 种子×12 策略重算**（选择逐位、损失≤1e-9）+ 同钉死流 5000 bootstrap 复算 + **B=20000 独立流交叉**（CI 端点偏差≤10% 宽）+ **scipy 正定求解器 ridge 交叉**（maxdiff 7.3e-15/3.1e-15）+ **GPU 32 行 spot 重嵌入 maxdiff=0.0（双臂）** + 判定/预测再推导 | **561** | **0** |
| R3 | 本地 macOS | **scipy 浮点二项系数**第三权重路径 + pandas round_trip + lexsort regret + 独立流 B=2000（seed 20261209）+ einsum/fsum 独立求和 + 哈希链 + 判定再推导 + **报告转录检查 17 项** | **151** | **0** |

合计 **R2 561 + R3 151 = 712 项独立复核 0 失败**；三套 BoN 权重数值路径（cumprod / math.comb 精确 / scipy 浮点二项）效用一致（≤1e-9），bootstrap 同钉死流逐位复现、独立高 B 流交叉通过。

- R3 首跑曾出现 matmul RuntimeWarning，查明为 **macOS Accelerate BLAS 误报**（有限随机向量点积同样触发、结果与 math.fsum 逐位一致）；R3 求和改 math.fsum 独立路径后干净重跑。复核脚本自身修正不动主跑结果（one-shot 守卫在位）。
- **实现 bug 披露**：主脚本 deploy 阶段首跑在 bootstrap 位置索引处崩溃（用了全 test 位置索引对余池数组，IndexError），**发生在首次完成部署评估之前**（deploy_summary 未产出）；修复为余池位置对齐后重跑 deploy+summarize。**协议零改动、replay 结果不受影响、test 仍恰一次完成评估**；修复留痕于 pipeline.log 与本报告。

## 10. 强制披露（引用本结果必须携带）

1. **analysis-prospective ≠ publication-prospective、非盲测**：数据 2026-06-28 已公开；项目从未评价（检索报告三路径确认）；协议冻结先于任何功能标签访问；8M/35M 相对方向先验在旧三面上已公开（R11 D），本面的"新"=未评价库存+先导/评估分离，不是对模型规模先验盲。
2. **与 GBA1 非独立**（同 Edinburgh 实验室同 FACS landing-pad 管线）；单面、无跨面 FWER 主张。
3. **功效上限**：8M 全 200 余池 oracle → 对恒 8M 双门槛结构不可达，Go 按字面不可能成立——该分支**计算前**已写入协议（非事后借口）。
4. **replay=同一固定库存的 200 次重抽样**，不是 200 个独立研究；有效库存数=1。
5. **FACS 4-bin 序数分数近 WT 压缩**（GBA1 同款风险）；仅活性终点（-a-2），丰度（-a-1）未用。
6. **成本**：目标规则每 replay 新增 200 标签；部署口径计 seed-0 先导 200；源规则复用 dev 标签 0 新增；无标签→测量单价换算依据。
7. **下载先于冻结**（R7 先例）：raw CSV 冻结前下载但仅解析身份列；文件头预览意外暴露 1 条 Ter 排除行 score（§1）。
8. **部署对比 ns 的功效限定**：gated−esm35 单 split 70 簇 p=0.1536，不能据此断言"无差异"，也不能据此宣称避害成立；replay 层避害证据与部署层 ns 并列呈现。
9. **不回填**：17 面主表、12/12、7/12、13/17、外部收益面 3 个等全部历史计数不变。

## 11. 产物路径与复现

- **远端结果**：`/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_prospective_double_arm_v1/`
  - `protocol/`（冻结协议+SHA）、`raw/`（scores CSV+O60260.fasta）、`derived/`（derived/variants-only/postfreeze_manifest）
  - `results/`：`input_manifest.json`、`embeddings_esm{35,8}_ridge.npz`、`scores_raw.npz`、`fit_summary.json`、`dev_audit.json`、`replay_draws.csv.gz`、`replay_drift.csv.gz`、`replay_summary.json`、`deploy_summary.json`、`summary.json`、`round2_results.json`、`round2.log`、`pipeline.log`
- **远端脚本**（`/home/proxy-function-gap/checks/v11_methods/`，已 git add 未 commit/push）：`run_prospective_double_arm.py`、`prospective_double_arm_frozen_protocol.json`、`audit_parkin_prefreeze.py`、`build_parkin_prospective_protocol.py`、`build_parkin_derived_postfreeze.py`、`launch_prospective_double_arm.sh`、`verify_prospective_double_arm_round2.py`、`verify_prospective_double_arm_round3.py`
- **本地 staging**：`.pool_staging/prospective_double_arm_staging/`（协议/审计/manifest/derived/results 全套+R3 脚本与结果）
- **本报告**：`deliverables/reports/docs/PROSPECTIVE_DOUBLE_ARM_20261205.md`
- **复现**：远端 `CUBLAS_WORKSPACE_CONFIG=:4096:8 PYTHONPATH=checks HF_HUB_OFFLINE=1 /root/miniconda3/envs/lucaone_cu128/bin/python checks/v11_methods/run_prospective_double_arm.py {prepare|extract|fit|dev_audit|replay|deploy|summarize}`（one-shot：summary 存在即拒绝重评；extract OOM 退出码 75 由 launch 脚本等待重试并记录 nvidia-smi 占用）；R2 同路径 verify_round2；R3 本地 `python3 verify_prospective_double_arm_round3.py [--report 报告路径]`。

## 12. 遗留问题

1. **净增量证据缺口仍未闭合**：本面 Go 不成立；若仍要冲 ICML 方法轨净增量叙事，需要**另一个独立新库存**（检索报告 C2 FGFR / C3 ADRB2 / C4 DNJA1 候选在库）上预注册复验——但本轮证据已提示 utility-only 头在漂移库存上反噬，复验设计应把**双条件门**纳入主候选而非仅作对照。
2. **门头×漂移因子实验**（机制假设 2）未做，属后续预注册批次；本轮不调阈值、不扩范围。
3. **丰度终点（-a-1）与 Parkin 其他实验室（C5/C6）未触**；跨终点/跨实验室选臂一致性是天然后续面。
4. **部署口径单 split 功效有限**（70 簇）；如需部署层避害判定，应预注册多先导批次聚合口径（新协议，非本轮）。
5. GPU 共享：本任务提取时 GPU 空闲（任务开始时曾被占 19.7GB/100%，记录于 pipeline.log 首次 attempt 的 nvidia-smi 快照）；未发生 OOM 重试。
6. 远端工作树存在**其他并行任务**未提交文件（spike_in_recovery 系列），本任务未触碰、未 add；收尾时该并行任务已自行 commit（HEAD `a186a6a`→`c2bd181`，2026-12-05 14:59，非本任务操作）；本任务 8 个新文件已在新 HEAD 上 git add，未 commit/push。