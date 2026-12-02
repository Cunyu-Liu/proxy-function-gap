# 叙事逐环证据审计（独立质疑）· 2026-12-02

> 任务：以顶会方法轨发表为目的，把论文 V2.4 + 两版最新 PPT 的科学故事拆成逐环主张，独立检验每一环是否被实验现象强证明。立场：质疑优先，不辩护。
> 审计对象：
> - 论文 `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`（V2.4 修订批次定稿，md SHA-256 `071f05d73fe0f2b2c2012fef0b3e1528311b6ed319e7382285b27f41d1fedb3e`，本次审计实测哈希一致）
> - 导师版 PPT `deliverables/ppt/proxy_function_gap_rgs_full_v2_3_20261201.pptx`（25 页，2026-12-01 15:12，**晚于交接文档记录的 v2.2**）
> - 组会版 PPT `deliverables/ppt/proxy_function_gap_group_meeting_v2_2_20261201.pptx`（15 页，2026-12-01 15:08，晚于交接记录的 v2.1）
> - 配套报告 `HANDOVER_20261201.md`、`RGS_V3_2_ABSTAIN_20261201.md`、`FULL_DECK_V2_3_20261201.md`、`GROUP_MEETING_DECK_V2_2_20261201.md` 等。
> 性质：**只读审计**。未跑任何实验、未改任何既有文件、未触碰冻结分数工件；本文件是唯一新建产物。所有"审计重算"均只读冻结臂均值/计数做描述性推导，不构成新 test 评价。

---

## 0. 三遍复核记录（数字对照冻结件）

| 遍 | 方法 | 检查数 | 结果 |
|---|---|---|---|
| R1 | 论文/PPT/交接文档声明值 ↔ 本地冻结 summary/audit/protocol JSON 逐项对照（17 面主表、v3.2 分区、退化四案例、CTC 19 行、交换性、学习门控逐折、RCPS、HEK v4、ESM 35M、q4、Cao 架构、MBO、插入 v2、覆盖分解、COM、关联 n=10/14/18、eTIS 全字段） | ≈120 项声明值 | 全部吻合；另发现 2 处措辞/溯源问题（见 §11） |
| R2 | 独立重算（换实现）：rel% 由臂均值重推（17 面×3 臂+eTIS×3 臂）、精确超几何 sf 用整数 `math.comb` 重推（GSE/RBM20/HEK 双口径 10 项）、HEK SE 比值与 8.65% 重推、9 份协议 SHA 字段核对、eTIS 冻结协议文件 SHA-256 实算、p2b 分解恒等式、RCPS Ogden 算术、CTC 分位数、GCK R² 间隙、GB1/eTIS 点估计-CI 关系 | **91 项** | **0 失败** |
| R3 | 跨工件一致性：论文 Table 1 逐行 ↔ 冻结件（17 行）、导师版 17 面表单元格 ↔ 冻结件、组会版关键数字存在性、披露守卫（非盲/回顾性/S1/S3/13/14 在两版 PPT 与论文中的有无）、CTC 19 行 Fraction 精确秩比较独立重推、v1 七面基线机械计数重推、论文 md 哈希 | 72 + 19 + 4 项 | 2 项表观失败均已解释：1 项为 Unicode 减号编码差（组会/导师版实含 −0.49%）；1 项为真实披露缺口（导师版未写 13/14 计数，见 §11） |

复核脚本与日志：`/tmp/narr_audit/r1_part*.txt`、`r2_recompute.txt`、`r3_cross.txt`（临时件，关键结果已摘录本报告）。冻结件权威路径在各环内给出。

**总体结论（先说）**：数字层面高度可信——抽查的约 120 个声明值与冻结件全部吻合，三套独立重算 0 失败，预注册纪律与证伪披露真实执行。**但叙事层面有 4 个高风险点**：(A) headline「12/12 部署面全显著」是相对 RandomN 的弱基线主张，门控相对 always-proxy 的显著性增量在 12 部署面上只有 1 面（eTIS），且 GB1 选错臂的真实代价（30.8 个百分点）未被量化披露；(B)「尾部可靠性决定选择价值」的强读法已被自己的预注册检验证伪（n=18 反转、n=10/14 成功规则 False），论文措辞已限定但 PPT 逻辑链仍把尾部信号当核心机制；(C)「门控选对更优臂」的机械计数（11/17）**低于 always-trust 基率（12/17）**，「选对」不是门控的卖点，拒绝才是；(D) 组会版 PPT 系统性移除了「回顾性/非盲测」披露且不带 S1/S3 敏感性失败，headline 在该语境下构成过度主张。另有若干中低风险措辞问题（§11）。

---

## 1. 环一：平均精度 ≠ 选择价值（proxy–function gap 存在）

**主张原文**
- 论文 §1 Failure 1：「the frozen mRNA proxy retains a non-trivial global correlation (Spearman 0.248 on PC3) yet its equal-budget best-of-16 benefit is 0.38% (p = 0.090)」；「Average fit metrics would say deploy; equal-budget regret says do not.」
- 导师版 S2：「Cao PC3：Spearman 0.248，等预算收益仅 0.38%（p=0.090）」；「反例（双向解耦）：T-cell r1 CNN MAE 1.567 MRL、偏倚 +1.064，收益却达 22.76%」。
- 组会版 S3：「mRNA 稳定性任务上，按代理分数选出的候选比随机挑选还差，遗憾高出 36.9%」「HEK293T N50：代理选择略差于随机（不显著）−2.1%」。

**支撑实验现象（冻结数字 + 工件）**
- Cao PC3：rel 0.3841%，p=0.0898，Spearman 0.2481 —— `.pool_staging/v11_downloads/v11_bundle/figures/p1a_cao_pc3_summary.json`（R1/R2 核对一致）。
- 研究级汇总（n=10 studies）：HEK293T N50 ρ=0.1559 → −2.1297%；mRNA stability ρ=−0.7656 → −36.8524%（tail_recall=0.0）—— `.pool_staging/v11_methods/study_level_summary.json` `study_rows`。
- 反向解耦：T-cell r1 MAE 1.567 MRL 而收益 22.76%（p=0.0004）—— MAE 溯源 `deliverables/paper/PAPER1_TAIL_RELIABILITY_V11_20261129.md` 第 33 行；22.76% 冻结于 `.pool_staging/rgs_v31_staging/results/defined_tcell_r1.json`。
- 插入面再证：k-mer ridge test R²=−0.3711 但收益 11.92%（p=0.0044）—— `.pool_staging/ogden_insertion_v2_staging/results/summary.json` `diagnostics`。
- COM/one-hot 对照：COM−CNN p=0.2294/0.4318/0.9751/0.6555 全 ns —— `.pool_staging/v11_methods/com_comparison_summary.json`。

**证据强度：强。** 多表面、双向（高相关低收益 + 低拟合高收益）、有冻结协议与三轮复核。这是全文最硬的一环。

**反证 / 未被证明的部分**
- 「平均精度≠选择价值」作为**现象**成立；但「gap 的幅度由什么决定」并未被本环证明（那是环二的主张，且已被限定）。
- mRNA 稳定性 ρ=−0.766 是**负相关**案例：它证明的是「相关符号错误时选择有害」，与「正相关但尾部不可靠」是两种不同失效；组会版把两者并置为同一论点，逻辑上可接受但机制不同。
- 导师版「偏倚 +1.064」在本地冻结 JSON 中**未找到可溯源字段**（MAE 1.567 可溯源；+1.064 仅硬编码在构建脚本 `build_rgs_full_deck_v2_3_20261201.py:402`）。见 §11-2。

**是否过度主张：否**（论文措辞克制）。组会版「整体相关很高，头部排序却不可靠」对 mRNA 稳定性案例不确切（该案例是相关为负，不是「相关很高」）。

**改写建议**：保持现状即可；把组会版 S3 的措辞改为「整体相关与头部选择价值可以脱节——甚至相关方向相反」，并为「偏倚 +1.064」补冻结溯源或删除该数字。

---

## 2. 环二：尾部可靠性（而非全局相关）决定选择价值

**主张原文**
- 论文 §3.6：「The tail-recall association with equal-budget benefit is robust at scenario level (n=10: ρ=0.879 …; n=14: ρ=0.864 …; n=18: ρ=0.818) and strengthens at study level (ρ=0.927, p=0.00013). **Superiority over global correlation is not established** … We claim the association, not the superiority」。
- 论文 §3.2：「We do **not** claim tail recall beats global correlation as a reliability signal」。
- 导师版 S25 逻辑链第 2 步：「诊断（§3.6）｜尾部召回关联收益：研究级 ρ=0.927（p=0.00013）；不主张优于全局相关」。
- 组会版 S6 把「头部召回」作为门控核心机制呈现（未提拟合通道）。

**支撑实验现象（冻结数字 + 工件）**
- n=10：ρ_tail=0.8788 vs ρ_global=0.7697，置换 p=0.00076；**预注册成功规则 `success_rule_met=False`** —— `deliverables/reports/source_data/cross_scenario_tail_audit_v2/association_results.json`。
- n=14：ρ_tail=0.8637 vs ρ_global=0.8022，差值 CI [−0.0762, +0.2589] 含 0，**success_rule_met=False** —— `.pool_staging/v11_round2/tail_association_extension_summary.json`。
- n=18：ρ_tail=0.8178 vs ρ_global=0.8308（**点估计反转**），Williams p=0.88 冻结于协议 —— `.pool_staging/v11_round3/v11r3_bundle/figures/v11_round3_delivery.json` checks `v3_rho_tail/v3_rho_global`；`.pool_staging/v11_round3/gate_signal_comparison_frozen_protocol.json`。
- 研究级：ρ_tail=0.9273 vs ρ_global=0.8303，Williams p=0.6213，差值 CI [−0.1899, +0.4156] 含 0，`superiority_confirmed=False` —— `.pool_staging/v11_methods/study_level_summary.json`。
- 信号消融：v1 七面 tail vs Spearman **0 分歧**（两者都 5/7 选对）—— `.pool_staging/v11_methods/rgs_ablation_summary.json`；v2 扩展 tail-vs-CTC 3 分歧（GCK 全池/GB1/Cao 升级）、tail-vs-Spearman 2 分歧（GCK 全池/Cao 升级）—— `.pool_staging/rgs_v2_context/gate_audit.json`（R1 逐面重推一致）。

**证据强度：关联=中强；优越性=已被证伪。** 审计问题「『tail 优越』是否被自己的消融证伪」的答案：**是，且是多重证伪**——(i) n=10/14 预注册成功规则（要求差值 CI 排除 0）双双失败；(ii) n=18 点估计反转、Williams p=0.88；(iii) 研究级差值 CI 含 0；(iv) v1 七面信号消融 0 分歧说明在良功效面上信号选择**不重要**。论文对此的诚实限定是到位的。

**反证 / 未被证明的部分（叙事仍有的漏洞）**
- v3.2 的 12 部署面中 **3 面靠全局拟合通道过关**（GFP 原始 R²=0.179、RAD51D ρ²=0.1021、eTIS ridge R²=0.142；`.pool_staging/rgs_v3_2_abstain_staging/results/dev_stats.json`）——即「全局拟合指标」在 25% 的部署面上**承载了部署信号**。若叙事写成「尾部而非全局相关决定选择价值」，这 3 面就是现成反例。正确表述是：尾部召回与全局拟合是**互补的、可校准的**信号通道，谁在哪个面上可用取决于 dev 结构。
- 关联分析是**回顾性、描述性**的（association_results.json `interpretation` 明言「tail reliability remains a descriptive diagnostic, not a statistically tested cross-scenario predictor」）；n=10/14/18 的行来自同一项目的评价面，非独立抽样，存在选择效应（面是被项目挑选的）。
- 信号消融的 3+2 分歧全部集中在小 dev/弱信号面，说明「信号选择开始重要」的边界恰是门控最不可靠的区域——这削弱「尾部信号是活性成分」的论断，支持「校准纪律+退化鲁棒才是活性成分」（论文 §4 已如此写）。

**是否过度主张：论文否；PPT 有中等风险。** 导师版逻辑链把「尾部召回关联收益」放在第 2 步作为诊断基石，虽带「不主张优于全局相关」限定，但整体叙事仍暗示尾部信号是机制核心；组会版完全未提拟合通道与优越性证伪。

**改写建议**：把环二从「尾部可靠性决定选择价值」改写为「**可校准的 dev 信号（尾部召回或拟合地板）+ 退化审计**决定部署决策；尾部信号与全局相关在良功效面上不可区分，优越性未被确立」。逻辑链第 2 步应改为「关联诊断：尾部召回与收益强关联（ρ=0.927），但优越性检验失败——这恰说明活性成分是校准纪律而非某个特定信号」。组会版 S6 应加一句「也有 3 个任务靠整体拟合指标过关」，否则机制呈现是选择性的。

---

## 3. 环三：门控选对更优臂

**主张原文**
- 论文摘要/§3.1：「is both significant and selects the better selector on **10/17**」；Table 1 计数「13/17 significant, **11/17 mechanically better**, 10/17 significant-and-better」。
- 导师版 S7：「12/12 部署面全显著（100%）」；S22 基线表（always-proxy 5/7、always-fallback 2/7、RGS v1 5/7、oracle 7/7）。
- 组会版 S8：「部署的 12 个全部显著收益（100%）」。

**支撑实验现象（冻结数字 + 工件）**
- 17 面主表逐位重建（R1/R2）：13 显著 / 11 选对 / 10 显著且选对 / 7 实质 —— `.pool_staging/rgs_v31_staging/results/*.json` + `.pool_staging/etis_staging/round3/summary.json`。
- v1 七面基线（冻结）：RGS=oracle **5/7**、胜 always-fallback **4/7**、**严格胜 always-proxy 仅 1/7**（HEK，Δ=−0.00295 遗憾单位）、**负于 always-proxy 1/7**（GSE349290，+0.1157）—— `.pool_staging/v11_methods/gate_baselines_summary.json`（`rgs_beats_always_proxy_on=1`）。三个 mRNA 收益面 + Ogden 上 RGS 与 always-proxy **完全同值**（门控信任 proxy 时二者等价）。
- 学习门控消融基率（冻结）：**always-trust 12/17 选对 > 规则 11/17**；always-fallback 5/17；CTC v2 14/17；学习 13/17 —— `.pool_staging/learned_gate_staging/results/{summary,per_fold}.json`（R2 逐折重推一致）。

**审计重算（只读冻结臂均值，描述性，非新检验）——17 面与 12 部署面的策略对比**

| 策略 | 17 面显著 | 17 面实质(≥10%) | 17 面机械选对 | 12 部署面显著 | 12 部署面实质 |
|---|---|---|---|---|---|
| RGS v3.1 门控 | **13** | 7 | 11 | **12/12** | 7 |
| always-proxy | 12 | 7 | **12** | 11/12 | 7 |
| always-fallback | 8 | 5 | 5 | 6/12 | 3 |
| oracle（逐面选更优臂） | 14* | 9* | 17 | 12/12 | 8 |

\* oracle 的 14/9 含 RBM20 的 id 伪影臂（12.94% 显著是伪影），**上界被退化污染**；剔除该面后 oracle 13/8。always-fallback 的 8 显著/5 实质同样含该伪影臂（剔除后 7/4）。12 部署面口径 = v3.2 的 12 面（HEK v4 弃权不在内；Cao 取 EDL 升级面）；该口径下无伪影臂入选，计数干净。

- 门控 vs always-proxy 在 12 部署面上的**全部差异只有两面**：eTIS（proxy −24.06% ns 有害 → 门控回退 73.75% p=0.0004，Δ遗憾 −559.678 p=0.0004）与 GB1（proxy 34.19% p=0.0036 → 门控回退 3.42% p=0.0036，**门控损失 30.77 个百分点**）。其余 10 面门控=always-proxy 逐位同值。
- 选错臂的量化代价（冻结臂均值差）：GB1 +1.053 遗憾单位（30.77pp）；Cao 升级 +0.25pp（2.20 vs 2.45，均显著）；GCK 全池 2.01pp（4.20 vs 6.21，P7 预注册代价）；GSE349290 4.04pp（−0.49 vs 3.55，均 ns）。
- 「11/17 机械选对」的 6 个「选错」中：GCK 全池与 RBM20 是**相对退化/伪影臂或刻意保守决策**的「错」（论文已披露），GB1/Cao 升级是 dev 代表性导致的真错，GSE349290 是 null 面上的无意义比较。真正有收益含义的选错只有 GB1（大代价）与 Cao 升级（微小）。

**证据强度：「门控能拒绝有害/null 部署」=强（eTIS 是锐利案例）；「门控比强基线更会选臂」=弱，且部分被自己的数据否定。**

**反证 / 未被证明的部分**
- 机械选对计数**低于 always-trust 基率**（11<12）。论文 §3.3e 的解释（计数奖励忽略退化保护）成立，但这意味着「选对更优臂」不能作为门控优越性的 headline 证据——它只能作为「门控没有系统性选错」的 sanity check。
- 12/12 全显著的增量几乎全部来自 eTIS 一面；若审稿人问「去掉 eTIS，门控相对 always-proxy 多显著了几面？」答案是 **0 面**（11/11 vs 11/11），且 GB1 上幅度更差。
- oracle 上界对比只在 v1 七面有冻结检验；17 面/12 部署面的 oracle 对比是本审计的描述性重算，论文未提供（缺口）。
- 不确定性阈值门控的失败（v1 三面误回退代价 0.64/0.64/1.01 MRL；v2 扩展 4/5 错）是冻结的（gate_baselines_summary.json + rgs_v2_context/gate_audit.json），支持「保守不确定性买不到选择价值」，但该结论限于所测的 ensemble-disagreement 信号，不能推广到所有不确定性门控（如深度集成以外的校准不确定性）。

**是否过度主张：是（高风险）。** 「12/12 部署面全显著」在论文中带 RandomN 口径与代价披露，尚可；但组会版把它呈现为无条件的「100%」，且两版 PPT 都没有「门控 vs always-proxy 增量」的正面回答。叙事若被读成「门控比直接用代理更好」，则被 GB1 与 10 个同值面证伪。

**改写建议**：把环三的主张从「门控选对更优臂」改写为「**门控的价值是拒绝与保护，不是更会挑臂**」：(1) 在收益面上门控≈always-proxy（这是设计使然：信任时二者等价）；(2) 门控的不可替代价值在 eTIS 式负迁移拒绝（−24.06%→73.75%）与本征 null 弃权；(3) 代价是 GB1 式 dev 代表性选错（30.77pp，应量化披露）与 GCK/HEK 式保守弃权。论文应补一张 12 部署面的策略对比表（always-proxy/always-fallback/oracle/不确定性门），并明示 oracle 上界在 RBM20 被伪影污染。组会版「100%」必须加「相对随机挑选」限定词。

---

## 4. 环四：校准纪律是活性成分（泄漏负对照 3/7→5/7）

**主张原文**
- 论文 §3.2：「A v1.0 run that trained the fallback on the calibration (dev) half itself selected the better arm on only **3/7** … Fixing the leakage … restored **5/7**.」
- 导师版 S11、组会版 S9：「让回退模型偷看校准集，选对率 5/7 掉到 3/7」。

**支撑实验现象（冻结数字 + 工件）**
- 冻结协议 amendment 明文记录 v1.0 缺陷运行保留为负对照（3/7）与修复（train-only，5/7）—— `.pool_staging/v11_methods/rgs_multisurface_frozen_protocol.json` `amendment`（R1 全文核对）；修复后计数 5/7 —— `.pool_staging/v11_methods/rgs_multisurface_summary.json` `gate_selected_better_arm_count=5`。
- 机制：泄漏使 fallback 记忆 dev、门控系统性低估冻结 proxy（amendment `reason` 字段：T-cell/HepG2 上 proxy 实际更优却被拒绝）。

**证据强度：强（作为负对照）。** 缺陷运行保留、修复先于 test、双向披露，纪律执行真实。

**反证 / 未被证明的部分**
- 3/7→5/7 是 **v1 七面历史口径**，样本极小（7 面、2 面之差）；「活性成分」的论断外推到 17 面没有重复实验（17 面上没有泄漏版对照）。
- 修复后的 5/7 恰等于 always-proxy 的 5/7（环三）——校准纪律把门控从「系统性偏反 proxy」修到「与 always-proxy 持平」，其增量上界是 oracle 7/7，而 2 面缺口在 null 面。换言之，校准纪律的价值是**消除偏差**，不是**创造选择价值**。
- 信号消融 0 分歧（环二）说明在良功效面上「用什么信号校准」不重要，重要的是「校准本身干净」——这与「校准纪律是活性成分」一致，但活性成分的**效应量**未被量化（无 17 面泄漏对照）。

**是否过度主张：否**（论文与 PPT 均标注 v1 历史口径）。

**改写建议**：保持；若要加强，补一个 17 面（或至少 v2 五面）的泄漏负对照重跑（新冻结协议），否则「活性成分」应限定为「在 v1 七面上被负对照证明」。

---

## 5. 环五：退化伪影与退化感知修复（RAD51D/GFP/RBM20）

**主张原文**
- 论文 §1 Failure 2 / §2.3 / §3.2：GBA1 18.45%（p=0.012）→1e-10 扰动 −1.62%；RBM20 12.94%（p=0.04999）三实现逐位可复现 →1e-12 扰动 −2.41%；RAD51D 伪召回 0.1720>真 0.1505 致 v1 假拒绝，v3.1 修复 24.67%；GFP v3.0 回归 12.37%→v3.1 修复 58.87%；GCK 全池 P7 代价 4.20% vs 6.21%。
- 导师版 S2/S10、组会版 S4/S9 同数字。

**支撑实验现象（冻结数字 + 工件，R1/R2 逐位核对）**
- GBA1：无舍入 18.4466%（p=0.011998）→ round≥1e-10 全部 −1.6181% —— `.pool_staging/paper_v2_staging/gba1_external/tie_diagnosis.json`、`summary.json`（onehot_minus_random p=0.011998）。
- RBM20：round9+id 口径 12.94% p=0.049990 → 1e-12/1e-10 均 −2.4102%；dev 伪召回 0.20833>0.08333 ∧ 伪遗憾 3.30872<3.49434 —— `.pool_staging/rbm20_round3_snapshot/splice_summary.json`。
- RAD51D：fallback round9 唯一值=1（max_tie_frac=1.0），伪召回 0.17204>真 0.15054，v1 拒绝→v3.1 信任，24.67% p=0.0088 —— `.pool_staging/rgs_v31_staging/audit/gate_audit.json`、`results/rad51d_esm.json`。
- GFP：fallback 4 唯一值、max_tie_frac=0.76738；v3.0 tie-neutral 期望 0.1094>真 0.09929 致假拒绝（12.366%）→v3.1 恢复 58.87% —— `gate_audit.json`、`.pool_staging/rgs_v3_staging/results/summary.json`。
- GCK 全池：primary max_tie_frac=0.95022，v3.1 回退 4.20% vs primary 6.21%（P7）—— `gate_audit.json`、`results/gse304851_gck.json`。
- 阈值稳健：0.5 先验固定；非退化臂 max_tie_frac≤0.0498、退化臂≥0.767，0.25/0.75 决策不变（R1 从 gate_audit 全 17 面验证间隔成立）。

**证据强度：强。** 这是全文机制证据最扎实的一环：伪影可复现性→扰动崩溃→dev 统计量同样被污染→修复有独立新表面（RBM20）驱动→机械后果预注册。tie-robust 三件套本身是可发表的方法学贡献。

**反证 / 未被证明的部分**
- 退化检测器是**启发式阈值**（round-1e-9 最大并列组≥0.5），无有限样本理论（论文列为 future work）；「退化」与「两层分离携带真实信号」（GCK 全池参考/同义检测）不可区分，P7 代价是该启发式的真实盲区。
- 修复的收益（RAD51D 24.67%、GFP 58.87%）本质是**信任了本来就强的非退化臂**——退化审计的贡献是「移除假拒绝」，不是「创造信号」；论文措辞（「converts the representation's real signal into a deployed benefit」）准确。
- RBM20 的「诚实 null」后续被 v2/35M 证明是**本征边界**（环七），v1 8.36% 正点估计是 split 组成依赖——引用铁律已冻结。

**是否过度主张：否。**

**改写建议**：保持；可补一句「退化检测的有限样本性质未知，0.5 阈值是工程约定（决策对 0.25–0.75 稳健）」以防审稿人追问理论保证。

---

## 6. 环六：conformal 证书的实际强度

**主张原文**
- 论文摘要/§2.5/§3.3：「certifying the selected arm's marginal top-t elite coverage at **0.9** without the equal-pool-size idealization」；「10/12 shared … 11/13 including eTIS … 6/6 ESM」。
- 导师版 S12/S13：「选中臂覆盖保证 0.9」「0.9 证书移除等大理想化」「19/19 决策不变」。
- 组会版 S10：「理论证书：CTC-Gate v2，0.9 覆盖保证」「机会损失 ≤ 0.1 × 全距」。

**支撑实验现象（冻结数字 + 工件）**
- 反例：per-arm α 被选臂覆盖精确 0.89920664<0.9，500,000 次 MC 交叉 0.898358 —— `.pool_staging/ctc_theorem_appendix/supplement_gate_counterexample.json`。
- v2.1 分数秩：19/19 决策与 v2 一致、trust 15/19、原始秩锚点偏差 0.0 —— `.pool_staging/ctc_gate_v2_1_staging/results/summary.json`（R3 用 Fraction 精确比较独立重推 19 行全一致）。
- 独立流 MC（B=2000×19）：分数秩覆盖 **0.9495–0.9700** 全在 3MC 误差内；C0 四面原始秩崩塌 **0.237/0.0795/0.167/0.768** —— 同目录 `round3_results.json` `mc_cross`（R2 重算 min/max 一致）。
- 交换性审计：C1 簇级 cap 平凡 **11/17**（R2 用 dev 簇数独立重推：4–157 簇 ⇒ m_cl≤16<19 ⇒ q>m）；C3 加权支撑缺失 **8/17**；GFP TV=1.000 —— `.pool_staging/exchangeability_staging/results/audit.json`（R2 重推一致）。
- P5 免疫证伪：RAD51D P=0.20、RBM20 splice 0.2655、loc 0.49；强信号面≤0.0005 —— `.pool_staging/ctc_v2_extended/results/summary.json` `mc_fallback_immunity`。
- 证书强度分布（Table 2 t/n_test）：**13/19 行前缀覆盖>80% 测试池**；eTIS 0.968、RBM20 loc 1.016 近平凡；信息量强的只有 GB1 0.235、GFP 0.072、AAV9 0.042、Ogden 0.552 四面。

**证据强度：定理修正与负对照=强；「证书」对 headline 收益的实际保障力=弱。**

**反证 / 未被证明的部分（证书实际强度的五重折扣）**
1. **对象错位**：证书界的是 top-t 前缀（t≫B=16）的机会损失分量，**不是 headline 的 BoN-16 遗憾**。12/12 显著收益没有任何一个被证书直接保障。
2. **边际非条件**：保证是对 dev/test 抽取的边际概率，条件于观测 dev 的单次实现可偏低（T-cell r2 真实覆盖 0.8462，论文已披露）。
3. **交换性是建模近似**：簇 hash split 下 (E) 不精确成立；C1 簇级证书 11/17 平凡、C2 组成漂移持续（RBM20 v2 是实证）、C3 加权 conformal 8/17 无支撑——分数秩只移除 C0。
4. **近平凡**：13/19 行前缀>80% 池；弱信号面上证书「有效但无信息」（eTIS 0.968）。
5. **退化免疫被证伪**：P5 强预测失败，弱信号主臂上常数臂有 20–49% 概率击败其证书。
- 另：CTC pipeline 的 fallback 正则化在 dev 上选（论文 §5 自认「mild frozen-selector deviation」），严格说违反定理假设 (i) 的「selector frozen before dev/test」——train-only 重跑列为 future work。这是一个**未被修复的假设违反**，审稿人可据此质疑 0.9 主张的严格性。

**是否过度主张：论文否（五重折扣全部披露）；组会版有中等风险**——S10 只呈现「0.9 覆盖保证、机会损失≤0.1×全距」，未提「前缀≠BoN-16、边际非条件、11/17 簇级平凡」，外行听众会把它读成「部署收益有理论保证」。

**改写建议**：把证书环的贡献定位从「我们提供部署保证」改写为「**我们修正了 post-selection 语义（反例 0.8992）、移除 C0 理想化（分数秩）、并用 RCPS 消融刻画了证书语义的样本复杂度代价**」——这是真实且可辩护的理论贡献。组会版 S10 必须加「证书针对头部前缀覆盖，不是对最终收益的保证」一句（导师版已有，组会版缺失）。论文应把 fallback dev 选正则的假设违反升级为显式 limitation 并给出 train-only 重跑计划。

---

## 7. 环七：外部泛化

**主张原文**
- 论文摘要/§3.5：「Three external benefit surfaces … GBA1 29.78% … RAD51D 24.67% … GCK missense-only 9.79% … all are non-blind and disclosed as such」；五边界（GSE349290/RBM20/HEK/Cao/eTIS）。
- 导师版 S18/S23；组会版 S11/S14（「3 个 2026 新数据真实收益」「诚实边界：RBM20 三代终局」）。

**支撑实验现象（冻结数字 + 工件）**
- GBA1 29.7761% p=0.0004（test R²=0.2389、ρ=0.5032，1,509/1,509 唯一分，三口径逐位不变）—— `.pool_staging/rgs_v31_staging/results/gba1_esm.json`、`.pool_staging/esm_scale_staging/results/summary.json`。
- RAD51D 24.67% p=0.0088 —— `results/rad51d_esm.json`。
- GCK 错义 A 口径 9.7859% p=0.0004、B 口径 8.43% p=0.0012 —— `results/gck_missense_esm.json`、`.pool_staging/gse_missense_staging/round3_data/summary.json`。
- GSE349290：v1 三臂全 null（blind 1.10% p=0.37、gated 2.45% p=0.58）；v2 表面自身 CNN 0.7483% p=0.4416 —— `.pool_staging/gse349290_v2_staging/results/summary.json`、abstain summary S2。
- RBM20 三代：v1 8.36% p=0.1708；v2 −2.7678% p=0.9722（test R²=−0.499）；35M 双 split 5.5104% p=0.291 / −1.2459% p=0.419 —— `.pool_staging/rbm20_splice_v2_staging/`、`rbm20_splice_35m_staging/`、abstain summary S3。
- eTIS：CNN −24.0625% p=0.0640（ns）、ρ=−0.1715；ridge 73.7474% p=0.0004；gated−blind −559.678 p=0.0004；sub6 三细胞系 −0.5519/−0.5692/−0.5401 —— `.pool_staging/etis_staging/round3/{summary,secondary_sub6}.json`。
- 非盲披露：16/17 面回顾性（test 半区均曾被更早冻结协议评价）；ESM2 面是已见 split 上的新模型族；eTIS 准前瞻（先冻结、一次 test）但数据先公开。论文 Draft status 与 §5 明文。

**证据强度：面内收益=强（tie-robust、三轮复核）；「外部泛化」作为类主张=中，结构性缺口明确。**

**反证 / 未被证明的部分**
- **全非盲测**：没有任何一个面是前瞻盲测。所有「外部收益」都是回顾性协议下的冻结评价；35M 消融是已见 split。这是论文自认的结构性缺口，任何事后加强不能替代。
- eTIS「负迁移」是**点估计陈述**（p=0.064，CI [−11.90, +373.62] 含 0）；「有害」未被显著性确立，sub6 同号只是描述性佐证（n=154）。论文措辞准确，但导师版 S2「eTIS：CNN 负迁移 −24.06%」与组会版 S14「eTIS 负迁移」未带 ns 限定。
- eTIS 73.75% 的 rel 轴 CI [39.03, 72.21] **不含点估计**（Δ=−421.99 亦在 ΔCI [−413.17, −223.35] 之外）；GB1 同性质（Δ=−0.1171 在 CI [−0.955, −0.191] 之外）。百分位簇 bootstrap 的小簇偏态已披露，但这是审稿人质疑区间可靠性的现成靶点（建议 BCa/studentized 或簇级置换复核，新协议）。
- eTIS 收益=天花板分离（62.3% 删失）、1,806 短类排除、同翻译起始家族——「外部」的含义被严格限定，不能读作新终点家族泛化。
- 3 收益面全部是 ESM2 冻结嵌入+线性 ridge 范式；「外部泛化」未证明任何非线性头/微调范式的迁移。

**是否过度主张：论文否；两版 PPT 的 eTIS「负迁移」措辞略过度（缺 ns 限定）；组会版整体缺非盲披露（高风险，见 §11-3）。**

**改写建议**：外部环的标题应是「**三个回顾性外部收益面 + 五个边界 + 一个准前瞻拒绝案例**」，而非「外部泛化」。eTIS 表述统一为「负迁移点估计（p=0.064，未显著）+ 双门控正确拒绝 + 回退显著收益」。论文应把「真正前瞻盲测」列为唯一能补齐外部效度的动作（已列），并在投稿信中主动说明，而非等审稿人发现。

---

## 8. 环八：可预测性（失效与收益皆可预测）

**主张原文**
- 论文 §4：「failure becomes *predictable* … benefit becomes *predictable*」；摘要 q4 覆盖预测。
- 导师版 S19/S20/S25 第 9 步；组会版 S12（「能解释→能预测→被验证：这是机制，不只是方法」）。

**已确认预测（冻结工件）**
| 预测 | 数字 | 工件 |
|---|---|---|
| q4 覆盖→规模收益（GBA1） | ρ=0.3800，置换 p=0.0008，81 位置，10,000 次 | `.pool_staging/esm_scale_staging/results/predictability_gba1.json` |
| q4（RAD51D） | ρ=0.3135，p=0.0281，49 位置 | `predictability_rad51d.json` |
| eTIS 失效机制预审计 | η²(suffix30)=0.972、62.3% 天花板删失，**冻结在打分前协议** | `.pool_staging/etis_staging/round3/etis_frozen_protocol.json`（R1 全文核对） |
| 退化修复机械后果（v3.1 P1–P7） | 全中（含 P7 代价） | `.pool_staging/rgs_v31_staging/results/summary.json` |
| 1/√K 方差缩减（HEK v4） | SE 0.308104→0.142710，比值 2.1589 vs √5=2.2361（偏差 3.5%） | `deliverables/reports/docs/HEK_N50_V4_20261201_evidence/summary.json`（R2 重算一致） |
| v3.2 P1–P7（含两代价、三敏感性） | 全中 | `.pool_staging/rgs_v3_2_abstain_staging/results/summary.json` |
| 覆盖分解 16→64 机会归零 | r1 1.4182→0、r2 1.7379→0，p=0.0002；净收益仅 r2 显著（−0.9961，p=0.0002；r1 −0.2119，p=0.3326） | `.pool_staging/v11_downloads/v11_bundle/figures/p2b_coverage_summary.json`（R2 恒等式重算一致） |
| MBO 不可比（P1/P2/P3） | 0/33、0/40 覆盖 0.0%；8/8 首步离支撑；外推 13.6768 vs 池内 5.1884 | `.pool_staging/mbo_incomparability_staging/results/summary.json` |

**已证伪 / 失败预测（冻结工件，全部如实披露）**
| 预测 | 结果 | 工件 |
|---|---|---|
| CTC P5 强退化免疫 | 证伪（RAD51D 0.20 / RBM20 0.2655 / loc 0.49） | `ctc_v2_extended/results/summary.json` |
| RCPS P2 强信号面全信任 | 证伪（Ogden 序统计量交叉翻转，放弃 47.43%） | `.pool_staging/rcps_staging/results/summary.json` |
| ESM 规模严格单调 | 证伪（GCK 9.79→5.82，配对 p=0.0756） | `esm_scale_staging/results/summary.json` |
| 学习门控 P1（≤11）/P3（≤10） | 证伪（13/12），但坍缩为基率+eTIS 例外 | `learned_gate_staging/results/{summary,per_fold}.json` |
| RBM20 split 稳定性（35M S1） | 未达成（双 split null）→ 本征边界终局 | `rbm20_splice_35m_staging/` |
| 插入面保守度可预测 P1 | honest null（ρ=0.0143，p=0.4718，15 位点） | `ogden_insertion_v2_staging/results/summary.json` |
| HEK v2 10.54% 显著 | 被 v3 证伪为小样本上行波动（p=0.0444→0.062） | `HEK_N50_V2_20261130_evidence/summary.json`、v3 报告 |
| 关联优越性（n=10/14 成功规则） | 双双 False；n=18 反转 | 环二工件 |

**证据强度：中强。** 预注册-证伪纪律真实执行（8 项失败全部保留），这是方法轨审稿人最看重的品质。但「可预测性」的**正面**证据只有 q4 两面（2/3）与 eTIS 机制预审计；其余确认预测多为机械后果（v3.1 P1–P7 是规则的直接推论，非独立机制预测）。

**反证 / 未被证明的部分**
- q4 的 GCK「无预测力与其下降一致」是**事后一致性**，不是独立确认：8M 同面该诊断也失败（ρ=−0.076，p=0.549），即 GCK 上覆盖代理从未有过预测力。「覆盖好→收益可预测」只在 2/3 面成立，且是逐位置相关（81/49 位置），不是逐面部署预测。
- eTIS 机制预审计虽在冻结协议中，但 η²=0.972 的「下游 17nt 主导」是**终点方差分解**，不是因果证明；CNN 盲区与负迁移的因果链未被干预实验确立（论文未主张因果，措辞准确）。
- 1/√K 比值 2.159 与理论 2.236 偏差 3.5%——配对 CRN 前缀超集设计下可接受，但「≈√5」是近似陈述。
- 学习门控 P1/P3 证伪后，「规则简洁性可辩护」的论断依赖**计数解读**（+2 来自翻转刻意保守决策），而非学习门控真的更差——若换一个不奖励忽略退化保护的效用函数（如遗憾加权），结论可能反转。论文已披露该解读边界。

**是否过度主张：论文否；组会版 S12「这是机制，不只是方法」略强**——2/3 面的逐位置相关 + 1 个事后一致性，支撑「机制有预测性证据」，不足以支撑「机制已确立」。

**改写建议**：把「收益可预测」限定为「**在进化覆盖好的面上，逐位置规模收益可被覆盖代理预测（2/3 面确认）；覆盖无预测力的面规模无保证**」。组会版 S12 落点改为「机制给出了可检验的预测，并且被检验了——包括被证伪的部分」。

---

## 9. 环九：架构不可跨越本征极限（Cao 四架构）

**主张原文**
- 论文 §1：「No architecture we tested — k-mer MLP, additive ridge, transformer, evidential transformer — crosses a 10% material-benefit threshold there」；§3.5：「Architecture raises the ceiling where signal exists and changes no verdict where it does not.」
- 导师版 S2/S5；组会版 S14（「Cao 内源 TE 最好架构 2.20%，低于 10% 门槛，架构跨不过去」）。

**支撑实验现象（冻结数字 + 工件）**
- Cao 基因隔离 split（test 2,138/707 基因）架构梯：adapted_mlp **−0.0627%**、adapted_ridge **1.0260%**、transformer-MSE **1.5950%**、transformer-EDL **2.2006%**（p=0.0228，arch 运行）—— `.pool_staging/v11_round2/p1c_cao_adaptation_summary.json`、`.pool_staging/paper_v2_staging/arch/cao_pc3_summary.json`。
- 全池旧代理（test 14,269/4,628 基因，不同估计量）：0.3841% p=0.0898；HEK 0.0327%、muscle 0.1679% —— `p1a_cao_{pc3,hek,muscle}_summary.json`。
- 同架构在 Ogden 有信号处：transformer-EDL 40.2801% ≈ CNN 39.5124%（配对 p=0.6697）—— `arch/ogden_summary.json`。
- v3.1 主表 Cao 升级行 2.20% p=0.0208（5,000 次 bootstrap 重跑）与 arch 运行 p=0.0228（10,000 次）是**两个冻结评价**，均显著、均<10%。

**证据强度：中。** 「所测四架构在 Cao 上不过 10%」是冻结事实；「本征极限」是**范式相对**的归纳。

**反证 / 未被证明的部分**
- 只有 **4 个架构 × 1 个表面**；未测 UTR 专用语言模型（论文引用 [5] Chu 5'UTR LM 但未在 Cao 上评价）、未测微调范式。「架构不可跨越」不能推广到未测家族。
- 架构梯两级是**不同估计量**（全池 n=14,269 vs 基因隔离 n=2,138），非配对比较——论文已披露，但组会版「最好架构 2.20%」未带该限定。
- 「本征」的更强证据来自 RBM20（8M/35M/one-hot/k-mer 四表征双 split 全 null）与 GSE349290（表面自身 CNN 亦 null），但每面的模型族同样有限；论文 §3.5 的措辞「under the current data and frozen-embedding linear-head paradigm no robust cross-position tail signal exists」是准确的限定，§1 的「No architecture we tested」也带了 we tested。
- Cao EDL 2.20% 显著（p≈0.02）说明**信号非零**，只是远低于实质门槛；「本征极限」更准确的表述是「本征**低信噪比**」，不是「无信号」。

**是否过度主张：论文否（限定到位）；组会版「架构跨不过去」略过度**（未带「所测四架构」与「范式相对」限定）。

**改写建议**：统一为「**在所测架构与冻结嵌入线性头范式内，Cao/RBM20/GSE349290 的尾部信号不足以支撑实质收益；这是数据侧的信噪比边界，不是对一切模型的否定**」。若审稿人追问，补 UTR-LM 或微调对照（新冻结协议）是唯一加强路径。

---

## 10. 环十：10% 实质门槛的先验依据 + 随机基线是否过弱（用户质疑专节）

**用户质疑**：「相对遗憾降低≥10% 就算显著？要求这么低？」

**首先澄清口径（论文 §2.1 冻结定义）**：显著（significant）= CI 上界<0 ∧ p<0.05；实质（material）= 额外要求 rel≥10%。**10% 不是显著性门槛，是实质性门槛**；12/12 是显著性主张，其中只有 7 面≥10%。AAV9 0.81%、Cao 2.20%、GB1 3.42%、T-cell r2 6.82%、GCK 错义 9.79% 都显著但<10%，论文从未把它们主张为实质收益。用户质疑若指向「12/12 里混入了 0.81% 这种微小收益」，答案是：**是的，12/12 中有 5 面显著但非实质**，headline 应同时给出「7/12 实质」。

**10% 的先验依据（冻结溯源）**
- Cao 冻结协议成功规则明文：「relative_regret_reduction_pct >= 10.0 (pre-registered material magnitude; **the weakest positive V10 scenario is 17.7%**)」—— `.pool_staging/v11_downloads/v11_bundle/figures/p1a_cao_pc3_summary.json` `primary.pre_registered_success_rule`。
- 即 10% 锚定于项目历史最弱正场景（17.7%）之下，先于 17 面主程序冻结。**有先验、非 test 后择优**；但锚是项目内部的，无领域标准/外部基准支撑，本质是工程约定。
- 阈值敏感性（审计描述性重算）：≥9% → 8 实质（+GCK 错义 9.79）；≥5% → 10 面过线（但含 RBM20 8.36 ns 与 T-cell r2 6.82 弱显著）。「7 实质」计数对阈值在 9–10% 区间敏感（GCK 错义恰在边界）。

**随机基线是否过弱：是，且这是 headline 的结构性弱点**
- RandomN 定义（§2.1）：同一随机排列的第 0 行——即从 BoN 看到的同 16 个提案中随机挑 1 个。等预算设计成立（机会分量在配对 contrast 中抵消），但**任何非退化排序器都大概率胜随机**；胜 RandomN 不构成「门控有价值」的充分证据。
- 强基线证据现状：always-proxy/always-fallback/oracle/不确定性门的冻结对比**只在 v1 七面**（gate_baselines_summary.json）；17 面只有学习门控消融的机械计数基率（always-trust 12/17）；**12 部署面上没有任何强基线对比表**。本审计 §3 的重算填了这个缺口（描述性）：always-proxy 11/12 显著、7 实质，门控增量=eTIS 一面 − GB1 幅度代价。
- 多重性：17 面各自预注册、无跨面 FWER 校正。描述性敏感性：Bonferroni 0.05/17=0.00294 下，13 显著缩至 **7 面**（tcell r1、ogden、gfp、aav9、gba1、gck 错义、etis，p 均 0.0004；GCK 全池 p=0.0032 与 GB1 p=0.0036 恰好出局）。论文的辩护是「每面独立预注册」，这在方法轨可接受，但应主动披露 FWER 敏感性。

**证据强度：门槛先验=中（有冻结出处、无外部锚）；基线强度=弱（headline 相对弱基线）。**

**是否过度主张：headline 有过度风险。** 「12/12 部署面全显著（100%）」若被读成「门控保证部署成功」或「门控优于直接用代理」，均不成立：前者被 S1/S3 敏感性失败证伪（dev-only 门控挡不住弱信号转移失败与组成漂移），后者被 §3 策略对比限定。

**改写建议（本环是全文最需要的改写）**
1. headline 改为双数字：「**12/12 部署面显著（相对等预算随机），其中 7/12 实质（≥10%）；2 本征 null 正确弃权；2 显著面保守弃权（代价 8.65%/4.20%）；2 敏感性失败披露（S1/S3）**」。
2. 补 12 部署面强基线表（§3 审计重算可作为新冻结协议的起点），把门控价值主张从「选对」改为「拒绝有害/null + 退化保护」。
3. 10% 门槛保留但注明「项目内部先验锚（最弱历史正场景 17.7%），非领域标准」，并给 9%/5% 敏感性。
4. 主动披露跨面 FWER 敏感性（7/17）与「每面独立预注册」的辩护。
5. 对用户质疑的直接回答写入论文 limitation：「显著≠实质≠值得部署；12/12 中 5 面收益<10%，部署价值还取决于终点单位与实验成本，本文不主张跨面可比的部署效用」。

---

## 11. 措辞 / 披露问题清单（审计新发现）

1. **论文 eTIS「两臂 jitter 逐位不变」措辞与冻结件不符（中风险）**。§3.5c 原文「keyed 1e-10/1e-12 jitter leaves **both arms'** point estimates bit-identical」；冻结件 `.pool_staging/etis_staging/round3/summary.json` `jitter_point_sensitivity`：CNN 臂 baseline −24.062474 → jitter −24.063345（移动 8.7e-4 pp，两 eps 间相同），**只有被选 ridge 臂逐位不变**。上游报告 `ETIS_QUASIPROSPECTIVE_20261201.md:68` 措辞正确（「CNN −24.0633（两 eps 相同）、ridge 73.7474 逐位不变」）。选择不变性证书只覆盖被选臂（最小非零间隔 3.82e-4），CNN 臂点估计可微移。建议论文改为「the selected arm's point estimate is bit-identical; the CNN point estimate shifts by <0.001 pp (identical across eps)」。不影响任何结论，但「bit-identical」是可被逐字核验的强词。
2. **导师版「偏倚 +1.064」本地无冻结溯源（低风险）**。MAE 1.567 可溯源 V11 论文；+1.064 仅见于构建脚本硬编码，本地冻结 JSON 未找到对应字段（可能来自远端 v11 拟合诊断）。建议补溯源或删除。
3. **组会版 v2.2 系统性移除防御性披露（高风险，对该受众）**。构建报告明文「『回顾性/非盲测』等防御性表述不入 PPT」；实测组会版全文无「非盲」「回顾性」「S1」「S3」「13/14」字样，headline「12/12 全部显著收益（100%）」无 RandomN 限定、无敏感性失败。导师版 v2.3 则完整携带（S16/S23）。组会版作为内部汇报可接受简化，但**若该 deck 被用于任何对外/评审语境即构成过度主张**；且「100%」在 S1 口径下（legacy Cao 计入）不成立（13/14）。建议组会版至少加一行脚注「回顾性评价；显著性相对随机挑选；口径见论文」。
4. **导师版未写 13/14 计数（低风险）**。S16 有「S1 legacy Cao→部署但 null」定性披露，但无「若计入则 13/14、全显著不成立」的定量后果；论文与交接文档有。建议补。
5. **CI 偏态靶点（中风险，已披露但可被攻击）**。eTIS rel CI [39.03, 72.21] 不含点估计 73.75（Δ 亦在自身 CI 外）；GB1 Δ=−0.1171 在 CI [−0.955, −0.191] 外；random 臂 572.21>570.45。百分位簇 bootstrap 小簇偏态，论文/图报告已披露「原样呈现未修正」。审稿人可质疑区间覆盖率；建议新协议下用 BCa 或簇级置换复核（不改冻结件）。
6. **oracle 上界被退化污染（低风险，审计新发现）**。17 面 oracle 14 显著含 RBM20 id 伪影臂（12.94%）；论文未提供 17 面 oracle 对比故未受影响，但若按 §3 建议补表，必须剔除/标注该面。
7. **CTC fallback 正则化 dev 选择违反定理假设 (i)（中风险，论文已自认）**。§5「mild frozen-selector deviation; train-only rerun is future work」。严格审稿人可据此质疑 0.9 主张；建议升级为显式 limitation 并优先补 train-only 重跑。
8. **Cao EDL 两个 p 值（0.0208 vs 0.0228）（极低风险）**。分别来自 v3.1 重跑（5,000 bootstrap）与 arch 原始运行（10,000 bootstrap），均冻结、均显著；论文两处各引其一，未注明是两次评价。建议加半句说明以免被读作不一致。

---

## 12. 逐环裁决汇总表

| 环 | 主张 | 证据强度 | 过度主张？ | 核心改写 |
|---|---|---|---|---|
| 1 | 平均精度≠选择价值 | **强** | 否 | 组会版措辞微调（负相关案例） |
| 2 | 尾部（而非全局）决定选择价值 | 关联中强；**优越性已证伪** | 论文否；PPT 中风险 | 改为「互补可校准信号+校准纪律是活性成分」 |
| 3 | 门控选对更优臂 | 拒绝=强；**选对优越性=弱** | **是（高风险）** | 价值=拒绝与保护；补强基线表；量化 GB1 代价 |
| 4 | 校准纪律是活性成分 | 强（v1 七面负对照） | 否 | 限定口径；可选 17 面泄漏对照 |
| 5 | 退化伪影与修复 | **强** | 否 | 补检测器启发式限定 |
| 6 | conformal 证书 | 修正/负对照=强；**保障力=弱** | 论文否；组会版中风险 | 贡献=语义修正+样本复杂度刻画，非部署保证 |
| 7 | 外部泛化 | 面内强；类主张中（全非盲） | 论文否；PPT eTIS 措辞略过度 | 「回顾性外部证据+准前瞻拒绝」；负迁移带 ns |
| 8 | 可预测性 | 中强（纪律真实；正面 2/3） | 论文否；组会版略强 | q4 限定逐位置 2/3；GCK 是事后一致性 |
| 9 | 架构不可跨越本征极限 | 中（4 架构×1 面） | 论文否；组会版略过度 | 范式相对+所测家族限定 |
| 10 | 10% 门槛 / 随机基线 | 门槛先验中；**基线弱** | **headline 有过度风险** | 双数字 headline（12/12 显著、7/12 实质）+强基线表+FWER 敏感性 |

---

## 13. 遗留问题（本审计未做 / 不能做）

1. **未跑任何新实验**：17 面/12 部署面强基线对比表、簇级置换信号检验、BCa CI 复核、泄漏负对照 17 面重跑、CTC fallback train-only 重跑、UTR-LM Cao 对照——均需新冻结协议，本审计只给出描述性重算与优先级建议。
2. **「偏倚 +1.064」溯源**未在本地冻结件中找到；未登远端核查（只读审计范围控制），标记为待溯源。
3. **真正前瞻盲测**仍是结构性缺口，本审计确认其不可被任何事后加强替代；投稿前应在 cover letter 主动披露。
4. 组会版 v2.2 / 导师版 v2.3 晚于 HANDOVER_20261201 记录的 v2.1/v2.2；交接文档 §1 的 PPT 状态行未更新到这两版（主会话统筹项）。
5. 本审计的策略对比重算（§3/§10）是**描述性、只读冻结臂均值**，无新 bootstrap/无新检验；若论文采纳为正式表格，须以新冻结协议重跑并三轮复核。
6. 跨面 FWER 敏感性（7/17）与阈值敏感性（9%→8 实质）同为描述性重算，未做多重校正下的正式推断。

---

*审计者：独立叙事证据审计（只读）。三遍复核：R1≈120 项声明值对照、R2 91 项独立重算 0 失败、R3 72+19+4 项跨工件一致性（2 项表观失败已解释）。唯一新建文件：本报告。冻结工件零改动。*