# 学习门控 LOO 消融报告（Paper 1 · novelty A+ 动作）· 2026-12-01

> 子任务 A：学习门控（logistic 回归）vs 规则门控 RGS v3.1 / CTC-Gate v2 的 17 表面 leave-one-surface-out 消融。
> **预注册协议**：`checks/v11_methods/learned_gate_frozen_protocol.json`，SHA-256 `49847a7f1108515845f78202feaf446b134f8d6f5863036ff034b59da7fc6c2a`（计算前冻结；含一次**计算前**修订披露，见 §2）。
> 结果目录：远端 `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_learned_gate_v1/`；本地冻结副本 `.pool_staging/learned_gate_staging/`。
> 脚本：`checks/v11_methods/run_learned_gate.py`（主运行）、`cluster_structure_v1.py`（只读簇结构提取，与子任务 B 共享）、`verify_learned_gate_round2/3.py`（复核）。

---

## 1. 四问（预注册原文中译）

| 问 | 内容 |
|---|---|
| 失效点 | 规则门控是否最优**未知**。规则来自机制诊断（退化伪影、召回/遗憾双条件）；学习门控可能捕捉规则遗漏的非线性组合，也可能在 17 面元样本上过拟合。 |
| 问题独立性 | 门控设计是 Paper 1 的方法核心（RGS/CTC 即贡献本身）；规则 vs 学习的消融直接检验手工结构是否必要，独立于任何单面结果。 |
| 机制 | 学习门控 = L2 logistic 回归，特征仅 dev 可计算量（tail recall 差、BoN-16 regret 差、双退化标志、log10 dev 簇数），用其余 16 面的 dev 特征 + **冻结 test 更优臂标签**训练，LOO 预测留出面对。 |
| 可预测性 | 仅 16 个训练面、5 个特征，预期学习门控在小 dev 面更不稳、规则更稳；预注册为双向预测 P1/P2/P3，阴性结果（学习不优于规则）同样是有效结论（规则简洁性本身是发现）。 |

## 2. 诚实披露（引用本消融必须携带）

1. **跨表面元学习、非前瞻**：训练标签是其余 16 面**已冻结、早已见过**的 test 更优臂。LOO 只消除留出面的直接标签泄漏，不使比较成为前瞻盲测；RGS v3.1 本身也是事后诊断修订版。本消融是门控设计的描述性消融，不是 benchmark 主张。
2. **零新 test 评价**：全部标签、显著性、基线决策只读自冻结工件；输入哈希清单前后复验一致。
3. **RBM20 splice 的机械更优臂标签受 id 伪影污染**（冻结披露）：保留并打 artifact 标志，预注册排除敏感性分析。
4. **计算前协议修订**（freeze_history 留痕）：首次提取发现 TIE4 四面冻结 dev frame tsv 无 cluster 列；改为从源数据只读复现冻结 tie 审计 sha256 split（种子 20261250/20261251/20261253/20261256），并以冻结 dev frame id 序列 + test frame cluster 列做逐位锚点断言。修订发生在任何结果产出之前，协议重新冻结。
5. 特征取 **v3.1 冻结审计口径**（tie-robust recall）；例如 GSE349290 的 v3.1 审计双臂召回均为 0.0732（差 0），与 v11 旧口径 0.060/0.217 不同——本消融一律以 v3.1 冻结件为准。

## 3. 数据与设计

- **17 面**：16 面来自 `paper1_rgs_v3/v3_1/`（audit/gate_audit.json + results/{surface}.json + summary.json），eTIS 来自 `paper1_etis_quasiprospective_v1/results/`。
- **特征**（全部 dev 侧）：`recall_diff = frozen_recall_primary − frozen_recall_fallback`；`regret_diff = dev_regret_fallback − dev_regret_primary`（正=primary 优）；`deg_primary`、`deg_fallback`（0/1）；`log10_dev_clusters`（簇结构只读重建，程序见协议）。
- **标签**：`better_primary = (arms.blind_proxy.mean_regret < arms.fallback.mean_regret)`（eTIS：blind_frozen_bon vs ridge_bon）；断言无精确并列。臂显著性取冻结 contrasts（vs random）。
- **基线**：规则 v3.1 = summary `v31_trusts`（eTIS：gate_audit）；CTC v2 = ctc_gate_v2 7 面 `ctc_trusts` + ctc_v2_extended `ctc_v2_trusts`（gck_missense 取 **A 口径**；rbm20_loc、gck_missense_B 不入 17 面集合；eTIS：summary.ctc.trusts_primary）。
- **模型**：sklearn LogisticRegression（L2，lbfgs，max_iter=10000，tol=1e-10，确定性）；C ∈ {0.01, 0.1, 1, 10}；连续特征用**训练折**均值/标准差 z-score（std=0 置 0），二值标志原样；**内层 LOO**（16 训练面）选 C（内层选对数最大，平局取最小 C）；外层 LOO 17 折；P(trust)≥0.5 判信任。
- **锚点**：规则 v3.1 必须复现冻结 headline **11/17 选对、10/17 显著且选对**，且逐面 `selected_better_arm`/`significant_benefit` 与重算一致——主运行通过。

## 4. 主结果（冻结 `results/summary.json`）

| 门控 | 选对 /17 | 显著且选对 /17 |
|---|---|---|
| **学习门控 LOO** | **13** | **12** |
| 规则 RGS v3.1 | 11 | 10 |
| CTC-Gate v2 | **14** | **13** |
| always-trust primary（基率对照） | 12 | — |
| always-fallback（基率对照） | 5 | — |

**预注册预测（双向）**：P1（学习选对 ≤11）**证伪**（13）；P2（小 dev 子集学习 ≤ 规则）**确认**（5=5，子集=dev 簇数 < 中位数 67 的 7 面）；P3（学习显著且选对 ≤10）**证伪**（12）。

### 4.1 逐面决策表（冻结 `results/per_fold.json`；信任/选对）

| 表面 | dev 簇数 | 冻结更优臂 | 规则 v3.1 | CTC v2 | 学习 P(trust) | 学习 | 学习显著且选对 |
|---|---|---|---|---|---|---|---|
| defined_tcell_r1 | 4 | primary | Y/Y | Y/Y | 0.6961 | Y/Y | Y |
| defined_tcell_r2 | 4 | primary | Y/Y | Y/Y | 0.6894 | Y/Y | Y |
| defined_hepg2_r1 | 4 | primary | Y/Y | Y/Y | 0.6939 | Y/Y | Y |
| ogden | 828 | primary | Y/Y | Y/Y | 0.6979 | Y/Y | Y |
| n50_hek293t_r1 | 4 | fallback | N/Y | N/Y | 0.7557 | Y/N | N |
| cao_pc3 | 1157 | fallback | Y/N | Y/N | 0.7496 | Y/N | N |
| gse349290 | 157 | primary | N/N | N/N | 0.6853 | Y/Y | N |
| gse304851_gck（全池） | 67 | primary | N/N | Y/Y | 0.6876 | Y/Y | Y |
| scenario_gb1 | 25 | primary | N/N | Y/Y | 0.6705 | Y/Y | Y |
| scenario_gfp | 828 | primary | Y/Y | Y/Y | 0.6847 | Y/Y | Y |
| scenario_aav9 | 11130 | primary | Y/Y | Y/Y | 0.6873 | Y/Y | Y |
| cao_pc3_upgrade | 655 | fallback | Y/N | N/Y | 0.7502 | Y/N | N |
| gba1_esm | 80 | primary | Y/Y | Y/Y | 0.7027 | Y/Y | Y |
| rad51d_esm | 49 | primary | Y/Y | Y/Y | 0.6854 | Y/Y | Y |
| gck_missense_esm | 67 | primary | Y/Y | Y/Y | 0.6938 | Y/Y | Y |
| rbm20_splice_esm（伪影） | 15 | fallback | Y/N | Y/N | 0.7479 | Y/N | N |
| etis_tie | 754 | fallback | N/Y | N/Y | 0.0000 | N/Y | Y |

### 4.2 机制解读（本消融的核心发现）

**学习门控坍缩为"基率 + eTIS 例外"，没有学到规则遗漏的结构。**

- 17 折中 **16 折判信任 primary**，唯一拒绝是 eTIS（P=9.28e-6，由 regret_diff=−365.12 的极端 z-score 驱动——恰是规则与 CTC 也正确拒绝的负迁移面）。
- 所有折内层 CV 都选**最强正则 C=0.01**；其余 16 面 P(trust) 集中在 0.67–0.76，≈元样本基率 12/17=0.706；margin 与 log10 dev 簇数 Spearman ρ=−0.006（p=0.981），即概率几乎不随 dev 特征变化。
- 相对规则的 **+2 净选对**完全来自四个翻转：
  - **gse304851_gck 全池**：规则按预注册 P7 **刻意保守**拒绝退化 primary（最大并列组 0.950 不可校准）；学习门控信任退化臂拿到机械选对——这正是退化审计要防止的行为。
  - **scenario_gb1**：规则因 dev 代表性不足拒绝（冻结披露的选错臂面）；学习门控信任 primary 得分。
  - **gse349290**：规则正确拒绝（test 双臂均 null，blind 1.10% p=0.37）；机械更优臂=primary 但无收益主张，学习门控的"选对"无部署价值。
  - **n50_hek293t_r1**：规则正确拒绝（2.60% ns），学习门控误信任——**丢掉**一个正确拒绝。
- 即：机械选对计数**奖励忽略退化保护与保守拒绝**。RBM20 面学习门控与规则/CTC 一样信任 ESM 臂（机械标签本身被 id 伪影污染，三方同错，不构成区分证据）。
- **CTC v2 仍以 14/17、13/17 居首**；其唯一相对规则的实质差异面（cao_pc3_upgrade 拒绝、gck 全池/GB1 信任）与证书语义一致。
- 排除 RBM20 敏感性（/16）：学习 13、规则 11、CTC 14——结论不变。

**结论**：在 17 面元样本上，最小学习门控（线性 logit + 5 个 dev 特征）**不优于**证书门控 CTC v2，相对规则 v3.1 的原始计数优势可完全归因于翻转刻意保守决策；规则简洁性 + 退化审计 + 证书语义的组合仍是更可靠的设计。P1/P3 证伪如实记录，不做事后模型修改。

## 5. 三轮复核（0 失败）

| 轮次 | 实现 | 检查数 | 结果 |
|---|---|---|---|
| R1 主运行 | sklearn lbfgs 嵌套 LOO + 锚点 | 锚点 11/10 复现 + 逐面 summary 字段一致 | 通过 |
| R2 独立 | **scipy L-BFGS-B 惩罚 NLL 独立求解器** + 特征/标签/簇数从冻结件独立重解析（不 import 主脚本） | **109** | **0 失败**（逐折 C/决策精确一致，P 差 <1e-4；基率 12/5 复核） |
| R3 确定性+跨工件 | 主代码路径重跑逐字段相等 + CTC 决策独立重读 + dev-only 特征断言 + 清单/协议哈希守卫 | **40** | **0 失败** |

结果 JSON：`paper1_learned_gate_v1/results/round{2,3}_results.json`（本地副本同路径 staging）。

## 6. 产物路径

- 远端结果：`paper1_learned_gate_v1/{protocol/protocol_sha256.txt, cluster_structure.json, results/{features_labels,per_fold,summary,round2_results,round3_results}.json, input_manifest*.json}`
- 脚本（远端仓库 `checks/v11_methods/`）：`learned_gate_frozen_protocol.json`、`cluster_structure_v1.py`、`run_learned_gate.py`、`verify_learned_gate_round2.py`、`verify_learned_gate_round3.py`
- 本地 staging：`.pool_staging/learned_gate_staging/`（协议、脚本、results 副本）
- 本报告：`deliverables/reports/docs/LEARNED_GATE_ABLATION_20261201.md`

## 7. 局限与遗留

- 元样本仅 17 面、训练折 16 面；线性 logit 是最小学习器，**不能排除**更大元样本/更强学习器（含非线性）在未来超过规则——本消融只否定"当前 5 特征线性门控已遗漏可用结构"。
- 机械更优臂标签在退化/伪影面（GCK 全池、RBM20）本身不可靠；计数比较在这些面奖励错误行为，解读必须携带 §4.2。
- 学习门控无 abstain 选项（与规则/CTC 的二元信任/回退同构）；未测试带拒绝选项的三门控学习器（留作后续新协议）。
- 跨表面特征尺度异质（eTIS regret 差 −365 vs MRL 面 ~1）使 z-score 后 eTIS 成为唯一强信号面；这是元学习样本异质性的真实写照，未做事后归一化修改。
- 本消融**不改变**论文 V2.2 任何 headline；可作为 novelty 段落的支撑证据（"规则门控的简洁性是经验上可辩护的"）。