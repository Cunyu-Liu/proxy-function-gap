# Spike-in 信号回收审计（48h 清单①）· 2026-12-04/05

**目的**：区分边界面 null 是"本征无信号"(RC1) 还是"管线/表征盲点"(RC7)。方法：向边界面测试池注入源家族已测强效应变体（spike-in，带真实标签，披露非盲），检验冻结评价管线能否回收（选中+regret 降）。协议先冻结；v2 为裁决层修订（冻结 v1 工件之上，不回填 headline）。

**远端**：`/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_spike_in_recovery_v1/`（results/summary_v2.json、results_v2_verdicts.json、verification_round2.json、逐面 results_/score_audit_/spike_scores_）。

## 关键裁决（summary_v2 / results_v2_verdicts）

| 表面 | v2 裁决 | 含义 |
|---|---|---|
| gse349290 | **RECOVERED** | 管线完好；spike-in 被回收（primary contrast Δ=−1.261, p=0.0002, rel 15.17%）→ 该面 null = **本征弱信号** |
| hek | **RECOVERED** | 管线完好 → 本征弱信号（与 v4 种子噪声结论一致） |
| rbm20_splice | **SCORING_BLINDSPOT** | **表征/打分盲点**（非本征 null）：ESM 对剪接终点无跨位置判别力 → 换表征可能修复，属可修根因 |
| cao_pc3 | **MIXED_INCONCLUSIVE / 臂特异盲点** | primary=transformer_edl 回收失败，但 transformer_mse / frozen_incumbent 可回收 → **EDL 头特异盲点**，评价机器完好 |

## 方法学发现（criterion_validity_finding）

v1 联合判据（S1 top-tier 条件选择率≥0.80 AND S2 regret 回收）**被两个正对照证伪为健康判别器**：已知-good 管线（headline 锚点逐位复现）S1 差一个数量级但 S2 通过。原因：实测标签极端尾部在 proxy 分数中仅弱富集（中位百分位≈0.54–0.56），与项目冻结结论"tail recall≈0.3–0.4 且 tail recall≠选择效用"一致；BoN-16 regret 降靠**整体排序质量（避开低标签行）**而非集中于精确 top-k 标签行。**S1/S3 降为描述性诊断，S2（regret 回收）为有效判别器。**

## 对根因树/路线的影响

- RC1（本征 null）确认于 GSE/HEK；**RC7/表征盲点确认于 RBM20（打分）与 Cao（EDL 臂）**——这两面不是"科学上不可做"，而是"当前表征/臂不对"，属可修根因（换表征/换臂），但须新冻结协议、不得回填 headline。
- 再次独立佐证"精度/召回≠选择效用"（R11 B 加性核 Spearman 最高但 utility 最低的同构现象）。
- 不改变 12/12 / 7/12 / 聚合符号检验结论；spike-in 为诊断层，非 headline。

## 复核与遗留

- verification_round2.json 存在；round3 与本地 commit 由主会话统筹（agent 超时中断于收尾）。
- 局限：回顾性、非盲、跨 assay 转移假设、裁决相对所测冻结臂；spike-in 标签来自源测量（披露）。
- 下一步：RBM20 换表征（如剪接特异特征/更大 ESM/结构）与 Cao 换臂（mse 头）作为**独立新批次**候选，须新协议+整组未见替换验证，不在本面调参。