# 交换性理论注记 · 执行报告（Paper 1 · theory A+ 动作）· 2026-12-01

> 子任务 B：CTC conformal 证书在簇 split 协议下的成立条件、逐面违反审计（冻结工件只读）、簇级零模型 MC 验证。
> 理论注记正文：`deliverables/paper/EXCHANGEABILITY_NOTE_20261201.md`（独立件，候选附录 §12b；**原附录 §§1–13 含 §11b 逐字未动**，字节守卫核验）。
> 预注册：`exchangeability_note_frozen_protocol.json`（SHA `ff3ad5a0d3bd47d344372c9f09e5adf3d506d620fd14b282c9dbc01367e7f51e`）+ 计算前冻结的分数秩附录协议 `exchangeability_normrank_addendum_protocol.json`。
> 远端结果：`/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_exchangeability_note_v1/`；本地副本 `.pool_staging/exchangeability_staging/`。

---

## 1. 做了什么

1. **精确条件陈述**（注记 §2）：
   - **C0 规模口径**（本轮新发现）：冻结 CTC 用 dev 池原始秩对比 test 池秩，隐含 n_dev≈n_test；给出分数秩修正 V=rank/n（单调、不改门控决策）。
   - **C1 部署单元=簇**：簇单元（含规模）交换时簇级 conformal 直接适用 Lemma 4.1；m_cl≥19 才有有限证书（α_arm=0.05）。
   - **C2 行交换性**：簇效应为零或 dev/test 大小构成匹配时近似成立；不等大小构成下精英选择有规模偏倚，(E) 是建模近似。
   - **C3 加权 conformal**（Tibshirani et al. 2019）：协变量=簇大小、w(s)=p_test(s)/p_dev(s)、+∞ 点质量取 sup 权重（保守边际版）；需支撑包含；修大小偏移不修 C0。
2. **证明草图**（注记 §3）：C0 失效命题（覆盖≈(1−α)·n_dev/n_test）、簇级归约、分数秩 PIT 论证、加权秩均匀性（Tibshirani Thm 1）；明确不主张条件覆盖（Barber 2021 不可能性）。
3. **逐面审计**（只读）：17 面 dev/test 簇数、行数、规模分布、最大行份额、大小分布 TV 距离、支撑缺失数；TIE4 dev 帧无 cluster 列 → 只读复现冻结 tie 审计 sha256 split 并做逐位 id/cluster 锚点。
4. **MC 验证**（仅用簇规模剖面，零新 test 评价）：6 regime ×17 面 ×2000 次 + 分数秩附录 3 regime ×17 面 ×2000 次；独立随机流 SeedSequence(20261201/20261202+idx)。

## 2. 关键数字

### 2.1 审计（冻结工件只读）

- **C0 规模失配 4 面**：GB1 n_dev/n_test=0.263、GFP 0.088、AAV9 0.175、RBM20 0.786；eTIS 1.117（保守侧）。冻结佐证 `selected_t_over_n_test`：GB1 0.2349、GFP 0.0721、AAV9 0.0421。
- **C1 cap 平凡 11/17 面**（dev 簇数 4–157 → m_cl≤16<19）；有限簇级证书 6 面：ogden/cao_pc3/gfp/aav9/cao_pc3_upgrade/etis（注：gfp 有限但 test 仅 16 簇）。
- **C2 大小偏移**：TV 最高 GFP **1.000**（dev 多为单行突变组 vs test 16×1000 行簇）、GB1 0.309、eTIS 0.272；TIE4/HEK 0.000（4 池等大）。
- **C3 支撑缺失 8/17 面**（test 出现 dev 没有的簇大小值）→ 加权证书在这些面平凡（MC 中 support-fail 频率 1.0）。

### 2.2 MC（名义覆盖 q/(m+1)≈0.951–0.963；MC 误差尺度 0.0049）

| 发现 | 数字 |
|---|---|
| R1 i.i.d.+原始秩：规模失配面的覆盖崩塌 | GB1 **0.240**、GFP **0.092**、AAV9 **0.165**、RBM20 **0.737**（与命题 3.1 预测 (1−α)·n_dev/n_test 吻合）；其余面 0.928–0.980≈名义；eTIS 1.000（保守） |
| R2 匹配大小：行级证书全部恢复 | 17 面 0.944–0.963 |
| R3 观测大小+簇效应：行级 | GB1 0.386、GFP 0.163、AAV9 0.296（规模主导）；最小偏差 −0.788 |
| R3 加权 | 平均 \|偏差\| 0.1328→**0.0965**（Q3 确认），但**主要来自平凡化**（8 面 t=∞）；GB1/AAV9 加权≈原始（修不了 C0） |
| R3 簇级 | 11 面 cap→1.000；有限面中 upgrade 0.929（低于名义 0.025，规模依赖聚合噪声）、aav9 0.321（簇级同样有规模口径问题）；R2 匹配大小下 6 有限面全部近名义（0.951–0.967） |
| **N1 分数秩 i.i.d.（修正验证）** | **17 面全部 0.944–0.973≈名义**（NP1 确认） |
| N2 分数秩+簇效应+观测大小 | 平均 \|偏差\| **0.0063**（vs 原始秩 R3 的 0.1328；NP3 确认）→ 去掉 C0 后大小构成本身在此零模型下温和 |

### 2.3 预注册预测（双向、如实）

- Q1（R1/R2 全近名义）**证伪**——证伪点恰是 C0 发现（GB1/GFP/AAV9/RBM20）；R2 全过。
- Q2（观测大小存在欠覆盖）**确认**；Q3（加权降平均偏差）**确认**（携带平凡化限定）；Q4（匹配大小簇级有效）**确认**（有限面）；Q4b（簇级偏差 vs TV 关联）ρ=0.268 p=0.298 **不显著**（偏差被 cap/规模主导）。
- NP1/NP2/NP3 **全确认**。

## 3. 对论文的影响（限定性披露，非撤回）

1. 17 面门控决策与全部 headline 计数**不变**（t_p≤t_f 对归一化单调不变）。
2. 覆盖语义必须携带新限定：GB1/GFP/AAV9（及轻度 RBM20）的冻结原始秩 t 是 dev 尺度；Theorem 7.1 的边际覆盖主张按附录 A2 的等大理想化解读，部署到更大 test 池需重标度 t_test=t·n_test/n_dev（或分数秩），或直接引用已交付的 t/n_test 前缀份额。
3. 簇级证书 11/17 平凡是**样本复杂度陈述**（与 §11b RCPS 小 k 平行），非信号否定。
4. 加权 conformal 不是现成修复：精确大小支撑 8/17 面缺失；粗化大小 bin 或大小分层设计需另立冻结协议（未执行、不主张）。
5. eTIS 近平凡证书（t/n_test=0.968）原有披露不变，且其 n_dev>n_test 属保守侧。

## 4. 三轮复核

| 轮次 | 内容 | 检查数 | 结果 |
|---|---|---|---|
| R1 主运行 | 协议先冻结；清单前后一致；附录字节守卫；one-shot | 审计 17 面 + MC 6 regime + 附录 3 regime | 通过 |
| R2 独立 | 簇数组从原始冻结件独立 pandas 重提取（TIE4 逐位锚点复检）+ 审计统计独立公式重算 + **独立随机流**（default_rng(20261201+idx+500000)）+ rankdata 秩 + 独立加权分位数实现；覆盖容差 0.025、名义/整数精确 | **514** | **0 失败** |
| R3 确定性+跨工件 | 主 MC 与附录同种子重跑逐字段相等 + 从交付 npz 重算审计 + TV 直方图重算 + cap 交叉核对（m_cl<19⇒cap 频率 1）+ 协议/附录哈希守卫 + 附录字节守卫 | **168** | **0 失败** |

> R3 首跑因 TIE4/v1 面簇 npz 为 object dtype（pandas astype(str).to_numpy()）触发 allow_pickle=False 拒绝；修复 `cluster_structure_v1.py` 强制 unicode dtype 后重跑，**cluster_structure.json 逐字节不变**（哈希前后 diff 为空，A/B 输入清单守卫不受影响），R3 重跑 **168 项 0 失败**（`round3_results.json`）。另：本地文档数字保真审计 70 项 0 失败（三份 md 的全部引用数字↔冻结 JSON 逐条对照）。

## 5. 产物路径

- 理论注记：`deliverables/paper/EXCHANGEABILITY_NOTE_20261201.md`
- 本报告：`deliverables/reports/docs/EXCHANGEABILITY_NOTE_REPORT_20261201.md`
- 远端：`paper1_exchangeability_note_v1/{protocol/*.txt, cluster_structure.json, *_clusters.npz, results/{audit,mc_results,summary,normrank_addendum,round2_results,round3_results}.json, input_manifest*.json, mc_run.log, normrank_run.log, verify_r2.log, verify_r3.log}`
- 脚本（远端仓库 `checks/v11_methods/`）：`exchangeability_note_frozen_protocol.json`、`exchangeability_normrank_addendum_protocol.json`、`run_exchangeability_audit.py`、`run_exchangeability_normrank.py`、`verify_exchangeability_round2.py`、`verify_exchangeability_round3.py`（+ 共享 `cluster_structure_v1.py`）
- 本地 staging：`.pool_staging/exchangeability_staging/`

## 6. 遗留

- 分数秩/大小分层证书的**真实数据重评**需新冻结协议（本注记只做零模型 MC，不重评冻结 test）。
- 零模型 σ_b=1、ρ=0.5 是建模选择；真实簇内依赖可能更强，N2 的"温和"结论限于该零模型（注记 Remark 3.5 已披露）。
- 若主会话决定把注记并入附录作 §12b：需同步更新附录核验与 release index（本任务刻意不动附录，避免破坏既有字节守卫）。