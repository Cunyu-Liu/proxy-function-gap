# Release v12.6 · HANDOVER 终版 R6 刷新报告 · 2026-12-02

> 任务：① `HANDOVER_20261201.md` 原地 R6 更新（双数字 headline + 门控价值 + 强基线事实 + 本轮工件状态 + 叙事修正记录 + 版式口径 + git 口径）；② 新建 `release_index_v12_6.json`（修复 v12.5 后全部合法 diverge + 收录本轮新产物，历史索引保留）；③ 本报告。
> 纪律：全部数字溯源冻结件（gate_increment / rgs_v3_2_abstain / rgs_v31 / etis / learned_gate / ctc_gate_v2_1 / dev_stats / Cao 冻结协议 + 各核验 JSON 与成品哈希实测）；复核 ≥3 遍；**不碰论文/图/PPT 正文（只读引用）**；不连远端；本地非 git 仓库，跳过 git 操作。
> 性质：交接文档与发布索引刷新，零科学数字改动、零新 test 评价。

---

## 1. HANDOVER_20261201.md 原地 R6 更新内容

文件保持同名原地更新（标题改「终版 R6（2026-12-02 原地更新）」），R4/R5 增补保留作历史 lineage。改动清单：

1. **headline 改双数字**：『**12/12 部署面显著（vs 等预算 RandomN，弱基线）、7/12 实质（≥10%）**』；显著=冻结 CI 排除 0 ∧ p<0.05；实质=rel≥10%（项目内部先验锚，非外部标准）；12/12 中 5 面显著但<10%，显著≠实质≠值得部署。旧「12/12 全部显著收益（100%）」口径废止（正文仅保留于历史/禁词说明语境）。
2. **门控价值改写**：**oracle 匹配 10/12 + 拒有害臂（eTIS −24.06% ns→+73.75%，Δ=−559.678 p=0.0004）+ 退化保护（GCK 全池 id 伪影扰动翻转）**；不得写成压倒盲策略的超级策略。
3. **新增强基线事实（gate_increment，协议 `0393ae21…4d57`，52 输入哈希，919 项复核）**：胜 always-fallback **5/12**（T-cell r1/Ogden/GFP/AAV9/GBA1）、胜 always-proxy **1/12**（eTIS）、**显著差于 always-proxy 1/12（GB1 Δ=+1.053 [+0.460,+1.457] p=0.0008，代价 30.77pp = proxy 34.19% vs 回退 3.42%，扰动稳定=真实选错）**、显著差于 always-fallback 0/12、**4 面胜 RandomN 显著但胜 always-fallback ns**（T-cell r2 p=0.0752 / HepG2 p=0.0532 / RAD51D p=0.1084 / GCK 错义 p=0.2915）、同时显著胜两盲 **0/12（结构性，两臂选择器定义性质）**、oracle 差距显著 1/12、第二处选错 Cao EDL +0.123 ns、不确定性门 8/16 有定义且 8/8 坍缩为 always-fallback（gated 显著胜 3/8）、**P1 未达成 5/10、P6 证伪判据成立**。新增 **§3.1d 强基线增量 12 面表**（逐格冻结 per_surface.json）+ headline 强基线 bullet + §2 主张 14。
4. **状态总览补本轮工件**：论文 **V2.5**（md SHA `66f2846a2ecd27f12540d10e337a370cbff782280dc1f6296889f929210dced7` / pdf SHA `6f0d6e6350ee3ff40a66c05d412b039a7dd4245a82b7d2a4599724177483c9b8`，**3901 项核验 0 失败**=原 3080 保留重跑+V2.5 补充 821=170+544+107）；导师 PPT **v2.4（27 页）**、组会 PPT **v2.3（16 页，恢复回顾性/非盲测披露）**（静态 9725 项×3 + 渲染级 863/242 行全过；pptx SHA `a6658af7…`/`ca929ee5…`）；图 **v13.3**（Figure1 覆写 + **Figure5_gate_increment** 九件，722 项=396+154+172）；**gate_increment 强基线审计**与**叙事逐环证据审计**两条新状态行；中间批 PPT v2.3/v2.2（20261201）与 v13.2 图降为历史行；release index 状态行更新 v12.6（900 项）。
5. **叙事修正记录（新 §1b，九条）**：tail 优越→**关联-only**（n=10/14 成功规则双 False、n=18 反转 Williams p=0.88；活性成分=校准纪律+退化鲁棒；拟合通道 3/12：GFP R²=0.179/RAD51D ρ²=0.102/eTIS ridge R²=0.142）；**选对臂降级**（11/17 < always-trust 基率 12/17，仅 sanity check）；**10% 内部锚**（Cao 冻结协议「最弱历史正场景 17.7%」之下）；**FWER 7/17**（Bonferroni 0.05/17=0.00294，GCK 全池 0.0032/GB1 0.0036 出局）；**CTC 假设(i)**（fallback dev 选正则=显式未修复假设违反，train-only 重跑列 future work）；**oracle 伪影污染**（17 面口径上界含 RBM20 伪影臂，12 部署面口径干净）；**证书前缀 13/19>80%**（信息量前缀 GB1 0.235/GFP 0.072/AAV9 0.042/Ogden 0.552）；eTIS jitter 措辞修正（仅 ridge 逐位不变，CNN −24.0625→−24.0633）；弃权→回退操作默认需逐面审计（RBM20 落在 id 伪影臂）；组会版恢复披露。§6 同步新增 R6 引用纪律九条。
6. **版式口径**：§4/§5 更新为 **6.2pt 压缩 preprint 披露**（BODY_SIZE 6.2、行高 1.02、段距 0.0015、表 6.6pt/0.0108、wrap 128 不变；总 10 页/References 第 9 页/0 溢出；旧 7.0pt（V2.4）口径作废；venue 模板重排后本压缩口径作废）。
7. **Git/GitHub 口径**：**HEAD = `ec9ca3d`（主会话推送口径）+ 本轮待推送**（gate_increment 5 文件远端已 add 未 commit；本地本轮新产物待主会话 commit+push 后更新 HEAD）；本地非 git 仓库事实保留。
8. **其余同步**：远端目录清单注记新增 `paper1_gate_increment_v1/`（R3 快照口径 95+1=96，本轮不连远端无新 ls）；§3.6 核验资产表补 V2.5/v13.3/decks/gate_increment/叙事审计/v12.6/R6 复核行；§5 遗留项更新（release 刷新已完成、NeurIPS 包 SHA pin 与 git 推送待主会话）；§7 下一步、§8 R6 复核记录。

## 2. Release index v12.6（新建，历史保留）

- **文件**：`deliverables/paper/release_index_v12_6.json`（release `proxy_function_gap_v12_6_narrative_fix`，supersedes v12.5，`DRAFT_NOT_SUBMITTED`）；构建脚本 `build_release_index_v12_6.py`（继承 v12.5→…→v12 清单链）。
- **规模**：**900 项产物** = v12.5 全部 **801** 项 + 本轮新增 **99** 项；v12–v12.5 索引/核验/脚本全部原样保留作历史 lineage。
- **diverge 修复（18 件，建索引前对 v12.5 逐文件 hashlib 实测）**：
  - 论文 V2.5：`PAPER1_RGS_METHODS_V2_2_20261201.md/.pdf`（2）+ `.pool_staging/paper_v22_staging/render_v22_pdf.py`（1）+ 12 个既有论文核验 JSON 重跑刷新（V2.2 ×3、MBO ×3、V2.3 ×3、V2.4 ×3，SHA pin 已同步 66f2846a/6f0d6e63）；
  - 图 v13.3：`Figure1_rgs_v3_multisurface.{pdf,png,svg}`（3）。
  - 其余 783 项与 v12.5 逐位吻合（0 意外 diverge、0 缺失）。
- **本轮新增 99 项（按类）**：gate_increment staging 协议/四脚本/五结果 JSON（10）；GATE_INCREMENT_AUDIT + NARRATIVE_EVIDENCE_AUDIT 报告（2）；论文 V2.5 报告+补充核验脚本+三轮核验 JSON（5）；图 v13.3 构建/校验脚本、Figure5 三格式、plot_data、source_manifest、三轮核验+基线守卫、报告（14）+ gate_increment source_data 字节一致副本（2，经继承 glob 收录）；导师 PPT v2.4 pptx/构建/渲染核验+渲染证据 PDF+27 PNG+fonts.conf（32）；组会 PPT v2.3 同套 16 PNG（21）；两版共享静态/渲染校验脚本+静态核验 JSON+DECKS 报告（4）；HANDOVER R6 复核脚本+三轮核验 JSON+本报告（5）；v12.5 lineage 索引/核验/构建/校验（4）。
- **source 注记更新**：论文 md/pdf/渲染器、HANDOVER、Figure1 三件、12 个刷新核验 JSON 的 source 字段改写为 V2.5/R6/v13.3 口径（科学数字零改动声明随注记携带）。

## 3. 三轮独立哈希核验（0 diverge）

脚本 `deliverables/paper/verify_release_index_v12_6.py`，结果 `release_index_v12_6_verification.json`：

| 轮 | 实现 | 检查数 | 失败 |
|---|---|---|---|
| R1 | hashlib.sha256（Python stdlib） | 900 | 0 |
| R2 | shasum -a 256（外部二进制） | 900 | 0 |
| R3 | openssl dgst -sha256（外部二进制） | 900 | 0 |
| 跨轮 | 三路径逐文件一致 + 与索引一致 | 900 | 0 |

合计 **3600 项检查 0 失败**；每轮记录索引自哈希；无重复路径、无空 source、无缺失文件。

## 4. HANDOVER R6 数字三轮复核（0 失败）

脚本 `.pool_staging/handover_staging/verify_handover_r6.py`（确定性输出，无时间戳），结果 `deliverables/reports/docs/HANDOVER_R6_VERIFICATION_20261202_ROUND{1,2,3}.json`：

| 轮 | 内容 | 检查数 | 失败 |
|---|---|---|---|
| R1 | 声明值↔冻结件：gate_increment 聚合/预测/协议 SHA、GB1 Δ/CI/p/pp、4 面 ns p、eTIS Δ、v3.2 部署/弃权/代价、论文与 PPT 成品哈希、渲染器 BODY_SIZE=6.2、3901/9725/722/919 核验计数、27/16 页与 863/242 行 | 102 | 0 |
| R2 | 独立重算：12 部署面 rel% 与三组配对差由臂均值重推、显著旗标由 CI+p 重推、oracle argmin 重推、计数 5/1/1/0/10/0、GB1 30.765580514710017pp、实质 7 面集合、12/12 全显著重推、FWER 13→7/17、基率 12/17、13/19 前缀、拟合通道 3/12、内部锚 17.7% 字符串、eTIS jitter 位移<0.001pp 且 ridge 逐位不变、v3.2↔gate_increment 逐面 rel/p 一致 | 186 | 0 |
| R3 | 跨工件：10 件关键产物 hashlib/shasum/openssl 三路径一致（md/pdf/两 pptx/Figure1×3/Figure5×3）、staging↔source_data 字节一致、v3.2↔gate_increment 部署集合/臂身份、HANDOVER R6 披露守卫 44 条（双数字/强基线/叙事修正/6.2pt/ec9ca3d 待推送/禁旧 headline）、release v12.6 索引与核验 all_pass、HANDOVER 条目哈希现行一致、五报告+gate_increment staging+Figure5 入索引、v12.5 历史保留 | 89 | 0 |

合计 **377 项 0 失败**；全套复跑第二遍输出逐字节一致（确定性守卫）。

## 5. 关键数字冻结溯源（本轮引用全部数字）

| 数字 | 冻结源 |
|---|---|
| 12/12 显著、7/12 实质、4 弃权、代价 8.65/4.20、S1 13/14 | `.pool_staging/rgs_v3_2_abstain_staging/results/summary.json`（rows 逐行重推） |
| oracle 10/12、5/12、1/12、1/12 差、0/12、ns4 p、GB1 +1.053/30.77pp、P1 5/10、不确定性门 8/8 坍缩 3/8 | `.pool_staging/gate_increment_staging/results/{summary,per_surface}.json`（协议 `0393ae21893c942866807afa12d1f7ceb996717fb2e93c14cd21c04a075d4d57`） |
| FWER 7/17、13/17 显著 | `.pool_staging/rgs_v31_staging/results/summary.json` 逐面 p + `.pool_staging/etis_staging/round3/summary.json`（Bonferroni 0.05/17 独立重算） |
| 基率 12/17 | `.pool_staging/learned_gate_staging/results/per_fold.json` better_primary 计数 |
| 13/19 前缀>80% | `.pool_staging/ctc_gate_v2_1_staging/results/summary.json` 选中臂 t/n_test 重算 |
| 拟合通道 0.179/0.102/0.142 | `.pool_staging/rgs_v3_2_abstain_staging/results/dev_stats.json` |
| 10% 内部锚 17.7% | `.pool_staging/v11_downloads/v11_bundle/figures/p1a_cao_pc3_summary.json` primary.pre_registered_success_rule |
| eTIS jitter −24.0625→−24.0633、ridge 逐位不变 | `.pool_staging/etis_staging/round3/summary.json` jitter_point_sensitivity |
| 论文 md/pdf SHA、3901 项 | 成品实测哈希 + 15 个核验 JSON（12 旧+3 新）计数求和 |
| PPT SHA、9725×3、27/16 页 | 成品实测哈希 + `decks_v2_4_v2_3_20261202_verification.json` + 两份 render_verification.json |
| 图 722 项、Figure2/3/4 字节不变 | `deliverables/figures/v13/verification/v13_3_round{1,2,3}_results.json` + `v13_3_baseline_figure234.json` |

## 6. 遗留问题（本任务未做 / 不能做）

1. **NeurIPS 包/checklist SHA pin 仍为 V2.4 口径**（`071f05d7…`/`c128b870…`）：包内 tex/pdf/README/checklist/声明需主会话按 V2.5 重建重排并重跑包核验与 529 项 checklist 核验；本任务边界（不碰论文/图/PPT 正文之外的投稿包）未触碰。
2. **git commit+push 待主会话**：gate_increment 5 文件（远端已 add）+ 本轮本地全部新产物；推送后更新 HANDOVER §1 Git 节 HEAD（当前写 `ec9ca3d`+本轮待推送口径）。注：gate_increment 审计时点远端工作仓库 HEAD 记录为 `830d216`，与 GitHub `ec9ca3d` 的先后关系以主会话实测为准。
3. **6.2pt 压缩版式**为满足 10 页约束的 preprint 口径，venue 模板重排后作废；核验脚本钉死恰 10 页，恢复 7.0pt 需删减非钉死 prose 或放宽页数约束。
4. **结构性缺口不变**：真正前瞻盲测/新数据通道是唯一能补齐外部效度的动作；BCa/簇级置换 CI 复核、CTC fallback train-only 重跑、17 面泄漏负对照、GB1/Cao dev 代表性修复、C1/C2 修复均需新冻结协议，本轮零新实验。
5. **强基线计数性质**：gate_increment 是回顾性审计的描述性/冻结 contrast 结果（零新 test），论文已采纳为 §3.1c 正式表格并带全部限定；若审稿要求前瞻确认须新协议。
6. 本任务未触碰论文/图/PPT 正文与任何冻结工件（只读引用）；未连远端；本地非 git 仓库，无 git 操作。

---

*执行：release v12.6 + HANDOVER R6 刷新子任务。索引 900 项三路径 3600 项检查 0 diverge；R6 数字三轮 377 项 0 失败；历史索引 v12–v12.5 全保留。*