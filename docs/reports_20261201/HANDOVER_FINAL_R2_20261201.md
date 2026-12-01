# 交接终版再更新（R2）+ 八维重评 · 交付报告（HANDOVER_FINAL_R2）· 2026-12-01

> 专属任务：【交接文档更新 + 八维 A+ 评估 · 终版 R2】。原地更新 `HANDOVER_20261201.md`（保留结构）与 `deliverables/reports/docs/EIGHT_DIMENSION_APLUS_ASSESSMENT_20261201.md`，同步到 **CTC v2.1 分数秩证书、学习门控 LOO 消融、附录 §12b、可复现 A+ 包、release v12.1、GitHub HEAD `234d0f3`、远端目录 90** 的最终状态；论文整合（任务口径"V2.3"）以 **V2.2 原地修订**方式由另一路进行中，如实标注。全部数字对照冻结 JSON 三轮复核 **≥700 项（实际 1429 项）0 失败**。
> 纪律遵守：不碰论文/图/PPT 及其源工件（只读引用）；远端仅只读 ssh/GitHub API 查询；本地非 git 仓库，无 git 写操作；并行任务产物只读同步，不代改、不钉移动中的哈希。

---

## 1. 做了什么

### 1.1 `HANDOVER_20261201.md`（原地 R2 更新）

- **状态总览**：新增 CTC v2.1（19/19 决策不变、trust 15/19、MC 部署覆盖 0.9495–0.9700、C0 四面负对照、725+475=1200 项 + 保真审计 586 项）、学习门控 LOO（13/12 vs 规则 11/10 vs CTC 14/13，坍缩为基率+eTIS 例外，P1/P3 证伪披露，109+40 项）、交换性注记→附录 §12b（C0–C3、cap 11/17、支撑失败 8/17、514+168 项、554 项×3 字节守卫）、可复现 A+ 包（env pin conda 156 行/pip 120 包、6 面数据脚本 dry-run 92 项、DATA_AVAILABILITY、312 项核验）、release v12.1（466 产物/1398 项哈希）、**导师版 PPT v2.2（23 页，17963 项校验 0 失败）**。
- **论文状态如实标注**：任务口径"V2.3"的整合实际以 **V2.2 原地修订**交付（版本号保持 2.2）；截至撰写 md 已含 CTC v2.1 分数秩语义、§3.3e 学习门控、§12b 指针，但另一路仍在编辑（sha 数分钟内两次变化）、修订版三轮核验尚未重跑完成——**不钉移动中的哈希，完成后引用最终 SHA**。现有 1578+131 项核验为修订前口径（sha `7261ac6a…`）。
- **Git**：GitHub=远端 HEAD `234d0f3`（CTC v2.1 commit），完全同步无 ahead、工作树干净；链 …→`54420bb`→`0c776b8`（学习门控+交换性）→`234d0f3`。
- **远端目录 87→90**：新增 `paper1_ctc_gate_v2_1`、`paper1_learned_gate_v1`、`paper1_exchangeability_note_v1`；快照 `remote_results_dirs_r2.txt`。
- **新增 §3.2c**（CTC v2.1 分数秩证书全节：决策等价、MC、C0 负对照、真实数据条件诊断、dev 覆盖口径区分、剩余限定）；§2 主张补 11/12（学习门控、证书条件精确化）；§3.5 消融表补学习门控/交换性行；§3.6 核验资产补 7 行；§4 补新脚本/A+ 包/staging；§5 可执行 A+ 动作全部标 ✅、剩余工作更新；§6 补 R2 坑约束（C0 分数秩语义、dev≠部署覆盖、条件诊断、学习门控计数解读、数据脚本纪律、许可如实、附录字节守卫）；§7/§8 更新。

### 1.2 `EIGHT_DIMENSION_APLUS_ASSESSMENT_20261201.md`（原地重评）

| 维度 | R1 | **R2** | 依据 |
|---|---|---|---|
| novelty | A | **A+** | 学习门控 LOO 关闭最后对照缺口（规则简洁性经验可辩护）+ 双可预测 + RCPS + C0 发现与修正 + tie-robust + MBO 实证 |
| rigor | A+ | **A+** | 六项证伪披露 + 计算前修订留痕×3 + 字节守卫 + 1200/554/312/1398 等计数级复核 |
| reproducibility | A | **A+** | env pin + 6 面数据脚本（dry-run 92）+ DATA_AVAILABILITY + release v12.1 466/1398 + git 全同步 + 确定性重建 |
| theory | A | **A+** | §12b C0–C3 精确条件/证明草图/17 面审计/零模型 MC + 分数秩修正真实冻结数据验证（1200 项）+ Barber 不可能性引用；剩余边界是定理级刻画 |
| significance | A− | **A−** | 被"无前瞻部署/湿实验 + 预印本未提交"结构性压住（不虚构） |
| clarity | A− | **A−** | 被 venue 未定/作者占位压住 |
| external validity | A | **A** | 被"全部非盲/同终点家族/无新家族前瞻复现"结构性压住 |
| presentation | A | **A** | v13.1 + PPT v2.1/v2.2（17963 项）；A+ 锁在 venue/元数据 |

**综合：4 维 A+、2 维 A、2 维 A−。** 明确分类：可执行 A+ 动作（env pin/数据脚本/交换性注记/学习门控/分数秩真实数据验证）已全部完成；significance/external validity 的 A+ 需真正前瞻盲测/新数据通道（结构性）；clarity/presentation 的 A+ 需 venue+元数据（用户人工项）。每维证据链=工件+核验轮数+冻结数字；缺口逐条可指认。

## 2. 关键数字（全部冻结 JSON 溯源，三轮复核）

- CTC v2.1：19/19 决策一致（17/17 子集）、trust 15/19、锚点偏差 0.0；MC 分数秩覆盖 0.9495–0.9700（名义 0.9507–0.9643，3MC 误差内）；C0 四面 ratio 0.2631/0.0881/0.1746/0.7857、原始秩 MC 崩塌 0.2370/0.0795/0.1670/0.7680；真实 test 覆盖 GB1 0.3913→0.9759、GFP 0.3738→0.9975、AAV9 0.3082→0.9210、RBM20 0.8333→0.9333（条件性）；725+475=1200、保真 586。
- 学习门控：13/12 vs 11/10 vs 14/13；基率 12/5；16/17 折信任、eTIS P=9.28e-6、C=0.01 全选、ρ=−0.006 p=0.981；小 dev 子集 5=5；排除 RBM20 /16：13/11/14；P1/P3 证伪、P2 确认；109+40。
- 交换性：C0 原始秩 MC 0.240/0.092/0.165/0.737；N1 0.944–0.973；N2 0.0063 vs 0.1328；Q3 0.1328→0.0965；Q2 −0.788；Q4b ρ=0.268 p=0.298；cap 11/17、支撑 8/17、TV GFP 1.000；514+168。
- 附录：§12b 554 项×3（输出 sha `f3ccfe2a…`）、§11b 111×3、原证明核验逐字节 `ef92d3c4…`；附录 SHA `299af134…`。
- 可复现包：312（174+77+61）、dry-run 6/6 面 92、audit-local 83、manifest 17 件/92,974 字节、远端 12 raw 哈希；env：Python 3.10.22、torch 2.7.1+cu128、cuDNN 90701、RTX 5090 sm_120、driver 595.84/CUDA 13.2。
- release v12.1：466 产物/33,988,689 字节/1398 项哈希 0 失败。
- PPT v2.2：23 页/17963 项 0 失败；组会 v2.1 维持（14 页/58 项）。
- Git `234d0f3` 同步；远端 90 目录。
- 既有 headline 不变：17 面 13/11/10/7、CTC 11/13、RCPS 9/18 vs 15/18、外部三面、eTIS 73.75%/−24.06%、插入 11.92%/14.83%、MBO 0/33/0/40。

## 3. 三轮数字复核（本任务 R2，1429 项 0 失败）

脚本：`.pool_staging/handover_staging/verify_handover_assessment.py`（R2 扩展）。

| 轮 | 独立路径 | 项数 | 结果 |
|---|---|---|---|
| R1 | 声明值↔冻结 summary/协议/核验 JSON（17 面主表逐格 + CTC v2.1/学习门控/交换性/§12b/可复现包/release v12.1 全字段 + git 快照 + V2.3 状态守卫） | **501** | 0 失败 |
| R2 | 独立重算：17 面计数、CTC v2.1 Fraction 决策等价 + MC 范围 + P3 方向、学习门控逐折计数、交换性 cap/支撑/N1 从 audit 重推、manifest  recount、RCPS/35M/eTIS/插入/MBO/HEK SE/q4 scipy | **194** | 0 失败 |
| R3 | 跨工件：round_trip TSV、**release v12.1 466 项存在性 + 逐文件 SHA 复验（动态 diverge 集合，全部属已知合法改写）**、核验 JSON 计数、12 图 SHA、PPT v2.1/v2.2、90 目录完整性、披露守卫（C0 负对照/dev≠部署/条件诊断/学习计数解读/许可如实）、路径存在性 | **734** | 0 失败 |

结果 JSON：`deliverables/reports/docs/HANDOVER_ASSESSMENT_VERIFICATION_20261201_ROUND{1,2,3}.json`（含两份文档 SHA-256 与 diverge 清单）。

**过程中发现并如实处理的问题**：
1. **论文整合是移动目标**：另一路以 V2.2 原地修订交付（无独立 V2_3 文件），撰写期间 md sha 两次变化（4e8db51a→50452b87）、修订核验未重跑——文档不钉移动哈希，标注"完成后引用最终 SHA"。
2. **release v12.1 diverge 动态化**：索引后合法改写包括附录 §12b、论文 md/pdf/渲染器（并行修订）、本任务 6 文件；核验脚本改为"diverge ⊆ 已知合法集合 + 其余逐位吻合"，不掩盖、不误报。
3. mc_cross rows 为 dict 结构、repro 核验 JSON 用 `pass` 键、AS 措辞与正则锚点——均为脚本适配，非文档数字错误。

## 4. 产物路径

| 产物 | 路径 |
|---|---|
| 交接 R2 | `HANDOVER_20261201.md`（根目录，原地更新） |
| 八维评估 R2 | `deliverables/reports/docs/EIGHT_DIMENSION_APLUS_ASSESSMENT_20261201.md`（原地更新） |
| 本报告 | `deliverables/reports/docs/HANDOVER_FINAL_R2_20261201.md` |
| 核验脚本 | `.pool_staging/handover_staging/verify_handover_assessment.py` |
| 三轮核验 JSON | `deliverables/reports/docs/HANDOVER_ASSESSMENT_VERIFICATION_20261201_ROUND{1,2,3}.json` |
| git/远端 R2 快照 | `.pool_staging/handover_staging/{git_state_r2.json, remote_results_dirs_r2.txt}` |

## 5. 遗留问题

1. **论文 V2.2 原地修订（任务口径 V2.3）仍在进行**：待另一路完成 + 三轮核验重跑后，主会话引用最终 SHA 更新交接 §1 与数字权威源；本报告与两份文档的数字以修订前冻结口径 + 新实验冻结件为准（headline 计数不受修订影响，19/19 决策不变）。
2. **用户人工项**：作者/单位/COI/许可/venue/DOI/正式模板排版。
3. **结构性缺口**：真正前瞻盲测/新数据通道/湿实验——significance 与 external validity 的 A+ 被其压住，不能由事后分析替代。
4. **主会话待办**：release index 刷新（收录 §12b、A+ 包、PPT v2.2、终版文档与修订后论文）；A+ 包 git 收录；DATA_AVAILABILITY 按 venue 并入论文；组会版 PPT 如需新节则同步；Fig3e/Fig1b 目视抽查。
5. 仍开放研究动作（不阻塞当前评级）：C1/C2 修复新协议、检测器有限样本理论、GB1/Cao dev 代表性、GCK 退化分级、HEK 600+ 种子、CTC fallback train-only、三门控学习器/更大元样本。
6. 本任务未触碰论文/图/PPT 文件；远端零写入；本地无 git 操作。