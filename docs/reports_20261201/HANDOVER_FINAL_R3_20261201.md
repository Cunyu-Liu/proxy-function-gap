# 交接终版再更新（R3）+ 八维重评 · 交付报告（HANDOVER_FINAL_R3）· 2026-12-01

> 专属任务：【交接文档更新 + 八维 A+ 评估 · 终版 R3】。原地更新 `HANDOVER_20261201.md`（保留结构）与 `deliverables/reports/docs/EIGHT_DIMENSION_APLUS_ASSESSMENT_20261201.md`，同步到 **RGS v3.2 弃权门控（12/12 部署面全显著）、论文 V2.4 批次定稿（3080 项）、图 v13.2（540 项）、HEK v4/RBM20 v2/35M/GSE349290 v2、GitHub HEAD `8d9653a`、远端目录 95、release v12.2（616 产物）**。全部数字对照冻结 JSON 三轮复核 **≥700 项（实际 1714 项）0 失败**。
> 纪律遵守：不碰论文/图/PPT 及其源工件（只读引用）；远端仅只读 ssh/GitHub API 查询；本地非 git 仓库，无 git 写操作。

---

## 1. 做了什么

### 1.1 `HANDOVER_20261201.md`（原地 R3 更新）

- **Headline 换 v3.2 弃权门控**：16 候选部署面 → **12 部署、12/12 全部显著（100%）**；**4 弃权**——GSE349290/RBM20 剪接**正确弃权**（本征 null），GCK 全池（4.20% p=0.0032）/HEK v4（8.65% p=0.0004）**保守代价如实披露**；goal_met=True、P1–P7 全中；**两项敏感性失败披露**（S1 legacy Cao 计入则 **13/14**、S3 RBM20 v2 组成漂移部署但 null）；规则=退化审计先行→精确超几何尾部检验（双 tie 口径合取 + Bonferroni）或 R²/ρ²≥0.05 地板→可行性帽；回顾性非盲测零新 test 评价；17 面 v3.1 诊断主表与 13/17 计数不变。
- **状态补全**：论文 **V2.4 批次定稿**（V2.2 文件原地修订，md SHA `c3abff73…`、PDF `f58912e0…` 10 页 7.0pt，**3080 项=2178+902**）；图 **v13.2**（Figure1 面板 d 分区 + Figure3e RBM20 终局小注，Figure2/4 字节不变，540 项）；**HEK v4**（K=1000 配对 CRN，8.65% p=0.0004、次 p=0.0012，SE 0.308→0.143≈√5，51+100 项）；**RBM20 v2**（−2.77% p=0.972、R²=−0.499，split 组成依赖，46+48 项）+ **35M 终局**（双 split null 5.51%/−1.25%，S1 未达成→本征边界不再尝试，170+167 项）；**GSE349290 v2**（CNN 0.75% p=0.442 三臂 null，57+15 项）；release **v12.2（616 产物）**。
- **Git**：HEAD `8d9653a`（GitHub=远端，同步无 ahead，工作树干净）；链 …→`5556a3c`（终稿同步）→`b665147`（HEK v4）→`297846e`（RBM20 v2）→`67aeb94`（35M）→`8d9653a`（v3.2）。
- **远端目录 90→95**（+5：hek_n50_v4/rbm20_splice_v2/rbm20_splice_35m/gse349290_v2/rgs_v3_2_abstain；任务文本"+4"实为 +5，按实测记录）；快照 `remote_results_dirs_r3.txt`。
- 新增 **§3.1c 部署/弃权分区节**（12 部署面数字、4 弃权机制、S1–S4 敏感性、口径四条、面级≠臂级）；§2 主张 13（弃权是正结果/可证对偶）；§3.4 边界表更新（HEK v4/RBM20 终局/GSE v2）；§3.6 核验资产 +8 行；§4 新脚本/staging；§5 剩余工作（"所有部署面显著"已诚实达成；Cao/HEK 口径决策权主会话，两口径冻结不得择优隐瞒）；§6 R3 坑约束 7 条（弃权正结果、dev-only 结构性边界、面级≠臂级、HEK v4 引用限定、RBM20 引用铁律、超几何交换性近似、0.05 地板来源）；§7/§8 更新。

### 1.2 `EIGHT_DIMENSION_APLUS_ASSESSMENT_20261201.md`（原地重评）

| 维度 | R2 | **R3** | 依据 |
|---|---|---|---|
| novelty | A+ | **A+** | v3.2 弃权门控新贡献（精确超几何 + 地板 + 双 tie 合取，弃权是正结果、可证对偶）+ 既有贡献链 |
| rigor | A+ | **A+** | S1/S3 敏感性失败 + 两代价全披露、P1–P7 全中、3080/376+271/540 计数级复核、字节守卫 |
| **significance** | A− | **A（升级）** | "所有部署面显著"诚实达成（12/12）+ 正确弃权 2 + 代价/失败不隐瞒 = 比 13/17 更强的可证部署主张；**A+ 仍被全回顾性/无前瞻部署案例压住（如实，不虚构）** |
| clarity | A− | **A−** | 含弃权的完整部署决策叙事；venue/元数据压住；7.0pt 压缩版式 |
| reproducibility | A+ | **A+** | release v12.2 616 + git 8d9653a 同步 + v3.2 纯 CPU ~1 分钟复现 |
| external validity | A | **A** | 边界终局强化（HEK v4 显著弱收益、RBM20 本征边界三次评价、GSE v2 null）；非盲结构性压住 |
| theory | A+ | **A+** | v3.2 精确超几何检验/可行性帽/功效诊断/样本复杂度语义加入；剩余边界定理级刻画 |
| presentation | A | **A** | v13.2 分区面板 540 项；PPT 尚未含 v3.2；venue/元数据压住 |

**综合：4 维 A+、3 维 A、1 维 A−。** 每维证据链=工件+核验轮数+冻结数字；缺口逐条可指认；significance 升 A 但 A+ 被全回顾性压住逐维写明。

## 2. 关键数字（全部冻结 JSON 溯源，三轮复核）

- v3.2：16 候选/12 部署/4 弃权；12/12 全显著；代价 HEK 8.65% p=0.0004、GCK 4.20% p=0.0032；S1 0.32% p=0.122（计入则 13/14）、S2 0.75% p=0.442（inner-val 0.0236/−0.0047）、S3 dev R²=0.149→test −2.77% p=0.972、S4 α=0.025 可部署；协议 `258ce315…`；376+271。
- HEK v4：Δ=−0.558、CI [-0.769, -0.235]、主 p=0.0004/次 0.0012；SE 0.308→0.143（比值 2.159≈√5）；K=1000、16,384 test；51+100。
- RBM20：v2 −2.77% p=0.972、R²=−0.499、379 test/20 簇；35M v1 5.51% p=0.291 R²=0.030、v2 −1.25% p=0.419 R²=−0.168；46+48/170+167。
- GSE v2：0.75% p=0.442、S1=FALSE；57+15。
- 论文 V2.4：md `c3abff73…`、PDF `f58912e0…`（10 页）；3080=2178+902（254+512+136）。
- v13.2：540=251+198+91；Figure1 pdf `9611f665…`/png `396bac1f…`/svg `4e1d1c3c…`，Figure3 pdf `b220c42e…`/png `06a8cb10…`/svg `39be38b0…`；Figure2/4 字节不变。
- Git `8d9653a` 同步；远端 95 目录；release v12.2 616 产物。
- 既有 headline 不变：17 面 13/11/10/7、CTC 11/13（19/19 决策）、RCPS 9/18 vs 15/18、外部三面、eTIS 73.75%、插入 11.92%、MBO 0/33/0/40。

## 3. 三轮数字复核（本任务 R3，1714 项 0 失败）

脚本：`.pool_staging/handover_staging/verify_handover_assessment.py`（R3 扩展）。

| 轮 | 独立路径 | 项数 | 结果 |
|---|---|---|---|
| R1 | 声明值↔冻结 summary/协议/核验 JSON（v3.2 全字段含 S1–S4、HEK v4、RBM20 v2/35M、GSE v2、V2.4 补充、v13.2、release v12.2、git 快照、定稿 SHA） | **619** | 0 失败 |
| R2 | 独立重算：v3.2 候选/部署/弃权计数 + 全显著重推（CI 上界<0 ∧ p<0.05）+ 正确弃权判定；HEK v4 rel/SE 比值≈√5；RBM20 v2/35M rel 从臂均值；GSE v2 rel；及 17 面/CTC v2.1/学习门控/交换性/RCPS/35M/eTIS/插入/MBO 既有重算 | **206** | 0 失败 |
| R3 | 跨工件：round_trip TSV、**release v12.2 616 项存在性 + 592 项逐文件 SHA 复验**（动态 diverge 6=本任务文件；定稿待刷新 12=V2.4 论文系对照最终 SHA 验证；v13.2 图 6 件对照报告 SHA 前缀）、核验 JSON 计数、Figure2/4 全哈希守卫、95 目录完整性、披露守卫（弃权代价/13/14/面级≠臂级/RBM20 引用铁律/旧 build 禁令）、路径存在性 | **889** | 0 失败 |

结果 JSON：`deliverables/reports/docs/HANDOVER_ASSESSMENT_VERIFICATION_20261201_ROUND{1,2,3}.json`（含两份文档 SHA-256）。

**过程留痕**：V32 predictions 值为 bool（脚本适配）；RBM20 round JSON 用 failures=[] 判据（无 n_checks 字段，计数 46/48/170/167 引自报告）；R3 文档重写后 13 处旧措辞正则适配（均为脚本侧，非数据错误）；U+2212 负号匹配。

## 4. 产物路径

| 产物 | 路径 |
|---|---|
| 交接 R3 | `HANDOVER_20261201.md`（根目录，原地更新） |
| 八维评估 R3 | `deliverables/reports/docs/EIGHT_DIMENSION_APLUS_ASSESSMENT_20261201.md`（原地更新） |
| 本报告 | `deliverables/reports/docs/HANDOVER_FINAL_R3_20261201.md` |
| 核验脚本 | `.pool_staging/handover_staging/verify_handover_assessment.py` |
| 三轮核验 JSON | `deliverables/reports/docs/HANDOVER_ASSESSMENT_VERIFICATION_20261201_ROUND{1,2,3}.json` |
| git/远端 R3 快照 | `.pool_staging/handover_staging/{git_state_r3.json, remote_results_dirs_r3.txt}` |

## 5. 遗留问题

1. **用户人工项**：作者/单位/COI/许可/venue/DOI/正式模板排版（7.0pt 压缩 preprint 版式非投稿模板）。
2. **结构性缺口**：真正前瞻盲测/新数据通道/湿实验——significance 与 external validity 的 A+ 被其压住；v3.2 的 12/12 是对冻结 test 的可证主张，S3 已实证 dev-only 门控挡不住组成漂移，不能替代前瞻验证。
3. **主会话待办**：release index 刷新（v12.2→v12.3，收录 v13.2/V2.4/v3.2 系新工件与本任务文件）；**Cao/HEK 口径编辑决策**（两口径数字已冻结，不得事后择优隐瞒）；组会版 PPT 如需 v3.2 分区则同步重建；Fig1d/Fig3e 目视抽查。
4. 仍开放研究动作（不阻塞评级）：簇级置换信号检验、C1/C2 修复、检测器有限样本理论、GB1/Cao dev 代表性、GCK 退化分级、CTC fallback train-only、三门控学习器。
5. 本任务未触碰论文/图/PPT；远端零写入；本地无 git 操作。