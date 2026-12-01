# 交接终版更新 + 八维重评 · 交付报告（HANDOVER_FINAL）· 2026-12-01

> 专属任务：【交接文档更新 + 八维 A+ 评估 · 终版】。原地更新 `HANDOVER_20261201.md`（保留 §1–§8 结构）与 `deliverables/reports/docs/EIGHT_DIMENSION_APLUS_ASSESSMENT_20261201.md`，同步到 **论文 V2.2 + MBO 定稿版、图 v13.1、两版 PPT v2.1、GitHub HEAD `54420bb`、五个新实验目录**的最终状态；全部数字对照冻结 JSON 三轮复核 **≥600 项（实际 1079 项）0 失败**。
> 纪律遵守：不碰论文/图/PPT 及其源工件（只读引用）；远端仅只读 ssh/GitHub API 查询；本地非 git 仓库，无 git 写操作；并行任务产物只读同步，不代改。

---

## 1. 做了什么

### 1.1 `HANDOVER_20261201.md`（原地终版更新，44KB+）

- **状态总览**：论文 V2.2 定稿（含 MBO 实证段落原地小修订，版本号不变；1578 项重跑 + MBO 补充 131 项）；CTC 附录 **§11b 已并入 RCPS 段落**（111 项 ×3 遍，原 §§1–13 逐字未动）；v13.1 四图（同名覆盖 Figure1/3/4，Figure2 字节不变，331 项）；两版 PPT v2.1（导师 20 页 **14951 项**、组会 14 页 58 项 ×3+渲染）；release index v12（297 产物、891 项三路径哈希）。
- **Headline 换 17 面口径**：13/17 显著、11/17 机械选对、10/17 显著且选对、7 实质（16 面程序预注册 ≥7 以 9/16 达成，不冒充 17 面预注册）；CTC 19 行 **11/13**（12 共有面 10/12 不变）；RCPS 9/18 vs CTC 15/18；外部三收益面（8M 主 headline）+ 35M 消融；eTIS 准前瞻边界面；插入 v2 有功效评价（不入主表计数）；MBO 不可比实证。
- **Git**：GitHub 与远端 HEAD 均 `54420bb`，**完全同步无 ahead**（旧待办 push 已关闭）；commit 链 eaf9010→ca08d17→980aff3→7894b7b→54420bb。
- **远端结果目录 82→87**：新增 `paper1_esm_scale_ablation_v1`、`paper1_etis_quasiprospective_v1`、`paper1_ogden_insertion_v2`、`paper1_rcps_gate_variant_v1`、`paper1_mbo_incomparability_v1`；全清单快照 `.pool_staging/handover_staging/remote_results_dirs_final.txt`。
- **关键结果与路径表**：17 面主表（逐位冻结）、CTC 19 行口径、§3.2b RCPS（阈值 45/19/185/92、Ogden 剖面 742/774→535/506→491/482→464/467、MC 0.0075）、外部三面 + 35M 六行 + q4、五边界（含 eTIS）、消融 + 插入 v2 + MBO 行，全部指向本地 staging 冻结 JSON 与远端目录。
- **剩余工作**：可选加强项落地清单（插入✓、CTC 证明✓、RCPS✓、MBO 实证✓、GSE304851 纳入✓、更大 ESM2✓）；仍开放项（GB1/Cao dev 代表性、GCK 退化分级、HEK 600+ 种子、加权 conformal、CTC fallback train-only）；**真正前瞻盲测/新数据通道为结构性缺口**；用户人工项（作者/单位/COI/许可/venue/DOI/模板）不变；主会话待办（release index 刷新、PPT 与 V2.2 新节逐字对齐决策、图件目视抽查、ETIS 报告 0.023→0.024 回改决策）。
- **坑与约束新增**：v13 旧 build 勿跑（会覆盖回历史口径图）；eTIS CI 不含点估计 + 四限定 + 不计第四收益面；RCPS 小 k 拒绝是样本复杂度陈述、α 风险≠覆盖分位、无放回建模近似；插入 v1 72.14% 无推断价值、配对 ns 不主张优越；MBO 0 覆盖是库设计性质非"COM 失败"；35M 不主张显著优越；HF 缓存 refs/main 坑。

### 1.2 `EIGHT_DIMENSION_APLUS_ASSESSMENT_20261201.md`（原地重评）

| 维度 | 上一版 | 终版 | 升级依据 |
|---|---|---|---|
| novelty | A− | **A** | RCPS 变体消融 closes 最近邻对照缺口 + 失效/收益双可预测（eTIS 预冻结审计、q4）+ MBO 实证 |
| rigor | A | **A+** | 四项证伪披露 + 1578/131/971/331/14951/891/111 计数级独立复核 + 冻结前审计更正留痕 + one-shot 守卫（过程纪律维已达 A+；前瞻性缺口在 external/significance 计入，不重复惩罚） |
| significance | A− | **A−** | 证据加强（7 实质面、eTIS 避免有害部署 −559.678 p=0.0004、插入修复）但被"无前瞻部署/湿实验 + 预印本未提交"结构性压住 |
| clarity | A− | **A−** | 统一失效→修复叙事 + 收益可预测高潮；被 venue 未定/作者占位压住 |
| reproducibility | A | **A** | release v12 297 产物三路径哈希 + git 全推送 + 快照固化 + 确定性重建；A+ 路径可执行（数据获取脚本/环境 pin/README），不被回顾性压住 |
| external validity | A− | **A** | eTIS 准前瞻首次评价（失效打分前可审计）+ 35M + 5 边界 + MBO 实证；A+ 被"全部非盲/同终点家族/无新家族前瞻复现"结构性压住 |
| theory | B+ | **A** | 严格证明附录 + 修正定理 + 精确反例 + RCPS Bentkus（精确二项/Decimal）+ 样本复杂度阈值推导 + MC 有效性 + §11b 并入；A+ 差交换性放松证明与检测器有限样本理论（可执行） |
| presentation | A− | **A** | v13.1 统一配色 0 重叠 + 两版 PPT v2.1 渲染级校验；A+ 锁在 venue/元数据（用户人工项） |

**综合 A（上一版 A−）**。明确分类：rigor 已达 A+；reproducibility/theory/novelty 的 A+ 是可执行非结构性动作；presentation/clarity 的 A+ 锁在用户人工项；significance/external validity 的 A+ 被全回顾性结构性压住。每维证据链全部为实际工件 + 核验轮数 + 冻结数字；诚实缺口逐条可指认（论文 §5、各报告限定节、本任务实测）。

## 2. 关键数字（全部冻结 JSON 溯源，三轮复核）

- 17 面：13/11/10/7；eTIS 行 reject、73.75%、CI [-413.170, -223.347]、p=0.0004（`.pool_staging/etis_staging/round3/summary.json`）。
- CTC：11/13（含 eTIS）、10/12（12 共有面）、6/6 ESM、0.9 证书、反例 0.8992、eTIS t 1500/1348、t/n_test 0.968。
- RCPS：9/18 vs 15/18、一致 12/18、机械 12/18（CTC 14/18）、可行面 9/11；k≥45/19/185/92；Ogden j=2 2.35% vs q=82；MC 最大 0.0075≤0.025；Hoeffding 2/18、matched-α 7/18；锚点偏差 0.0。
- 35M：GBA1 31.50%/RAD51D 32.72%（p=0.0004）、GCK 5.82%（p=0.0076）；配对 p=0.335/0.386/0.076；q4 GBA1 ρ=0.380 p=0.0008、RAD51D ρ=0.313 p=0.028。
- eTIS：CNN −24.06%（p=0.064）、ρ=−0.171；dev 0.045<0.135、616.5>251.4；η²(suffix30)=0.972、62.3% 天花板、1,806 短类排除；sub6 −0.552/−0.569/−0.540（n=154）；S1=FALSE。
- 插入 v2：k-mer 11.92% p=0.0044（CI [-1.462, -0.229]）、padded 14.83% p=0.0028、配对 +0.247 p=0.466；963/868 簇、7,243/1,552/1,552；R²=−0.371、ρ=0.106、召回 0.299；P1 ρ=0.014 p=0.472；CNN 锚点 39.51% Δ=0.0。
- MBO：0/33、0/40（0.0%）；邻居 20/18,253（0.11%）、8/5,888（0.14%）；外推 13.68 vs 5.19（测量极值 6.98）；双锚点 Δ=0.0；P1/P2/P3 确认。
- 核验计数：V2.2 1578（434+584+560）、MBO 补充 131（53+37+41）、§11b 111×3、V2.1 971、v13.1 331（161+74+96）、导师 PPT v2.1 14951（5140+5107+4704）、组会 58（8+4+46）、release v12 891=297×3、eTIS 66+59、规模 106+148、RCPS 356+69、插入 43+43、MBO 99+104。
- Git：`54420bb`（origin=远端，ahead 0，工作树干净）；远端目录 87。

## 3. 三轮数字复核（本任务，1079 项 0 失败）

脚本：`.pool_staging/handover_staging/verify_handover_assessment.py`（终版重写扩展）。

| 轮 | 独立路径 | 项数 | 结果 |
|---|---|---|---|
| R1 | 两份文档声明值（正则抽取）↔ 冻结 summary/协议/核验 JSON 按声明精度比对；17 面主表逐格（16 面 v3.1 + eTIS）；RCPS/35M/eTIS/插入/MBO 全字段；全部核验计数；git 快照 | **409** | 0 失败 |
| R2 | 不读 summary 相对字段：16 面 + eTIS 从臂均值独立重算 rel%/显著/选对/实质并累加 13/11/10/7；35M 从每面 JSON 臂均值重算 + 8M 锚点；q4 Spearman 从 per_position scipy 重算；插入 rel/配对/门控规则重推；RCPS 计数从 rows 重算 + Bentkus k≥45/CTC m≥19 独立推导 + MC max；CTC 11/13 重推；MBO 覆盖/外推重算；HEK SE 从 npz；覆盖加和；研究级 ρ | **158** | 0 失败 |
| R3 | pandas round_trip TSV↔主表；gate 审计↔summary；**release v12 297 项存在性 + 281 项逐文件 SHA-256 复验**（16 项预期 diverge 单列）；12 图件 SHA↔v13.1 报告块；全部核验 JSON 计数与 passed；引用路径存在性；87 目录完整性；披露语义守卫（eTIS 非第四收益面/35M 不主张优越/插入配对 ns/RCPS 小 k 语义/MBO 非 COM 失败/旧 build 禁令/CI 不含点估计/盲测措辞逐处）；八维结构与评级声明 | **512** | 0 失败 |

结果 JSON：`deliverables/reports/docs/HANDOVER_ASSESSMENT_VERIFICATION_20261201_ROUND{1,2,3}.json`（含两份文档 SHA-256）。

**过程中发现并如实处理的问题**：
1. U+2212 负号解析（脚本修复，非文档错误）。
2. q4 RAD51D p=0.028097 按文档 3 位小数口径比对（0.028）；覆盖 r1 p 值正则首匹配碰撞 eTIS 段（加锚点）。
3. **release index v12 哈希 diverge 16 项**：9 个 v13.1 图件（索引建于同名覆盖前）+ CTC 附录（§11b 并入）+ 本终版任务 6 文件（交接/评估/脚本/三轮核验 JSON）。其余 281 项逐位吻合。已在两份文档披露并列入主会话刷新待办；核验脚本对预期 diverge 集合单列计数，不掩盖。
4. 撰写期间并行任务落地 MBO 定稿小修订与附录 §11b——两份文档已同步到该最终状态（只读引用，未代改）。

## 4. 产物路径

| 产物 | 路径 |
|---|---|
| 交接终版 | `HANDOVER_20261201.md`（根目录，原地更新） |
| 八维评估终版 | `deliverables/reports/docs/EIGHT_DIMENSION_APLUS_ASSESSMENT_20261201.md`（原地更新） |
| 本报告 | `deliverables/reports/docs/HANDOVER_FINAL_20261201.md` |
| 核验脚本 | `.pool_staging/handover_staging/verify_handover_assessment.py` |
| 三轮核验 JSON | `deliverables/reports/docs/HANDOVER_ASSESSMENT_VERIFICATION_20261201_ROUND{1,2,3}.json` |
| git/远端只读快照 | `.pool_staging/handover_staging/{git_state_final.json, remote_results_dirs_final.txt}` |

## 5. 遗留问题

1. **用户人工项**：作者/单位/COI/许可/venue/DOI/正式模板排版（当前 PDF 为 7.6pt 压缩 preprint 版式）。
2. **结构性缺口**：无真正前瞻盲测/新数据通道；significance/external validity 的 A+ 被其压住，任何事后加强不能替代。
3. **主会话待办**：release index v12 刷新（16 项 diverge）；PPT 是否逐字对齐 V2.2 §3.3d/§3.5d 的决策（v2.1 已含 RCPS/插入页、headline 一致）；ETIS 报告 0.023→0.024 回改决策；图件目视抽查（Fig3e/Fig1b）。
4. 仍开放的可选加强（均需新冻结协议）：GB1/Cao dev 代表性、GCK 退化分级、HEK 600+ 种子、加权/cluster-robust conformal、CTC fallback train-only、学习门控消融、检测器有限样本理论。
5. 本任务未触碰论文/图/PPT 文件；远端零写入；本地无 git 操作。`/tmp/rbm20_round3/` 源目录仍在但快照已固化，不再依赖。