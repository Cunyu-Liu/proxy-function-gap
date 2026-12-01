# NeurIPS 投稿 Checklist 与声明包 · 2026-12-01

> 任务：为方法轨论文（V2.4 定稿，文件名保持 V2_2）构建 NeurIPS 投稿 checklist 与四份声明 + 投稿元数据占位表，全部基于实际工件，逐项给证据指针；三轮核验（指针存在性 + 数字对照）。
> 纪律执行：**未改动论文正文/附录/图件/任何冻结件**（论文 md SHA `c3abff73…`、PDF SHA `f58912e0…`、附录 SHA `299af134…` 终检逐位一致）；不碰排版包 `main.tex`（本任务只新增独立文件）；作者/单位/COI/许可/venue 全部为待填占位，未编造；本地非 git，无提交；未连远端（全部证据取本地冻结副本与核验 JSON）。

---

## 1. 做了什么

在 `deliverables/paper/neurips_submission_20261201/` 新建 5 份英文投稿件（与排版包同目录、不同文件）：

| 文件 | 内容 |
|---|---|
| `NEURIPS_PAPER_CHECKLIST.md` | NeurIPS 官方 16 项问题逐项回答（12 项 Yes、4 项 NA：safeguards/crowdsourcing/IRB/LLM），每项附理由 + 证据指针（冻结 JSON 路径、协议 SHA 前缀、仓库脚本名、核验轮数与检查数） |
| `BROADER_IMPACT_STATEMENT.md` | 生物序列设计代理可靠性门控的正负社会影响（正：治疗设计 safer deployment、弃权是正结果、tie-robust 评价纪律减少文献假阳性、失效/收益可预测；负：边际证书与 dev-only 门控的 false assurance、保守弃权代价、AAV tropism 双用邻近性、非盲测证据基础、算力成本） |
| `REPRODUCIBILITY_STATEMENT.md` | 四层可复现支撑：冻结协议纪律（11 个分析协议 SHA 表 + 仓库脚本清单）、env pin（conda 156 行 + pip 120 包 + GPU/CUDA 记录）、数据脚本（三模式，dry-run 6/6 面 92 项）、release index v12.3（751 产物、2253 项哈希核验）+ 全部独立核验轮数 + 诚实限定 |
| `ETHICS_STATEMENT.md` | 回顾性公共数据、无人体/动物/新湿实验；许可如实表（GBA1 CC0、RBM20 CC BY 4.0、RAD51D 文章 CC BY-NC-ND 4.0 非商业、三个 GEO 面无显式许可不冒称 CC0、ESM2 MIT）；逐面非盲测披露；科学诚信机械执行（预注册/证伪披露/负对照/保守代价）；双用考虑；作者元数据占位声明 |
| `SUBMISSION_METADATA.md` | 投稿元数据占位表：标题（逐字取自论文）、作者/单位/通讯/COI/基金/venue/许可/DOI 全部 `[TO FILL]`；双盲合规项（匿名仓库链接待建）；投稿包清单；提交前人工项 7 条（含 RAD51D 许可措辞对齐、Cao/HEK 双口径不得择优） |

**16 项回答口径**（与官方问题一一对应）：1 claims Yes、2 limitations Yes、3 theory Yes、4 reproducibility Yes、5 open access Yes（匿名链接为人工项）、6 setting Yes、7 significance Yes、8 compute Yes（如实披露 wall-clock 未系统记录）、9 ethics Yes、10 broader impact Yes、11 safeguards NA、12 licenses Yes（附对齐项）、13 new assets Yes、14 crowdsourcing NA、15 IRB NA、16 LLM NA（ESM2 是标准已发表预训练资产，非原创/非标准 LLM 核心组件）。

## 2. 三轮核验（脚本 `.pool_staging/neurips_checklist_staging/verify_neurips_checklist.py`）

| 轮 | 内容 | 检查数 | 失败 |
|---|---|---|---|
| R1 | 5 份文件全部反引号证据指针存在性（本地路径含 `{1,2,3}`/`{1..4}`/通配展开；`repo:` 脚本名对照 HANDOVER §4 记录）+ 逐文件 curated 数字串双向对照（在本文件 ∧ 在权威源逐字出现） | **282** | **0** |
| R2 | 从冻结 JSON 独立重算全部 headline：v3.2 16 候选/12 部署/4 弃权/全部署显著/两代价 8.65(p=0.0004)、4.20(p=0.0032)/45 输入哈希；v3.1+eTIS 13/17、11/17、10/17、7 实质、9/16 预注册目标；eTIS 73.75/−24.06/−0.171；CTC v2.1 19 行 19/19 一致 15 trust、MC 分数秩 0.9495–0.9700、原始秩崩塌 0.237/0.0795/0.167/0.768；RCPS 9/18 vs 15/18、一致 12、机械 12、Hoeffding 2、matched 7；学习门控 13/12 vs 11/10 vs 14/13；35M 31.50/32.72/5.82、S1 2/3、显著 3/3；HEK v4 K=1000、SE 0.308→0.143、Δ=−0.558、p 0.0004/0.0012；11 个协议 SHA 前缀；论文核验总数 3080（12 个 JSON 逐项 n_fail=0）；repro 174+77+61=312；附录 111/554；release 751 all_pass；v3.2 376+271 | **65** | **0** |
| R3 | 跨工件守卫：论文 md/pdf/附录 SHA-256 实测 = 权威值；附录 SHA 与 §11b/§12b 核验记录一致；release index v12.3 对包内引用的已收录文件逐个重算 sha256 比对（≥25 件覆盖断言）；**全数字 token 扫描**（5 份文件全部数字 token 必须能在论文/交接/附录/repro 报告/release 报告/DATA_AVAILABILITY/冻结 JSON 并集中逐字溯源）；指针存在性第二实现复查 | **182** | **0** |
| 合计 | | **529** | **0** |

结果 JSON：`deliverables/reports/docs/NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND{1,2,3}.json`。**确定性复跑**：三轮各重跑第二遍，结果 JSON 逐字节一致（输出不含时间戳）。

首轮运行曾暴露并已修复的真实问题（审计价值）：
1. checklist 初稿 curated 数字串有 7 个未写入文件正文（73.75/0.149/−2.77/0.972/3/7/5/7/测试套件计数）→ 补入对应项理由，全部为论文逐字数字。
2. `1,000`（千分位）与权威源 `1000` 不逐字一致 → 按论文口径改 `1000`；`57 + 15` 按交接原文改 `57+15`。
3. `Theorems 5.1/5.2` 的斜杠被 token 扫描切成伪数字 `5.1/5` → 改 `5.1–5.2`（附录逐字有 5.1、5.2）。
4. 正文字体口径：交接 §4 写 7.6pt 为旧口径，实测当前渲染器 `.pool_staging/paper_v22_staging/render_v22_pdf.py` `BODY_SIZE = 7.0`（与交接 §1 状态行一致）→ 声明按 **7.0pt** 写。
5. 自指指针（本报告与三轮核验 JSON）在首轮尚未写出 → 报告落盘后终轮全过（非豁免、非跳过）。

## 3. 关键数字（全部与 V2.4 正文逐字一致，R1/R2/R3 三重对照）

- headline：v3.2 **12/12** 部署面全显著（16 候选、4 弃权）；v3.1 **13/17** 显著、**10/17** 显著且选对（16 面程序 9/16 达标）；CTC v2/v2.1 被选臂 **0.9** 分数秩证书、**11/13** 机械选对（12 共有面 10/12）、19/19 决策不变、MC **0.9495–0.9700**；外部三收益面 GBA1 **29.78%**、RAD51D **24.67%**、GCK 错义 **9.79%**（p 均 0.0004/0.0088/0.0004）。
- 弃权代价与敏感性：HEK **8.65%**（p=0.0004）、GCK 全池 **4.20%**（p=0.0032）；S1 legacy Cao 计入则 **13/14**；S3 RBM20 v2 dev R²=**0.149** → test **−2.77%**（p=0.972）。
- 核验资产：论文 **3080** 项、repro **312** 项、release v12.3 **751×3=2253** 项、图 v13.2 **540** 项、附录 §11b **111×3**/§12b **554×3**、测试套件 **332 passed + 106 subtests**。
- 环境：Python 3.10.22、torch 2.7.1+cu128、RTX 5090 32GB（32,607 MiB）sm_120、driver 595.84/CUDA 13.2、cuDNN 90701。

## 4. 产物路径

| 产物 | 路径 |
|---|---|
| 投稿包（5 件） | `deliverables/paper/neurips_submission_20261201/{NEURIPS_PAPER_CHECKLIST,BROADER_IMPACT_STATEMENT,REPRODUCIBILITY_STATEMENT,ETHICS_STATEMENT,SUBMISSION_METADATA}.md` |
| 三轮核验脚本 | `.pool_staging/neurips_checklist_staging/verify_neurips_checklist.py` |
| 三轮核验 JSON | `deliverables/reports/docs/NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND{1,2,3}.json` |
| 本报告 | `deliverables/reports/docs/NEURIPS_CHECKLIST_20261201.md` |

## 5. 诚实限定与遗留问题（交主会话/用户）

1. **RAD51D 许可措辞不一致（提交前必须对齐）**：论文 §6 与 Reference [15] 写 "CC-BY"，权威许可记录 `DATA_AVAILABILITY.md`（可复现 A+ 包）为文章 **CC BY-NC-ND 4.0**（非商业）。本包按权威记录如实写并显式披露该对齐项；**未改冻结论文**（数字/正文纪律）。本工作为非商业研究，与更严格记录相容。
2. **compute 项 wall-clock 缺口**：冻结 summary 无系统运行时长记录（v3.2 `elapsed_seconds=null`；仅 HEK v4 统计运行记录 29.5 s）。checklist 第 8 项答 Yes 但如实披露该缺口，只主张硬件/内存/env pin，未编造时长。
3. **双盲匿名仓库链接**：现仓库 URL 具名（`github.com/Cunyu-Liu/proxy-function-gap`），投稿需匿名镜像/ZIP——元数据表 `[TO FILL]`，未编造。
4. **作者/单位/COI/venue/许可/DOI**：全部占位待用户填；标题逐字取自论文 front matter。
5. **venue 模板排版**：当前 PDF 为 matplotlib 压缩 preprint 版式（正文 7.0pt、10 页、主文≤9），非 NeurIPS 模板；排版由并行任务/主会话负责，本包未触碰 `main.tex`。
6. **release index 收录**：本包 6 个新文件（5 投稿件 + 本报告）与 3 个核验 JSON 在 v12.3 索引之后产生，未入索引；下次刷新（v12.4）时收录。核验脚本在 `.pool_staging/`（staging 惯例）。
7. **结构性缺口不变**：无前瞻盲测；checklist/声明均如实披露，任何事后加强不能替代（HANDOVER §7）。
8. 交接文档内部小口径差异（§1 状态行 7.0pt vs §4 复现节 7.6pt）：本包以渲染器实测 7.0pt 为准；交接文本未动，建议主会话下次更新时统一。