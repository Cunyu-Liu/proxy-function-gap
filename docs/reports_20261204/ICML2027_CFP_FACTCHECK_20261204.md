# ICML 2027 官方 CFP / 时间线核对 · FACTCHECK · 2026-12-04

- **报告角色**：独立研究尽调审计员（ICML 资深审稿人 + ML 实验审计员立场）。只读取证、不辩护、不编造。
- **专属任务**：ICML 2027 官方 CFP/时间线核对（不碰其他任务文件；本报告是唯一新建工作区产物）。
- **核对基准日**：2026-12-04（Asia/Shanghai）。所有网页均于当日访问。
- **项目背景锚点（只读）**：`HANDOVER_20261201.md`（R9/R11 口径）、`deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`（V2.8）、`deliverables/reports/docs/PRIOR_ART_NOVELTY_AUDIT_20261203.md`、`GATE_INCREMENT_AUDIT_20261202.md`、`NARRATIVE_EVIDENCE_AUDIT_20261202.md`。
- **方法**：FetchURL 抓取官方页面提取文本 + curl 只读原始 HTML/JSON 复核（OpenReview API、icml.cc 页面源码、倒计时变量）+ Python `datetime` 独立重算周数。**未跑任何实验、未改任何代码/数据/checkpoint、未下载样式文件本体。**
- **证据分级标签**（全文每条结论携带）：
  - **【官方已确认】**：icml.cc / openreview.net / neurips.cc / proceedings.mlr.press 一手页面原文。置信度：**高**＝≥2 个独立官方来源一致或官方文本+原始 HTML 双路复核；**中**＝单一官方页面孤证。
  - **【往年推测】**：由 ICML 2025/2026 官方日期外推 2027 未公布项。置信度：**低–中**，明确标注推测，不得当官方日期引用。
  - **【个人判断】**：审计员基于官方规则对本项目的推断/建议。置信度按论证强度标注。
  - **【未知】**：无法从一手来源验证。不编造。

---

## 0. 裁决速览（TL;DR）

1. **ICML 2027 官方 CFP 已发布**【官方已确认·高】：`https://icml.cc/Conferences/2027/CallForPapers` 全文在线，页脚修订记录 **Nov. 13 初版 / Nov. 17 澄清 / Nov. 20 增 position paper 贡献类型**（2026 年）。官网首页公告"The ICML 2027 Call for Papers will be posted soon"是**滞后信息**，与 CFP 页面实况矛盾（两处原始 HTML 均已复核）。
2. **关键截止已全部官方公布**【官方已确认·高】：摘要 **2027-01-14 23:59 AoE**、全文 **2027-01-22 23:59 AoE**（北京时间分别为 **01-15 19:59:59** 与 **01-23 19:59:59**）；补充材料**无单独截止**（与全文同一截止）；OpenReview 建账建议 **2026-12-31 AoE**；投稿系统 **2027-01-08** 开放。
3. **rebuttal/评审中期日期未公布**【未知】，但**评审期 2027-02-24 至 2027-03-16 已官方公布**（配额政策页）【官方已确认·中】；一阶段拒稿通知 **2027-02-23**、最终决定 **2027-05-03**、camera-ready **2027-05-28 AoE** 均官方【高/中】。rebuttal 截止按往年推测 **2027-03 下旬至 04 上旬**【往年推测·低–中】。
4. **格式**：单 PDF、正文 **≤8 页**（超页自动拒）、参考文献/impact statement/附录不限页；camera-ready 9 页；仅 LaTeX（icml2027 样式）；双盲；**AI Disclosure Statement 强制**（不计页数）【官方已确认·高】。与 2025/2026 的 8 页规则一致。
5. **2027 五项新政策**【官方已确认·高】：两阶段评审（AC 初筛 + SAC 复核每份一阶段拒稿）、Contribution Type 必选（7 类，含 Negative Results 与 Datasets/Evaluations/Benchmarks；**不是独立 track、无独立配额**）、评审 LLM 单一 Policy B、作者 GenAI 披露强制、投稿配额（每作者 ≤20 篇）+ 强化互惠评审（指定互惠评审人 ≤6 篇、≥3 篇作者必须进 PC）。
6. **track/workshop 归属**：ICML **没有** NeurIPS 式独立 Datasets & Benchmarks track（D&B 是 NeurIPS track；ICML 2027 以主轨 Contribution Type 承接）【官方已确认·高】；**ML4H 不是 ICML workshop**，是独立 symposium（PMLR 独立卷，2025 届 12-13/14 San Diego，与 NeurIPS 2025 同城、会期紧随其后）【官方已确认·高；co-located 关系为推断·中】；ICML 2024/2025/2026 官方 workshop 列表中**均无名为"AI4Science"或"ML4H"的 workshop**（四份列表 grep 0 命中），对应系列名为 **"AI for Science"**（ICML 2024、2026 有，2025 无；NeurIPS 2025 有）【官方已确认·高】。ICML 2027 workshop CFP **尚未发布**（页面原文"will be posted here soon"）【官方已确认·高】。
7. **周数（自 2026-12-04）**【官方日期+独立重算·高】：到摘要截止 **41 天 ≈ 5.9 周（5 周 6 天）**；到全文截止 **49 天 = 整 7.0 周**；到建账建议截止 27 天 ≈ 3.9 周；到 12-15 投稿流程更新公告仅 **11 天**。
8. **对本项目最硬的三条约束**【个人判断】：现 NeurIPS 包主文 **9 页** > ICML **8 页**上限，须减 1 页并按 icml2027 模板重排（现 5.7pt 压缩 preprint 版式按交接文档自声明作废）；本项目大量 agent 辅助研究/写作 → **必须写实质性 AI 披露声明**（政策明示披露本身不扣分，但要求说明 AI 输出如何被验证——本项目三轮核验/冻结 JSON 纪律正好是可写的验证证据）；**互惠评审资格**按 2027-01-14 前在指定 venue 的接受论文判定（作者列表摘要截止后冻结，全部作者须有 OpenReview 账号）。

---

## 1. 问题 (1)：ICML 2027 官方 CFP 是否已发布？

**结论：已发布。**【官方已确认·高】

| 证据 | 内容 | 来源 |
|---|---|---|
| CFP 页面全文在线 | 标题"ICML 2027 Call for Papers"，含格式、日期、双盲、dual submission、评审标准、伦理、impact statement、lay summary、self-ranking 全部章节 | https://icml.cc/Conferences/2027/CallForPapers （FetchURL 提取文本 + curl 原始 HTML 双路复核） |
| 页脚修订记录（原始 HTML 逐字命中） | `# Nov. 13th: initial version`；`# Nov. 17h: clarification added "Since serving on the program committee in any role requires meeting the reciprocal reviewer eligibility criteria, an author who does not meet them may appear on at most 2 submissions."`；`# Nov. 20th: call for position papers is out. Added position paper as contribution type.`（原文"17h"为官网笔误，照录） | 同上，curl 原始 HTML grep |
| 配套官方政策页已上线 | ContributionTypes / UseOfGenerativeAIByAuthors / ReciprocalReviewingAndSubmissionQuotas / AuthorInstructions / LLM-Policy / CallForPositionPapers 等链接全部存在于 CFP 原始 HTML；其中 ContributionTypes、GenAI 政策、配额页、AuthorInstructions 四页本次已全文抓取核实 | CFP 原始 HTML href 提取；各页 URL 见 §8 |
| OpenReview venue 已建 | `ICML.cc/2027/Conference` group 存在：title="Forty-fourth International Conference on Machine Learning"，location="Rio de Janeiro, Brazil"，contact=program-chairs@icml.cc；**cdate=2026-10-19T19:22:09Z，mdate=2026-11-03T05:34:57Z**（毫秒时间戳 1792437729838/1793684097348 独立换算） | https://api2.openreview.net/groups?id=ICML.cc/2027/Conference （curl JSON；网页版 https://openreview.net/group?id=ICML.cc/2027/Conference 为 JS 壳，FetchURL 仅返回页脚，已记录该方法局限） |
| 投稿表单尚未开放 | `ICML.cc/2027/Conference/-/Submission` invitation **404 Not found**（API 原文，2026-12-04 查询）→ 与"Submission site opens: January 8, 2027"一致；表单字段（含 Contribution Type 下拉）目前无法核验【未知】 | https://api2.openreview.net/invitations?id=ICML.cc/2027/Conference/-/Submission |

**矛盾记录（不隐瞒）**：官网首页 Latest Announcements 仍写"The ICML 2027 Call for Papers will be posted soon."，同页又写"ICML 2027 dates and location confirmed: Riocentro, Rio de Janeiro, Brazil, July 31 – August 6, 2027"。CFP 页面与首页公告**互相矛盾**；以 CFP 页面+修订记录+配套政策页+OpenReview venue 四路证据为准，判定首页公告滞后。【官方已确认·高】来源：https://icml.cc/Conferences/2027 （提取文本+原始 HTML 双路）。

**前瞻警示**【官方已确认·高】：CFP 原文"Note: ICML is planning to make some updates to the submission process (but not the submission format). We will announce them by December 15, please stay tuned."——**2026-12-15（距核对日 11 天）前会公布投稿流程更新**（明确不改格式）。更新内容目前【未知】，建议主会话 12-15 后复查 CFP 页。

---

## 2. 问题 (2)：摘要 / 论文 / 补充 / rebuttal 截止日期

### 2.1 ICML 2027 官方已公布日期（全部 AoE 除非另注）

| 事项 | 日期 | 证据标签/置信度 | 来源 |
|---|---|---|---|
| OpenReview 建账建议截止 | **2026-12-31 AoE**（非机构邮箱注册激活最长 2 周；全体作者必须有账号） | 官方·高（CFP+Dates+AuthorInstructions 三源一致） | CFP / Dates / AuthorInstructions |
| 投稿系统开放 | **2027-01-08** | 官方·高（CFP+Dates+首页三源一致；首页带星号，见 §2.3） | 同上 |
| **摘要截止** | **2027-01-14 23:59 AoE** ＝ 2027-01-15 11:59:59 UTC ＝ **北京时间 2027-01-15 19:59:59** | 官方·高（CFP+Dates+首页+首页倒计时 JS 变量四源一致） | CFP"January 14, 2027 11:59 PM AOE"；首页源码 `var abstractdeadline = "2027/01/15 11:59:59 UTC"` |
| **全文截止** | **2027-01-22 23:59 AoE** ＝ 2027-01-23 11:59:59 UTC ＝ **北京时间 2027-01-23 19:59:59** | 官方·高（同上四源） | CFP"January 22, 2027 11:59 PM AOE"；首页源码 `var papersubmissiondeadline = "2027/01/23 11:59:59 UTC"` |
| **补充材料截止** | **无单独截止**：与全文同一截止（2027-01-22 AoE）；附录直接并入主 PDF 不限页 | 官方·高（CFP"There will be no separate deadline for the submission of supplementary material"+AuthorInstructions"All supplementary material must be submitted by the same deadline as the paper submission"） | CFP / AuthorInstructions |
| 作者列表冻结 | 摘要截止后**不得增删作者**（可重排序）；placeholder 摘要大改有被移除风险 | 官方·高 | CFP"Changes to Abstract/Title/Authorship" |
| 一阶段拒稿通知 | **2027-02-23**（附 AC 简短理由；每份一阶段拒稿须 SAC 复核） | 官方·高（CFP+Dates 双源） | CFP / Dates |
| **评审期（互惠评审人完成评审）** | **2027-02-24 至 2027-03-16** | 官方·**中**（配额政策页单源，但为逐字原文） | https://icml.cc/Conferences/2027/ReciprocalReviewingAndSubmissionQuotas "complete their assigned reviews during the reviewing period (February 24–March 16, 2027)" |
| 最终决定通知 | **2027-05-03** | 官方·高（CFP+Dates+首页三源） | CFP / Dates / 首页 |
| 线下出席意向问卷 | **2027-05-11 23:59 AoE**（Author Console） | 官方·中（AuthorInstructions 单源） | AuthorInstructions camera-ready 节 |
| **Camera-ready 截止** | **2027-05-28 23:59 AoE** | 官方·中（AuthorInstructions 单源；Dates 页未列） | AuthorInstructions"Camera-ready submissions are due on May 28, 11:59pm AOE" |
| 会议本体 | **2027-07-31 至 08-06**，Riocentro，里约热内卢，巴西；07-31 Expo、08-01 Tutorials、08-02–04 主会、08-05–06 Workshops | 官方·高（首页公告+OpenReview start_date=2027-07-31T15:00Z 换算一致） | 首页 / OR API |
| 延期政策 | "Abstract and paper submission deadlines are strict. In no circumstances will extensions be given." | 官方·高 | CFP"Deadlines" |

### 2.2 未公布项：reviews 放出 / rebuttal / 讨论期具体日期 →【未知】+【往年推测】

2027 Dates 页（原始 HTML 复核）只有 6 个条目：建账建议、开放、摘要、全文、一阶段拒稿、最终通知；**grep "Rebuttal / Author Response / Reviews / Discussion / Camera" 全部 0 命中**（Camera-ready 日期仅见于 AuthorInstructions）。

往年官方参照（均为【官方已确认·高】，来源 https://icml.cc/Conferences/2026/Dates 与 https://icml.cc/Conferences/2025/Dates ）：

| 节点 | ICML 2025（官方） | ICML 2026（官方） | ICML 2027 |
|---|---|---|---|
| 摘要截止 | 2025-01-23 AoE | 2026-01-23 AoE | **2027-01-14 AoE（官方）** |
| 全文截止 | 2025-01-30 AoE | 2026-01-28 AoE | **2027-01-22 AoE（官方）** |
| 评审截止 | 2025-03-13 | 2026-03-12（emergency 03-23） | **2027-03-16（官方，配额页"reviewing period"终点）** |
| reviews 放出/讨论开始 | 2025-03-25（discussion starts） | 2026-03-24（reviews released） | 【未知】 |
| **作者 response（rebuttal）截止** | **2025-03-31** | **2026-03-30** | 【未知】 |
| 作者-评审讨论结束 | 2025-04-08 | 2026-04-07 | 【未知】 |
| AC-评审讨论结束 | 2025-04-13 | 2026-04-12 | 【未知】 |
| 最终通知 | 2025-05-01 | 2026-04-30 | **2027-05-03（官方）** |
| camera-ready | 2025-06-09 | （2026 Dates 未列） | **2027-05-28 AoE（官方，AuthorInstructions）** |
| 会议 | Vancouver，2025-07-13–19（CFP） | Seoul，2026-07-06–11（CFP） | Rio de Janeiro，2027-07-31–08-06（首页） |

**2027 rebuttal 推测**【往年推测·低–中】：2025/2026 两年"评审截止→rebuttal 截止"间隔均为 18 天（2025：03-13→03-31；2026：03-12→03-30）；reviews 放出均在评审截止后 12 天（2025：03-13→03-25；2026：03-12→03-24）。以 2027 官方评审期终点 03-16 外推：**reviews 放出约 2027-03-28 前后（区间 03-23 至 03-28），rebuttal 截止约 2027-03-29 至 04-04，讨论期约至 04 上旬–中旬**。此为推测，**不得当官方日期引用**；且 2027 新增一阶段拒稿（02-23），二阶段流程可能微调节奏。官方公布前以【未知】为准。

### 2.3 两处官方文本小瑕疵（如实记录，不影响日期判定）

- 首页 Important Dates 中"Jan 08 '27 **\***"与"May 03 '27 **\***"带星号，但首页/Dates 页原始 HTML 中**未找到星号脚注定义**（grep 仅命中 CSS 注释）→ 星号含义【未知】（个人判断：可能表示"待最终确认"，但无文本依据）。Dates 页与 CFP 对同两个日期**不带星号**且三源一致，故日期本身按官方已确认处理。
- AI Disclosure Statement 位置措辞两页不一致：AuthorInstructions 要求"unnumbered section next to the Acknowledgements and Impact Statement, **before the References**"；GenAI 政策页写"at the end of the paper, **before or after the references**"。【官方已确认·中（两页原文均已抓取）】个人判断：投稿按更具体的 AuthorInstructions（References 前、与 Impact Statement 相邻）执行，camera-ready 前以官方样式文件/example paper 为准。

---

## 3. 问题 (3)：页数 / 格式 / 匿名 / 评审重点

### 3.1 ICML 2027 官方规则（本年规则已公布，无需依赖往年）

**页数与格式**【官方已确认·高（CFP+AuthorInstructions 双源）】：
- 单 PDF：**正文 ≤8 页**，参考文献、impact statement、附录**不限页**；"any submission whose main body goes over the 8 page limit will be automatically rejected"。
- camera-ready 正文 **9 页**（+1 页）；**无 camera-ready 补充材料**（代码/数据须放 archival 仓库并在正文链接）。
- 文件大小：投稿 **≤50MB**，camera-ready **≤20MB**。
- **仅支持 LaTeX**（icml2027.zip 样式 + example_paper.pdf；链接见 CFP 原始 HTML：https://media.icml.cc/Conferences/ICML2027/styles/icml2027.zip 、https://media.icml.cc/Conferences/ICML2027/styles/example_paper.pdf ，本次未下载本体）；**US letter**（非 A4）；camera-ready 须过 **papercheck.icml.cc** 格式检查器并取得 5 字母码；本年**无 Type 3 字体检查**；实验图建议矢量（eps/pdf）。
- 标题/章节标题实词首字母大写（非全大写）；摘要单段、理想 4–6 句；引文字号与正文一致。

**匿名（双盲）**【官方已确认·高】：
- 强制匿名，违规自动拒；自引尽量第三人称；不得含致谢/基金号/非匿名仓库链接；已发表重叠工作须以保持匿名的方式引用并说明差异；匿名引用（如自己在投他刊的工作）须把被引文作为补充材料上传。
- **允许 arXiv 预印本**、允许评审期内做报告；但**投稿版本不得引用非匿名版本**，且**评审期内任何场合不得宣传"在投 ICML"**（含社交媒体）。
- 补充材料（代码 zip/pdf、数据）必须匿名：去除作者名与 license；匿名 GitHub 仓库须用**截止后不再改动的分支**，链接放在 zip 内独立文本文件。
- 评审期内投稿不公开；**接受论文的原始投稿版本+补充材料+匿名评审/ meta-review / rebuttal / 讨论将在 OpenReview 公开**（2026 政策延续；2027 AuthorInstructions 原文确认）。**被拒论文是否可选公开**：2026 CFP 有 opt-in 条款，2027 文本只写"Only accepted papers will be made public"→ 2027 被拒公开选项【未知】。

**评审重点与流程**【官方已确认·高】：
- CFP Reviewing Criteria 原文要旨：original and rigorous research of significant interest to the ML community；**所有主张清晰陈述并由可复现实验和/或可靠理论分析支撑**；贡献须置于更广泛文献脉络中，**承认并区分相关先验工作**。（与本项目 V2.8 先验工作审计的措辞红线方向一致——见 §7 个人判断。）
- **两阶段评审（2027 新）**：一阶段由 AC 决定是否进入二阶段；"明显不会被接受"的论文获一阶段拒稿，**每份一阶段拒稿须 SAC 确认，存疑即进完整评审**；一阶段拒稿 02-23 通知附简短理由；进入二阶段的论文**通常 3 份评审**；作者 response 期后还有**一轮**追加讨论；**response 期不得上传修改版论文**。
- **Contribution Type 必选（2027 新）**：General / Theory / Application-driven / Concept and Feasibility / Negative Results / Datasets, Evaluations and Benchmarks / Position papers，七选一，按**主要科学贡献**选；评审人须确认类型并读对应评审指引，类型不匹配会被自动检查；**不是独立 track、不设独立接受配额**；评审不得因缺少"该类型不必需的证据形式"而惩罚论文，也不得要求把论文改成另一类型。
- **评审 LLM 政策（2027 新）**：单一 Policy B（对应 ICML 2026 的 B 策）——允许隐私合规 LLM 帮助理解论文/相关工作和润色评审；**禁止把判断与批评委托给 LLM**；评审人对内容全责。
- **作者 GenAI 披露（2027 新，强制）**：所有投稿必须含 **AI Disclosure Statement**（不计页数）；实质用途须披露（构思/假设、理论框架、数学推导与证明、方法/实验设计、** substantial 代码生成**、数据生成/清洗/分析、合成数据、结果解读、**实质性文献综述**、图表生成、**大段起草**）；常规拼写/语法/排版豁免；拿不准时**倾向于披露**；GenAI 作为研究方法本身时须在正文详述到可复现；**GenAI 不得署名作者**；未披露/虚报可致 desk reject；**使用 GenAI 本身不作为评审加减分依据**；须说明 AI 输出如何被评估/验证（政策页有 8 个示例声明）。来源：https://icml.cc/Conferences/2027/UseOfGenerativeAIByAuthors 。
- **配额与互惠评审（2027 新）**：每作者 ≤**20** 篇；每篇须指定 1 名**合格**互惠评审人（该作者最多被指定 **6** 篇）；**≥3 篇**的作者必须进 PC（reviewer/AC/SAC）；不合格作者最多 **2** 篇、且最多 **1** 篇"全体作者均不合格"的投稿；**合格＝截至 2027-01-14 摘要注册截止在指定 venue 有接受论文**（ICML/NeurIPS/ICLR/UAI/AISTATS/JMLR/**TMLR（含 D&B track）**/ACL 系（含 Findings）/CL/TACL/COLM/CVPR/ICCV/ECCV/TPAMI/AAAI/IJCAI/JAIR/3DV/ICRA/IROS/RSS/CoRL/KDD/COLT；**workshop、position、short、demo、industry 论文不算**）；资格按 OpenReview profile 判定，profile 须完整（含 DBLP 链接），信息不实可 desk reject；配额在摘要注册时检查，超限可在全文截止前撤稿修复，否则**随机 desk reject** 超额部分；互惠评审人不交评审/评审质量极低 → 其被指定论文可 desk reject。来源：https://icml.cc/Conferences/2027/ReciprocalReviewingAndSubmissionQuotas 。
- **伦理**：抄袭、**prompt injection**、评审期宣传在投、串通（显式/默契）一律禁止；可被 ethics review 标记，极端情况 PC 可依伦理拒稿（伦理评审人无拒稿权）。
- **concurrent 工作定义**：**全文截止前不足 2 个月公开的工作视为 concurrent**（即 **2026-11-22 之后**公开），欢迎但不强制讨论。【官方已确认·中（AuthorInstructions 单源逐字）】
- **dual submission**：禁止与已发表/已接受/并行在投他刊他会的实质相同稿件；**同届 ICML 重叠作者的多篇投稿互为先验工作**（若一篇使另一篇显得 incremental 可构成拒稿理由）；**无正式 proceedings 的 workshop 报告不构成 dual submission 违规**。
- 其他：impact statement 强制（不计页数，可用官方模板句）；接受后 camera-ready 须交 **lay summary**；多投稿作者 **self-ranking 强制**（2026 为自愿）；**线下出席可选**（proceedings-only 与线下论文同等待遇、同可获奖/获 distinction；proceedings-only 至少 1 人虚拟注册）；会后有 post-conference 修订窗口；接受后撤稿须走 retraction 声明流程。

### 3.2 往年规则对照（标注：以下为 2025/2026 官方原文，非 2027 规则）

| 规则 | ICML 2025（官方） | ICML 2026（官方） | ICML 2027（官方） |
|---|---|---|---|
| 正文页数 | 8 页+不限 refs/impact/附录，单文件 | 同左 | 同左（camera-ready 9 页） |
| 双盲 | 是 | 是 | 是 |
| 补充材料 | 无单独截止 | 无单独截止 | 无单独截止 |
| 出席要求 | **原则上至少 1 人线下**（barring exceptional circumstances） | **改为可选**（proceedings-only 同待遇） | 可选（延续） |
| 互惠评审 | 首年引入：每篇 1 名合格作者评审；≥4 篇作者须评审 | 每篇 1 名；同一人最多被指定 **2** 篇；≥4 篇须评审（可降至 3） | 每篇 1 名；最多被指定 **6** 篇；**≥3 篇须进 PC**；新增 20 篇配额与"不合格作者 ≤1 篇"规则 |
| 评审 LLM | 无专门政策（作者可用 GenAI、文责自负） | 双政策 A/B 可选 | **单一 Policy B** |
| 作者 GenAI 披露 | 鼓励说明 | 允许使用、文责自负、鼓励说明 | **强制 AI Disclosure Statement** |
| 评审流程 | 单阶段 | 单阶段 | **两阶段（AC+SAC 初筛）** |
| Contribution Type | 无 | 无（NeurIPS 2026 首创，CFP 原文承认） | **7 类必选** |
| 原始投稿+评审公开 | 无此条款 | **接受论文强制公开**；被拒可选公开 | 接受论文公开（AuthorInstructions 确认）；被拒选项未提及【未知】 |
| position papers | 独立 OpenReview 站点 | 独立站点 | **主轨内选 Position 类型**（简化） |

来源：https://icml.cc/Conferences/2025/CallForPapers 、https://icml.cc/Conferences/2026/CallForPapers 、https://icml.cc/Conferences/2027/CallForPapers （均全文抓取）。

---

## 4. 问题 (4)：相关 track / workshop（ML4H、AI4Science、Datasets & Benchmarks 是否在 ICML）

### 4.1 Datasets & Benchmarks：**不是 ICML 的独立 track；是 NeurIPS 的 track**

- **NeurIPS D&B track 存在**【官方已确认·高】：https://neurips.cc/Conferences/2025/CallForDatasetsBenchmarks 全文（"NeurIPS 2025 Datasets & Benchmarks Track Call for Papers"；单盲可选、强制数据/代码提交+Croissant 元数据；日期随主轨：摘要 2025-05-11、全文 05-15、补充 05-22、通知 09-18 AoE）；NeurIPS 2025 官网组委会含"Datasets and Benchmarks Chair"（https://neurips.cc/Conferences/2025 原始 HTML）。注：https://neurips.cc/Conferences/2026/CallForDatasetsBenchmarks 本次访问 **404**（2026 届 D&B CFP 未在该 URL 发布或已移位）→ NeurIPS 2026 D&B 细则【未知】，不影响"track 属于 NeurIPS"的判定。
- **ICML 2027 以主轨 Contribution Type 承接**【官方已确认·高】：ContributionTypes 页原文"Select Datasets, Evaluations and Benchmarks when the primary contribution advances the resources, methods, or scientific understanding used to evaluate machine learning systems"（含新评估方法/指标、审计与压力测试、benchmark 失效模式识别等——**与本项目 tie-robust 评价协议/等预算 BoN-vs-RandomN 基准高度相关**）；同页明确"**Contribution Types are not separate tracks and are not intended to establish separate acceptance quotas**"。来源：https://icml.cc/Conferences/2027/ContributionTypes 。
- 对本项目交接文档"TMLR/D&B 保底"（`HANDOVER_20261201.md:150`）的口径澄清【个人判断·高】：其中 D&B 只能指 **NeurIPS D&B track**（或 TMLR），**不能理解为"ICML D&B track"**——ICML 没有该独立 track。

### 4.2 ML4H：**不是 ICML workshop；独立 symposium（NeurIPS 渊源）**

- **ICML 官方 workshop 列表无 ML4H**【官方已确认·高】：对 https://icml.cc/virtual/2024/events/workshop 、https://icml.cc/virtual/2025/events/workshop 、https://icml.cc/virtual/2026/events/workshop 三份完整列表全文 grep `ML4H|Machine Learning for Health` **0 命中**（2026 列表有"Structured Data for Health"，是另一 workshop，非 ML4H）。
- **NeurIPS 2025 官方 workshop 列表亦无 ML4H**【官方已确认·高】：https://neurips.cc/virtual/2025/events/workshop 全文 grep 0 命中（有 GenAI4Health、Learning from Time-Series for Health 等其他健康类 workshop）。
- **ML4H 是独立 symposium，PMLR 独立出版**【官方已确认·高】：https://proceedings.mlr.press/ 卷列表原文——v116 "NeurIPS 2019 ML4H Workshop"、v136 "NeurIPS 2020 ML4H Workshop"、v158 "ML4H Symposium 2021"、v193 "2nd Machine Learning for Health Symposium"（2022）、v225 "3rd Machine Learning for Health Symposium"（2023）、v259 "Proceedings or ML4H 2024"（原文笔误照录）、**v297 "Proceedings of ML4H 2025"**。
- **ML4H 2025 届会期/地点**【官方已确认·高】：https://proceedings.mlr.press/v297/ 卷首原文"Volume 297: Machine Learning for Health Symposium, **13-14 December 2025, The Westin San Diego Gaslamp Quarter, San Diego, CA, USA**"，内文每篇标注"Proceedings of the **Fifth** Machine Learning for Health Symposium"。
- **与 NeurIPS 2025 的关系**：NeurIPS 2025 = **San Diego, CA, Dec 2–7, 2025**（https://neurips.cc/Conferences/2025 原始 HTML 逐字"San Diego, CA Dec 2nd - 7th, 2025"；另有 Mexico City 卫星会场 Nov 30–Dec 5）。ML4H 2025 同城、会期紧随其后（NeurIPS 12-07 结束，ML4H 12-13 开始，间隔 6 天） → **"co-located with NeurIPS 2025"为推断**【推断·中】（两个官方事实支撑，但 PMLR/NeurIPS 页面均未逐字写"co-located"；且 NeurIPS 官网警示"Unless an event is listed on neurips.cc, it is not authorized or endorsed by NeurIPS"——ML4H 不在其 workshop 列表，说明它是**独立活动**而非 NeurIPS 官方 workshop）。
- **ML4H 2026 现状**【未知】：https://ml4h.cc/ 与 https://www.ml4h.cc/ 从本环境**网络不可达**（FetchURL network error；curl 返回 000），https://ml4h.github.io/ 404。无法验证 ML4H 2026 是否举办/挂靠何处。注意区分 **MLHC**（Machine Learning for Healthcare，PMLR v340=MLHC 2026）是**另一个**会议，勿与 ML4H 混淆。

### 4.3 AI4Science：**ICML 官方列表中无名为"AI4Science"的 workshop；对应系列名为"AI for Science"**

- 四份官方列表（ICML 2024/2025/2026 + NeurIPS 2025）grep `AI4Science` **0 命中**【官方已确认·高（列表内 absence；不排除其他年份/其他 venue 用此名）】。
- **"AI for Science"系列 workshop 实况**【官方已确认·高】：
  - ICML 2024：**"AI for Science: Scaling in AI for Scientific Discovery"**（2024 列表原文）。
  - ICML 2025：**无**（2025 列表 grep "for Science" 0 命中）。
  - ICML 2026：**"AI for Science: AI Scientists -- Tools, Co-authors, or Founders?"**（2026 列表原文；主题含 AI 科学家工具/合著者/创始人分类、评估标准、署名与治理）。
  - NeurIPS 2025：**"AI for Science: The Reach and Limits of AI for Scientific Discovery"**（2025 NeurIPS 列表原文；含生成/代理模拟器保真度、实验数据稀缺与偏倚、dataset proposal competition）。
- 来源：https://icml.cc/virtual/2024/events/workshop 、https://icml.cc/virtual/2025/events/workshop 、https://icml.cc/virtual/2026/events/workshop 、https://neurips.cc/virtual/2025/events/workshop 。

### 4.4 与本项目（生物序列 proxy 可靠性/部署门控）最相关的 ICML workshop（官方列表原文题名）

| 年份 | Workshop 题名 | 相关性【个人判断】 |
|---|---|---|
| ICML 2026 | **Generative and Agentic AI for Biology** | 生物序列设计+agent 验证器 outlook 的直接对口社区 |
| ICML 2026 | **Statistical Frameworks for Uncertainty in Agentic Systems** | 摘要原文聚焦 distribution-free coverage/risk/**abstention**、anytime-valid 推断——与 CTC/RGS 证书语义最接近的 ICML 2026 workshop |
| ICML 2026 | 3rd Workshop on Multi-modal Foundation Models and Large Language Models for Life Sciences | 蛋白/基因组基础模型评估 |
| ICML 2026 | Structured Data for Health | 健康数据（非 ML4H） |
| ICML 2025 | 2nd Generative AI for Biology Workshop | GenBio 系列（ICML 2026 届改名为 Generative and Agentic AI for Biology） |
| ICML 2025 | Workshop on Multi-modal Foundation Models and Large Language Models for Life Sciences | 同上系列首届 |
| ICML 2024 | ML for Life and Material Science: From Theory to Industry Applications | 生物/材料转化 ML |

（题名均逐字取自 §4.2/4.3 所列官方列表页；ICML 2026 届会期 2026-07-10 前后，列表含具体日期房间。）

### 4.5 ICML 2027 workshop：**CFP 尚未发布，名单未知**

- https://icml.cc/Conferences/2027/CallForWorkshops 页面原文仅一句："The ICML 2027 Call for Workshops will be posted here soon."【官方已确认·高】→ 2027 workshop 名单/申请截止【未知】。
- 会期已定：workshops = **2027-08-05–06**（首页公告）【官方已确认·高】。
- 【往年推测·低–中】按 2025/2026 官方节奏（2025：申请开放 01-21、截止 02-10、通知 03-18；2026：开放 01-21、截止 02-13、通知 03-20、建议投稿 04-24、统一通知 05-14，均见各年 Dates 页）推测 2027：**workshop 申请约 2027-01 下旬开放、02 中旬截止、03 下旬通知；workshop 论文建议截止约 2027-04 下旬、统一通知约 2027-05 中旬**。均为推测。
- 策略相关官方规则：无 proceedings 的 workshop 报告**不构成 dual submission 违规**（CFP 原文）→ 主轨投稿与 workshop 展示可并行【官方已确认·高】。

---

## 5. 问题 (5)：从 2026-12-04 到各截止的周数

计算方式：Python `datetime.date` 差值独立重算（基准日 2026-12-04，Asia/Shanghai 当日；AoE 截止换算为 UTC/北京时间后按日历日差计）。【官方日期+独立重算·高；推测项单独标注】

| 目标 | 日期 | 天数 | 周数 | 性质 |
|---|---|---|---|---|
| 投稿流程更新公告（"by December 15"） | 2026-12-15 | 11 | **≈1.6 周（1 周 4 天）** | 官方 |
| OpenReview 建账建议截止 | 2026-12-31 AoE | 27 | **≈3.9 周（3 周 6 天）** | 官方 |
| 投稿系统开放 | 2027-01-08 | 35 | **=5.0 周** | 官方 |
| **摘要截止** | 2027-01-14 AoE（北京 01-15 19:59:59） | 41 | **≈5.9 周（5 周 6 天）** | 官方 |
| **全文+补充材料截止** | 2027-01-22 AoE（北京 01-23 19:59:59） | 49 | **=7.0 周（整 7 周）** | 官方 |
| 一阶段拒稿通知 | 2027-02-23 | 81 | ≈11.6 周 | 官方 |
| 评审期结束 | 2027-03-16 | 102 | ≈14.6 周 | 官方（配额页） |
| rebuttal 截止（推测 03-29 至 04-04） | ~2027-03-30 | ~116 | **≈16.6 周** | **往年推测** |
| 最终通知 | 2027-05-03 | 150 | ≈21.4 周 | 官方 |
| camera-ready | 2027-05-28 AoE | 175 | =25.0 周 | 官方（AuthorInstructions） |

**口径说明**：任务问"到推测截止的周数"——因 2027 摘要/全文截止**已官方公布**，上表直接给官方值（摘要 ≈5.9 周、全文 =7.0 周），无需推测；仅 rebuttal 等未公布项给推测值并标注。与往年相比：2027 摘要截止比 2026/2025（均 01-23）**提前 9 天**，全文比 2026（01-28）提前 6 天、比 2025（01-30）提前 8 天【官方已确认·高】——**按往年"1 月底"惯性排期会晚一周以上，属实际风险**。

---

## 6. 未知项清单（无法从一手来源验证，不编造）

1. 2027 reviews 放出日、rebuttal 截止日、讨论期起止（官方未公布；§2.2 仅给往年推测）。
2. 首页"Jan 08 '27 \*"/"May 03 '27 \*"星号的脚注含义（原始 HTML 无定义）。
3. 2026-12-15 前将公布的"submission process updates"具体内容。
4. ICML 2027 workshop CFP、workshop 名单、workshop 论文截止（页面明示未发布）。
5. 2027 被拒论文是否可选公开评审材料（2026 有 opt-in，2027 文本未提及）。
6. OpenReview 投稿表单实际字段（Submission invitation 404，尚未创建）。
7. ML4H 2026 是否举办/挂靠（ml4h.cc 本环境不可达）。
8. NeurIPS 2026 D&B CFP 细则（2026 URL 404）；NeurIPS 2027 全部日期（未发布，且超出本任务范围，未检索）。
9. ICML 2027 接受率/投稿量目标、一阶段拒稿比例（官方未公布任何数字）。

---

## 7. 对本项目的含义（全部【个人判断】，非官方结论；引用官方规则处已给来源）

以下仅列 CFP 核对直接触发的投稿约束，**不替代**其他任务的科学审计。

1. **页数硬冲突**：现 NeurIPS 包 V2.8 主文 **9 页**（`HANDOVER_20261201.md:40`），ICML 2027 上限 **8 页**且超页自动拒（§3.1）→ 若投 ICML 须净减 1 页正文并按 icml2027 模板重排；现 5.7pt 压缩 preprint 版式本就自声明"投稿按 venue 模板重排时本压缩口径作废"（`HANDOVER_20261201.md:92`）。93 条参考文献（论文 md [1]–[93] 口径；NeurIPS bib 为 96 条）+附录不限页对 ICML 有利（现 NeurIPS 包 References 第 10–15 页、附录 A 第 16–48 页的结构可重组为 ICML 单文件不限页附录；`HANDOVER_20261201.md:14`）。置信度：高（规则与现状均有一手证据）。
2. **AI 披露声明必须新写**：本项目代码/审计/写作大量 agent 辅助（交接文档全篇可见），落在 GenAI 政策"实质用途"清单内（代码生成、文献综合、大段起草、图表）；政策要求披露**AI 输出如何被验证**——本项目"冻结 JSON+三轮独立复核+协议 SHA 先冻结"纪律（如 `GATE_INCREMENT_AUDIT_20261202.md:14-16` 的 919 项复核）正是可写进声明的验证证据。政策明示披露本身不扣分、未披露可 desk reject。置信度：高。
3. **Contribution Type 选择**【个人判断·中】：主贡献是"可部署退化感知门控+conformal 证书+评价协议"的组合（`PRIOR_ART_NOVELTY_AUDIT_20261203.md:16`）→ **General** 或 **Application-driven** 较贴合；若把卖点改为跨模态等预算基准/审计协议本身，则 **Datasets, Evaluations and Benchmarks** 有明确官方口径支持（"auditing or stress testing""new evaluation methodologies"，且"不需要新学习算法"）。**Negative Results 不适用**（论文主贡献非负结果，负结果只是披露成分）。类型决定评审指引与匹配，两阶段评审下首屏主张强度直接影响一阶段去留。
4. **两阶段评审 × 弱基线 headline 风险**：一阶段 AC 快速判断"明显不会被接受"即拒（SAC 复核）。本项目独立审计已裁决"12/12 显著是 vs RandomN 弱基线、胜 always-fallback 仅 5/12、GB1 真实代价 30.77pp"（`GATE_INCREMENT_AUDIT_20261202.md:6-9`；`NARRATIVE_EVIDENCE_AUDIT_20261202.md:23`）——摘要/首屏若只呈现 12/12 而不带强基线限定，在 2027 流程下**一阶段拒稿风险被放大**。V2.8 摘要已含双数字与强基线事实（paper md:13），方向正确。置信度：中（流程规则官方，风险判断为审稿人视角推断）。
5. **互惠评审资格与账号**：须有作者在 **2027-01-14 前**于指定 venue（含 TMLR）有接受论文并维护完整 OpenReview profile；若全体作者不合格，本项目最多投 **1 篇**（Paper 1 单篇够用）且豁免互惠指定。**全部作者 12-31 前建账**（非机构邮箱激活最长 2 周）；作者列表摘要截止后冻结。学生作者无合格论文时这是硬门槛。置信度：高（规则官方；本项目作者资格现状未核验→【未知】，需主会话自查）。
6. **concurrent 窗口**：2026-11-22 之后公开的工作=concurrent（欢迎不强制讨论）。V2.8 已把 8 篇在投稿标注 under review/concurrent 并给 OpenReview URL（`HANDOVER_20261201.md:14`）——**其公开日期是否落在窗口内本次未逐篇核验**（超出本任务范围），建议投稿前按 2026-11-22 阈值复查。置信度：规则高；逐篇核验未做。
7. **匿名化与代码提交**：GitHub `Cunyu-Liu/proxy-function-gap`（`HANDOVER_20261201.md:105`）非匿名 → 投稿正文/补充**不得链接**；代码须匿名 zip 或匿名仓库**冻结分支**；arXiv 预印本可发但投稿不得引用其非匿名版本、评审期不得宣传在投 ICML。本项目"远端服务器+密钥"等运维信息也不得出现在投稿中。置信度：高。
8. **venue 时序**：NeurIPS 2026（Sydney，2026-12-06–12，官方公告见 neurips.cc/Conferences/2025 首页）投稿截止已过且稿件状态 `DRAFT_NOT_SUBMITTED`（paper md:9）→ 现实目标为 **ICML 2027（01-22 截止）** 或 **NeurIPS 2027（截止未公布【未知】，往年约 5 月【往年推测】）**。ICML 通知 05-03 早于 NeurIPS 2027 推测截止 → 被拒后转投 NeurIPS 2027 时序上可行（推测）；**同一稿件不得同时在投两会**（dual submission，官方）。TMLR 保底不受会期约束（rolling，官方常识级判断，本次未抓 TMLR 页面→标注个人判断）。
9. **workshop 并行选项**：无 proceedings 的 ICML workshop 不违反 dual submission（官方）→ 可主轨投稿+workshop 展示并行；但 **ML4H 不在 ICML**（§4.2），若瞄准 ML4H 需按独立 symposium 的 CFP 另行核对（2026 届信息【未知】）。

---

## 8. 证据清单（全部外部事实的 URL 与访问方式；访问日均为 2026-12-04）

### 8.1 成功抓取的一手来源

| # | URL | 方式 | 用途 |
|---|---|---|---|
| 1 | https://icml.cc/Conferences/2027 | FetchURL 提取文本 + curl 原始 HTML（/tmp/icml2027_home.html） | 会期/地点公告、滞后 CFP 公告、首页日期卡、倒计时 JS 变量（abstractdeadline/papersubmissiondeadline） |
| 2 | https://icml.cc/Conferences/2027/Dates | FetchURL + curl（/tmp/icml2027_dates.html） | 6 项官方日期；rebuttal/reviews/camera 关键词 0 命中复核 |
| 3 | https://icml.cc/Conferences/2027/CallForPapers | FetchURL + curl（/tmp/icml2027_cfp.html） | CFP 全文、修订记录、12-15 预告、全部政策页 href、样式文件链接 |
| 4 | https://icml.cc/Conferences/2027/AuthorInstructions | FetchURL | 8 页/50MB/20MB、AI 披露位置、补充材料同截止、双盲细则、response 流程、camera-ready 05-28/问卷 05-11、concurrent 2 个月定义、papercheck |
| 5 | https://icml.cc/Conferences/2027/ContributionTypes | FetchURL | 7 类定义、评审匹配/确认机制、"非独立 track 无独立配额"原文 |
| 6 | https://icml.cc/Conferences/2027/UseOfGenerativeAIByAuthors | FetchURL | 强制披露清单、豁免、验证要求、8 示例、执法 |
| 7 | https://icml.cc/Conferences/2027/ReciprocalReviewingAndSubmissionQuotas | FetchURL | 20/6/3/2/1 配额、合格 venue 清单、**评审期 02-24–03-16**、执法 |
| 8 | https://icml.cc/Conferences/2027/CallForWorkshops | FetchURL | "will be posted here soon"原文 |
| 9 | https://icml.cc/Conferences/2026/Dates | FetchURL | 2026 全部官方日期（rebuttal 03-30 等）+workshop 节奏 |
| 10 | https://icml.cc/Conferences/2026/CallForPapers | FetchURL | 2026 格式/政策（8 页、出席可选、原始稿公开、互惠 2 篇上限） |
| 11 | https://icml.cc/Conferences/2025/Dates | FetchURL | 2025 全部官方日期（rebuttal 03-31、camera-ready 06-09 等） |
| 12 | https://icml.cc/Conferences/2025/CallForPapers | FetchURL | 2025 格式/政策（8 页、线下原则、互惠首年） |
| 13 | https://api2.openreview.net/groups?id=ICML.cc/2027/Conference | curl JSON（/tmp/icml2027_or_group.json） | venue 存在性、title/location、cdate/mdate/start_date 时间戳 |
| 14 | https://api2.openreview.net/invitations?id=ICML.cc/2027/Conference/-/Submission | curl JSON | 404 → 投稿表单未创建 |
| 15 | https://openreview.net/group?id=ICML.cc/2027/Conference | FetchURL（仅 JS 壳页脚） | CFP 指定的投稿入口 URL 存在性；内容核验改走 API（方法局限已记录） |
| 16 | https://icml.cc/virtual/2026/events/workshop | FetchURL（全文存 tool-results） | 2026 workshop 全列表；AI4Science/ML4H 0 命中；GenBio/UQ-Agentic/AI for Science/Structured Data for Health 题名 |
| 17 | https://icml.cc/virtual/2025/events/workshop | FetchURL（全文存 tool-results） | 2025 列表；"for Science" 0 命中；2nd GenBio、MMFM Life Sciences 题名 |
| 18 | https://icml.cc/virtual/2024/events/workshop | FetchURL（全文存 tool-results） | 2024 列表；AI for Science: Scaling、ML for Life and Material Science 题名 |
| 19 | https://neurips.cc/virtual/2025/events/workshop | FetchURL（全文存 tool-results） | NeurIPS 2025 列表；ML4H 0 命中；AI for Science: Reach and Limits 题名 |
| 20 | https://neurips.cc/Conferences/2025/CallForDatasetsBenchmarks | FetchURL | D&B 是 NeurIPS track 的直接官方证据 |
| 21 | https://neurips.cc/Conferences/2025 | FetchURL + curl（/tmp/neurips2025_home.html） | San Diego Dec 2–7 2025 原文；D&B Chair；NeurIPS 2026 Sydney 公告；"非官网列出不被 NeurIPS 背书"警示 |
| 22 | https://proceedings.mlr.press/ | FetchURL | ML4H 系列卷（v116/136/158/193/225/259/297）；ICML 2025=v267、2026=v306 |
| 23 | https://proceedings.mlr.press/v297/ | FetchURL | ML4H 2025（第五届）会期/地点/卷首原文 |

### 8.2 抓取失败/不可达（如实记录）

| URL | 结果 |
|---|---|
| https://ml4h.cc/ 、https://www.ml4h.cc/ | FetchURL network error；curl HTTP 000（连接失败）→ ML4H 2026 信息【未知】 |
| https://ml4h.github.io/ | HTTP 404 |
| https://neurips.cc/Conferences/2026/CallForDatasetsBenchmarks | HTTP 404 |
| https://api2.openreview.net/venues?id=ICML.cc/2027/Conference | HTTP 404（该 API 路径不存在，改用 groups 端点成功） |

### 8.3 本地只读证据（路径:行号）

- `HANDOVER_20261201.md:7`（投稿仅剩人工项与 publication-prospective 缺口）、`:14`（R9/V2.8、8 篇在投 concurrent 标注）、`:40`（NeurIPS 包主文 9 页）、`:92`（压缩版式按 venue 模板重排作废）、`:105`（GitHub 非匿名仓库）、`:150`（定位 NeurIPS/ICML 主轨、TMLR/D&B 保底）。
- `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md:9`（`DRAFT_NOT_SUBMITTED`）、`:13`（摘要已含双数字 headline 与强基线事实）。
- `deliverables/reports/docs/GATE_INCREMENT_AUDIT_20261202.md:6-9`（弱基线/强基线裁决）、`:14-16`（协议 SHA 与 919 项复核）。
- `deliverables/reports/docs/NARRATIVE_EVIDENCE_AUDIT_20261202.md:23`（叙事 4 高风险点）。
- `deliverables/reports/docs/PRIOR_ART_NOVELTY_AUDIT_20261203.md:16-21`（组合 novelty 裁决与措辞红线）。

### 8.4 临时取证文件（工作区外，/tmp，只读取证产物）

`/tmp/icml2027_home.html`、`/tmp/icml2027_dates.html`、`/tmp/icml2027_cfp.html`、`/tmp/icml2027_or_group.json`、`/tmp/icml2027_or_sub.json`、`/tmp/neurips2025_home.html`；四份 workshop 列表全文存于本会话 tool-results 目录（路径见各 FetchURL 回执）。工作区内**仅新建本报告一个文件**。

---

## 9. 三遍复核记录（≥3 遍要求）

| 遍 | 方法 | 覆盖 | 结果 |
|---|---|---|---|
| **R1** | FetchURL 提取文本逐页通读 | §8.1 全部 23 个成功来源；2027 CFP/Dates/首页/AuthorInstructions/ContributionTypes/GenAI/配额/Workshops 八页 + 2026/2025 Dates+CFP 四页 + NeurIPS D&B/首页 + PMLR 两页 + 四份 workshop 列表 | 关键日期/规则摘录成文；发现首页公告与 CFP 实况矛盾、AI 披露位置两页措辞差异、首页星号无脚注三处异常并记录 |
| **R2** | curl 原始 HTML/JSON 独立复核（换实现路径） | 2027 CFP 原始 HTML 17 个关键短语逐字命中（Nov. 13/17/20、December 15、8 pages、single file、no separate deadline、two-stage、February 23、May 3, 2027、January 14/22、December 31、more than 20、at most 6、3 or more、AI Disclosure）；首页倒计时变量 `abstractdeadline="2027/01/15 11:59:59 UTC"`、`papersubmissiondeadline="2027/01/23 11:59:59 UTC"` 与 AoE 换算一致；Dates 页 rebuttal/reviews/discussion/camera 关键词 0 命中；OR API 时间戳独立换算（cdate 2026-10-19、mdate 2026-11-03、start 2027-07-31T15:00Z）；Submission invitation 404 原文；NeurIPS 2025 首页"San Diego, CA Dec 2nd - 7th, 2025"逐字命中 | 全部与 R1 一致，0 矛盾（除已记录的官方页面自身瑕疵） |
| **R3** | 跨源一致性 + 独立重算 + 报告回读 | 摘要 01-14/全文 01-22 四源一致（首页/Dates/CFP/倒计时 JS）；最终通知 05-03 三源一致；camera-ready 05-28 与评审期 03-16 为单源（已降置信度标注"中"）；workshop 归属四份列表 grep 复核（AI4Science/ML4H 0 命中、2025 "for Science" 0 命中）；周数用 Python `datetime.date` 独立重算（27/35/41/49/81/102/150/175 天）；往年 rebuttal 间隔重算（2025：03-13→03-31=18 天；2026：03-12→03-30=18 天）；报告写完后回读一遍核对全部日期/URL/行号引用 | 0 失败；单源项与推测项均已显式标注 |

**复核局限（如实披露）**：2026/2025 CFP 与 Dates 各仅一次 FetchURL（无第二实现路径重抓），但两年日期在 CFP↔Dates 之间互相印证（2026：01-23/01-28 双源；2025：01-23/01-30 双源）；OpenReview 网页版为 JS 壳无法渲染核验，改用官方 API（同一数据源的后端）；ml4h.cc 不可达属环境网络限制，不排除站点本身存续；workshop 列表 grep 的 absence 结论限于"该四份官方列表内无此名"，不外推为"该品牌从未在任何 venue 出现"。

---

## 10. 结论按证据类型汇总（任务五问逐条）

| 问 | 结论 | 类型 | 置信度 |
|---|---|---|---|
| (1) CFP 是否已发布 | **已发布**（Nov 13 初版，Nov 17/20 修订）；首页"posted soon"公告滞后；12-15 前另有投稿流程更新预告 | 官方已确认 | 高 |
| (2) 摘要/论文/补充/rebuttal 截止 | 摘要 **2027-01-14 AoE**、全文 **2027-01-22 AoE**、补充**同全文截止**（官方）；rebuttal **未公布=未知**，往年推测 03-29–04-04；评审期 02-24–03-16、一阶段拒稿 02-23、最终 05-03、camera-ready 05-28 AoE（官方） | 官方已确认 + 未知 + 往年推测（分项标注） | 高/高/低–中 |
| (3) 页数/格式/匿名/评审重点 | 8 页单 PDF+不限 refs/附录、camera-ready 9 页、仅 LaTeX、US letter、50/20MB、双盲、AI 披露强制、两阶段评审、7 类 Contribution Type、Policy B、配额 20/6/3、concurrent=截止前 2 个月内公开；2025/2026 同 8 页规则（往年对照已标注） | 官方已确认（2027 本年规则，非往年推测） | 高（单源项中） |
| (4) ML4H/AI4Science/D&B 是否在 ICML | **D&B 不是 ICML track（是 NeurIPS track；ICML 2027 为主轨贡献类型）**；**ML4H 不是 ICML workshop（独立 symposium，NeurIPS 渊源，2025 届 San Diego 12-13/14）**；**"AI4Science"之名不在 ICML 2024/25/26 列表，对应系列为"AI for Science"（2024/2026 有、2025 无）**；2027 workshop CFP 未发布 | 官方已确认（absence 结论限列表范围；co-located 为推断） | 高（推断项中） |
| (5) 2026-12-04 至截止周数 | 摘要 **41 天≈5.9 周**；全文 **49 天=7.0 周**；建账 27 天≈3.9 周；12-15 公告 11 天；rebuttal（推测）≈16.6 周 | 官方日期+独立重算（推测项标注） | 高 |

**审计员总评（个人判断）**：ICML 2027 的时间线对本项目是**紧但可行**的窗口——距全文截止整 7 周，且比往年提前约一周；真正的硬约束不是日期而是 (a) 9→8 页重排、(b) AI 披露声明、(c) 互惠评审资格与 12-31 建账、(d) 两阶段评审下首屏主张必须携带强基线限定（本项目独立审计已裁决的弱基线问题在 2027 流程下代价更高）。12-15 的流程更新公告是下一个必须复查的官方节点。
