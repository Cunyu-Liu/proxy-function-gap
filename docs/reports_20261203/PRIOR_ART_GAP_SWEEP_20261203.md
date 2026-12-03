# 先验工作 novelty 审计 · 遗漏渠道补扫（Gap Sweep）

- **审计日期**：2026-12-03（Asia/Shanghai）
- **审计角色**：独立 novelty 审计子代理（专属任务＝补扫三册遗漏渠道，只做本任务）
- **输入**：`PRIOR_ART_NOVELTY_AUDIT_A_AGENT_20261203.md`（门控/选择性/conformal 部署）、`PRIOR_ART_NOVELTY_AUDIT_B_AGENT_20261203.md`（现象/评估口径/多表面）、`PRIOR_ART_NOVELTY_AUDIT_C_AGENT_20261203.md`（agent/基础模型决策）
- **比对锚点**：沿用三册口径（C1–C6 / B1–B6 / headline 组合＝dev 校准双条件部署门控 + 退化/id 并列审计 + conformal top-t 精英覆盖证书（α/2 Bonferroni + 分数秩）+ 弃权正决策 + 等预算 BoN functional regret vs RandomN + cluster bootstrap + tie-robust + 多表面生物基准 + 预注册证伪）。本册不重新定义锚点。
- **范围声明**：只补扫三册因渠道受限漏掉的 **Google Scholar / bioRxiv 站内搜索 / PMLR/DBLP（NeurIPS/ICML/ICLR/AISTATS/UAI 2024–2026）/ MLCB/RECOMB 2024–2026**，并复核三册 4 个存疑项。**未触碰论文/图/PPT/其他任务文件，未跑实验**。本文件为唯一交付物，供主会话并入总报告 `PRIOR_ART_NOVELTY_AUDIT_20261203.md`。

---

## 0. 裁决速览（TL;DR）

1. **headline 维持"未被整体抢先"**。补扫渠道（PMLR 18 卷 + NeurIPS 2024/2025 官方 proceedings 共约 2.6 万篇标题全扫 + MLCB 2023/2024/2025 全目录 + RECOMB 2024/2025 全章节 + EPMC/Crossref/OpenReview 交叉）中，**无任何单篇**同时覆盖我方完整组合。
2. **但补扫发现 8 篇三册未收的高相关新命中（新 P1）**，其中两篇组件级重叠度高于三册多数已收条目，**必须补引 + 逐点 delta**：
   - **TRACER / When High Surrogate Scores Mislead**（ICLR 2027 在投）：offline MBO + **理论推导 reliability gate** + **Design-Bench 5 任务**（与我方已引 Design-Bench 同基准，可能含 GFP/UTR 生物面）——"高 surrogate 分≠可靠排序"与我们 C5/C1 直接相邻。
   - **When Accurate Fits Cannot Certify Deployment**（AI4ChipDesign @ NeurIPS 2026 poster）：芯片电迁移域"**精确拟合≠可认证部署** + 部署非可辨识性 + 证书 + **20/20 种子正确返回 ABSTAIN**"——与我们 C5 现象 + C2 弃权是正结果 + 证书可行性**结构级平行**（跨域）。
   - 其余 6 篇：Conformal Alignment（NeurIPS 2024）、Valid Selection among Conformal Sets（NeurIPS 2025）、Conformalized Multiple Testing after Data-dependent Selection（NeurIPS 2024）、LEC 选择条件风险控制+双模型路由（ICML 2026）、Auditing Confidence-Calibrated Benchmarking of Single-Cell Perturbation Models（bioRxiv 2026-10）、TadA-Bench（ICML 2026，TadABench-1M 的已发表升级版）。
3. **4 个存疑项全部复核完毕**（§3）：ConfAgents 题摘错配确认为 **arXiv 元数据摘要错挂**（HTML 全文是真 ConfAgents，CP Judger 机制确认）；crBH 摘要逐字复核与 A/C 描述一致（仍在投）；Fidelity Regret 确认存在且**新增 venue＝NeurIPS 2026 Workshop Sim2Science**；Decision benchmarking 经 bioRxiv API + **JATS 全文 127,780 字符独立重扫**确认 B 册全部关键词断言。
4. **命名碰撞复核维持"无碰撞"**：CTC-Gate / Reliability-Gated Selection / proxy-function gap / functional regret / accuracy-selection mismatch 在 PMLR 18 卷 + NeurIPS 2024/2025 约 2.6 万标题中 **0 命中**；EPMC 精确短语复核与 A/B 一致（CTC＝循环肿瘤细胞缩写过载确认）。
5. **渠道不可用如实披露**（§1）：内置浏览器在本子代理不可用；**Google Scholar 网络层不可达（TCP 连接超时）**；bioRxiv 搜索页 403；**DBLP 被 Anubis 工作量证明反爬挡（两镜像均挡）**；Semantic Scholar 全程 429。已用 **PMLR/NeurIPS 官方 proceedings（比 DBLP 更强的一手来源）+ Europe PMC + Crossref + OpenReview + api.biorxiv.org + JATS + Springer** 替代。残余遗漏风险见 §10。

---

## 1. 渠道可用性诚实记录

| 渠道 | 状态 | 证据 | 替代方案 |
|---|---|---|---|
| 内置浏览器 `mcp__desktop_browser__run` | **不可用** | 调用返回 "This subagent run is not currently running with built-in browser control enabled" | FetchURL + Bash curl/python urllib |
| **Google Scholar** | **网络层不可达** | FetchURL 两次 "fetch failed"；curl 诊断＝对 74.125.195.x:443 **TCP connect timeout**（非 403，是连接被断） | EPMC 精确短语 + Crossref + OpenReview + PMLR/NeurIPS 官方卷全扫（§2 轮 3） |
| **bioRxiv 站内搜索** | **403（Cloudflare）** | `biorxiv.org/search/proxy%20reliability%20gating` → 403；内容页 429 | **EPMC SRC:PPR**（索引 bioRxiv 预印本）+ **api.biorxiv.org/details**（题录+摘要）+ **JATS 全文 XML 可直取**（Decision benchmarking 127,780 字符成功） |
| **DBLP** | **Anubis 反爬挡** | `dblp.org/search/publ/api` 与镜像 `dblp.uni-trier.de` 均返回 "Making sure you're not a bot!"（PoW 挑战，需 JS）；curl/FetchURL/浏览器 UA 均挡 | **PMLR 官方卷页直抓**（proceedings.mlr.press 可达，18 卷全量标题）+ **NeurIPS 官方 proceedings**（proceedings.neurips.cc 可达）+ OpenReview（ICLR）——对目标会议而言是比 DBLP 更一手的全量来源 |
| Semantic Scholar API | **全程 429** | 7 组查询 ×2 重试均 429（与 A/B/C  encountered 一致） | EPMC + Crossref + OpenReview 交叉 |
| PMLR（proceedings.mlr.press） | **可达** | 18 卷全量抓取成功 | — |
| NeurIPS proceedings | **2024/2025 可达；2026 未上线（404）** | 2024＝4,493 篇、2025 main＝5,823 篇全量；`paper/2026` 404（会议 2026-12 进行中，proceedings 未出版） | OpenReview "NeurIPS 2026 poster" venue 条目部分覆盖（§5/§7） |
| MLCB（PMLR） | **可达** | v240＝MLCB **2023**（18 篇）、v261＝MLCB **2024**（10 篇）、v311＝MLCB **2025**（23 篇）全目录；**MLCB 2026 卷未出版** | — |
| RECOMB（Springer LNCS） | **可达（Crossref ISBN 过滤 + Springer 章节页）** | RECOMB 2024＝57 章（ISBN 9781071639894）、RECOMB 2025＝55 章（9783031902529）全章节标题；**RECOMB 2026 卷 Crossref 未注册** | — |
| Europe PMC REST | 可达（间歇 503，重试成功） | 精确短语 + PPR 2026 窗口查询 | — |
| Crossref API | 可达（间歇 429，退避重试成功） | RECOMB 卷定位 + 命名查询 | — |
| OpenReview api2 search | 可达 | crBH/TadABench/新命中全文摘要 | — |
| arXiv abs/HTML | 可达 | ConfAgents/Fidelity Regret 复核 | — |

> **披露纪律**：Scholar 独有索引（学位论文/部分 workshop/非 DOI 文献）与 DBLP 独有聚合无法直接覆盖；但目标会议（NeurIPS/ICML/ICLR/AISTATS/UAI/MLCB/RECOMB/COPA/COLT）的**官方全量 proceedings 已直扫**，对"会议论文是否抢先"这一问题，官方卷比 Scholar/DBLP 检索更强。残余风险见 §10。

---

## 2. 检索方法与复核轮次（≥3 遍交叉检索式，实际 4 轮 / 6 独立渠道）

**轮 1（PMLR/NeurIPS 官方全量标题扫 + 组合窄过滤 + 摘要精读）**
- 抓取 18 卷：ICML 2024/2025/2026（v235/v267/v306）、AISTATS 2024/2025/2026（v238/v258/v300）、UAI 2024/2025/2026（v244/v286/v337）、MLCB 2023/2024/2025（v240/v261/v311）、COPA 2024/2025/2026（v230/v266/v329）、COLT 2024/2025/2026（v247/v291/v336）+ NeurIPS 2024/2025 官方 proceedings。合计约 **26,000 篇标题**。
- 宽关键词过滤（conformal/abstention/selective/surrogate/reliab/regret/protein/biolog/fitness/UTR/mRNA/AAV/capsid/variant/drug/molecul/screening/best-of/top-k/trust/fallback/gating/risk-control/calibrat/sequence-design/Goodhart/proxy）→ 1,204 命中；再按**组合式**窄过滤（conformal×selection/bio/surrogate/trust、abstention×bio、surrogate×reliability/gate、regret×bio/design、bio×calibration/benchmark、gate×reliability/proxy、proxy×reliability/reward、best-of/top-k/risk-control/Goodhart）→ **120 条**；精读 **38 篇完整摘要**（PMLR abs 页 / NeurIPS abstract 页）。

**轮 2（MLCB/RECOMB 专用渠道 + OpenReview 定向）**
- MLCB 三卷**全目录**逐题审（51 篇，非仅关键词命中）+ 6 篇相邻命中摘要精读。
- RECOMB：Crossref `filter=isbn:…,type:book-chapter` 取 2024/2025 两卷**全部 112 章标题**，关键词过滤 + ConformalAMR 章节页全文摘要精读；Crossref 书目查询确认 RECOMB 2026 卷未注册。
- OpenReview search 端点定向：`crBH` / `Conformal Top-k Selection` / `TadABench` / `conformal selection abstention protein` / `surrogate reliability gating deployment` / `functional regret equal budget` → 发现 TRACER、芯片部署非可辨识性、PCCS、MCCS（ICLR 2026）、TadA-Bench（ICML 2026）等新命中并取全文摘要。

**轮 3（命名碰撞精确短语 + bioRxiv 替代渠道 + 交叉复核）**
- **精确短语扫全部 PMLR 18 卷 + NeurIPS 2024/2025 标题**：`CTC[- ]?Gate|Reliability[- ]Gated Selection|proxy[- ]function gap|functional regret|accuracy[- ]selection mismatch|reliability[- ]gated` → **0 命中**（约 2.6 万标题）。
- EPMC 精确短语：`"proxy-function gap"`（0）、`"proxy function gap"`（0）、`"functional regret"`（3，全心理学/临床 regret，无生物序列义）、`"accuracy-selection mismatch"`（0）、`"reliability-gated selection"`（0）、`"CTC-Gate"`（9，全循环肿瘤细胞）、`"proxy reliability" AND gating`（0）、`"surrogate reliability"`（12，全无关域）。
- EPMC **SRC:PPR（bioRxiv 预印本）2026 窗口**日期降序补扫：`(conformal OR abstention OR "selective prediction") AND (protein OR "sequence design" OR UTR OR mRNA OR AAV)`（20 命中）；`conformal AND (selection OR "top-k" OR ranking)`（45 命中）；`("equal-budget" OR "budget-matched" OR "matched-cost") AND (protein OR sequence OR UTR OR fitness)`（**仅 1＝Decision benchmarking**，独立佐证 B 册"最接近"裁决）；`("reliability-gated" OR "CTC-Gate")`（15，全跨域）。
- Crossref 命名查询（CTC-Gate/reliability-gated selection/proxy-function gap/functional regret protein/accuracy-selection mismatch）：无方法同名（CTC turbo decoder/CTC 结肠成像/WSN cluster-head 等无关命中，与 A 册一致）。

**轮 4（存疑项复核 + 新命中摘要补读 + 全文验证）**
- ConfAgents：arXiv abs 页（元数据摘要＝HealthFlow）+ **HTML 全文**（真 ConfAgents，CP Judger/split conformal/消融逐节确认）。
- crBH：OpenReview 全文摘要逐字复核 + venue 状态确认（仍 ICLR 2027 Conference Submission）。
- Fidelity Regret：arXiv abs 页全文摘要 + **Comments venue 字段**（NeurIPS 2026 Workshop Sim2Science）。
- Decision benchmarking：api.biorxiv.org 题录+摘要 + **JATS 全文 XML 独立重扫**（regret/conformal/abstain/best-of/degenerate/one-hot/UTR/AAV/mRNA 均 0 命中；shortfall=2、bootstrap=10）。
- 补读：Conformalized Multiple Testing / Performative Risk Control 完整摘要（轮 1 截断者）；ExAUL/Geometry-Calibrated Conformal Abstention（NeurIPS 2026 poster）；Auditing Confidence-Calibrated Benchmarking / Cilantro-sl / Kinase benchmark（EPMC core 摘要）。

**复核结论**：6 独立渠道（PMLR 官方/NeurIPS 官方/EPMC/Crossref/OpenReview/arXiv+Springer）、4 轮交叉、>60 检索式/过滤式，命中收敛；轮 3/4 新增多为轮 1/2 已见或相邻域。**三册 headline 裁决在补扫渠道下维持**。

---

## 3. 三册存疑项特别复核（4 项，全部闭环）

### 3.1 ConfAgents（arXiv 2508.04915）题摘错配 —— **已解：元数据摘要错挂，全文机制确认**
- **证据**：abs 页（https://arxiv.org/abs/2508.04915）标题＝ConfAgents，但元数据摘要＝HealthFlow/EHRFlowBench 自进化 agent（C 册记录的错配属实，仅 v1，2025-08-06）。**HTML 全文**（https://arxiv.org/html/2508.04915v1）的摘要与正文是**真 ConfAgents**：PKU/HKU/Edinburgh/HDRUK，代码 github.com/PKU-AICare/ConfAgents。
- **全文确认的机制**：**CP Judger**＝标准 split conformal prediction 构造诊断预测集（校准集非一致性分数定阈值 τ）；**预测集含>1 选项→升级**到 AssistAgents 多 agent 会诊 + 迭代动态 RAG；单选项→直接采纳。消融含 w/o CP Judger（退化为朴素置信阈值）。域＝MedQA 等 4 个医疗 QA 基准；声称降成本>50%。
- **裁决更新**：C 册"安全（域不同+证据不足）"→ **"安全（域不同，机制已确认）"**。这是 **per-instance conformal 预测集大小触发"升级到昂贵协作"的分诊门**（fallback＝更多计算/检索，非廉价加性模型），与 C24 Conformal Triage、C2 Flexible Routing 同族；**无**生物序列 proxy 部署、无退化审计、无 top-t 精英覆盖证书、无等预算 BoN regret。**不 preempt**。
- **引用**：可选 P2（跨域 conformal 分诊门对照；若引，**须引全文/标题，不可引 abs 页错挂摘要**，并注明 arXiv 元数据异常）。

### 3.2 crBH 池规模秩修正（OpenReview G7Tr0y1pyj）—— **复核一致，仍在投**
- **证据**：OpenReview search 端点全文摘要逐字复核（https://openreview.net/forum?id=G7Tr0y1pyj）。venue 仍＝**ICLR 2027 Conference Submission**（在投，concurrent）。
- **摘要确认要点**（与 A T1-5 / C D8 描述一致）：top-k 成员资格依赖测试池其他项（非固定结果阈值）；**校准/测试池规模不同→秩空间失配**；exact rank projection 给校准项落入测试 top-k 外的概率；projected conformal statistics + null-proportion-adjusted BH step-up；**主方法保证是渐近 FDR/power**，另给**联合交换性下保守精确有限样本 certified 变体**。
- **delta 维持**：其误差准则＝FDR（top-k 成员选错率），我们＝coverage-first top-t 精英边际覆盖 + 机会损失 + 两臂 α/2 Bonferroni；其 rank projection（概率）≠ 我们 V=rank/n 公共单调变换；其选一个分数序子集，我们在两臂间选臂并给被选臂证书。**C0/分数秩修正须引并区分（concurrent）**，P1 维持。

### 3.3 Fidelity Regret（arXiv 2611.22263）—— **确认存在 + venue 升级**
- **证据**：https://arxiv.org/abs/2611.22263（v1，2026-11-17，Noah Flynn）。全文摘要与 B 册 A1 描述一致（21,362 设计组合子空间、5 实测 gate 库×3 物种、72 cells、均值归一化 regret 0.369、仅 6 cells 零 regret、参考轴依赖 0.113 vs 0.801、拓扑验证并列、oracle whitelist≥25% 仍 30/52 cells 正 regret、匹配 modeled-cost 预算 α=0.34 重打分补救 0.016 vs 0.305/0.034、330/360 cells 改善）。
- **新增事实（B 册未记）**：① **venue＝NeurIPS 2026 Workshop "Sim2Science: ML with Imperfect Scientific Models"**（Comments 字段）——不再只是 arXiv 预印本，引用时须注明 workshop；② 摘要还含"**设计空间优化与冻结语言模型反馈引导搜索会到达高 regret 区域；在匹配零 regret 对照上额外优化反而降 regret**"（B 册未提，强化"优化放大 proxy–function gap"现象）。
- **裁决维持**：B 册 P0 必引、"不得主张首次发现/首次测量该现象"红线不变；related work 区分（遗传回路 simple regret + 验证器并列 + 匹配预算补救 vs 我方门控+证书+tie-robust 扰动守卫+跨模态 BoN-vs-RandomN 等预算协议+预注册证伪）。

### 3.4 Decision benchmarking（bioRxiv 10.64898/2026.10.13.758966）—— **题录/摘要/全文关键词三重确认**
- **证据**：① api.biorxiv.org/details 题录（Ding W, Lu C, Li Y, Gong H, Wang Z；Sydney；2026-10-20；bioengineering）；② 官方摘要与 B 册一致（217 ProteinGym assay、2.47M 变体、95 预测器、matched cost、零样本精度校准后解释发现变异<1/5、calibrated priors 在 20–100 测量超 budget-matched additivity、measured additivity 50–100 测量后反超 top-variant discovery/约 500 global ranking、evidence-based routing）；③ **JATS 全文 XML（127,780 字符）独立重扫**：`regret=0, conformal=0, abstain=0, best-of=0, degenerate=0, one-hot=0, UTR=0, AAV=0, mRNA=0；shortfall=2, bootstrap=10`——**B 册"全文无 regret/conformal/abstain/best-of/degenerate/one-hot/UTR/AAV/mRNA 字样"断言逐词验证通过**。
- **裁决维持**：B 册 P0 必引；"序贯测量 matched-cost decision benchmarking（仅蛋白）vs 我方固定池等预算 BoN functional-regret 部署门控+证书（跨模态）"区分不变。EPMC `equal-budget/budget-matched/matched-cost × protein/sequence/UTR/fitness` 查询**仅命中此篇**，独立佐证其为评估口径侧最接近先行。

---

## 4. 新命中 · Tier 1（三册未收，P1 必引/强烈建议，已读完整摘要）

> 字段：标题/作者/venue/日期/URL → 做了什么 → 与锚点 delta → preempt？→ 引用优先级。
> preempt 判定标准沿用 A 册：是否单篇同时覆盖 headline 全组合。以下均**不整体 preempt**。

### N1. When High Surrogate Scores Mislead: Pairwise Ranking Reliability for Offline Model-Based Optimization（TRACER）
- **作者/venue/日期/URL**：匿名；**ICLR 2027 Conference Submission（在投，concurrent）**；OpenReview 2026-09 投稿窗口；https://openreview.net/forum?id=NwKHjDCNbV
- **做了什么**（全文摘要）：offline MBO 中 surrogate 引导优化在**低支撑区域产生误导性偏好**；"高 surrogate 分数或秩**并不表明诱导的成对排序可靠**"。TRACER 两阶段：Stage I 从采样列表提取高价值组身份并传播到扰动视图 + KAN（B-spline 局部支撑理论）；Stage II 搜索后**整合 offline 支撑与局部预测稳定性证据，用理论推导的 reliability gate 决定何时修订既有优先级**。9 数据集：**Design-Bench 5 任务（19 基线）+ GTOPX/SOO-Bench 4 任务（8 基线）**，两基准平均秩最佳。
- **delta**：
  - vs C1/C5：**"高 surrogate 分≠可靠排序 + reliability gate + offline MBO + Design-Bench"与我方主题直接相邻**，且 Design-Bench 是我方已引基准（其 5 任务可能含 GFP/UTR 等生物面，具体任务需全文确认）。**但**：其 gate 是**搜索/优化过程中成对排序修订门**（生成式 MBO，pool-external 候选），非**固定池 per-surface trust-proxy/fallback-加性/abstain 部署门控**；判据＝offline 支撑+局部预测稳定性，非 dev tail-recall∧regret 双条件。
  - vs C2/C3：无弃权作为正部署决策、无 conformal 证书（"理论推导 reliability gate"非分布无关有限样本证书）、无 α/2 Bonferroni/分数秩。
  - vs C4/B3：无等预算 BoN functional regret vs RandomN、无退化 id 并列审计、无 tie-robust 扰动守卫、无 cluster bootstrap。
- **preempt？**：**不整体 preempt**。**但抢占宽口径**"offline MBO 中 surrogate 排序可靠性门控"（在投，concurrent）。**组件级重叠度高于三册多数已收条目**（同基准 Design-Bench + reliability gate 措辞）。
- **引用**：**新增 P1（必引，注明 ICLR 2027 在投/concurrent）**。在 C1/C5 与 related work offline MBO 段引并区分：搜索时排序修订 vs 部署时臂门控；无证书/退化/等预算 regret。

### N2. When Accurate Fits Cannot Certify Deployment: Deployment Non-Identifiability in AI-Assisted Chip Reliability
- **作者/venue/日期/URL**：Ranjan P（Utrecht University）；**AI4ChipDesign 2026 Poster @ NeurIPS 2026**；OpenReview 2026；https://openreview.net/forum?id=Y5BkJSgBwp
- **做了什么**（全文摘要）：芯片电迁移（EM）加速试验→使用条件外推；"**模型可精确拟合加速区间而部署预测仍不可辨识**"。EMBen-Synth 受控基准（真生成过程已知）：优化器无关构造达 **15.97× 隐藏部署分歧**而加速数据拟合误差≤0.15 log-lifetime；黑箱 ML（MLP/KAN/符号回归）继承风险，物理正则化变体改善；**鲁棒 compatible-set 证书**从 91.8× 中位最坏部署分歧仅降到 88.4×（最优单批试验设计后），**20/20 种子在 2× sign-off 限下正确返回 ABSTAIN**。结论：需部署感知可辨识性检验+显式物理约束，不能只靠加速窗口拟合质量。
- **delta**：
  - vs C5/B1：**"精确拟合≠可认证部署"＝我们"平均精度≠选择价值/部署价值"的跨域同构现象**（芯片 EM vs 生物序列功能）。
  - vs C2：**"证书不可行→正确 ABSTAIN"＝我们"无臂有信号→abstain（弃权是正结果）"的跨域同构**；其 2× sign-off 限≈我们可行性帽/保守代价披露。
  - vs C3：compatible-set 证书（最坏部署分歧界）非 top-t 精英边际覆盖+机会损失；无两臂 α/2/分数秩。
  - vs C1/C4/B3：无 trust-proxy/fallback-加性两臂、无等预算 BoN regret、无退化 id 并列审计、无多生物表面；域＝芯片可靠性物理外推。
- **preempt？**：**不 preempt**（域/estimand/机制不同）。**但现象级+弃权语义+证书可行性三重平行**，是 C5/C2 主张收窄的跨域 concurrent 证据（已发表 NeurIPS 2026 workshop）。
- **引用**：**新增 P1（现象级+弃权语义，跨域 concurrent）**。在 C5/B1 与 C2 弃权讨论处引；我方不得主张"首次揭示精确拟合≠可部署/首次把弃权当正结果"。

### N3. Conformal Alignment: Knowing When to Trust Foundation Models with Guarantees
- **作者/venue/日期/URL**：Yu Gui, **Ying Jin, Zhimei Ren**；**NeurIPS 2024**；https://proceedings.neurips.cc/paper_files/paper/2024/hash/870ccde24673d3970a680bb48496ed63-Abstract-Conference.html
- **做了什么**（全文摘要）：部署 FM 输出前确保对齐人类价值；框架识别**输出满足用户指定对齐准则的单元**，保证**被选单元中规定比例确实满足准则**（与 FM/数据分布无关）；用带真值对齐状态的参考数据训练 alignment predictor，选预测对齐分超数据依赖阈值者，认证其输出可信。应用＝QA + 放射学报告生成。
- **delta**：
  - vs C1/C3：**"conformal + 知道何时信任 FM + 选择保证"措辞高度相邻**（Jin/Ren 与 Confidence on the Focal 同组）。**但**：per-unit **输出对齐选择**（FDR 型"被选单元达标比例"），非 per-surface 两臂 proxy-vs-fallback 部署门控；无退化审计、无 top-t 精英覆盖+机会损失、无两臂 α/2。
  - vs C2/C4/B：无弃权正决策、无等预算 BoN regret、无生物序列/多表面；域＝QA/放射报告。
- **preempt？**：**不整体 preempt**。**但抢占**"conformal 保证用于判断何时信任基础模型输出"宽口径（NeurIPS 2024 已发表，高可见度）。三册均未收＝**显著遗漏**。
- **引用**：**新增 P1（必引）**。related work conformal 信任/选择段引并区分（per-unit 输出对齐 FDR 选择 vs 部署级臂门控+精英覆盖证书+退化+functional regret）。

### N4. Valid Selection among Conformal Sets
- **作者/venue/日期/URL**：Mahmoud Hegazy, Liviu Aolaritei, **Michael I. Jordan**, Aymeric Dieuleveut；**NeurIPS 2025**；https://proceedings.neurips.cc/paper_files/paper/2025/hash/ff9386992bb2b9cee1dddf0bd5f328de-Abstract-Conference.html
- **做了什么**（全文摘要）：多个有效 conformal 预测集（不同模型/方法）中**选最 desirable（如最小）会使覆盖保证失效**；提出**稳定性方法保证被选预测集的覆盖**；扩展到 online conformal + 附加结构精化。
- **delta**：
  - vs C3：**post-selection 有效性核心关切重叠**——他们"选集后保覆盖"，我们"选臂后保被选臂边际覆盖（α/2 union bound）"。语义不同：他们**被选 conformal 集的覆盖**（stability-based），我们**被选臂 top-t 精英边际覆盖+机会损失**；无两臂门控/分数秩/退化/生物。
  - 与 A T1-13 Valid Stopping（同作者 Hegazy）同族；与 Confidence on the Focal（conditional-on-selection）互补定位。
- **preempt？**：**不 preempt**。**但抢占**"在多个 conformal 集/证书间做选择后仍保有效"通用主张（NeurIPS 2025 已发表）。我们 C3 post-selection 修正须引以定位。
- **引用**：**新增 P1（必引，理论）**。与 Confidence on the Focal、crBH 并列于 C3 post-selection 讨论。

### N5. Conformalized Multiple Testing after Data-dependent Selection
- **作者/venue/日期/URL**：Xiaoning Wang, Yuyang Huo, Liuhua Peng, Changliang Zou；**NeurIPS 2024**；https://proceedings.neurips.cc/paper_files/paper/2024/hash/6b99cfe8f27a30d013f49a970aacd6e8-Abstract-Conference.html
- **做了什么**（全文摘要）：数据依赖选择程序后的 conformalized 多重检验；用 **holdout 标记集模拟选择后的扭曲分布**；**按选择规则稳定性自适应挑标记数据构造校准集**，使校准数据与被选测试单元**交换**→有效 conformal p-values + BH 控制**被选子集 FDR**；统一理论框架处理被选子集随机性与 p-value 依赖。
- **delta**：
  - vs C3：**post-selection conformal 有效性**直接相邻——他们**重建交换性**（holdout 模拟选择分布）给被选子集 FDR；我们**两臂 α/2 Bonferroni union bound**给被选臂边际精英覆盖。机制/误差准则均不同；无门控/退化/BoN/生物。
  - 与 N4、Confidence on the Focal、crBH 构成 post-selection conformal 四重相邻，三册仅收后者。
- **preempt？**：**不 preempt**。**但抢占**"数据依赖选择后 conformal 多重检验有效性"通用理论（NeurIPS 2024 已发表）。
- **引用**：**新增 P1（必引，理论）**。C3 post-selection 段引并区分（重建交换性 FDR vs 两臂 union bound 精英覆盖）。

### N6. LEC: Linear Expectation Constraints for Selection-Conditioned Risk Control in Selective Prediction and Routing Systems
- **作者/venue/日期/URL**：Zhiyuan Wang, Aniri, Tianlong Chen, Yue Zhang, Heng Tao Shen, Xiaoshuang Shi, Kaidi Xu；**ICML 2026**；https://proceedings.mlr.press/v306/wang26a.html
- **做了什么**（全文摘要）：FM 答案不可靠+启发式不确定性无统计保证；**选择条件风险控制**＝被接受预测错误概率≤用户指定水平；把选择性预测重构为**选择/错误指示器上的线性期望约束**（直接控制期望接受错误数/期望接受预测数之比＝选择条件边际错误率）；交换性下**仅靠 held-out 校准集的有限样本充分条件**→风险约束下保留最大化阈值；**扩展到双模型路由**（主模型不确定性超阈值→委托后续模型，保持系统级选择条件错误控制）。QA/VQA 实验。
- **delta**：
  - vs C1/C3：**"选择性预测 + 双模型路由 + 选择条件风险有限样本控制"与我方 trust/fallback + 证书结构相邻**（ICML 2026 已发表）。**但**：per-query 路由（主→后续模型，fallback＝更贵模型），非 per-surface 固定池 BoN 臂门控（fallback＝廉价加性模型）；误差准则＝**选择条件错误率（risk-first）**，非 coverage-first top-t 精英覆盖+机会损失；无两臂 α/2 Bonferroni/分数秩/退化审计/弃权正决策/等预算 BoN regret/生物多表面。
  - 与 C2 Flexible Routing（NeurIPS 2026）、C3 Safe Model Routing（AISTATS 2026 workshop）、C4 TACR 同族但**已发表 ICML 2026 主会**，可见度更高。
- **preempt？**：**不整体 preempt**。**但抢占**"选择条件风险控制 + 双模型路由有限样本保证"宽口径。
- **引用**：**新增 P1（必引）**。C1/C3 与 related work conformal 路由段引并区分。

### N7. Auditing Confidence-Calibrated Benchmarking of Single-Cell Perturbation Models
- **作者/venue/日期/URL**：（EPMC 题录，作者见 bioRxiv 页）；**bioRxiv 2026-10-12**；doi:10.64898/2026.10.12.758706
- **做了什么**（EPMC core 摘要）：**只报不确定性区间覆盖的基准会把 UQ 方法排反**：scVI 在 unseen Norman 扰动上，MC dropout 是三者中**校准最差**（名义 0.90 实际覆盖 0.0191）却**是最佳排序信号**（选其最自信 10 个细胞使 DE-gene 误差较随机降 63.6%）；"**校准与排序是不同性质，须分开测量**"。审计自建评测 harness：2 数据集（Norman 2019/Replogle 2022）×6 split×3 模型（scVI/CPA/线性 Ridge）×3 UQ（MC dropout/分位回归/split conformal）；**identity predictor（原样返回输入）在全部 6 split 达扰动效应相关 1.000＝echo ceiling**，scVI 0.27–0.74 是对 echo 而非 null 测量；对常数训练均值预测器，scVI 在 Norman 99.7% cells 胜但 Replogle 仅 0.2%；harness 从未含 null 基线。
- **delta**：
  - vs B1/C5：**"校准≠排序/选择价值"＝我们"平均精度≠选择价值"的跨域同构**（单细胞扰动 vs 生物序列设计）。
  - vs B3：**identity predictor echo ceiling＝退化/恒等预测器伪影**，与我们"退化预测器 id 并列伪影伪造显著"机制平行（他们恒等回显，我们 id 并列）；**null 基线缺失批判≈我们弱基线审计/RPA**。
  - vs B2/C4：无等预算 BoN functional regret vs RandomN 配对、无 cluster bootstrap/tie-robust 扰动守卫、无门控/证书/弃权；域＝单细胞扰动预测基准审计。
- **preempt？**：**不 preempt**。**但现象级（校准≠选择）+ 退化伪影 + 弱基线批判三重平行**（2026-10，concurrent）。
- **引用**：**新增 P1（现象级+评估纪律）**。B1/B3 与 gate_increment 弱基线讨论处引为跨域 concurrent 证据。

### N8. TadA-Bench: A Million-Variant Benchmark for Future-Round Discovery Toward Agentic Protein Engineering
- **作者/venue/日期/URL**：Jin Gao, Juntu Zhao, Zirui Zeng, Jiaqi Shen, Junhao Shi, Dukun Zhao, Yuming Lu, Dequan Wang；**ICML 2026 regular**；https://proceedings.mlr.press/v306/gao26a.html ；OpenReview https://openreview.net/forum?id=KMwrxaoAW4
- **做了什么**（全文摘要）：**TadABench-1M 的已发表升级版**（C 册 D15 记 NeurIPS2025-AI4Science Spotlight/ICLR 2026 在投；本次确认 ICML 2026 regular，同 31 轮 TadA 定向进化、百万变体、Seq2Graph 标签统一）。新框架＝"**agentic 蛋白工程时代，系统应优先排序未来湿实验而非拟合静态测量**"；保 campaign 时间序的**固定数据 replay 任务**（给早期轮，排序仅出现在后期轮的变体）；对齐 DNA/RNA/蛋白视图；**random-split 对照显示强插值，但 future-round 排序与有限预算候选选择弱得多**；进化覆盖比局部数据密度更有信息量。
- **delta**：
  - vs B5/analysis-prospective：**future-round/时间外推 + 有限预算候选选择评价**与我方第 18 analysis-prospective 面/外部面精神相邻；random-split ρ≈0.8 vs temporal ρ≈0.1（旧版摘要）＝**插值≠前瞻选择价值**。
  - vs B2/C4：其"有限预算候选选择"是基准任务指标，非等预算 BoN-B vs RandomN 配对 functional regret + cluster bootstrap + tie-robust；无门控/证书/退化审计/弃权。
  - vs C（agent 包装）：其"agentic protein engineering"是基准定位叙事，无 agent 门控实现。
- **preempt？**：**不 preempt**。**但**"百万变体湿实验 replay + 未来轮发现 + 有限预算选择"基准已发表（ICML 2026），我方前瞻/外部面评价须引以定位。
- **引用**：**新增 P1（升级 C 册 D15：从"可选/基准背景"升为"建议必引"，注明 ICML 2026 已发表 + 与 TadABench-1M 同源）**。B5/前瞻评价段引并区分（基准 replay vs 部署门控+证书+等预算 regret 协议）。

---

## 5. 新命中 · Tier 2（三册未收，P2 建议引，摘要确认）

| # | 标题 / 作者 / venue / URL | 做了什么（摘要确认） | delta（简） | preempt | 引用 |
|---|---|---|---|---|---|
| N9 | **Corrected Max-Rank for Finite-Sample Conformal Prediction** / Schlembach, Smirnov, Winands / **COPA 2026（PMLR v329）** / [abs](https://proceedings.mlr.press/v329/schlembach26a.html) | Max-Rank 秩空间规则有效但**分数空间实现错误**：秩阈值 q 翻译成第 q 个校准分**少一个 order statistic**，正确应为第 (q+1) 个 + **无足够大 order statistic 时 +∞ 约定**；修正后证有限样本覆盖 | **与我方 CTC v2 有限样本分位数 + cap-to-∞ 同类失效的独立证明+修正**（多目标回归域）；强化 A T2-5 "A level is not a rank" 定位：我们贡献＝在 post-selection 两臂证书中证明+修正，非发现 bug 类 | 否 | **P2（C3 cap-to-∞ 定位必引）** |
| N10 | **Max-Rank: Efficient Multiple Testing for Conformal Prediction** / Timans, Straehle, Sakmann, Naesseth, Nalisnick / **AISTATS 2025（v258）** / [abs](https://proceedings.mlr.press/v258/timans25a.html) | 利用 conformal 检验正依赖的 **max-rank FWER 校正**，优于 Bonferroni，可插任何 conformal 程序 | 我们 α/2 Bonferroni 的**依赖感知替代**（C6 多重检验工具相邻）；非生物/非门控 | 否 | P2（C6 可选引） |
| N11 | **Calibrating Decision Robustness via Inverse Conformal Risk Control** / Wenbin Zhou, Shixiang Zhu / **ICML 2026（v306）** / [abs](https://proceedings.mlr.press/v306/zhou26bv.html) | 鲁棒 predict-then-optimize 的鲁棒水平 ad hoc；给**miscoverage + regret 双有限样本保证**，追踪 miscoverage–regret Pareto 前沿供校准 | "conformal + regret + 决策校准"相邻（C3/C4）；但鲁棒优化域，非固定池 BoN/两臂门控/精英覆盖/退化 | 否 | P2 |
| N12 | **SCOPE: Selective Conformal Optimized Pairwise LLM Judging** / Badshah, Emami, Sajjad / **ICML 2026（v306）** / [abs](https://proceedings.mlr.press/v306/badshah26a.html) | 校准接受阈值使**非弃权判断错误率≤α**（交换性下）；Bidirectional Preference Entropy 去位置偏置；α=0.10 实证 FDR≈0.097–0.099 | verifier/judge 选择性 conformal（C2 弃权+评分器相邻）；LLM 成对评判域，非生物 proxy 部署/精英覆盖/BoN | 否 | P2 |
| N13 | **Automatically Adaptive Conformal Risk Control** / Blot, **Angelopoulos, Jordan**, Brunel / **AISTATS 2025（v258）** / [abs](https://proceedings.mlr.press/v258/blot25a.html) | 数据驱动确定条件函数类，**近似条件风险控制**（超越用户给定分组）；回归/分割 | C6 条件覆盖/自适应 CRC 相邻（与 A T1-4 联合证书互补）；非生物/非门控 | 否 | P2 |
| N14 | **KMM-CP: Practical Conformal Prediction under Covariate Shift via Selective Kernel Mean Matching** / Laghuvarapu, Deb, Sun / **UAI 2026（v337）** / [abs](https://proceedings.mlr.press/v337/laghuvarapu26a.html) | KMM 直接控制覆盖误差 bias–variance；**selective 扩展＝识别可靠支撑重叠区域、仅在该子集做 conformal 校正**；分子性质基准覆盖 gap 降>50% | **低支撑重叠→限制校正区域≈我们 C3 加权支撑失败/C2 可行性帽精神**；ConfHit 同作者；分子性质 UQ 非部署门控 | 否 | P2 |
| N15 | **Partial Causal Structure Learning for Valid Selective Conformal Inference under Interventions** / Asiaee, Aryan, Long / **UAI 2026（v337）** / [abs](https://proceedings.mlr.press/v337/asiaee26b.html) | 基因组扰动（Replogle K562 CRISPRi）中交换性仅在"不影响目标"的干预子集内成立；学干预-目标关系选校准干预；**量化误纳影响目标的干预时覆盖退化 + 保守修正** | **C6 交换性审计×生物扰动**相邻；selective conformal 校准子集选择，非部署门控/精英覆盖/BoN | 否 | P2 |
| N16 | **Detecting Antimicrobial Resistance Through MALDI-TOF MS with Statistical Guarantees Using Conformal Prediction（ConformalAMR）** / Corvelo Benz, Miranda, Chen, Sattler, **Borgwardt** / **RECOMB 2025（LNCS，doi:10.1007/978-3-031-90252-9_5）** / [chapter](https://link.springer.com/chapter/10.1007/978-3-031-90252-9_5) | 知识图谱增强 conformal predictor，AMR 预测集覆盖保证 + 降 FDR；Klebsiella pneumoniae 多抗生素 SOTA | **RECOMB/MLCB 渠道唯一 conformal 命中**；分类覆盖/FDR，非序列设计部署门控/精英覆盖/退化/BoN | 否 | P2（conformal 生物应用，填 MLCB/RECOMB 空白） |
| N17 | **Beware of Data Leakage from Protein LLM Pretraining** / Hermann, Fiedler, Nguyen, Nowicka, Bartoszewicz / **MLCB 2024（PMLR v261）** / [vol](https://proceedings.mlr.press/v261/) | 蛋白热稳定性预测：**pretraining-aware split vs naive split**，预训练泄漏平均扭曲性能 11.1% | 校准卫生/泄漏审计相邻（B2/B6，与 CRISPR leakage、AMP split 审计同族）；非门控/证书/BoN | 否 | P2 |
| N18 | **Characterizing uncertainty in predictions of genomic sequence-to-activity models** / Bajwa, Rastogi, Kathail, Shuai, Ioannidis / **MLCB 2023（PMLR v240）** / [vol](https://proceedings.mlr.press/v240/) | Basenji2 复制 ensemble：**参考序列上高置信但错、变异序列上低置信**；eQTL/个人基因组>50% 复制不一致 | B1 现象（置信≠正确）×基因组调控序列相邻；非门控/BoN/退化 id 审计 | 否 | P2 |
| N19 | **Catastrophic Goodhart: regularizing RLHF with KL divergence does not mitigate heavy-tailed reward misspecification** / Kwa, Thomas, Garriga-Alonso / **NeurIPS 2024** / [abs](https://proceedings.neurips.cc/paper_files/paper/2024/hash/1a8189929f3d7bd6183718f42c3f4309-Abstract-Conference.html) | 重尾 reward 误差下 KL 正则不防 reward hacking（catastrophic Goodhart）；实测 reward 模型误差近轻尾 | B 概念背景（proxy–function gap≈reward overoptimization/Goodhart）的**已发表 NeurIPS 2024 代表**；LLM RLHF 域 | 否 | P2（B 概念背景补强） |
| N20 | **Conformal Tail Risk Control for Large Language Model Alignment** / Chen, Shen, Deng, **Lei** / **ICML 2025（v267）** / [abs](https://proceedings.mlr.press/v267/chen25bd.html) | 控制任意 distortion risk measure（损失分位加权平均，含尾风险）；人机评分失准校准；CRC↔L-statistics 联系 | **tail 风险 + 评分器失准**相邻（C5 tail 可靠性/C6）；LLM 对齐域，非生物序列选择 | 否 | P2 |
| N21 | **WATCH: Adaptive Monitoring for AI Deployments via Weighted-Conformal Martingales** / Prinster, Han, Liu, Saria / **ICML 2025（v267）** / [abs](https://proceedings.mlr.press/v267/prinster25a.html) | 部署后在线监控：加权 conformal test martingale 控假警报、适应 mild covariate shift、**诊断 concept shift vs out-of-support shift** | C6 交换性/部署监控相邻；非部署前门控/证书/BoN | 否 | P2 |
| N22 | **Multivariate Conformal Selection（mCS）** / Bai, Zhao, Yu, Yang / **ICML 2025（v267）** / [abs](https://proceedings.mlr.press/v267/bai25d.html)；**Multi-Condition Conformal Selection（MCCS）** / Hao, Liao, Jing, Wei / **ICLR 2026 Poster** / [OR](https://openreview.net/forum?id=giL8Q1V26J)；**Partial Conjunction Conformal Selection（PCCS）** / 匿名 / **ICLR 2027 在投** / [OR](https://openreview.net/forum?id=LPPPJmn37r) | conformal selection 族扩展：mCS 多变量响应 FDR；MCCS 合取/析取多条件 FDR；PCCS r-out-of-d 部分合取（**证明标准 Bonferroni 调整部分合取在 CS 下可失效**） | B Tier C "conformal selection 族"泛称→**具体已发表/在投条目**；FDR 选择语义≠我方 coverage-first 精英覆盖；PCCS 的 Bonferroni 失效结论与我们 α/2 两臂 union bound 语境不同（FDR vs 覆盖）须区分 | 否 | P2（族引用落地；PCCS 注明在投） |
| N23 | **FLIP2: Expanding Protein Fitness Landscape Benchmarks for Real-World ML Applications** / Didi, Alamdari, Lu, Wittmann, Johnston, Amini, Madani, Czeneszew / **ICML 2026（v306）** / [abs](https://proceedings.mlr.press/v306/didi26a.html) | 7 新蛋白 fitness 数据集（酶/PPI/光敏蛋白）+ 真实工程 campaign split；**简单模型常匹配或超 fine-tuned PLM** | B5 基准背景 + B1 现象（PLM 效用受限）；非门控/证书/BoN regret | 否 | P2 |
| N24 | **Performative Risk Control: Calibrating Models for Reliable Deployment under Performativity** / Li, Chen, Mao, Lei, Deng / **NeurIPS 2025** / [abs](https://proceedings.neurips.cc/paper_files/paper/2025/hash/d6c71e8beb41e142e463b16818537ed0-Abstract-Conference.html) | 预测影响结果（performativity）下的迭代校准风险控制，有限样本保证；信用违约实验 | 部署反馈分布漂移相邻（Fannjiang feedback covariate shift 同精神）；非生物/非门控 | 否 | P2 |
| N25 | **Active, anytime-valid risk controlling prediction sets** / Xu, Karampatziakis, Mineiro / **NeurIPS 2024** / [abs](https://proceedings.neurips.cc/paper_files/paper/2024/hash/6eb05d8bc6bd7bb6868c64b5802125bd-Abstract-Conference.html) | RCPS 扩到序贯/自适应数据收集 + anytime-valid；**主动标注预算约束** + 最优 label policy + regret 结果 | C6 RCPS 变体 + 预算相邻；非固定池部署门控/精英覆盖/生物 | 否 | P2 |
| N26 | **Learning Surrogates for Offline Black-Box Optimization via Gradient Matching** / Hoang, Fadhel, Deshwal, Doppa, Hoang / **ICML 2024（v235）** / [abs](https://proceedings.mlr.press/v235/hoang24a.html) | **显式界定 imperfect surrogate 与真实最优的性能 gap**（按 surrogate 匹配潜在梯度场程度 bound 优化质量）+ 梯度匹配 surrogate 学习；材料/化学设计 | **B1 "surrogate 不完美→优化性能 gap"的已发表理论先行**（ICML 2024，早于本稿）；offline MBO 搜索域，非部署门控/等预算 BoN 评价/退化 | 否 | P2（B1 现象溯源补强） |
| N27 | **PerTurboAgent: An LLM-based Agent for Designing Iterative Perturb-Seq Experiments** / Hao, Lee, Wang, Scalia, **Regev** / **MLCB 2025（PMLR v311）** / [vol](https://proceedings.mlr.press/v311/) | LLM agent 自主数据分析+知识检索设计迭代 Perturb-seq，预测候选基因 panel | C 轨 agent×生物实验设计相邻（Regev 组，MLCB 渠道）；**无统计部署门控/证书/退化/等预算 regret**（agent 选实验，非门控 proxy） | 否 | P2（C 轨 agent 背景补强） |
| N28 | **Geometry-Calibrated Conformal Abstention for Language Models** / （OR wAjaheyp6R） / **NeurIPS 2026 poster** / [OR](https://openreview.net/forum?id=wAjaheyp6R) | post-hoc conformal abstention：有限样本参与保证 + 参与条件下正确率数据依赖下界；表征几何校准置信对齐"模型无知" | C21 LLM conformal 弃权族新成员（已接收 NeurIPS 2026）；非生物 proxy 部署 | 否 | P2/备查 |
| N29 | **Uncertainty-aware synthetic lethality prediction with pretrained foundation models（Cilantro-sl）** / bioRxiv 2026-02-25 / doi:10.64898/2026.02.25.708096 | FM 嵌入 + in silico 基因敲除 + conformal 预测集做 SL 基因对可靠实验优先化 | conformal×生物优先化（基因对，非序列设计）；分类覆盖非部署门控 | 否 | P2/备查 |
| N30 | **Systematic Benchmarking of Kinase Bioactivity Models Across Splitting Strategies and Protein Representations** / bioRxiv 2026-04-20 / doi:10.64898/2026.04.20.719590 | 7 架构×352,874 记录×507 激酶×3 split（random/scaffold/target-held-out）；RF≈神经；**树 UQ 在校准与选择性预测指标上超 MC-Dropout** | B2/B5 评估设计敏感性相邻；非门控/BoN regret | 否 | P2/备查 |
| N31 | **When to Trust Simulated Data: Conformal Prediction for Selective Synthetic Data Integration** / Yondem 等 / **COPA 2026（v329）** / [abs](https://proceedings.mlr.press/v329/yondem26a.html) | 合成样本纳入＝**reliability-aware selection**；跨检测器定位一致性非一致性分数 + conformal 接受阈值；自动驾驶/声呐 | "何时信任模拟数据"≈trust surrogate 精神（数据级非 proxy 部署级）；目标检测域 | 否 | 备查 |
| N32 | **What Can Conformal Risk Control Certify for PET/CT Tumour Segmentation?** / Zheng, Ray / **COPA 2026（v329）** / [abs](https://proceedings.mlr.press/v329/zheng26a.html) | 二元 missed-lesion 损失**不可认证**（最小阈值经验风险 0.177>α）vs voxel 损失可认证；"全局阈值救不回网络从未支持的病灶" | **证书可行性/不可行披露≈我们可行性帽/近平凡前缀**（与 CRISPR cohort 算术同精神）；医学分割域 | 否 | 备查（C2 可行性对照） |
| N33 | **Conformal Classification with Equalized Coverage for Adaptively Selected Groups** / Zhou, Sesia / **NeurIPS 2024** / [abs](https://proceedings.neurips.cc/paper_files/paper/2024/hash/c4bf73386022473a652a18941e9ea6f8-Abstract-Conference.html) | 自适应选特征条件下有效覆盖（公平/效率折中） | post-selection 条件覆盖相邻（C3）；非生物/非门控 | 否 | 备查 |
| N34 | **High Probability Risk Control Under Covariate Shift** / Almeida 等 / **COPA 2025（v266）** / [abs](https://proceedings.mlr.press/v266/almeida25a.html) | LTT 重要性加权扩 covariate shift，比 rejection sampling 基线少保守 | C6 加权支撑/移位相邻；非生物 | 否 | 备查 |
| N35 | **Optimal Zero-shot Regret Minimization for Selective Classification with OOD Detection** / Dadalto Câmara Gomes, Romanelli / **UAI 2025（v286）** / [abs](https://proceedings.mlr.press/v286/dadalto-camara-gomes25a.html) | 聚合现成 SC/OOD 检测器，regret 最小化保最坏拒绝风险 | 选择性分类 regret 理论背景；非生物/非部署门控 | 否 | 备查 |
| N36 | **Generative Inverse Design with Abstention via Diagonal Flow Matching** / De Campos, Krebs, Gottschalk / **ICML 2026（v306）** / [abs](https://proceedings.mlr.press/v306/de-campos26a.html) | 架构内生不确定性（Zero-Deviation/Self-Consistency）支持**多生成中选最优 + 不可靠弃权 + OOD 检测**；翼型/燃气轮机/光子学 | "选择+弃权+OOD"组合跨域（工程逆设计）；非生物序列/非 conformal 证书/非 BoN regret | 否 | 备查 |
| N37 | **Target-Aware Bandit Allocation for Scalable Surrogate Optimization in Chemical Space（BOBA）** / Haddadnia 等 / **ICML 2026（v306）** / [abs](https://proceedings.mlr.press/v306/haddadnia26a.html) | bandit 分配 surrogate 推理算力到库分区，免全库推理；超大库虚拟筛选 | 预算感知 surrogate 筛选背景；非部署门控/证书/BoN regret | 否 | 备查 |
| N38 | **Conformal Prediction for Reliable Stock Selections** / Kaya, Nguyen / **COPA 2025（v266）** / [abs](https://proceedings.mlr.press/v266/kaya25a.html) | CP 校准预测集助"判断何时信任预测"选股 | 跨域 trust 选择；金融非生物 | 否 | 备查 |

---

## 6. 新命中 · Tier 3（备查/背景，标题或摘要片段确认）

- **BoN/reward-hacking 理论族（B 概念背景补强，LLM 域）**：Is Best-of-N the Best of Them?（ICML 2025，[abs](https://proceedings.mlr.press/v267/huang25c.html)，coverage 条件决定 BoN 最优性/reward hacking）；Theoretical guarantees on the best-of-n alignment policy（ICML 2025，[abs](https://proceedings.mlr.press/v267/beirami25a.html)）；Revisiting the (Sub)Optimality of Best-of-N（COLT 2026，[abs](https://proceedings.mlr.press/v336/sriraman26a.html)，win-rate 视角 + 可证消除 reward hacking 变体）；Learning to Choose or Choosing to Learn: BoN vs SFT for Bit String Generation（AISTATS 2026，[abs](https://proceedings.mlr.press/v300/somerstep26a.html)，realizability 失败时 BoN 可更优）；Majority of the Bests: Improving BoN via Bootstrapping（NeurIPS 2025）；Scalable BoN Selection via Self-Certainty（NeurIPS 2025）。
- **conformal 方法背景**：Conformal Risk Training（NeurIPS 2025，OCE/CVaR 尾风险端到端）；Beyond Greedy Exits（NeurIPS 2025，bandit 自适应早退阈值）；Aligning Model Properties via CRC（NeurIPS 2024，性质测试→CRC）；Localized Adaptive Risk Control（NeurIPS 2024）；Fast yet Safe: Early-Exiting with Risk Control（NeurIPS 2024）；Conformal Poset Prediction for Label Ranking（COPA 2026）；Geometric CP with Spatial Ranks（ICML 2026，**spatial rank≠我方分数秩 V=rank/n**）；Reliable CP for Ordinal Classification RPS（UAI 2026）；Conformal Selection of Counterfactual Explanations（COPA 2026）；Transductive conformal inference with adaptive scores（AISTATS 2024）；Lightweight Online Multivariate CP（COPA 2026）。
- **MLCB/RECOMB 其余相邻（基准/设计/泄漏背景）**：On Modelability and Generalizability: Drug Synergy Artefacts（MLCB 2023，数据偏倚解释性能变异≤0.22 ΔAUPRC）；Evaluating Tuning Strategies for Sequence Generation with PLMs（MLCB 2023）；RiboGL 核糖体密度预测（MLCB 2024，mRNA 翻译延伸相邻面）；GUANinE v1.0 基因组序列-功能基准（MLCB 2023）；Sequential Optimal Experimental Design of Perturbation Screens（RECOMB 2024）；Contrastive Fitness Learning: Low-N Protein Fitness（RECOMB 2024）；regLM 调控 DNA 设计（RECOMB 2024）；RNA design exact seeding（RECOMB 2025）。
- **EPMC 2026 PPR 窗口外围（标题级确认，未读摘要）**：Source- and Release-Aware Calibration Recovers EGFR Potency Prediction Under Cross-Source and Future-Release Domain Shift（Research Square 2026，校准×未来发布移位）；Local structure-activity landscape roughness detects the activity-cliff failure mode that standard QSAR reliability [misses]（Research Square 2026，可靠性失效模式）；Two-Phase Stratified Pilot Discovery and Streaming Selective Feature Acquisition for Cost-Constrained Prediction（Preprints 2026-11）；Calibrated automatic relevance determination: finite-sample FDR control for variable selection（Research Square 2026）；Answer Well, Refuse Well: Trustworthy Causal Estimation with a Reliability-Gated Foundation Model（Preprints 2026-08，reliability-gated FM+拒绝，跨域）；The Deferral Frontier: Reliability-Gated Selective Prediction for Clinical AI（Research Square，**B 册已收 Bioengineering 2026 版的预印本**）。
- **NeurIPS 2026 poster（OpenReview 可见，proceedings 未上线）**：ExAUL Online Conformal Abstention Under Adversarial Bandit Feedback（[OR](https://openreview.net/forum?id=M3UtnMEDaL)）＝**C 册 C21 已收 arXiv 2506.14067 的已接收版**（venue 升级，非新论文）。

---

## 7. 既有条目 venue 升级 / 交叉验证（补扫对三册的修正）

| 三册条目 | 原记录 | 补扫确认 | 行动 |
|---|---|---|---|
| **Fidelity Regret**（B A1/P0） | arXiv 2611.22263 预印本 | **NeurIPS 2026 Workshop Sim2Science**（abs Comments） | 引用注明 workshop；P0 维持 |
| **TadABench-1M**（C D15） | NeurIPS2025-AI4Science Spotlight / ICLR 2026 在投 | **TadA-Bench，ICML 2026 regular**（PMLR v306 gao26ao；OR KMwrxaoAW4），同源 31 轮/Seq2Graph/百万变体，新增 future-round + 有限预算选择框架 | **升 P1 建议必引**（N8）；注明已发表 + 同源 |
| **CalPro**（A T2-39） | arXiv 2601.07201 | **ICML 2026**（v306 shihab26b，标题变体 "Structure-Aware Sensitivity Bounds"） | 备查→可引已发表版 |
| **Transductive Conformal Inference for Full Ranking**（A T2-10） | NeurIPS 2025 | **官方 proceedings 确认**（2025 hash 0922ceeb…） | 无需改 |
| **GraphFLA**（B B22） | arXiv 2510.24826 | **NeurIPS 2025 Datasets & Benchmarks Track**（官方 proceedings） | 引用注明 D&B |
| **Conformal Prediction for UQ in DTI**（A T2-36） | arXiv 2505.18890 | **COPA 2025（PMLR v266 rakhshaninejad25a）** | 备查→可引已发表版 |
| **Conformal Triage Deployment Audit**（C C24） | CoRR 2026 | **COPA 2026（PMLR v329 li26a）** | 引用注明 COPA 2026 |
| **Multivariate / Multi-Condition Conformal Selection**（B Tier C 族泛称） | "conformal selection 族" | **mCS＝ICML 2025 poster；MCCS＝ICLR 2026 Poster**（具体条目落地） | 族引用→具体引用（N22） |
| **ExAUL**（C C21） | arXiv 2506.14067 | **NeurIPS 2026 poster**（OR M3UtnMEDaL） | 引用注明已接收 |
| **crBH**（A T1-5 / C D8） | ICLR 2027 在投 | **仍在投**（venue 字段复核），摘要逐字一致 | P1 维持，concurrent 注明 |
| **Decision benchmarking**（B A2/P0） | bioRxiv，JATS 全文扫描 | **api.biorxiv 题录+摘要+JATS 127,780 字符独立重扫全部断言通过** | P0 维持 |
| **ConfAgents**（C C10） | 题摘错配，机制无法确认 | **HTML 全文确认 CP Judger 机制**（§3.1） | "证据不足"→"机制确认，域不同"；可选 P2 |

---

## 8. 命名碰撞复核（补扫渠道）

| 检索词 | PMLR 18 卷 + NeurIPS 2024/2025（约 2.6 万标题，精确短语正则） | EPMC 精确短语 | Crossref | 裁决 |
|---|---|---|---|---|
| `CTC-Gate` / `CTC gate` | **0** | 9 命中全＝circulating tumor cells（循环肿瘤细胞） | CTC turbo decoder/CTC 结肠成像/CTC 档案等无关 | **无方法同名**；CTC 缩写过载确认（A/B/C 一致） |
| `Reliability-Gated Selection` | **0** | **0** | 最近＝PSO-LSTM WSN cluster-head（A 册已记） | **无方法同名** |
| `reliability-gated`（修饰词） | **0**（会议标题中未出现） | PPR 15 命中全跨域（联邦负载/LLM agent/老年 RAG/小麦预测/临床 deferral/水下检测/HPC/风机/因果估计 FM/RGB-D） | Deferral Frontier 等 | 修饰词不独占（A 册一致），**会议正式标题中无生物序列门控同名** |
| `proxy-function gap` / `proxy function gap` | **0** | **0** | 无相关（proxy caching/gap junction 等无关） | **术语未被抢占** |
| `functional regret` | **0** | 3 命中全心理学/临床 regret（casual sex/counterfactual/医护失眠），**无生物序列义** | 心理学/哲学 regret | **生物术语未被抢占**（B 册一致） |
| `accuracy-selection mismatch` | **0** | **0** | 无相关（临床 imaging mismatch 等） | **术语未被抢占** |

**结论**：补扫渠道**未发现任何命名碰撞**，三册命名裁决维持。RGS/CTC 缩写过载消歧建议不变（首现全称 + 声明非 RGS 蛋白家族/非循环肿瘤细胞/非时序分类）。

---

## 9. 总裁决与补引清单（并入三册 P0/P1/P2）

### 9.1 headline 裁决
**维持"未被整体抢先"**。补扫的约 2.6 万会议标题 + MLCB/RECOMB 全目录 + EPMC 2026 预印本窗口 + OpenReview 定向中，**无单篇**同时覆盖：生物序列固定池 BoN 部署 + per-surface trust/fallback-加性/abstain 三门 + 退化 id 并列审计 + coverage-first top-t 精英覆盖证书（α/2 Bonferroni + 分数秩 + cap-to-∞）+ 等预算 BoN functional regret vs RandomN + cluster bootstrap + tie-robust + 多表面 + 预注册证伪。新命中各占**部分**要素（§4/§5 逐篇 delta）。

### 9.2 新增组件级重叠警示（须收窄措辞 + 补引）
- **"offline MBO surrogate 排序可靠性门控"**：TRACER（N1，在投）——我方须强调**部署级固定池臂门控 + conformal 证书 + 退化审计 + 等预算 regret**，非搜索时排序修订。
- **"精确拟合≠可认证部署 + 弃权是正结果"**：芯片部署非可辨识性（N2，已发表 workshop）——C5/B1 现象与 C2 弃权语义不得主张首次。
- **"conformal 判断何时信任 FM 输出"**：Conformal Alignment（N3，NeurIPS 2024）——A 册"conformal certificate for proxy deployment"宽口径须再收窄。
- **"选择后 conformal 有效性"**：Valid Selection among Conformal Sets（N4）+ Conformalized Multiple Testing after Data-dependent Selection（N5）+ 既有 Confidence on the Focal/crBH——C3 post-selection 修正须引四重相邻并区分（marginal 两臂 union bound vs stability/重建交换性/conditional）。
- **"选择条件风险控制 + 双模型路由"**：LEC（N6，ICML 2026）——C1/C3 与跨域路由族（Flexible Routing/Safe Model Routing/TACR）并列区分。
- **"校准≠排序/选择 + 恒等预测器伪影 + null 基线缺失"**：Auditing Confidence-Calibrated Benchmarking（N7）——B1/B3 现象与弱基线审计须引为跨域 concurrent。
- **"未来轮/有限预算候选选择基准"**：TadA-Bench（N8，ICML 2026）——B5/analysis-prospective 须引并区分。
- **"有限样本秩→分位数 off-by-one + ∞ 约定"**：Corrected Max-Rank（N9）——强化 A T2-5 定位：我们贡献＝post-selection 两臂证书中的证明+修正。

### 9.3 补引清单（并入三册优先级体系）

**P0（维持三册原有，无新增 P0）**：A 册 Fannjiang PNAS22 / Functional protein mining / TxConformal / Risk-Controlled DFT Selection；B 册 Fidelity Regret（**venue 更新为 NeurIPS 2026 Workshop Sim2Science**）/ Decision benchmarking / Generalisation≠Model-Selection / CRISPR conformal selection。补扫未发现超过这些优先级的新奠基/抢先者。

**P1 新增（8 篇，必引/强烈建议）**：
1. **TRACER / When High Surrogate Scores Mislead**（ICLR 2027 在投，OR NwKHjDCNbV）——注明 concurrent。
2. **When Accurate Fits Cannot Certify Deployment**（AI4ChipDesign @ NeurIPS 2026，OR Y5BkJSgBwp）——现象+弃权跨域。
3. **Conformal Alignment**（NeurIPS 2024，Gui/Jin/Ren）。
4. **Valid Selection among Conformal Sets**（NeurIPS 2025，Hegazy/Aolaritei/Jordan/Dieuleveut）。
5. **Conformalized Multiple Testing after Data-dependent Selection**（NeurIPS 2024，Wang/Huo/Peng/Zou）。
6. **LEC**（ICML 2026，Wang 等）。
7. **Auditing Confidence-Calibrated Benchmarking of Single-Cell Perturbation Models**（bioRxiv 2026-10-12，10.64898/2026.10.12.758706）——concurrent。
8. **TadA-Bench**（ICML 2026，PMLR v306 gao26ao）——升级 C 册 D15。

**P2 新增（建议引）**：N9 Corrected Max-Rank（C3 cap-to-∞ 定位**建议必引**）+ N10 Max-Rank；N11 Inverse CRC 决策鲁棒；N12 SCOPE；N13 Automatically Adaptive CRC；N14 KMM-CP；N15 Partial Causal selective conformal；N16 ConformalAMR（RECOMB 2025）；N17 Protein LLM 预训练泄漏（MLCB 2024）；N18 基因组序列-活性 UQ（MLCB 2023）；N19 Catastrophic Goodhart（NeurIPS 2024）；N20 Conformal Tail Risk Control（ICML 2025）；N21 WATCH（ICML 2025）；N22 mCS/MCCS/PCCS 族落地；N23 FLIP2（ICML 2026）；N24 Performative Risk Control（NeurIPS 2025）；N25 Active anytime RCPS（NeurIPS 2024）；N26 Gradient Matching surrogates（ICML 2024，B1 溯源）；N27 PerTurboAgent（MLCB 2025）；N28 Geometry-Calibrated Conformal Abstention（NeurIPS 2026）；N29 Cilantro-sl；N30 Kinase split benchmark。

**P3/备查**：N31–N38 + §6 全部（BoN 理论族/conformal 方法背景/MLCB/RECOMB 其余/EPMC 外围标题级条目）。

> **引用纪律**：ICLR 2027 在投（TRACER/PCCS/crBH 等）须注明 OpenReview URL + under review/concurrent；bioRxiv 2026-09 后预印本相对我方 2026-11 冻结多为 concurrent；NeurIPS 2026 proceedings 未上线者以 OpenReview venue 字段为准，投稿前复查。ConfAgents 若引须用全文（abs 元数据摘要错挂）。

---

## 10. 残余遗漏风险（诚实披露）

1. **Google Scholar 网络层不可达**（TCP 超时，非仅反爬）：Scholar 独有索引（学位论文/部分 workshop/非 DOI/全文匹配排序）未覆盖。已用 6 替代渠道交叉，且目标会议官方全量 proceedings 直扫（比 Scholar 检索更强），但**仅被 Scholar 索引的极 niche 来源仍可能漏**。
2. **DBLP Anubis 挡**：DBLP 聚合/检索式未用；但 PMLR/NeurIPS 官方卷 + OpenReview（ICLR）+ Crossref ISBN（RECOMB）已覆盖目标会议**全量**，DBLP 独有增量有限。
3. **bioRxiv 站内搜索 403**：搜索页独有排序/全文匹配未用；EPMC SRC:PPR 索引 + api.biorxiv + JATS 替代（Decision benchmarking 全文成功）。**bioRxiv 搜索全文匹配可能漏检仅正文出现关键词者**。
4. **NeurIPS 2026 主会 proceedings 未上线（404）**：仅 OpenReview "NeurIPS 2026 poster" 条目可见（EGBO/Flexible Routing/ExAUL/Geometry-Calibrated 等已捕获）；**主会 accepted 全量不可枚举**，残余风险。MLCB 2026（2026-12 会议）/RECOMB 2026 卷未出版/未注册，同。
5. **Semantic Scholar 全程 429**：S2 独有聚合未用（与 A/B/C 一致）。
6. **ICLR 2027 在投匿名**：TRACER/PCCS/crBH 等可能修改/被拒；以 2026-12-03 可见状态为准，投稿前复查。
7. **RECOMB 付费墙**：除 ConformalAMR 摘要外，其余章节仅标题级确认（足以判域/方法不符，但正文细节重合可能漏判）。
8. **外围条目确认级别**：§6 部分为标题级/摘要片段（已标注）；§4/§5 核心均完整摘要确认。
9. **时间窗**：补扫聚焦 2024–2026（含 2026-12-03 可见最新）；2026-12-03 之后新预印本不在覆盖内，投稿前应再扫。
10. **novelty 审计本质**：无法证明"不存在"，只能证明"在可达渠道+检索式下未发现整体抢占者"。本册闭合了三册点名的 PMLR/DBLP/MLCB/RECOMB 渠道缺口（官方卷直扫），Scholar/bioRxiv 搜索/DBLP 以替代渠道闭合但非原渠道全量。

---

## 11. 给主会话的合并建议

- 本文件＝**遗漏渠道补扫分报告**，请与 A/B/C 三册合并入 `PRIOR_ART_NOVELTY_AUDIT_20261203.md`。合并时：
  - **§4 新 P1 八篇**并入总 P1 清单（与 A 册 P1 19 条、B 册 P1 9 条去重：本册八篇均三册未收，无重复）。
  - **§7 venue 升级表**直接修正三册对应条目（Fidelity Regret workshop / TadA-Bench ICML 2026 / CalPro ICML 2026 / GraphFLA D&B / DTI COPA 2025 / Conformal Triage COPA 2026 / mCS ICML 2025 / MCCS ICLR 2026 / ExAUL NeurIPS 2026）。
  - **§3 存疑项复核结论**替换三册对应"存疑/证据不足"标注（ConfAgents 机制确认；crBH 一致仍在投；Fidelity Regret venue 升级；Decision benchmarking 全文断言验证通过）。
  - **§9.2 组件级重叠警示**并入总"宽口径收窄"表（A 册 §6.2 / B 册 §9 / C 册 §8）：新增 TRACER（offline MBO 门控）、芯片部署非可辨识性（精确拟合≠部署+弃权）、Conformal Alignment（信任 FM）、post-selection 四重相邻、LEC（选择条件路由）、单细胞校准审计（校准≠排序+恒等伪影）、TadA-Bench（未来轮基准）、Corrected Max-Rank（秩→分位数修正）。
  - **headline 裁决三册一致维持**：未被整体抢先；命名无碰撞；缩写过载消歧建议不变。
- **最高优先级行动**（在三册基础上追加）：补引 N1 TRACER + N2 芯片部署非可辨识性 + N3 Conformal Alignment + N4/N5 post-selection 两篇 + N6 LEC + N7 单细胞校准审计 + N8 TadA-Bench + N9 Corrected Max-Rank；§1.1 未引证句补引时把 N7（校准≠排序）与 B 册 P0 一并考虑。
- **残余缺口**（主会话若需闭合）：NeurIPS 2026 主会 proceedings 上线后重扫；MLCB 2026/RECOMB 2026 卷出版后补；Scholar 可达环境（非本子代理）下复核命名与极 niche 来源。

---

*报告完。渠道可用性见 §1；检索轮次/检索式见 §2；存疑项复核见 §3；新命中逐篇 delta+preempt+引用见 §4/§5/§6；venue 升级见 §7；命名碰撞见 §8；总裁决+补引清单见 §9；残余风险见 §10。本任务未触碰论文/图/PPT/其他任务文件，未跑实验；证据缓存于 /tmp/gapsweep/（PMLR/NeurIPS 命中 JSON、摘要 JSON、MLCB/RECOMB 章节、EPMC/Crossref/OR 结果、Decision benchmarking JATS 全文）。*