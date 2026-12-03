# 查重 B：proxy–function gap / functional regret / 评估口径 · 独立 novelty 审计

- 审计日期：2026-12-03（Asia/Shanghai）
- 审计者：独立 novelty 审计子代理（任务 B，只读，不跑实验、不改论文）
- 比对基准：`HANDOVER_20261201.md`（R8）+ `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`（V2.7）
- 本分册文件：`deliverables/reports/docs/PRIOR_ART_NOVELTY_AUDIT_B_AGENT_20261203.md`
  （与 A/C 分册同目录并行，供主会话合并入 `PRIOR_ART_NOVELTY_AUDIT_20261203.md`；本任务未触碰 A/C 文件）

---

## 0. 裁决速览（TL;DR）

1. **名称未被占用**：`proxy-function gap`、`functional regret`（生物语境）、`accuracy-selection mismatch`、`top-decile recall`、`equal-budget`（生物语境）、`RGS / reliability-gated selection`、`CTC-Gate` 在 arXiv / Europe PMC / Crossref / OpenReview / Semantic Scholar 均**无同名命中**。`CTC` 缩写在生物医学文献中＝circulating tumor cells（循环肿瘤细胞），存在缩写碰撞，建议论文首次出现处展开全称。
2. **headline 未被整体抢先**：没有任何单篇预印本/发表同时做出「可部署 dev 校准门控（trust proxy / fallback 加性 / abstain）＋ conformal top-t 覆盖证书 ＋ tie-robust 扰动守卫 ＋ 跨模态（mRNA UTR/翻译起始/蛋白 DMS/AAV）固定池等预算 BoN functional-regret 基准 ＋ tail 关联（非优越）＋ 预注册证伪纪律」。
3. **但 B 类现象与评估口径的各组件已被多篇独立记录，且时间早于本稿（2026-12-01/03）**，最接近的四篇必须引用并仔细区分，否则构成 novelty 过度主张：
   - **Fidelity Regret**（arXiv 2611.22263，2026-11-17，遗传回路设计）：proxy 选择的 simple regret ＋ 验证器并列伪影 ＋ 多库×多物种多表面 ＋ 匹配预算补救。**这是 B 侧现象+评估组合的最接近先行工作**。
   - **Decision benchmarking**（bioRxiv 10.64898/2026.10.13.758966，2026-10-20，ProteinGym 217 assay）：matched-cost 决策基准、精度解释发现变异<1/5、shortfall（regret 类量）、selection-vs-random ＋ assay-bootstrap、proxy-vs-additive 的 evidence-hierarchy routing。
   - **A Generalisation Signal Need Not Be a Model-Selection Signal**（arXiv 2609.39099，2026-09-30）：泛化信号≠模型选择信号、低几何分反而偏好 collapsed predictors。
   - **What Conformal Selection Can Certify in CRISPR Off-Target Design**（arXiv 2611.15555，2026-11-11）：conformal 证书可行性（cohort 算术）＋ benchmark leakage ＋ free baselines。
4. **论文 §1.1 存在一处未引证主张**：「Prior work documents the accuracy–selection mismatch and recommends functional regret under equal-budget controls.」当前 References 无对应条目。该句必须补引（见 §6 P0/P1 清单），否则既是未引证主张、又与本审计发现的先行工作冲突。
5. **措辞红线**：不得主张「首次发现/首次测量 proxy–function gap 现象」或「首次提出等预算 functional regret 评估」。可主张的 novelty 是**可部署门控+证书+tie-robust 协议+跨模态固定池 BoN 基准+预注册证伪纪律**这一组合，以及 tail 关联（非优越）的诚实刻画。

---

## 1. 任务范围与比对基准（B 类主张清单）

本分册只审 B 类（现象 + 评估口径 + 多表面基准），不审 A 类（门控/证书方法本身）与 C 类（其他）。与 A/C 重叠的条目在 §5 标注「移交 A」。

| 编号 | 我方 B 类主张 | 论文出处 |
|---|---|---|
| B1 | proxy–function gap 现象命名；平均精度≠选择价值（Failure 1：Cao PC3 Spearman 0.248 但 BoN-16 收益 0.38%） | Abstract / §1 Failure 1 |
| B2 | 等预算 BoN-B（B=16）functional regret vs RandomN 配对对比；200 种子 ×5000 cluster bootstrap；百分位 95% CI + sign-p；显著（CI 上界<0 ∧ p<0.05）/实质（≥10%，内部锚）双门槛 | §2.1 |
| B3 | 退化（近常数）预测器 id 并列伪影制造假显著（GBA1 18.45%→−1.62%；RBM20 12.94% 可复现但 1e-12 扰动→−2.41%）；tie-robust 三口径（round-1e-9 主口径 + 退化报告 + 1e-10/1e-12 keyed jitter 扰动守卫） | §1 Failure 2 / §2.6 |
| B4 | tail 可靠性（top-decile recall）与选择收益**关联**（场景级 ρ=0.879/0.864/0.818，研究级 ρ=0.927），**非优越**（n=18 反转、Williams p=0.88、信号消融 0 分歧） | §3 关联 / HANDOVER §1b-3 |
| B5 | 多表面基准：17 冻结面 + 第 18 analysis-prospective 面，跨 mRNA 翻译/翻译起始/蛋白功能/荧光/AAV capsid 生产与嗜性 + 2026 外部 ESM2 面（GBA1/RAD51D/GCK） | §3.1 / §3.5 |
| B6 | 跨研究失效/负迁移（Failure 3：GSE349290 正确拒绝；eTIS CNN −24.06% 负迁移，机制打分前可审计） | §1 Failure 3 / §3.5c |

---

## 2. 检索方法与覆盖（≥3 轮交叉检索式）

数据源与工具：arXiv API（`export.arxiv.org/api/query`）、Europe PMC REST（覆盖 bioRxiv/medRxiv/PubMed，`resulttype=core` 取摘要）、bioRxiv API（`api.biorxiv.org/details`）+ JATS 全文 XML、Crossref API、OpenReview API（`api2.openreview.net/notes/search`）、Semantic Scholar Graph API。Google Scholar 直接访问被 403 拒绝（见 §7 遗漏风险）。所有命中均**读摘要/页面确认**，未凭印象。

- **第 1 轮（核心词组）**：arXiv 15 式 + Europe PMC 16 式 + S2 12 式。
  词组：`"proxy-function gap"`、`"proxy function gap"`、`"functional regret"`、`"accuracy-selection mismatch"`、`"equal-budget" AND (protein/UTR/sequence design)`、`"best-of-N" AND (protein/UTR/sequence design)`、`"tail recall"`、`"top-decile recall"`、`"surrogate reliability"`、`"tie-breaking" AND (fitness/deep mutational)`、`"degenerate predictor"`、`"selection value" AND proxy`、`"reward overoptimization"`、`"conformal" AND "protein fitness"`、`"selective prediction" AND (protein/molecular/UTR)`、`"budget-matched"`。
- **第 2 轮（同义改写 + 基准类 + 名称查重）**：arXiv 13+14 式 + Europe PMC 12 式 + Crossref 6 式 + OpenReview 5 式。
  词组：UTR/AAV/capsid benchmark、`"protein fitness" AND evaluation AND (top-k/regret)`、`Goodhart AND (protein/sequence design/biological)`、`surrogate AND abstention`、`"when to trust" AND (surrogate/proxy)`、`regret AND "sequence design"`、`"one-hot" AND fitness AND baseline`、ProteinGym/FLIP/Fit4Function/RNAGym、`"conformal" AND "top-k"/"model selection"`、`"early enrichment"/BEDROC AND "virtual screening"`、`"conformal selection"`、`"offline model-based" AND "biological sequence"`、`"reliability-gated selection"`、`"CTC-Gate"`、`"multi-surface"`、`"functional" AND "regret" AND "design"`。
- **第 3 轮（2025–2026 新预印本补漏 + 日期排序补扫）**：arXiv 8 式（relevance）+ 5 式（**submittedDate 降序**，防 relevance 埋没极新 exact match）+ Europe PMC 8 式 + 逐篇摘要精读（id_list 批量取全文摘要；Decision benchmarking 取 JATS 全文 68k 字符做关键词扫描）。
  日期排序补扫词组：`"sequence design" AND evaluation AND regret`、`fitness AND "simple regret"`、`UTR AND selection AND ribosome`、`surrogate AND "biological sequence" AND reliability`、`proxy AND function AND gap`。

检索时间窗：2023-01-01 至 2026-12-31（Europe PMC 加 `FIRST_PDATE` 过滤；arXiv 不限年份但重点核对 2025–2026）。限流处理：arXiv/S2/bioRxiv 均遇 429，采用 15s 间隔 + 指数退避重试；bioRxiv 网页 429 改走 API+JATS。

---

## 3. 逐篇比对表 · Tier A（高度相邻，必须引用 + 仔细区分）

> 每篇给出：标题/作者/venue/日期/URL → 它做了什么 → 与 B1–B6 逐点 delta → preempt 裁决 → 是否需新增引用。
> delta 记法：`≈` 重合 / `≠` 我方独有 / `∅` 对方未做。

### A1. Fidelity Regret: Measuring Simulator Misspecification in Verifiable Design
- **作者/venue/日期/URL**：Noah Flynn；arXiv:2611.22263v1（q-bio/遗传回路设计）；2026-11-17；https://arxiv.org/abs/2611.22263
- **它做了什么**：在遗传回路（genetic-circuit）设计中，拓扑验证器只能确认程序是合法回路，物理性能排序需模拟器。定义 **fidelity regret ＝ 廉价模拟器选择设计时相对参考的 simple regret**，在 21,362 个设计组合子空间（5 个实测 gate 库 ×3 个物种，72 cells）上测量。均值归一化 regret 0.369，仅 6 cells 零 regret；regret 强依赖参考轴（同一酵母库 cytometry quality 0.113 vs growth burden 0.801）。**拓扑验证把所有合法 gate 赋值并列（tie）**，oracle whitelist 保留≥25% 设计空间仍在 30/52 cells 留正 regret。在**匹配 modeled-cost 预算**下比较补救：固定规则花 α=0.34 预算对廉价模拟器 top 设计用参考重打分，均值超额 regret 0.016（cheap-only 0.305、reference-only 0.034），330/360 cells 改善。结论：任何经模拟器/数字孪生优化的工作流都可能「满足验证器却在真实物理目标上表现差」，fidelity regret 是跨域检测此 gap 并比较预算感知补救的可迁移模板。
- **逐点 delta**：
  - B1 ≈：明确陈述「满足 verifier/proxy 却在真实目标上差」＝proxy–function gap 的广义表述；**≠** 我方命名 proxy–function gap 并落到 mRNA/蛋白/AAV 具体失效机制（窗口盲区/天花板删失/位置组成漂移）。
  - B2 ≈：用 simple regret（max−selected）＋匹配预算；**≠** 我方是 **BoN-B=16 vs RandomN 配对对比 + 相对 regret 降低 + cluster bootstrap CI/sign-p + 显著/实质双门槛**；对方是单设计 simple regret 的 per-cell 归一化，无 BoN-vs-RandomN 等预算配对、无 cluster bootstrap、无 10% 实质锚。
  - B3 ≈：验证器并列（tie）导致选择由排序键决定、正 regret 持续＝并列伪影现象；**≠** 我方有**退化检测器（round-1e-9 最大并列组≥0.5）+ 三口径 tie-robust 协议 + 1e-10/1e-12 keyed jitter 扰动守卫 + 可复现≠有效（RBM20 三实现逐位一致仍崩塌）**的系统审计；对方未做扰动守卫/退化检测器。
  - B4 ∅：对方无 tail-recall↔收益关联分析。
  - B5 ≈：多库×多物种＝多表面（72 cells）；**≠** 我方跨**模态**（mRNA UTR/翻译起始/蛋白 DMS/荧光/AAV capsid）17+1 面 + 2026 外部 ESM2 面；对方限于遗传回路 DNA 组合子空间。
  - B6 ∅：对方无跨研究负迁移/正确拒绝叙事。
  - 方法层 ∅：对方**无** dev 校准双条件门控、**无** trust/fallback/abstain 三分类部署策略、**无** conformal top-t 覆盖证书、**无** 预注册证伪预测。
- **preempt 裁决**：**不抢先我方 headline**（门控+证书+跨模态 BoN 协议）。**但部分抢先**「首次在生物设计中测量 proxy 选择 regret gap + 并列伪影 + 多表面 + 预算感知补救」这一宽主张——对方 2026-11-17 已发，早于本稿。**我方不得主张首次发现/首次测量该现象**。
- **需新增引用**：**是（P0，必引）**。related work 须明确：Fidelity Regret 在遗传回路独立提出 fidelity/simple regret + 验证器并列 + 匹配预算补救；我方增量＝可部署门控+conformal 证书+tie-robust 扰动守卫+跨模态固定池 BoN-vs-RandomN 等预算协议+预注册证伪。

### A2. Decision benchmarking reveals when protein foundation models add experimental value
- **作者/venue/日期/URL**：Ding W, Lu C, Li Y, Gong H, Wang Z（Zhiyong Wang，University of Sydney）；bioRxiv；2026-10-20；doi:10.64898/2026.10.13.758966；https://www.biorxiv.org/content/10.64898/2026.10.13.758966v1
- **它做了什么**（据 JATS 全文 68k 字符确认）：跨 **217 个 ProteinGym assay、2.47M 变体、95 个预测器**的 **decision benchmarking**，在 **matched cost** 下评估模型与测量是否改善决策。核心发现：**零样本精度（absolute Spearman）校准后解释发现（discovery）变异<1/5**；零样本相关与校准 top-1% recall 的 Pearson r=0.44。**Calibrated priors 在 20–100 测量预算超过 budget-matched additivity**，但随组分测量累积优势收窄；**measured additivity 在 50–100 测量后于 top-variant discovery 反超零样本**（global ranking 约 500）。指标含 top-20 enrichment of measured top-1%（fold over random）、discovery rate、**shortfall（best measured 距 pool max 的差＝regret 类量）**、rank gap、recall；**targeted selection minus random sampling on shared holdouts + 95% assay-bootstrap CI**；deterministic shared splits 保 matched comparison。**Evidence hierarchy（四序贯证据检查、固定优先级）给出 assay 级起始策略推荐，fallback 为 additive/low-data 监督模型**；real routing vs random routing 置换检验（10,000 次）；leave-one-protein 阈值重估保留 216/217；2,000 次 protein-clustered 扰动 retention 0.877–0.963。全文**无 regret/conformal/abstain/best-of/degenerate/one-hot/UTR/AAV/mRNA 字样**。
- **逐点 delta**：
  - B1 ≈：精度≠选择价值（accuracy 解释 discovery<1/5）在蛋白多 assay 上已记录；**≠** 我方落到具体失效机制 + 跨模态 + 命名。
  - B2 ≈：matched-cost、selection-vs-random、assay-bootstrap、shortfall（regret 类）；**≠** 我方 **固定池 BoN-B=16 vs RandomN 配对 functional regret + cluster bootstrap（pool/gene/position/tile 单元）+ 显著/实质双门槛**；对方是**序贯测量/主动学习**语境（acquisition rounds、measurement budget），shortfall 是 best-measured 距 pool-max，非 BoN-B 选择 regret 的等预算配对估计量。
  - B3 ∅：对方无退化/id 并列伪影审计、无扰动守卫（其 protein-clustered 扰动是 routing 稳健性，非 score-jitter tie 守卫）。
  - B4 ≈：零样本相关↔top-1% recall 关联（r=0.44）；**≠** 我方 tail-recall↔BoN 收益关联（ρ=0.879/0.927）+ 明确非优越证伪。
  - B5 ≈：蛋白 DMS 多 assay（217）；**≠** 我方跨模态（mRNA/翻译起始/蛋白/荧光/AAV）+ 2026 外部面；对方**仅蛋白**。
  - B6 ∅：无跨研究负迁移/正确拒绝。
  - 门控 ≈：evidence-hierarchy routing ＋ additive fallback ≈ trust-proxy/fallback 思路；**≠** 我方是**预注册 dev 校准双条件（tail-recall+regret）+ 退化审计 + abstain + conformal 证书**的可部署门控；对方是基准衍生的固定优先级推荐图（benchmark-level recommendation），非部署决策层、无证书、无弃权。
- **preempt 裁决**：**不抢先 headline**。**部分抢先**「精度≠选择 + matched-cost 决策基准 + proxy-vs-additive routing」在蛋白 DMS 的宽主张（2026-10-20 早于本稿）。
- **需新增引用**：**是（P0，必引）**。这是评估口径侧最接近的已发预印本；related work 须区分「序贯测量 matched-cost decision benchmarking（蛋白）」vs 我方「固定池等预算 BoN functional-regret 部署门控 + 证书（跨模态）」。

### A3. A Generalisation Signal Need Not Be a Model-Selection Signal
- **作者/venue/日期/URL**：Nagarsekar A, Bhat MPA, Nesarkar A, Godhwani V, Yedida R, Challa A, Sravan D, Saha S；arXiv:2609.39099v2；2026-09-30；https://arxiv.org/abs/2609.39099
- **它做了什么**：计算生物学模型选择常用训练域内验证数据，部署却在域外。测试用 Hessian 范数启发的 forward-only proxy 及常见 Hessian 度量，跨**分子性质、蛋白 fitness、药物响应**任务给候选模型排序。反假设：几何度量并不随验证 Spearman 恶化而更有用；proxy 仍与泛化 gap 相关，**但该信号不能可靠识别部署最优模型**；曲率界不保跨模型排序，**低几何分甚至偏好 collapsed predictors**。结论：泛化信号≠模型选择信号。
- **逐点 delta**：B1 ≈（泛化/精度信号≠选择信号）；B3 ≈（collapsed/degenerate predictors 被偏好）；**≠** 对方 proxy 是 Hessian 几何泛化代理、决策是跨 shift 模型选择，**非序列-功能 surrogate 的 BoN 候选选择**；B2/B4/B5/B6 ∅（无 functional regret/BoN/门控/证书/多表面生物设计基准/tail 关联）。
- **preempt 裁决**：**不抢先**（不同 estimand 与决策对象）。但「精度/泛化≠选择 + collapsed predictor」现象已被记录，我方 Failure 1/2 不得写成首次发现。
- **需新增引用**：**是（P0）**，作为现象相邻先行工作。

### A4. What Conformal Selection Can Certify in CRISPR Off-Target Design: Benchmark Leakage, Free Baselines, and a Finite-Sample Cohort Requirement
- **作者/venue/日期/URL**：Malekpouri M, Lotfi S；arXiv:2611.15555v1；2026-11-11；https://arxiv.org/abs/2611.15555
- **它做了什么**：质疑 conformal selection 作为 ML CRISPR guide 设计安全层的证书可达性。算术约束：conformal p-value 下限 1/(cohort+1)，BH 选择要认证单候选需 cohort ≥ pool/错误率；公共 cohort 仅 10 条验证 guide，2000 池@10% 需 20000 → >96% splits 接受集为空。两个基准发现：标准 CIRCLE-seq 文件 10 guides 挂在 80 个 on-target 字符串下，按 sequence 列分组 CV 导致 train/test 同 guide（**leakage**）；纠正后 pair-level 判别与 per-guide fidelity 崩塌；去泄漏后**训练-free 位置权重分与近匹配基因组位点裸计数不被训练 oracle 击败（free baselines）**。给出纠正协议、新模型须击败的基线、认证管线所需 cohort 规模。
- **逐点 delta**：B2 ≈（calibration hygiene/leakage 审计、free baseline 对照）；证书可行性算术 ≈ 我方 feasibility cap C(n,k)≥1/α_arm 精神；**≠** 对方是 **FDR conformal selection（二分类 off-target）**，我方是 **coverage-first top-t 精英覆盖证书 + 两臂 Bonferroni 后选择修正**；B1/B3/B4/B5/B6 ∅（无 BoN functional regret/退化 id 伪影/tail 关联/跨模态多表面/负迁移）；无 trust/fallback/abstain 门控。
- **preempt 裁决**：**不抢先 B 侧 headline**；**A 侧强相邻**（conformal 证书可行性 + leakage + free baselines），**移交 A 分册核对**。
- **需新增引用**：**是（P0）**。我方 calibration-hygiene 消融（3/7→5/7）与 one-hot ridge free baseline 须引此为相邻先行；CTC feasibility cap 须与其 cohort 算术区分。

### A5. Feedback-Calibrated Protein Optimization with Batch-Aligned Tail Arbitration (BATA)
- **作者/venue/日期/URL**：Lin Z, Fang X, Fu T, Xu X；arXiv:2609.37808v1；2026-09-29；https://arxiv.org/abs/2609.37808
- **它做了什么**：蛋白优化在有限实验预算下发现高 fitness 序列。现有方法无法随测量累积适应预测证据可靠性变化、保证关键高 fitness 候选正确排序。提出 BATA：用实验反馈**自适应组合 prior-informed 与 task-specific 排序**做下一批选择，**校准聚焦 batch-aligned 高 fitness（tail）区域**。在 GB1/PABP/TrpB 景观，480 测量后 final best fitness 平均 task rank 1.67（最佳）。提出 feedback-calibrated predictor arbitration。
- **逐点 delta**：B4 ≈（tail/高 fitness 区域校准）；trust-proxy/fallback arbitration ≈ 我方两臂选择；GB1 表面重合；**≠** 对方是**主动学习下一批选择（序贯测量）**，非固定池部署门控；B2 ∅（无 BoN-vs-RandomN 等预算 functional regret + cluster bootstrap）；B3 ∅（无退化/id 伪影/扰动守卫）；无 conformal 证书、无 abstain；B5 仅蛋白 3 景观。
- **preempt 裁决**：**不抢先**。tail 校准 + predictor arbitration 思路相邻，须区分序贯 AL vs 固定池部署门控。
- **需新增引用**：**是（P1）**。

### A6. Benchmark Averages Hide the Failures That Matter: Quantizing ESM-2 for Protein Variant-Effect Prediction
- **作者/venue/日期/URL**：Shao Q；bioRxiv；2026-08-15；doi:10.64898/2026.08.10.744024
- **它做了什么**：基准 6 种数值精度配置 ESM-2（650M–15B）在完整 ProteinGym 替换基准（201 assay、2.41M 变体），**paired bootstrap clustered on protein**。三发现反常识：(1) **基准均值掩盖决定可部署性的失效**——任何配置均值相关变化<0.007，但 INT8 动态量化在 3B 与 fp32 均值不可区分（p=0.34）却把单 assay ρ 从 0.591 打到 0.223；**选择须按 worst-case 而非 mean**。(2) 对 fp32 的 fidelity 界风险但不能排质量（预测变化幅度 r=0.56–0.81 但不预测方向）。(3) 量化大模型被用小模型支配（18 组合仅 3 Pareto 最优，全 650M）。
- **逐点 delta**：B1 ≈（均值掩盖尾部/单 assay 失效、worst-case 决定可部署性）；B2 ≈（**paired bootstrap clustered on protein**＝我方 cluster bootstrap 同精神）；**≠** 对方是量化精度研究、指标 per-assay Spearman，**非 proxy 选择 BoN functional regret**；B3/B4/B5/B6 ∅（无退化 id 伪影/tail 关联/跨模态/负迁移/门控/证书）。
- **preempt 裁决**：**不抢先**。但「均值≠可部署性 + cluster bootstrap + worst-case」已记录，我方 B1/B2 措辞须承认相邻。
- **需新增引用**：**是（P1）**。

### A7. Abstention Spends Its Budget on Local Label Variance More Than on Novelty: Auditing Conformal Calibration and Selective Prediction under Molecular Scaffold Shift
- **作者/venue/日期/URL**：Srivastava A, Kassetty K；arXiv:2611.01512v1；2026-11-01；https://arxiv.org/abs/2611.01512
- **它做了什么**：审计 split conformal 校准 + 选择性预测用于分子性质预测（lipophilicity 回归、BBBP 分类，Bemis-Murcko scaffold split，固定模型与评估分子、仅变校准折 18 重复）。(i) 覆盖依赖**校准来源**：训练-scaffold 校准低于名义（PICP 0.841@0.90），novel-scaffold 校准恢复（0.904）。(ii) CQR 修正为常数，conformal 化不改变弃权对象。(iii) 弃权分（CQR 宽度/ensemble 方差）追踪**局部标签方差而非化学新颖性**（偏 Spearman 0.067/0.047）。(iv) **固定 assay 预算下，按区间宽度/ensemble 方差门控从不改善 hit precision 超过点预测排序**（预设操作点 + 20 探索设置）；裸 novelty 门在最小预算有小未校正增益。(v) exact conformal selection 在训练-scaffold 校准下超 FDR 目标（0.303@q=0.2）。
- **逐点 delta**：B2 ≈（calibration provenance/hygiene、固定预算门控不增益）；**≈ 我方不确定性门 8/8 坍缩为 always-fallback、gated 仅 3/8 显著胜**的发现精神；**≠** 对方是分子性质（lipophilicity/BBBP）scaffold shift 的弃权审计，**非序列设计 BoN 部署门控**；无 trust/fallback/abstain 三分类、无 top-t 覆盖证书、无退化 id 伪影、无跨模态多表面；B1/B3/B4/B5/B6 ∅。
- **preempt 裁决**：**不抢先**。calibration hygiene + 不确定性门无增益的相邻先行，须引以支撑我方「活性成分＝校准纪律+退化鲁棒，而非不确定性门」。
- **需新增引用**：**是（P1）**。

---

## 4. 逐篇比对表 · Tier B（相邻，建议引用 / related work 增补）

| # | 标题 / 作者 / venue / 日期 / URL | 它做了什么（确认自摘要） | 与 B 类 delta（要点） | preempt | 需引 |
|---|---|---|---|---|---|
| B1 | Activity-specific benchmarking of antimicrobial peptide predictors: when classification performance and virtual screening utility diverge / Cabezas-Mera F 等 / J Cheminform / 2026-11-23 / doi:10.1186/s13321-026-01339-7 | 10 配置×7 AMP 预测器×5 活性数据集，分类指标（MCC/F1/ROC）vs VS 早富集（BEDROC α=20/AUPRC/EF 0.5–10%），1:50 active:decoy×200 迭代，配对置换检验，嵌套 CV 分离模型选择与评估，CD-HIT 90% 冗余控制；无单一预测器普适优越，冗余控制后排序重排 | B1 现象（分类精度≠选择/早富集价值）在 AMP/VS 已记录；≠ 非序列设计 BoN functional regret、无门控/证书/退化审计/跨模态 | 否 | P1 |
| B2 | A Decision-Centric Benchmark of Enrichment and Potency Ranking in CNN-Rescored Molecular Docking / Lai YH, Huang HC / IJMS / 2026-10-28 / doi:10.3390/ijms27219652 | 同一分数同一化合物跨 5 CNS 靶点同时评 enrichment 与 potency ranking；ranking 几乎为零（中位 ρ=0.020）且多种纠正不恢复；enrichment 强基准依赖（decoy 匹配后 ΔAUC +0.153→≤0.05）；无结构分类器 ROC 0.959–0.993 | B1（enrichment≠potency ranking、基准/decoy 伪影）相邻；≠ 小分子 docking 非生物序列设计、无 functional regret/门控 | 否 | P2 |
| B3 | Evidence-aware comparison of sequence-centric machine learning for antibody discovery and optimization / Zhao J, Yan X, Han J, Xie H / Brief Bioinform / 2026-07-01 / doi:10.1093/bib/bbag459 | 2020–2026.06 抗体 ML 结构化映射，三层功能栈+三分析轴；四个框架审计显示 **split units、recovery metrics、computational proxies、sequence novelty 改变 headline 解读**；报告 checklist（数据集/split/负样本构建/生成评估） | B2/B5 评估纪律高度相邻（split 单元/恢复指标/proxy 改变结论）；≠ 综述映射框架非 functional-regret BoN 基准、非门控方法、抗体域 | 否 | P1 |
| B4 | Mitigating Goodhart's law in epitope-conditioned TCR generation using plug-and-play reward designs / Zhang P 等 / Bioinformatics / 2026-08-01 / doi:10.1093/bioinformatics/btag499 | TCR 生成 RL 后训练用 surrogate binding 预测器易 Goodhart：reward 膨胀、分布漂移、生物不合理/非特异序列；plug-and-play 奖励设计（生物先验+ensemble+max-margin/contrastive 特异性）抑制退化序列、限 surrogate-reward 膨胀 | B1 Goodhart/proxy-reward gap 在生物序列生成已记录；≠ 生成/RL 奖励设计非固定池选择评估/门控/证书 | 否 | P1 |
| B5 | Benchmarking uncertainty quantification for protein engineering / Greenman KP, Amini AP, Yang KK / PLOS Comput Biol / 2025-01-07 / doi:10.1371/journal.pcbi.1012639 | FLIP 上 panel 深度学习 UQ，跨分布 shift 比 accuracy/calibration/coverage/width/rank corr；one-hot vs 预训练表征；回顾性 AL/BO；无单一最佳 UQ，**不确定性采样常无法击败 greedy** | B2/B4 相邻（UQ 校准/覆盖、不确定性采样不增益≈我方不确定性门坍缩）；≠ 无 BoN functional regret/部署门控/证书/退化 id 伪影/跨模态 | 否 | P1 |
| B6 | A systematic analysis of regression models for protein engineering / Michael R 等 / PLOS Comput Biol / 2024-05-03 / doi:10.1371/journal.pcbi.1012061 | 不同评估准则可致截然不同结论（取决于 metric 与泛化定义）；回归样本偏倚可误导性能结论；强调校准不确定性 | B1 现象（metric 选择改变结论）蛋白工程先行；≠ 无等预算 functional regret/BoN/门控 | 否 | P1 |
| B7 | Evaluating virtual screening methods: good and bad metrics for the "early recognition" problem / Truchon JF, Bayly CI / J Chem Inf Model / 2007-02-09 / doi:10.1021/ci600426e | BEDROC 提出，早识别问题：全局 ROC/AUC 不反映顶部早富集 | B1/B4 **长期先行**：全局精度≠顶部选择价值早在 2007 VS 已确立；≠ 小分子 VS 非生物序列设计、无 regret/门控/证书 | 否 | P1（现象溯源必引） |
| B8 | Deep Learning for Virtual Screening: Five Reasons to Use ROC Cost Functions / Golkov V 等 / arXiv:2007.07029 / 2020-06-25 | 主张直接优化 ROC/logAUC 促早富集（高阈值合成 hit） | B1/B4 VS 早富集先行族；≠ 非序列设计 regret/门控 | 否 | P2 |
| B9 | Inference for Hit Enrichment Curves, with Applications to Drug Discovery / Ash JR, Hughes-Oliver JM / arXiv:1912.09526 / 2019-12-19 | 富集曲线推断：跨 testing fraction 与跨算法相关、点wise CI/ simultaneous confidence bands、EmProc | B2/B4 统计推断相邻（富集曲线不确定性）；≠ 非 BoN functional regret/cluster bootstrap 部署门控 | 否 | P2 |
| B10 | ProteinGym: Large-Scale Benchmarks for Protein Design and Fitness Prediction / Notin P 等 / NeurIPS 2023 D&B / bioRxiv 2023-12-08 / doi:10.1101/2023.12.07.570727 | 蛋白 fitness/设计大规模基准，Spearman/NDCG/top-recall 等 | B5 蛋白 DMS 基准先行；≠ 无等预算 BoN functional regret/门控/证书/跨模态 | 否 | P2 |
| B11 | RNAGym: Large-scale Benchmarks for RNA Fitness and Structure Prediction / Arora R 等（Marks DS, Notin P）/ bioRxiv / 2025-06-17 / doi:10.1101/2025.06.16.660049 | RNA fitness/二级/三级结构基准，70 标准化 DMS assay>1M 突变、901k 化学映射、215 PDB 结构 | B5 RNA 基准先行；≠ 我方 mRNA UTR 翻译效率面非 RNA fitness DMS、无 regret/门控 | 否 | P2 |
| B12 | Systematic multi-trait AAV capsid engineering for efficient gene delivery (Fit4Function) / Eid FE 等 / Nat Commun / 2024-08-04 / doi:10.1038/s41467-024-50555-y | 均匀采样可制造序列空间的 capsid 库+可复现筛选训练 6 模型，多性状（肝靶向/可制造）设计，88% 库变体验证，跨物种预测 | B5 AAV ML 工程先行；≠ 设计/工程非评估协议/门控/证书；我方 AAV 面用 Ogden19/Bryant21 数据 | 否 | P2 |
| B13 | Improved Off-policy Reinforcement Learning in Biological Sequence Design (δ-Conservative Search) / Kim H 等（Bengio E, Hernández-García A, Park J）/ arXiv:2410.04461v2 / 2024-10-06 | proxy 模型 OOD misspecification；δ-保守搜索限制探索到可靠区，按 proxy 不确定性自适应 δ；DNA/RNA/蛋白/肽 | B1/B6 proxy 可靠性+保守使用相邻（COM 类）；≠ 搜索/训练方法非部署门控/评估协议/证书 | 否 | P2 |
| B14 | Bidirectional Learning for Offline Model-based Biological Sequence Design / Chen C, Zhang Y, Liu X, Coates M / ICML 2023 / arXiv:2301.02931v3 | 离线 MBO 生物序列设计，预训练 LM+线性头 proxy，双向学习+bi-level 平衡 | B5 离线 MBO 生物序列先行；≠ 无等预算 functional regret/门控/证书 | 否 | P2 |
| B15 | Automated benchmarking with structured variant effect data (ProteinGym Framework, PGF) / van der Flier FJ 等（Frazer J）/ bioRxiv / 2026-11-27 / doi:10.64898/2026.11.27.769673 | 标准化 VEP 数据集/模型接口/评估协议；示例实验测监督模型识别超训练集性质变体的能力 | B5 基准基础设施相邻（top-variant discovery 目标）；≠ 无 BoN functional regret/门控/证书 | 否 | P2 |
| B16 | PG-LLM: Benchmarking General-Purpose Language Models for Protein Variant Ranking / Arora R, Chen LT, Du M, Marks DS, Church GM / bioRxiv / 2026-07-28 / doi:10.64898/2026.07.27.741045 | 276 变体优先任务（217 ProteinGym+59 时间 held-out），13 LLM vs 95 预测器同指标 Spearman；时间 held-out 控污染 | B5 排序基准+污染控制相邻；≠ Spearman 非 functional regret、无门控 | 否 | P2 |
| B17 | How to Spend Your Oracle Budget: Practical Guidance for Protein Structure Prediction Models / Kalisz A 等 / arXiv:2608.12192v1 / 2026-08-12 | oracle 预算感知 guidance 基准：FK-steering/DPO/Best K-of-N/O3，2 蛋白靶点，无单一方法跨预算/ oracle 普适支配 | B2 预算感知 BoN 类评估相邻；≠ 蛋白结构预测非序列-功能选择 regret、无门控/证书 | 否 | P2 |
| B18 | Low-N Protein Activity Optimization with FolDE / Roberts JB 等 / arXiv:2510.24053v1 / 2025-10-28 | ALDE 最大化 campaign 末成功；naturalness warm-start+constant-liar batch；20 靶点 top-10% 多 23%（p=0.005）、top-1%  likelihood +55% | B2/B5 AL discovery 评估相邻；≠ 序贯 AL 非固定池 BoN regret/门控 | 否 | P2 |
| B19 | Investigating the performance of foundation models on human 3'UTR sequences / Vilov S, Heinig M / NAR / 2025-09-01 / doi:10.1093/nar/gkaf871 | 3'UTR 专属 FM vs 全基因组 FM，下游 RBP motif/功能变体/MPRA 表达/mRNA 半衰期 | B5 UTR 评估相邻（3'UTR 非 5'UTR MRL）；≠ 无 regret/门控 | 否 | P2 |
| B20 | HydraFlow: A Controlled Comparison of Guidance Mechanisms for 5'UTR Design / Lee JW, Lee SH, Choi S, Shin H / arXiv:2612.03343v1 / 2026-12-02 | 共享离散流平台比较 3 CFG+3 predictor-guided 机制，2D 闭式基准+MPRA（MRL/MFE），exact-posterior 诊断，Wasserstein-1 分布保真 | B5 极新 5'UTR 设计评估相邻；≠ 分布保真非选择 functional regret、无门控/证书 | 否 | P2 |
| B21 | A General Harness for Protein Foundation Model Fitness Prediction (VenusREM-Harness) / Tan Y 等 / arXiv:2609.34654v2 / 2026-09-28 | 模型无关 training-free 检索增强 mutation harness，按不确定性融合 MSA 证据+gated 背景校正+score shrinkage；1211 assay/3.1M 变体跨 ProteinGym/VenusMutHub/VenusViroHub，Spearman 平均+0.073 | B5 多基准 fitness harness 相邻（"gated" 是分数校正非部署门控）；≠ 相关指标非 regret、无证书/弃权 | 否 | P2 |
| B22 | Augmenting Biological Fitness Prediction Benchmarks with Landscapes Features from GraphFLA / Huang M, Zhou S, Li K / arXiv:2510.24826v1 / 2025-10-28 |  fitness 景观地形 20 特征，跨 ProteinGym/RNAGym/CIS-BP 5300+ 景观，释 155 组合完整经验景观 | B5 多模态景观基准相邻；≠ 地形特征非 functional regret/门控 | 否 | P2 |
| B23 | Budget-Constrained Compound Library Prioritization with Risk Awareness and Uncertainty Quantification / Liang S / arXiv:2606.26624v1 / 2026-06-25 | 固定 Top-k 预算风险感知库压缩，2D activity proxy+split-conformal 区间+泄漏审计+EF@1%/Hit@10 decision-layer replay | B2 预算+conformal+泄漏审计相邻；≠ 小分子库非生物序列 BoN regret、无部署门控/证书 | 否 | P2 |

---

## 5. Tier C（远相邻 / 概念背景 / 移交 A）

以下与 B 类 headline 无直接抢先关系，多为概念背景或**门控/证书方法侧（A 类）相邻**，列供主会话与 A 分册核对，B 侧一般不必引（除非论文做广义 related work）。

- **移交 A（trust/fallback/abstain + 分布无关证书方法相邻，非生物序列）**：
  - Proactive Routing to Interpretable Surrogates with Distribution-Free Safety Guarantees（Uddin I, Khider M, Bauer A；arXiv:2603.14623；2026-03-15）：轻量 gate 在 black-box 与可解释 surrogate 间 proactive routing，Clopper-Pearson conformal 校准 routed-set 违反率≤α（prob 1−δ），35 OpenML 数据集。**与 CTC-Gate trust/fallback + 分布无关保证精神最接近的非生物先行**，A 分册必核。
  - RankCert（Kadir N；arXiv:2609.26069；2026-08-02）：**equal-budget** 8 辅导策略认证，多准则（model-averaged utility/probability-best/**posterior regret**/cross-domain rank/family coverage/LOO）一致才认证否则 **abstain**；与 confidence-gated point certificate 比较；1280 frozen held-out。AI tutor 域。
  - Causal Judge Evaluation: Calibrated Surrogate Metrics for LLM Systems（Landesberg E, Narayan M；arXiv:2512.11150；2025-12-11）：cheap LLM judge proxy 对小 oracle slice 校准+可审计 surrogate validity+拒绝 level claims；Chatbot Arena。
  - Audited Selective Verification for Risk-Controlled N-1 Thermal Contingency Screening（Manoharan J；arXiv:2607.13221；2026-07-14）：cheap surrogate 提议跳过+在线随机审计+校准阈值认证 thermal-violation-rate 界，部署 shift 下有效；电网。
  - Multifidelity Topology Optimization with Runtime Verification and Acceptance Control（Tatke N, Kaczmarczyk J；Materials；2026-02-16；doi:10.3390/ma19040769）：粗网格 surrogate 提案+细网格周期验证+accept/reject/revert best-verified；结构优化。
  - Optimized Conformal Selection (OptCS)（Bai T, Jin Y；arXiv:2411.17983；2024-11-27）：data-dependent score 构建后 valid conformal p-value + 有限样本 FDR；drug discovery/LLM。**后选择有效性**与 CTC Bonferroni 后选择修正相邻。
  - Calibrated Abstention for Reliable TCR–pMHC Binding Prediction under Epitope Shift（Bekov A 等；arXiv:2604.13254；2026-04-14）：temperature scaling+conformal abstention 有限样本覆盖保证，epitope-held-out。
  - Deferral-Rule Geometry, Not Multidimensional Reliability, Explains Selective-Prediction Gains in Clinical AI（Bioengineering；2026-10-23；doi:10.3390/bioengineering13111255）。
  - conformal selection 族（Multi-Condition/Multivariate/Online/ACS/Neyman-Pearson/Diversifying/E-Variables 等，2025–2026）：FDR 选择语义，与 CTC coverage-first top-t 不同。
- **概念背景（proxy–function gap ≈ reward overoptimization / Goodhart）**：
  - reward overoptimization 族（Gao 等 scaling laws；Best-of-N through the Smoothing Lens arXiv:2507.05913；Best-of-Tails arXiv:2603.06797；InfoRM；Uncertainty-Penalized DPO；RewardUQ 等）：LLM BoN vs gold reward、KL 预算、reward hacking。
  - Selection of the fittest or selection of the luckiest: Goodhart's law in evolution（Mallein B 等；arXiv:2503.21849；2025-03-27）。
  - ProteinDPO（Widatalla T 等；Nat Methods；2026-08-14；doi:10.1038/s41592-026-03137-3）：生成模型 "alignment gap"（预训练规则≠目标功能）。
  - When Is Accuracy Evidence?（arXiv:2610.03465；2026-10-02）；PolyDiscover trust-aware polymer discovery（arXiv:2610.38843；2026-10-28）；Better Call Reward: Reward Hacking as Strategic Abstention（arXiv:2610.06439；2026-10-05）；Box Thirding: Anytime Best Arm Identification（arXiv:2602.18186；2026-02-20）。
- **B3 方法学平行（非生物域，可选引）**：What FLARE's Published Numbers Actually Measure（Cao D D；arXiv:2610.33604；2026-10-24）：金融基准评分规则伪影+degenerate predictor 不可区分+ambiguity/coverage/floor 三量。与我方「可复现≠有效/评分规则伪影」精神平行，域不同。
- **B1 工程先行族（surrogate accuracy ≠ optimization performance / model management）**：Impact of Surrogate Model Accuracy on Performance and Model Management Strategy in Surrogate-Assisted…（Array；2025；doi:10.1016/j.array.2025.100461）等 surrogate-assisted evolutionary optimization 模型管理文献。
- **数据偏倚背景**：Better Protein Function Prediction by Modeling Survivorship Bias (PULSE)（Chao Z 等；arXiv:2605.06879；2026-05-07）。
- **生物序列设计 proxy-reward 方法背景**：RiboPO（arXiv:2510.21161）、codonGPT（NAR 2025）、Codonseek（Brief Bioinform 2026）、mRNA 进化设计（arXiv:2605.27986）、UTR-STCNet（arXiv:2507.16801）、GROOT（arXiv:2411.11265）、AAV 预训练嵌入极限（arXiv:2602.14828）、RL-guided AAV capsid（arXiv:2603.19473）。

---

## 6. 需补引用清单（按优先级）

### P0 · 必引（最接近，直接影响 novelty 措辞与 §1.1 未引证句）
1. **Fidelity Regret** — arXiv:2611.22263（2026-11-17）。遗传回路 proxy 选择 simple regret + 验证器并列 + 多库×物种 + 匹配预算补救。
2. **Decision benchmarking** — bioRxiv doi:10.64898/2026.10.13.758966（2026-10-20）。蛋白 matched-cost 决策基准 + 精度≠发现 + shortfall + selection-vs-random assay-bootstrap + proxy-vs-additive routing。
3. **A Generalisation Signal Need Not Be a Model-Selection Signal** — arXiv:2609.39099（2026-09-30）。泛化≠选择 + collapsed predictors。
4. **What Conformal Selection Can Certify in CRISPR Off-Target Design** — arXiv:2611.15555（2026-11-11）。conformal 证书可行性 + leakage + free baselines（亦移交 A）。

### P1 · 强烈建议（现象/评估相邻，支撑诚实措辞）
5. BATA — arXiv:2609.37808（2026-09-29）。
6. Benchmark Averages Hide the Failures That Matter — bioRxiv doi:10.64898/2026.08.10.744024（2026-08-15）。
7. Abstention Spends Its Budget on Local Label Variance — arXiv:2611.01512（2026-11-01）。
8. Michael et al., A systematic analysis of regression models for protein engineering — doi:10.1371/journal.pcbi.1012061（2024）。
9. Greenman et al., Benchmarking UQ for protein engineering — doi:10.1371/journal.pcbi.1012639（2025）。
10. Truchon & Bayly, BEDROC / early recognition — doi:10.1021/ci600426e（2007）。（现象溯源）
11. AMP activity-specific benchmarking — doi:10.1186/s13321-026-01339-7（2026）。
12. Evidence-aware antibody comparison — doi:10.1093/bib/bbag459（2026）。
13. Goodhart TCR reward designs — doi:10.1093/bioinformatics/btag499（2026）。

### P2 · related work / 基准背景增补
14. ProteinGym — doi:10.1101/2023.12.07.570727（NeurIPS 2023 D&B）。
15. RNAGym — doi:10.1101/2025.06.16.660049（2025）。
16. Fit4Function — doi:10.1038/s41467-024-50555-y（2024）。
17. δ-Conservative Search — arXiv:2410.04461（2024）。
18. Bidirectional Learning offline MBO — arXiv:2301.02931（ICML 2023）。
19. PGF — doi:10.64898/2026.11.27.769673；PG-LLM — doi:10.64898/2026.07.27.741045。
20. Oracle Budget — arXiv:2608.12192；FolDE — arXiv:2510.24053。
21. 3'UTR FM — doi:10.1093/nar/gkaf871；HydraFlow — arXiv:2612.03343；VenusREM-Harness — arXiv:2609.34654；GraphFLA — arXiv:2510.24826。
22. Decision-Centric docking — doi:10.3390/ijms27219652；Golkov ROC cost — arXiv:2007.07029；Ash hit enrichment — arXiv:1912.09526；Budget-Constrained Compound — arXiv:2606.26624。

### P3 · 移交 A 分册核对（B 侧一般不引）
Proactive Routing（2603.14623）、RankCert（2609.26069）、Causal Judge（2512.11150）、Audited Selective Verification（2607.13221）、Multifidelity Topology（10.3390/ma19040769）、OptCS（2411.17983）、Calibrated Abstention TCR-pMHC（2604.13254）、Deferral-Rule Geometry（10.3390/bioengineering13111255）、conformal selection 族、LLM BoN/reward-overoptimization 族、FLARE（2610.33604）。

---

## 7. 名称查重结果（专项）

| 检索词 | arXiv | Europe PMC | Crossref | OpenReview | S2 | 结论 |
|---|---|---|---|---|---|---|
| "proxy-function gap" / "proxy function gap" | 0 | 0 | 0 相关 | 0 | 模糊无 exact | 名称未占用 |
| "functional regret"（生物） | 2（poker CFR 2014；ITR value-function regret 2026） | 0 | 仅心理/哲学 | 0 | 限流未完成 | 生物术语未占用；注意与 ITR/bandit simple regret 区分；Fidelity Regret 用 fidelity/reference simple regret 概念同而名异 |
| "accuracy-selection mismatch" | 0 | 0 | 0 相关 | 0 | 模糊无 exact | 术语未占用，现象已被多篇记录 |
| "top-decile recall" | 0 | 0 | 0 相关 | — | — | 术语未占用；top-1% recall/top-k recall/NDCG/EF@1% 为相邻既有指标 |
| "equal-budget"（生物） | 0 | 0 相关 | 0 相关 | — | 模糊 | 术语未占用；matched cost/budget-matched/matched modeled-cost 为相邻用语 |
| "RGS" / "reliability-gated selection" | 0 | reliability-gated 命中均非生物（HPC/立体视觉/临床） | — | 0 生物 | — | 名称未占用 |
| "CTC-Gate" | 0 | 命中＝circulating tumor cells（缩写碰撞） | — | 0 | — | 名称未占用；CTC 缩写碰撞需展开全称 |
| 跨模态 multi-surface（mRNA UTR+蛋白 DMS+AAV）measured functional-regret 基准 | 无单一命中 | 无 | 无 | 无 | 无 | Design-Bench/ProteinGym/RNAGym/Fit4Function 各覆盖部分；我方跨模态固定池实测 regret 组合是新的 |

---

## 8. 遗漏风险说明（诚实披露）

1. **Google Scholar 未能直接扫描**：本子代理 FetchURL 与 curl 访问 scholar.google.com 均 403/网络拒绝；内置浏览器在本子代理不可用。以 Semantic Scholar（部分成功）+ Crossref + OpenReview + arXiv + Europe PMC 交叉替代。Scholar 独有索引（部分会议/工作坊/学位论文/非 DOI 文献）可能存在遗漏。
2. **Semantic Scholar 严重限流**：首批查询成功后持续 429，修复脚本重跑仍 900s 超时，仅取得部分结果；S2 覆盖不完整。
3. **bioRxiv 网页 429**：Decision benchmarking 经 api.biorxiv.org + JATS 全文 XML 成功取得并关键词扫描；其余 bioRxiv 预印本仅取 Europe PMC core 摘要，**未读全文**，正文细节重合可能漏判。
4. **arXiv 限流**：部分查询 429 重试后成功；relevance 排序可能埋没极新 exact match，已用 submittedDate 降序补扫 5 式降低风险。
5. **OpenReview 盲审在审稿件不可见**：仅搜到 NeurIPS 2026 poster 标题（Conformal Cache、Efficient Proxy Certificates 等，均非生物序列部署），NeurIPS 2026 在审全文未公开，无法排除在审稿件重合。
6. **非英文文献未覆盖**：中文预印本/学位论文/期刊未检索。
7. **付费墙全文未读**：期刊条目仅摘要确认。
8. **同义措辞可能未尽**：已覆盖 surrogate-function mismatch / predictor-utility / score-fitness / fidelity regret / alignment gap / reward overoptimization / Goodhart 等，但仍可能有未想到的表达。
9. **本审计只读摘要/页面，未跑实验、未改论文**（符合任务约束）；逐篇 delta 基于摘要/全文关键词，个别正文细节（如对方是否在某附录做了 tie 守卫）以已读文本为限。

---

## 9. 对论文的具体修改建议（供主会话决策，本任务不改稿）

1. **§1.1 未引证句必须补引**：「Prior work documents the accuracy–selection mismatch and recommends functional regret under equal-budget controls.」→ 补引 P0（Fidelity Regret、Decision benchmarking）+ P1（Michael 2024、Greenman 2025、BEDROC 2007）。若找不到完全对应「functional regret under equal-budget controls」的先行原文，应改写为「相邻领域已记录精度≠选择价值（VS early-enrichment、蛋白工程 metric 分析、matched-cost decision benchmarking、遗传回路 fidelity regret），我方将其操作化为可部署门控+证书+跨模态固定池 BoN 等预算协议」。
2. **headline 措辞红线**：禁「首次发现/首次测量 proxy–function gap」「首次提出等预算 functional regret 评估」。可主张「首个可部署 dev 校准退化感知门控 + conformal top-t 证书 + tie-robust 协议 + 跨模态（mRNA/蛋白/AAV）固定池 BoN-vs-RandomN 等预算基准 + 预注册证伪纪律的组合」。
3. **related work 增段**：(a) 现象溯源（BEDROC/early-enrichment、Michael 2024、Goodhart TCR、Generalisation≠Model-Selection）；(b) 评估口径相邻（Decision benchmarking matched-cost、Fidelity Regret matched-budget simple regret、Benchmark Averages cluster bootstrap、AMP/VS divergence、Evidence-aware antibody checklist）；(c) 基准背景（ProteinGym/RNAGym/Design-Bench/Fit4Function/PGF/PG-LLM）；(d) 证书可行性/泄漏/free-baseline 相邻（CRISPR conformal selection、Abstention Spends Budget、OptCS——与 A 分册协调）。
4. **CTC 缩写展开**：首次出现处写全 Conformal Top-t Certificate（或论文实际全称），避免与 circulating tumor cell CTC 混淆。
5. **与 A/C 分册协调**：A4（CRISPR conformal）、A 侧 Proactive Routing/RankCert/OptCS 等同时触及门控/证书，引用与区分措辞须三册一致，避免重复或矛盾。

---

## 10. 复核记录（≥3 遍交叉检索式）

- 遍 1：核心 exact-phrase 词组（arXiv 15 + EPMC 16 + S2 12）→ 名称查重 0 命中 + 首批相邻候选。
- 遍 2：同义改写 + 基准类 + 名称查重（arXiv 27 + EPMC 12 + Crossref 6 + OpenReview 5）→ Tier A/B 候选扩充 + 名称碰撞确认。
- 遍 3：2025–2026 新预印本补漏 + submittedDate 降序补扫（arXiv 8+5 + EPMC 8）+ 逐篇摘要精读（id_list 批量）+ Decision benchmarking JATS 全文关键词扫描 + Fidelity Regret/RankCert/Oracle Budget 全文摘要 → 裁决与需补引用清单定稿。
- 证据缓存：`/tmp/novelty_audit_B/`（r1–r6 检索 JSON、shortlist1–3 摘要、decision_benchmarking.xml 全文）。本分册为唯一交付文件；未触碰 A/C 分册与论文/图/PPT。

（完）