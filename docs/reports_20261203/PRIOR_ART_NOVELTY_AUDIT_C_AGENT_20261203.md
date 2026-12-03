# 查重 C：LLM agent / 基础模型决策 × 生物设计自动化 · Prior-Art Novelty 审计

- 日期：2026-12-03
- 审计者：独立 novelty 审计 subagent（专属任务 C，只做本任务，不碰其他任务文件）
- 本地主张权威源：`HANDOVER_20261201.md`（R8）、`deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`（V2.7）
- 本文件为 C 轨专属报告；主会话应将其并入总报告 `deliverables/reports/docs/PRIOR_ART_NOVELTY_AUDIT_20261203.md`（本 subagent 不写该总文件，避免与 A/B 轨冲突）。
- 纪律：不跑实验、不改论文；所有比对均基于读到的摘要/页面（全文摘要 vs Crossref 摘要片段已逐条标注）；不凭印象。

---

## 0. 我们的 headline（用于比对的基准，摘自 V2.7）

RGS/CTC-Gate 对**生物序列设计 proxy** 做**部署门控**：
1. dev 校准 **tail-recall + 等预算 regret 双条件** → trust proxy / fallback 加性模型；
2. **退化检测**（round-1e-9 最大并列组 ≥0.5）+ **tie-robust 扰动守卫**（id 并列伪影暴露）；
3. **RGS v3.2 弃权**（dev-only 精确超几何尾部召回检验，双 tie 口径合取 + Bonferroni，或 R²/ρ²≥0.05 地板；无臂有信号→abstain，弃权是正结果）；
4. **CTC-Gate v2/v2.1 conformal top-t 覆盖证书**（每臂 α/2 Bonferroni、有限样本分位数、cap-to-∞、分数秩 V=rank/n 移除等大池理想化 C0）+ 机会损失界；
5. 评估口径：**等预算 BoN-B functional regret vs RandomN**、cluster bootstrap、强基线增量审计（oracle 匹配 / 拒有害臂 / 退化保护，非压倒盲策略）；
6. 现象：平均精度≠选择价值；退化预测器 id 并列伪影；tail 可靠性与收益**关联（非优越）**；
7. **多表面**（mRNA UTR/MRL、蛋白 DMS/荧光、AAV 生产/趋向）+ 2026 外部面（GBA1/RAD51D/GCK）+ analysis-prospective 第 18 面。

**C 轨核心问题**：(a)「agent + 门控」组合是否已有人做？(b) 我们的编排-agent 包装是否有 novelty 空间？(c) headline 是否被 agent/基础模型决策文献 preempt？

---

## 1. 检索方法与覆盖（≥3 遍交叉检索式）

来源与工具：arXiv API（export.arxiv.org，7 批）、OpenReview API（api2，3 批）、Crossref API（posted-content，3 批，含 bioRxiv 新前缀 10.64898 与旧前缀 10.1101）、bioRxiv/chemRxiv 内容页直读（curl）、Semantic Scholar API（1 批）。内置浏览器在本 subagent 不可用；bioRxiv 搜索页有 Cloudflare 盾，改用 Crossref + 内容页直读绕过（已如实记录）。

**第 1 遍（arXiv，agent × 生物设计）**
- `all:"LLM agent" AND all:"protein design"`（6）
- `all:"agent" AND all:"mRNA" AND all:"design"`（4）
- `all:"autonomous" AND all:"protein engineering" AND all:"agent"`（2）
- `all:"agent" AND all:"surrogate" AND all:"calibration"`（25）
- `all:"conformal" AND all:"LLM" AND all:"abstention"`（16）
- `all:"self-driving" AND all:"laboratory" AND all:"reliability"`（25）
- `all:"JEPA" AND all:"protein"`（3）

**第 2 遍（交叉：S2 / OpenReview / Crossref / bioRxiv 直读）**
- S2：`LLM agent protein design reliability gate`（1619，取前 20）
- OpenReview：`protein design agent reliability` / `surrogate gating deployment conformal` / `LLM agent biological design abstention`
- bioRxiv 直读：OIH（10.64898/2026.04.21.719907）、BioDesignBench（10.64898/2026.05.06.723381）
- arXiv：`all:"world model" AND all:"protein design"`（0）、`all:"UTR" AND all:"agent" AND all:"language model"`（0）、`all:"CRISPR" AND all:"agent" AND all:"LLM"`（3）、`all:"ProtAgents"`（2）

**第 3 遍（换式复核 + 名称碰撞 + 组件级）**
- arXiv：`all:"BioDiscoveryAgent"`、`ti:"Robots That Ask For Help"`（KnowNo）、`all:"reliability-gated"`（25）、`all:"functional regret"`（2）、`all:"proxy-function gap"`（0）、`all:"selective" AND all:"surrogate" AND all:"deferral"`（5）、`all:"V-JEPA"`（25）、`all:"world model" AND all:"drug design"`（0）、`all:"UTR" AND all:"LLM"`（0）、`all:"CTC-Gate"`（0）、`all:"agent" AND all:"conformal" AND all:"scientific"`（19）、`all:"self-driving" AND all:"agent" AND all:"uncertainty"`（25）、`all:"mRNA" AND all:"LLM" AND all:"design"`（2）、`all:"foundation model" AND all:"decision" AND all:"protein"`（6）、`all:"agent" AND all:"abstention" AND all:"laboratory"`（1）、`all:"Agent Laboratory"`（8）、`all:"degeneracy" AND all:"proxy"`（25，全为天体物理 degeneracy 噪声）、`all:"surrogate" AND all:"abstention" AND all:"deployment"`（0）、`all:"LLAMBO"`（3）、`all:"AI co-scientist"`（25）、`all:"agent" AND all:"surrogate" AND all:"trust"`（23）
- OpenReview：`AgenticUQ uncertainty quantification agents`、`functional regret equal budget selection`、`proxy reliability deployment gate biological sequence`、`agent orchestrating surrogate model selection calibration`、`abstention molecular design selective prediction`、`BioDiscoveryAgent genetic perturbation`、`Reject-to-Protect selective molecular prediction`、`surrogate trust fallback abstain deployment gate`、`conformal top-k elite coverage selection certificate`、`degenerate predictor tie artifact selection significance`、`agent wet lab reliability gate autonomous experiment`
- Crossref：`agent protein design`@10.64898、`LLM agent`@10.64898、`conformal`@10.64898、`reliability gate`（全）、`surrogate selection deployment`@10.1101（0）、`UTR design agent`、`mRNA design agent`、`world model biological design decision`
- bioRxiv 直读（全文摘要）：PPI-Caliper、Functional protein mining、ChatNT、Cirrina、MechAInistic、Distribution-Constrained Reliable 5′UTR、mRNA-GPT
- arXiv id_list 全文摘要：GPU Forecasters、LipoAgent、EGBO、ELMS、FocusGate、spectral-SDL agent、agentic multi-fidelity、Black-Box Reliability Certification、SHIFT-JEV、Aegis-VLA、Swarms、Agent Rosetta、Compressing Validation Bottleneck、ConfAgents、Molecular LLM Agents、StructBioReasoner、PULSES、Proteo-R1、Retrieval-and-competition
- venue 核验（arXiv abs 页 Comments/JRef + OpenReview venue 字段）：CRISPR-GPT→Nature BME；EGBO→NeurIPS 2026；KnowNo→CoRL 2023 Oral；LLAMBO→ICLR 2024；ABLE→NeurIPS 2025 Biosecurity workshop；Notes2Skills→EMNLP 2026 Findings；BioDiscoveryAgent→ICLR 2025 Poster；Agent Rosetta/PDAgent→ICML 2026 regular；Minibinder Lab→ICML 2026 AIWILD。

**确认方式标注**：下文每篇注明「全文摘要」或「片段」（Crossref/OR 截断摘要）。核心比对篇均为全文摘要；外围排除篇多为片段，已足以判定域/方法不符。

---

## 2. 总裁决（先给结论）

**C 轨 headline 裁决：未被 preempt。** 在 arXiv/bioRxiv/OpenReview/顶会 2024–2026（重点 2025–2026）范围内，**没有任何单篇 agent / 基础模型决策 / 自主实验室工作**实现我们的完整组合：
> dev 校准 tail-recall+regret 双条件部署门控 + 退化/id 并列伪影审计 + conformal top-t 覆盖证书（α/2 Bonferroni 后选择修正 + 分数秩池规模修正）+ 弃权作为正部署决策 + 等预算 BoN functional regret vs RandomN + cluster bootstrap + tie-robust 扰动守卫 + 多表面（mRNA/蛋白/AAV）基准 + 2026 外部面。

**「agent + 门控」组合是否已有人做？**
- **生物序列设计域：无完整实现。** 最接近的是 (i)「Compressing the Validation Bottleneck」(2607.04508) 的 cost-aware surrogate agent 按**预测不确定性**在高/低成本测量间选择（生物+材料，但无 dev 校准双条件、无 conformal 证书、无弃权、无退化审计、无等预算 regret 评价）；(ii) GALILEO（NeurIPS26 AgenticLS）更新「verifier required for advancement」，但 verifier 由 LLM 推理/记忆更新，非统计门控；(iii) LipoAgent 把毒性作为**决策级前置约束**（条件预测目标），非校准门控；(iv) Minibinder Lab **诊断** agent 可靠性边界（不能自纠错误工具配置），但**不提供**统计门控解法。
- **跨域已存在「conformal/校准 + 路由/弃权 + agent」**：KnowNo（CoRL23，conformal LLM planner 弃权）、Flexible Routing via Uncertainty Decomposition（NeurIPS26，weak/oracle/abstain 三路由+regret 界）、Safe Model Routing（AISTATS26 workshop，Clopper-Pearson conformal gate）、TACR/CCC（ICLR27 在投）、Black-Box Reliability Certification（conformal 秩校准 agent 答案，coverage-or-abstain）、ConformalGuard（COLM26 / ACL ARR26）、SHIFT-JEV（LTT 认证弃权+增益门）。**这些都不是生物序列 proxy 部署门控**，无退化审计/等预算 BoN regret/多表面基准。
- **world-model + reliability gate 已在机器人域存在**：Aegis-VLA（2611.33993）、ObjMimic（2611.39343）——证明「世界模型+可靠性门」组合非空，但域为 VLA 操作/接触动力学，非生物设计。JEPA×生物设计决策**空缺**（ProteinJEPA/IsoAlign 仅表征预训练；V-JEPA 系全为视频/机器人）。

**编排-agent 包装的 novelty 空间：有，但有条件。** 若包装只是「LLM 编排工具 + 启发式/LLM-judged 验证」，则已被 GALILEO/RAC/Minibinder Lab/OIH/ProtAgents/Agent Rosetta 等覆盖，**无 novelty**。**唯有把 RGS/CTC 统计门控本身作为 agent 的「部署验证器/弃权裁决器」**（dev 校准双条件 + conformal 证书 + 退化审计 + 等预算 regret，而非 LLM 主观判断），才构成与现有 agent 文献的可辩护差异。建议：编排-agent 包装**不应作为 headline 主张**，而应作为「把已验证的统计门控嵌入自主设计闭环」的系统贡献/未来工作；headline 仍锚定 RGS/CTC 方法与多表面证据。当前 V2.7 正文不含 agent/LLM 包装（grep 确认 0 命中），故包装是**可选增量**，不影响现有 headline 的 novelty 裁决。

**组件级重叠警示（必须引用+逐点 delta，否则审稿人可能质疑单点 novelty）**：crBH（池规模秩失配）、Returned-Predictor Audit（弱基线批判/usage-vs-matching）、Auditing Learned Admission Gate（双臂+conformal+对照失败）、Distribution-Constrained Reliable 5′UTR（同域 MRL/UTR 可靠性）、PPI-Caliper / Functional protein mining（生物 conformal）、Confidence on the focal（后选择条件覆盖）。这些**不抢先完整 headline**，但与我们个别组件机制邻近，详见 §3.D/§3.E 与 §5 移交清单。

---

## 3. 逐篇比对

preempt 裁决等级：
- **安全**：域/方法/estimand 均不同，不抢先任何主张。
- **概念重叠**：共享高层动机，需引用+delta，不抢先 headline。
- **组件邻近**：个别机制与我们某组件重叠，需重点 delta；headline 仍安全。
- **同域邻近**：落在我们同一生物表面/同一 proxy 家族，需最仔细 delta；headline 仍安全但必须引用。

### 3.A 生物设计 agent / 编排（C 核心，逐点 delta）

| # | 工作 | 作者/venue/日期/URL | 它做了什么 | 与我们主张的逐点 delta | preempt | 需新增引用 |
|---|---|---|---|---|---|---|
| A1 | **Compressing the Validation Bottleneck: An Agentic Self-Driving Lab** | Kyunghoon Hur, Chihun Lee；arXiv 2607.04508；2026-07-05；https://arxiv.org/abs/2607.04508 （全文摘要） | 单 agent 两组件：prior-aware agentic DOE 减少 trials-to-target；**cost-aware surrogate agent 按预测不确定性在高/低成本测量间选择**（生物+材料域） | ① 选择依据=预测不确定性，**非** dev tail-recall+regret 双条件；② 无 conformal 证书/α/2 Bonferroni/分数秩；③ 无退化/id 并列审计；④ 无弃权作为正部署决策；⑤ 无等预算 BoN functional regret vs RandomN/cluster bootstrap/tie-robust；⑥ 高/低成本**测量**选择 ≠ 固定池 trust-proxy/fallback-additive **部署门控**；⑦ 无多表面基准。摘要为「aim to」式短论，未见冻结协议/预注册 | **组件邻近**（agent+不确定性驱动 surrogate/测量选择，最接近 C 命题） | **是（C 直接相关，必引）** |
| A2 | **GALILEO: From Wet-Lab Feedback to Therapeutic Intervention Rules** | Nan Jiang, Hao Xiao, Yingcheng Wu, Qiang Gao；NeurIPS 2026 Workshop AgenticLS Poster；2026-08-26；https://openreview.net/forum?id=SmKjCrE3yT （全文摘要） | 具身多 agent 治疗肽发现闭环；OTAS 记忆；**更新三对象：机制假设、生成策略、以及「verifier required for advancement」**；frozen computation–diversity–agent funnel 选 10 候选；两轮湿实验 | ① verifier 由 LLM 推理/湿反馈**更新**，非 dev 校准统计门控；② 无 tail-recall+regret 双条件/conformal 证书/退化审计/弃权；③ 候选选择靠 funnel+agent 推理，非等预算 BoN regret 评价；④ 域=治疗肽（与我们蛋白面部分相邻），但无固定池 proxy 部署门控、无多表面基准、无 tie-robust。**「agent 更新 verifier」是 C 命题最强邻近**，但 verifier 性质根本不同 | **组件邻近**（agent 编排+验证器更新） | **是（C 直接相关，必引）** |
| A3 | **LipoAgent: Coordinating Fine-Tuned LLM Agents for Safer Lipid Design** | Leshu Li, An Lu, Haiyu Wang 等（NYU SAI-Lab）；arXiv 2605.25250；2026-05-24；https://arxiv.org/abs/2605.25250 （全文摘要） | 安全感知多 agent 脂质发现；**毒性作为决策级前置约束**（条件预测目标：有毒则效率预测无关）；多 agent 验证+分歧时轻量人监督；mRNA 转染效率预测+32% 相对改善；湿实验验证 ranking 转化 | ① 「毒性前置」是**条件预测/硬约束**，非 dev 校准 tail-recall+regret 门控；② 无 conformal 证书/退化审计/弃权；③ 多 agent 验证+人监督 ≠ 统计证书；④ 域=脂质/LNP（mRNA 递送），非 UTR/MRL proxy 部署；⑤ 评价=预测精度+湿实验 ranking，非等预算 BoN functional regret vs RandomN/cluster bootstrap；⑥ 无多表面基准 | **概念重叠**（「决策级约束」措辞邻近，机制不同） | **是（C 直接相关）** |
| A4 | **Minibinder Lab: The Reliability Gap Of Agents For Designing High Quality Protein Binders** | Anda-Raluca Epure, Deepa Mal Korani, Jonathan G. Hedley, Maxim Secor, Alejo Nevado-Holgado, Philip Torr（Oxford/Novo Nordisk）；ICML 2026 AIWILD；2026-05-08；https://openreview.net/forum?id=TfGHVHLm0r （全文摘要） | 12 专门 agent 协调 minibinder 生成/分析/批判/精修；PD-L1/PDGFR/CD3 三靶点；**诊断关键失效：agent 不能自纠错误工具配置，坚持错误选择尽管下游输出矛盾**→「autonomous deployment 前必须解决的可靠性边界」 | ① **只诊断问题，不提供统计门控解法**；② 无 dev 校准双条件/conformal/退化审计/弃权；③ 评价=专家判「reasonable」+结构指标，非等预算 regret；④ 其「可靠性边界」叙事**佐证我们动机**（agent 不可靠→需门控），但本身不是门控方法 | **概念重叠**（动机佐证，非方法抢先） | **是（C 直接相关，动机引用）** |
| A5 | **Minibinder Lab Plus / Think** | 同 A4 组；WiML@NeurIPS 2026 Submission；2026-08-18；https://openreview.net/forum?id=OrvosGnh2O （全文摘要） | 10 agent 闭环产生 CoT 推理轨迹→SFT 对齐 LLM 判断 good/bad binder；Laboratory Notebook 记忆设计轨迹 | ① **学习式 LLM 判断**（SFT 对齐专家反馈），非 dev 校准统计门控；② 无 conformal 证书/退化审计/弃权/等预算 regret；③ 与我们「学习门控 LOO 消融」形成对照：他们学 LLM 判断 binder 好坏，我们证明最小学习门控不优于证书门控——可引为「学习式判断 vs 统计证书」对照 | **概念重叠** | **是（C 相关）** |
| A6 | **OIH (Open Intelligence Hub): autonomous LLM-agent platform for binder design & ADC prioritization** | Ganggang Liu, Mingjie He, Liang Sun, Fuxian Chen, Yu Zhang；bioRxiv 10.64898/2026.04.21.719907；2026-04-23；https://www.biorxiv.org/content/10.64898/2026.04.21.719907v1 （全文摘要） | 32 容器化工具动态规划执行；**tier-based decision routing + ipSAE-guided interface filtering**；failure-to-knowledge 蒸馏；5 肿瘤靶点；全部计算预测待实验验证 | ① 决策路由靠 **ipSAE/ipTM 结构置信启发式**，非 dev 校准 tail-recall+regret；② 无 conformal 证书/退化审计/弃权；③ 评价=ipTM/ipSAE 分数+分类正确率，非等预算 BoN regret；④ 域=binder/ADC，非固定池 proxy 部署门控；⑤ 无多表面基准/预注册冻结协议 | **概念重叠**（agent 决策路由，启发式非统计） | **是（C 相关）** |
| A7 | **BioDesignBench: Benchmarking & behavioral characterization of LLM agents for protein design** | Jeonghyeon Kim, Philip Romero；bioRxiv 10.64898/2026.05.06.723381；2026-05-08；https://www.biorxiv.org/content/10.64898/2026.05.06.723381v1 （全文摘要） | 76 专家 curated 蛋白设计任务基准+人类/非 LLM 基线+工具轨迹行为指标；发现 agent **评估候选太浅、少比较替代、过早终止探索**；强制更深多指标评估可改善 | ① **基准/行为诊断**，非门控方法；② 无 dev 校准/conformal/退化/弃权/等预算 regret；③ 其「评估太浅」发现**佐证我们动机**（评估纪律重要）；④ 可作为「agent 评估缺陷」动机引用，与我们的 tie-robust/强基线审计纪律呼应 | **概念重叠**（动机佐证） | **是（C 相关，动机引用）** |
| A8 | **EGBO: Expert-Guided Bayesian Optimization for Sustainable Protein Design** | Anna T. Thomas, Georgios Zaverdinos, Petros Mandalis 等；arXiv 2611.40257；2026-11-30；**NeurIPS 2026**；https://arxiv.org/abs/2611.40257 （全文摘要） | 研究 LLM agent 应直接提议/委托 BO/选设计空间再委托；形式化 EGBO（专家选低维子空间+自适应扩展）；分解 selection gap/optimization gap；FormulateBench 24 任务；植物奶湿实验+29%/26% | ① 决策=**谁做实验/选哪个子空间**（agent vs BO 分工），非「是否信任 frozen proxy 部署」；② selection gap ≠ 我们的 functional regret/等预算 BoN；③ 无 conformal 证书/退化审计/弃权；④ 域=蛋白配方（食品），非 UTR/DMS/AAV 固定池；⑤ 无 tie-robust/cluster bootstrap/多表面 proxy 基准 | **概念重叠**（agent 决策分工，estimand 不同） | **是（C 相关）** |
| A9 | **ELMS: Evaluator-in-the-Loop MCTS via LLM Agents for Motif Scaffolding** | Haotian Hu, Oguzhan Gungordo, Siheng Xiong, Faramarz Fekri；arXiv 2610.02924；2026-10-02；https://arxiv.org/abs/2610.02924 （全文摘要） | 把结构评估器反馈变成定向设计动作；Critic Agent 诊断 state-local 失效、Policy Agent 选算子、MCTS 分配搜索；GeomMotif/MotifBench 成功率大幅超基线 | ① evaluator-in-the-loop 是**生成式搜索中的结构反馈**，非固定池 proxy 部署门控；② 无 dev 校准双条件/conformal/退化/弃权；③ 评价=任务成功率（结构），非等预算 functional regret；④ 域=motif scaffolding 生成，非 frozen proxy 选择 | **安全**（生成搜索≠部署门控） | 可选（C 外围） |
| A10 | **Agent Rosetta** | Jacopo Teneggi, S.M.B.A. Turzo, Tanya Marwah, Alberto Bietti, P.D. Renfrew, V.K. Mulligan 等；arXiv 2603.15952（2026-03-16，v2 2026-06-15）；**ICML 2026 regular**（OR M78xLFN7EJ）+ NeurIPS2025 AI4Science/SEA；https://arxiv.org/abs/2603.15952 （全文摘要） | LLM agent+结构化环境操作 Rosetta（物理基设计软件，含非经典氨基酸）；迭代精修达用户目标；强调环境设计而非纯 prompt | ① agent 操作**物理软件**，非统计 proxy 部署门控；② 无 dev 校准/conformal/退化/弃权/等预算 regret；③ 评价=设计质量匹配专家/专用模型，非 functional regret；④ 域=Rosetta 设计 pipeline | **安全** | 可选（C 外围，agent 包装对照） |
| A11 | **PDAgent: LLM-Driven Autonomous Agent for In Silico Protein Design via Directed Mutation** | Song Ouyang, Zhijie Dong, Yong Luo 等；ICML 2026 regular（OR TwTvDVj6cH）；2026-01-24；https://openreview.net/forum?id=TwTvDVj6cH （全文摘要） | ReAct 五阶段（THINK/PLAN/ACT/OBSERVE/REFLECT）模板定向突变；7 生物物理维度；100 任务 91.86% 约束满足、pLDDT 87.69 | ① 闭环**生成/突变**agent，非 frozen proxy 部署门控；② 无校准双条件/conformal/退化/弃权；③ 评价=约束满足率/pLDDT，非等预算 regret；④ 无多表面 proxy 基准 | **安全** | 可选 |
| A12 | **PROTEAN: Can LLM Agents Perform Text-Guided Protein Structure Editing?** | Encheng Su, Xinping Liu, Yizhou Wang 等；arXiv 2610.17765；2026-10-13；https://arxiv.org/abs/2610.17765 （全文摘要） | 自然语言目标→局部结构编辑（保催化 motif/骨架）；跨生成后端编排 | ① 结构编辑 agent，非 proxy 部署门控；② 无校准/conformal/退化/弃权/等预算 regret | **安全** | 可选 |
| A13 | **ABLE: Agentic BAIM-LLM Evaluation** | Bryce Cai, Geetha Jeyapragasan, Samira Nedungadi, Jake Yukich, Seth Donoughe；arXiv 2609.05818；2026-09-05；NeurIPS2025 Biosecurity Safeguards workshop；https://arxiv.org/abs/2609.05818 （全文摘要） | 基准：LLM agent 使用 ProteinMPNN/AlphaFold3 等生物 AI 模型（双用蛋白设计）；15 前沿模型，7 拒绝全部任务 | ① **工具使用基准+生物安全**，非门控方法；② 无校准/conformal/退化/弃权/等预算 regret；③ 关注 dual-use 拒绝，与我们的「弃权是正部署决策」语义不同（安全拒绝 vs 统计无信号弃权） | **安全** | 可选（动机/安全对照） |
| A14 | **ProtAgents** | A. Ghafarollahi, M.J. Buehler；arXiv 2402.04268；2024-01-27；https://arxiv.org/abs/2402.04268 （全文摘要） | 多 LLM agent 协作 de novo 蛋白设计，结合物理+ML surrogate；动态环境多专家 | ① agent 协作**使用** surrogate，非对 surrogate 做部署门控；② 无 dev 校准双条件/conformal/退化/弃权；③ 无等预算 regret/多表面基准；④ 早期（2024）agent 包装代表 | **概念重叠**（agent+surrogate，但无门控） | **是（C 相关，早期代表）** |
| A15 | **Swarms of LLM Agents for Protein Sequence Design with Experimental Validation** | Fiona Y. Wang, Di Sheng Lee, David L. Kaplan, Markus J. Buehler；arXiv 2511.22311；2025-11-27；https://arxiv.org/abs/2511.22311 （全文摘要） | 去中心化 swarm：每 agent 负责一个残基位点，迭代提议上下文感知突变；无微调；α 螺旋/coil 实验验证 | ① 生成式 swarm 设计，非 proxy 部署门控；② 无校准/conformal/退化/弃权/等预算 regret；③ 实验验证=结构/收敛，非 functional regret vs RandomN | **安全** | 可选 |
| A16 | **BioDiscoveryAgent** | Yusuf Roohani, Andrew Lee, Qian Huang, Jian Vora, Zachary Steinhart, Kexin Huang 等；arXiv 2405.17631（2024-05-27，v3 2025-03-09）；**ICLR 2025 Poster**（OR HAwZGLcye3）；https://arxiv.org/abs/2405.17631 （全文摘要） | LLM agent 设计基因扰动实验，无需训练 ML/显式 acquisition；Claude 3.5 Sonnet 较 BO 基线+21%（6 数据集）/非必需基因+46%；含未发表数据集防泄漏；可预测基因组合；工具=文献检索/代码/另一 agent 批判 | ① **实验设计 agent**（选哪些基因扰动），非固定池 proxy 部署门控；② 无 dev 校准双条件/conformal/退化/弃权；③ 评价=表型检测改善 vs BO，非等预算 BoN regret；④ 「另一 agent 批判」=LLM 验证，非统计证书；⑤ 域=基因扰动筛选 | **概念重叠**（agent 生物决策代表，无门控） | **是（C 相关，必引代表）** |
| A17 | **CRISPR-GPT** | Yuanhao Qu, Kaixuan Huang, Ming Yin 等；arXiv 2404.18021（2024-04-27，v2 2025-08-21）；**Accepted Nature Biomedical Engineering**；https://arxiv.org/abs/2404.18021 （全文摘要+venue 核验） | LLM agent+领域知识/工具自动化 CRISPR 基因编辑实验设计：选系统/设计 gRNA/递送/protocol/验证实验 | ① 实验设计自动化 agent，非 proxy 部署门控；② 无校准/conformal/退化/弃权/等预算 regret；③ 域=CRISPR 编辑 | **安全** | 可选（C 外围，顶刊 agent 代表） |
| A18 | **ChatNT** | Guillaume Richard, Bernardo P. de Almeida, Hugo Dalla-Torre 等（InstaDeep/BioNTech）；bioRxiv 10.1101/2024.04.30.591835；2024-05-02；https://www.biorxiv.org/content/10.1101/2024.04.30.591835v1 （全文摘要） | 首个多模态对话 agent 理解 DNA/RNA/蛋白序列；Nucleotide Transformer SOTA；**perplexity-based 置信校准** | ① 校准的是**自身预测置信**（perplexity），非对外部 frozen proxy 做部署门控；② 无 conformal 证书/退化审计/弃权/等预算 regret；③ 对话式多任务，非固定池选择；④ 「生物 FM+对话 agent+置信校准」是 C 包装邻近，但校准对象/语义不同 | **概念重叠**（FM agent+置信校准，对象不同） | **是（C 相关）** |
| A19 | **StructBioReasoner: Scalable Agentic Reasoning for Biologics Targeting IDPs** | Matthew Sinclair, Moeen Meigooni, Archit Vasan 等；arXiv 2512.15930（2025-12-17，v2 2026-04-27）；https://arxiv.org/abs/2512.15930 （全文摘要） | 锦标赛多 agent IDP binder 设计；HPC 联邦中间件 Academy；Der f 21/NMNAT-2；787 候选>50% 优于人参考 | ① 生成式 agent 编排+锦标赛推理，非 proxy 部署门控；② 无校准/conformal/退化/弃权；③ 评价=结合自由能（计算），非等预算实测 regret | **安全** | 可选 |
| A20 | **Cirrina: LLM-driven pharmacological reasoning agent for preclinical CNS drug evaluation** | Binita Rajbanshi, Khalid Iqbal, Anuj Guruacharya；bioRxiv 10.64898/2026.03.29.713781；2026-03-31；https://www.biorxiv.org/content/10.64898/2026.03.29.713781v1 （全文摘要） | 「不是预测问题而是推理问题」；LLM+8 机制药理工具跨数据层推理、按靶点调阈值；181 CNS 化合物 68% vs 规则 31% | ① **推理式决策**（按靶点调阈值），非 dev 校准统计门控；② 无 conformal/退化/弃权/等预算 regret；③ 域=CNS 临床前评估；④ 「同一数值输出因上下文需不同解释」与我们「平均精度≠选择价值」动机呼应，但机制=LLM 推理非统计证书 | **概念重叠**（决策 framing 呼应） | 可选（C 相关，动机对照） |
| A21 | **ProtAgent: Post-Training Compact Protein Tool Agents** | Yuxiang Wang, Baojian Zhou, Qifang Zhao 等；arXiv 2610.33746；2026-10-24；https://arxiv.org/abs/2610.33746 （全文摘要） | SFT+REINFORCE 训练 8B 蛋白**注释**工具 agent；interaction-level credit assignment | ① 注释工具 agent，非设计 proxy 部署门控；② 无校准/conformal/退化/弃权/等预算 regret | **安全** | 否 |
| A22 | **AgentFold: Closed-Loop Agentic Search for Protein Folding Model Design** | Mingquan Liu, Jiangyu Chen, Hanqun Cao 等；EMNLP 2026（OR C3jKfUaStl）；https://openreview.net/forum?id=C3jKfUaStl （全文摘要） | 多 agent 闭环搜索可执行代码变体改进 ESMFold；MCTS 分配算力；~80 变体/5000 GPU-h；lDDT+7.5% | ① agent 改进**模型代码**，非对 frozen proxy 做部署门控；② 无校准/conformal/退化/弃权/等预算 regret；③ 「gated refinement」是架构设计模式，与我们的部署门控无关 | **安全** | 否 |
| A23 | **MechAInistic: LLM-guided Multi-Agent for Genome-Scale Constraint-Based Metabolic Models** | Josh Loecker 等（Nebraska）；bioRxiv 10.64898/2026.05.11.723319；2026-05-13；https://www.biorxiv.org/content/10.64898/2026.05.11.723319v1 （全文摘要） | Architect-Reviewer 多 agent 把自然语言→可执行 model-grounded 代谢建模工作流+结构化报告；RA/MS 免疫细胞用例药物重定位假设 | ① Reviewer 监督=LLM 审计，非统计部署门控；② 无校准/conformal/退化/弃权/等预算 regret；③ 域=代谢建模假设生成 | **安全** | 否 |
| A24 | **Molecular LLM Agents: From Architectural Design to Scientific Autonomy（survey）** | Jiatong Li, Wengyu Zhang, Weida Wang 等；arXiv 2608.23104（2026-08-24，v2）；https://arxiv.org/abs/2608.23104 （全文摘要） | 分子 LLM agent 概念框架：架构视图+**科学自主性阶梯 L1–L4**（L1 固定工作流→L4 科学议程）；识别缺失能力与部署风险 | ① **综述/定位框架**，非方法；② 无门控实现；③ 可用于定位我们的编排-agent 包装处于 L2/L3（feedback-aware），并指出「部署风险/验证」是其列出的缺失能力——**支持我们的包装 novelty 空间论证** | **安全**（综述） | **是（C 相关，定位引用）** |
| A25 | **Can AI Scientists Coordinate at Runtime? (RAC)** | Zijian Liu, Yangzhixin Luo, Junyu Lu 等；arXiv 2610.00980；2026-10-01；https://arxiv.org/abs/2610.00980 （全文摘要） | 运行时 agent 协调：选 agent/scoped work contracts/**artifact-grounded verification**；验证 informs 后续 agent 但不阻塞 | ① 验证=artifact-grounded（LLM/产物），非统计 conformal 门控；② 无校准双条件/退化/弃权/等预算 regret；③ 通用科研编排，非生物 proxy 部署；④ 与 GALILEO 同为「编排+验证」邻近，验证性质不同 | **概念重叠**（编排+验证） | 可选（C 相关） |
| A26 | **Four-Axis Decision Alignment for Long-Horizon Enterprise AI Agents** | Vasundra Srininvasan；arXiv 2604.19457；2026-04-21；https://arxiv.org/abs/2604.19457 （全文摘要） | 长程企业 agent 决策分解四正交轴：factual precision/reasoning coherence/compliance reconstruction/**calibrated abstention (CAR，分离 coverage 与 accuracy)** | ① **calibrated abstention 作为评价轴**（企业贷款/理赔），非生物 proxy 部署门控；② 无 conformal 证书/退化审计/tail-recall+regret；③ 「分离 coverage 与 accuracy」与我们「显著≠实质≠值得部署」/弃权语义呼应，但域/机制不同 | **概念重叠**（弃权评价轴呼应） | 可选（C 相关） |
| A27 | **Agentic Resource Allocation for Batch Multi-Objective BO in Autonomous Materials Discovery** | Robert Robinson, Shakti Prasad Padhy 等；arXiv 2610.04134；2026-10-02；https://arxiv.org/abs/2610.04134 （全文摘要） | 多目标 BO 合金设计+自适应策略调优（资源约束 SDL） | ① BO 资源分配，非 proxy 部署门控；② 无校准/conformal/退化/弃权/等预算 regret；③ 域=材料 | **安全** | 否 |
| A28 | **Agentic AI for Self-Driving Laboratories in Soft Matter（survey）** | Xuanzhou Chen, Audrey Wang 等；arXiv 2601.17920；2026-01-25；https://arxiv.org/abs/2601.17920 （全文摘要） | SDL 自主性=agent-environment 交互（观测/动作/成本/约束）；综述 BO/active learning/规划/RL/工具使用 | ① 综述，无门控方法；② 可引为 SDL agent 背景 | **安全** | 可选 |
| A29 | **Autonomous adaptive spectral analysis with an LLM agent for SDL** | Yuki K. Wakabayashi, Yui Ogawa；arXiv 2610.25619；2026-10-19；https://arxiv.org/abs/2610.25619 （全文摘要） | LLM 监督确定性数值分析：有效结果接受、可恢复失效有界调参重分析、**无可辩护值则返回 NaN（弃权）**；203 β-Ga2O3 光谱，20 异常恢复 16/NaN 4 | ① **「报告值 vs NaN」是表征级弃权**，非 proxy 部署门控（trust/fallback/abstain）；② 无 dev 校准双条件/conformal 证书/退化审计；③ 弃权依据=LLM 评估光谱证据，非统计无信号检验；④ 域=材料光谱表征。**「agent+弃权」组合在 SDL 已存在**，但语义/机制不同 | **组件邻近**（agent+弃权，跨域） | **是（C 相关，弃权组合对照）** |
| A30 | **Agentic multi-fidelity learning of quasiparticle and excitonic properties** | Arnab Neogi, Aaron Forde 等（LANL）；arXiv 2606.07836；2026-06-05；https://arxiv.org/abs/2606.07836 （全文摘要） | agent 引导多保真 GW-BSE：识别 spike/near-zero-gap collapse/跨保真不一致；**structural agent 赋置信权重+选择性用高精度参考**；GP 修正+校准不确定性 | ① agent 诊断**数值脆弱性**+置信加权，非 dev 校准 proxy 部署门控；② 无 conformal top-t 证书/退化 id 审计/弃权/等预算 regret；③ 「显式诊断数值脆弱而非直接插值」与我们「退化审计先行」动机呼应；④ 域=材料激发态 | **概念重叠**（agent+surrogate 可靠性诊断，跨域） | 可选（C 相关） |
| A31 | **PULSES: multi-agent AI for autonomous excited-state model building** | Fangning Ren, Lechen Dong 等；arXiv 2610.32392；2026-10-23；https://arxiv.org/abs/2610.32392 （全文摘要） | 专家批准边界内多 agent 自动化激发态模型构建/部署；orchestrator+**artifact-specific scientific assurance**；「成功执行≠正确」 | ① assurance=专家边界+产物验证，非统计部署门控；② 无校准/conformal/退化/弃权/等预算 regret；③ 域=计算化学 | **安全** | 否 |
| A32 | **From Phase Prediction to Phase Design: ReAct Agent for HEA Discovery** | Iman Peivaste, Salim Belouettar；arXiv 2603.11068；2026-03-10；https://arxiv.org/abs/2603.11068 （全文摘要） | ReAct agent 查询**校准 XGBoost surrogate**（94.66% acc）提议/验证/精修 HEA 成分；较 BO/随机 rediscovery 更高 | ① agent **使用**校准 surrogate 做生成提议，非对 surrogate 做部署门控；② 无 conformal 证书/退化/弃权/等预算 regret；③ 域=合金相设计 | **安全** | 否 |
| A33 | **DED-Agent** | Michael Song, Yilong Dai, Lin Cheng；arXiv 2611.32822；2026-11-24；https://arxiv.org/abs/2611.32822 （全文摘要） | supervisor+3 专家 agent 自主热仿真模型开发/校准（激光定向能量沉积） | ① agent 编排**仿真模型校准**，非 proxy 部署门控；② 无 conformal/退化/弃权/等预算 regret；③ 域=增材制造 | **安全** | 否 |
| A34 | **MDAgent / CoRAgent / DynaMate / ToPolyAgent** | 见 §4 外围表 | MD/过渡态/蛋白-配体 MD/拓扑聚合物仿真 agent | 均为仿真工作流编排，无 proxy 部署门控/校准证书/弃权/等预算 regret | **安全** | 否 |
| A35 | **Octopus: multi-scale AI swarms for CRC vulnerabilities** | Christopher Baker 等；arXiv 2607.16262；2026-06-28；https://arxiv.org/abs/2607.16262 （全文摘要） | 神经符号架构：零泄漏本地 LLM swarm+算法物理引擎；多尺度临床转化 | ① 假设生成+机制建模，非 proxy 部署门控；② 无校准/conformal/退化/弃权/等预算 regret | **安全** | 否 |
| A36 | **AssayBench** | Edward De Brouwer, Carl Edwards 等；arXiv 2605.10876；2026-05-11；https://arxiv.org/abs/2605.10876 （全文摘要） | assay 级虚拟细胞基准（1920 公开扰动 screen），表型预测，适合 LLM/agent | ① **预测基准**，非门控方法；② 无校准/conformal/退化/弃权/等预算 regret 评价；③ 可引为生物预测评估背景（与我们的多表面功能评价对照） | **安全** | 可选（B 移交） |
| A37 | **AIChatBio / IMMUNIA / SigSpace / CellAgent / CompBioAgent / Talk2Biomodels / BioGAIP / StructAgent / RNA-ligand self-improving agent / Biosecurity Agent / Multi-agent MARL Pareto protein / Multi-Agent LLM Protein Ranking / Multi-target Drug Discovery Orchestration / Self-Evolving Bio Protocols / WetBench / BenchBench-Protocol / Molarium / Agent Laboratory / AgentRxiv / LAP** | 见 §4 外围表 | 对话/单细胞/代谢/ cryo-EM / RNA-配体 / 生物安全 / 蛋白生成排序 / 药物发现编排 / protocol / 基准 / 通用科研 agent | 均为分析/生成/编排/基准，**无 dev 校准双条件部署门控 + conformal top-t 证书 + 退化审计 + 弃权 + 等预算 BoN regret + 多表面基准**的组合 | **安全** | 否（个别可作背景） |

### 3.B 基础模型 / JEPA / world-model 决策（C 核心第二支）

| # | 工作 | 作者/venue/日期/URL | 做了什么 | 逐点 delta | preempt | 引用 |
|---|---|---|---|---|---|---|
| B1 | **Proteo-R1: Reasoning Foundation Models for De Novo Protein Design** | Fang Wu, Weihao Xuan, Heli Qi 等；arXiv 2605.02937（2026-05-01，v2 2026-08-10）；https://arxiv.org/abs/2605.02937 （全文摘要） | 双专家：MLLM 理解专家识别关键功能残基→**残基级硬约束**→扩散生成专家条件 co-design；推理与几何生成解耦 | ① FM **推理决策**（哪些残基功能关键）驱动生成，非对 frozen proxy 做部署门控；② 无 dev 校准双条件/conformal/退化/弃权/等预算 regret；③ 「设计决策」是生成约束，非 trust/fallback/abstain 部署裁决 | **概念重叠**（FM 决策×蛋白设计，无门控） | **是（C 相关）** |
| B2 | **Retrieval and competition: how a protein foundation model starts a protein** | Piotr Jedryszek, Oliver M. Crook；arXiv 2605.16331（2026-05-05，v2 2026-06-03）；https://arxiv.org/abs/2605.16331 （全文摘要） | 机制可解释性：ESM2-8M 预测起始甲硫氨酸**不是检测而是检索位置先验默认**；真 N 端非 Met 时仍预测 Met；「匹配统计平均、在生物学偏离处失效」 | ① **解释 FM 置信≠生物证据**（统计默认电路），非部署门控方法；② 无校准/conformal/弃权/等预算 regret；③ **与我们「退化预测器/平均≠选择价值」主题强呼应**：他们揭示 FM 输出统计默认，我们揭示退化臂 id 并列伪影+平均精度≠选择价值；可引为机制佐证 | **组件邻近**（退化/默认预测器主题，机制可解释性 vs 门控） | **是（C/B 相关，主题佐证）** |
| B3 | **ProteinJEPA** | Dan Ofer, Dafna Shahaf, Michal Linial；arXiv 2605.07554（2026-05-08，v2 2026-09-23）；https://arxiv.org/abs/2605.07554 （全文摘要） | JEPA 补充 MLM 预训练 PLM（ESM2 35M/150M）；19 任务 78/114 优于 compute-matched MLM | ① **表征预训练**，无决策/门控/部署；② JEPA×蛋白=表征，非决策 | **安全** | 可选（JEPA 空缺佐证） |
| B4 | **IsoAlign: Isoform-Aware DNA-Protein Alignment via JEPA** | Niousha Sadjadi 等；arXiv 2611.00241；2026-10-30；https://arxiv.org/abs/2611.00241 （全文摘要） | DP-JEPA+IM-JEPA 基因组表征预训练（剪接感知） | ① 表征预训练，无决策门控 | **安全** | 否 |
| B5 | **V-JEPA 2 / 视频 JEPA world-model 系（25 命中）** | 见 §4 | 视频/机器人/EEG 世界模型与规划（La-JEPA、ReJEPA、Recursive Self-Models JEPA Planning 等） | ① 全为**视频/机器人/脑电**域，**无生物序列设计决策**；② JEPA×生物设计决策**空缺**（仅 B3/B4 表征） | **安全**（域空缺） | 否（可引为 JEPA 决策域空缺证据） |
| B6 | **Aegis-VLA: Reliability-Gated Action Refinement via Trajectory World Model** | Lennox Wei, Jiaqi Yao 等；arXiv 2611.33993；2026-11-25；https://arxiv.org/abs/2611.33993 （全文摘要） | 世界模型引导 VLA：轨迹世界模型预测物体运动+位置不确定性；**Reliability Gate 学习何时采纳修正**（demonstration-relative improvement+预测不确定性）；拒绝修正则保留 base action | ① **world-model + reliability gate + 拒绝→保留 base** 组合已存在，但域=机器人动态操作；② gate 是**学习式**（demonstration-relative），非 dev 校准 tail-recall+regret/conformal 证书；③ 无退化 id 审计/弃权作为正决策/等预算 BoN regret/多表面生物基准；④ 「拒绝修正保留 base」≈ 我们的 fallback 语义，但 estimand/域根本不同 | **组件邻近**（WM+可靠性门+fallback，跨域） | **是（C 相关，WM+gate 组合证据）** |
| B7 | **ObjMimic: Differentiable Contact World Model** | Zhewen He 等；arXiv 2611.39343；2026-11-29；https://arxiv.org/abs/2611.39343 （全文摘要） | 接触世界模型 amortize 操作策略学习；**learned reliability gate 控制接触转变附近的解析策略梯度** | ① WM+学习可靠性门，域=机器人接触动力学；② 非生物 proxy 部署门控；③ 无 conformal/退化/弃权/等预算 regret | **组件邻近**（跨域） | 可选 |
| B8 | **mRNA-GPT** | Sizhen Li, Paul Chauvin, Ofek Gross, Michael Bailey, Sven Jager；bioRxiv 10.64898/2026.03.31.715707；2026-04-02；https://www.biorxiv.org/content/10.64898/2026.03.31.715707v1 （全文摘要） | 生成式全长 mRNA 设计 FM（30M 自然 mRNA 预训练）；PPO+oracle reward 联合优化 5′UTR/CDS/3′UTR；Pareto 多目标 | ① **生成式 FM 设计**，非 frozen proxy 部署门控；② 无校准双条件/conformal/退化/弃权/等预算 regret；③ 与我们已引 UTR-LM/mRNA2vec/mRNAutilus 同族（生成/预测），新增相邻 FM；④ oracle reward=计算 oracle，非实测 functional regret | **安全**（生成 FM，无门控） | 可选（B 移交，mRNA FM 背景） |
| B9 | **UTR-Diffusion / UTR-DynaPro / CodonBERT / mRNArchitect / Scalable Differentiable Folding / Gradient-based mRNA Optimization** | 见 §4 | UTR/mRNA 生成/预测/优化模型 | 均为生成/预测/优化，无部署门控/校准证书/弃权/等预算 regret 组合 | **安全** | 否（B 移交背景） |

### 3.C agent + conformal / 弃权 / 路由（跨域组合证据，C 核心第三支）

| # | 工作 | 作者/venue/日期/URL | 做了什么 | 逐点 delta | preempt | 引用 |
|---|---|---|---|---|---|---|
| C1 | **KnowNo: Robots That Ask For Help** | Allen Z. Ren, Anushri Dixit, Alexandra Bodrova, Sumeet Singh, Stephen Tu, Noah Brown 等；arXiv 2307.01928；2023-07-04（v2 2023-09-04）；**CoRL 2023 Oral**；https://arxiv.org/abs/2307.01928 （全文摘要+venue 核验） | conformal prediction 对齐 LLM planner 不确定性，统计保证任务完成+最小化人类求助；多步规划弃权 | ① **LLM agent + conformal + 弃权**代表先例，但域=机器人任务规划；② 弃权=预测集不唯一时求助，非「无臂有信号→不部署」；③ 无 dev tail-recall+regret 双条件/退化 id 审计/等预算 BoN regret/多表面生物基准；④ 每步预测集覆盖 ≠ 被选臂 top-t 边际覆盖证书 | **组件邻近**（agent+conformal+弃权组合先例，跨域） | **是（C 必引，组合先例）** |
| C2 | **Flexible Routing via Uncertainty Decomposition** | Charlotte Peale, Siddartha Devic, Parikshit Gopalan, Udi Wieder, Aravind Gollakota；**NeurIPS 2026 poster**（OR m7fOVAfEEw）；2026-05-05；https://openreview.net/forum?id=m7fOVAfEEw （全文摘要） | 不确定性分解（不可约/可约）统一**路由+弃权**：低不确定→weak model，可约高→oracle，不可约高→abstain；regret 相对最优 router 的界 | ① **trust(weak)/fallback(oracle)/abstain 三决策+regret 理论**已存在，但域=分类（多标注）；② 每查询路由，非每表面 frozen proxy 部署门控；③ 不确定性分解 ≠ tail-recall+regret 双条件/conformal top-t 证书；④ 无退化 id 审计/tie-robust/等预算 BoN/多表面生物基准；⑤ 其「abstain when irreducible uncertainty high」≈ 我们弃权语义，但判据/estimand 不同 | **组件邻近**（三决策+regret 界，跨域，最接近决策结构） | **是（C 必引，决策结构对照）** |
| C3 | **When Does Calibration Matter for Safe Model Routing? CRC Under Imperfect Gate Calibration** | Iqtedar Uddin, Mazin Khider, André Bauer；Calibration for Modern AI @ **AISTATS 2026**（OR pzkgmhNPjT）；2026-02-22；https://openreview.net/forum?id=pzkgmhNPjT （全文摘要） | 每输入决定 surrogate 能否安全替代昂贵黑箱（容差 τ）；轻量 gate 分类器+**Clopper-Pearson conformal 阈值**保证 routed 输入违反率≤α（prob 1−δ）；形式分离概率校准与分布无关安全；35 OpenML | ① **conformal gate for surrogate deployment** 最接近措辞，但每输入路由、域=表格 OpenML；② 无两臂 α/2 Bonferroni 后选择修正/分数秩池规模修正；③ 无退化 id 审计/弃权作为正决策/等预算 BoN regret/tail-recall 双条件；④ 违反率控制 ≠ top-t 精英覆盖证书；⑤ 无生物序列/多表面 | **组件邻近**（conformal surrogate 部署门，跨域） | **是（C 必引，措辞最近）** |
| C4 | **Threshold-Aware Conformal Routing (TACR)** | 匿名；**ICLR 2027 Conference Submission**（OR C7QOP63qf5）；2026-09-14；https://openreview.net/forum?id=C7QOP63qf5 （全文摘要） | surrogate vs 全仿真路由：conformal 区间完全在阈值一侧→用 surrogate，相交→路由仿真；阈值感知目标学习输入依赖 scale；split-conformal 保边际覆盖+上界错误阈值决策概率；减少 14–75% 仿真委托 | ① **conformal trust/fallback 路由**，但每输入、标量阈值决策、域=科学/工程仿真；② 无两臂 Bonferroni 后选择/分数秩/退化审计/弃权/等预算 BoN regret；③ 阈值决策 ≠ top-t 精英覆盖；④ 无生物序列多表面 | **组件邻近**（conformal 路由，跨域） | **是（C/B 相关）** |
| C5 | **Black-Box Reliability Certification for AI Agents via Self-Consistency Sampling and Conformal Calibration** | Charafeddine Mouzouni；arXiv 2602.21368（2026-02-24，v2 2026-11-29）；https://arxiv.org/abs/2602.21368 （全文摘要+Comments） | 黑箱 AI 系统每任务一个 reliability level；K 次采样答案按频率秩排序；**split-conformal 校准秩**→有限样本分布无关保证（coverage-or-abstain）；v2 修正证明、弃权/silent-miss 率、Clopper-Pearson 下界 | ① **conformal 秩校准 + coverage-or-abstain** 机制与我们 CTC（分数秩+覆盖+弃权）邻近，但对象=**agent 答案**而非生物 proxy 选择；② 无两臂 α/2 Bonferroni 后选择修正/退化 id 审计/tail-recall+regret 双条件/等预算 BoN regret；③ 频率秩 ≠ 精英分数秩 V=rank/n；④ 无多表面生物基准；⑤ 其「coverage-or-abstain」与我们「证书+弃权」语义呼应 | **组件邻近**（conformal 秩+弃权，跨域） | **是（C 必引，机制邻近）** |
| C6 | **SHIFT-JEV: Certified Abstention and Gain-Gated Continual Adaptation for LLM Decision Models under Shift** | Muhammad Atif Saeed 等；arXiv 2610.34329；2026-10-25；https://arxiv.org/abs/2610.34329 （全文摘要） | LLM 决策模型（固定选项概率分布）漂移下监控/弃权/持续适应；**Learn-then-Test 认证弃权阈值**+漂移/标签先验检测+**期望增益门**（held-out 显著改善且不损旧 regime 才接受更新） | ① LTT 认证弃权+增益门 ≈ 我们「dev-only 检验+保守接受」纪律，但域=LLM 分类决策漂移；② 无 tail-recall+regret 双条件/conformal top-t 证书/退化 id 审计/等预算 BoN regret；③ 增益门是模型更新接受，非 proxy 部署 trust/fallback；④ 无生物多表面 | **组件邻近**（认证弃权+增益门，跨域） | **是（C 相关）** |
| C7 | **ConformalGuard: False-Positive-Controlled Action Gating for LM Classifiers** | Bishnu Bista 等；**COLM 2026**（OR bPUdqX3pCF）；2026-03-26；https://openreview.net/forum?id=bPUdqX3pCF （全文摘要） | 模型无关校准层包裹固定评分函数，有限样本控制合法输入触发干预率（FPR）；零-shot LM API 分数粗糙（10–11 唯一值）使温度缩放/isotonic 与原始阈值操作等价 | ① conformal action gating，域=LM 分类器（钓鱼/审核/欺诈）；② **其「分数粗糙→校准操作等价于阈值」发现与我们「退化臂 round-9 并列→校准统计是 id 伪影」强呼应**；③ 无两臂 Bonferroni/top-t 覆盖/弃权作为正决策/等预算 BoN regret/生物多表面 | **组件邻近**（conformal 门+粗糙分数洞察，跨域） | **是（C/B 相关，退化洞察对照）** |
| C8 | **ConformalGuard: CRC for Safeguarding LLM-Based Multi-Agent Systems** | 匿名；ACL ARR 2026 October Submission（OR 8EjiMo1ISU）；2026-10-11；https://openreview.net/forum?id=8EjiMo1ISU （全文摘要） | CRC 控制多 agent 系统恶意 agent 隔离的假隔离风险；校准异常证据+跨轮累积 | ① **agent + conformal 风险控制门**已存在（安全域）；② 非生物 proxy 部署；③ 无 tail-recall+regret/top-t 证书/退化 id 审计/等预算 regret | **组件邻近**（agent+conformal 门，跨域） | 可选（C 相关） |
| C9 | **GPU Forecasters: Language Models as Selective Surrogates for Kernel Runtime Optimization** | Zaid Khan, Justin Chih-Yao Chen, Jaemin Cho, Elias Stengel-Eskin, Mohit Bansal；arXiv 2605.31464；2026-05-29；https://arxiv.org/abs/2605.31464 （全文摘要） | LLM 作**选择性 GPU surrogate** 预测 kernel 性能；「准确+选择性：知道何时可能错并**委托 GPU**」；评价预测准确/校准/有限 GPU 预算下恢复快 kernel 的实用性；RL 改善置信校准；等预算基线对照 | ① **selective surrogate + trust/defer + 等预算评价**概念最接近我们 trust-proxy/fallback，但域=GPU kernel；② 委托对象=真机测量，非加性 fallback 模型；③ 无 dev tail-recall+regret 双条件/conformal top-t 证书/退化 id 审计/弃权；④ 等预算=GPU 测量预算下搜索效果，非固定池 BoN functional regret vs RandomN+cluster bootstrap；⑤ 无生物多表面 | **组件邻近**（选择性 surrogate+委托+等预算，跨域，概念最近） | **是（C 必引，概念对照）** |
| C10 | **ConfAgents: A Conformal-Guided Multi-Agent Framework for Cost-Efficient Medical Diagnosis** | Huiya Zhao, Yinghao Zhu, Zixiang Wang, Yasha Wang, Junyi Gao, Liantao Ma；arXiv 2508.04915；2025-08-06；https://arxiv.org/abs/2508.04915 （全文摘要；**异常：标题 ConfAgents 但摘要实为 HealthFlow/EHRFlowBench 自进化 agent，题摘错配**） | 标题声称 conformal 引导多 agent 医疗诊断；摘要描述 HealthFlow 自进化策略+EHRFlowBench | ① 域=医疗诊断/EHR 分析，非生物序列 proxy 部署；② **题摘错配，conformal 机制无法从摘要确认**（如实记录，不凭标题印象）；③ 即便 conformal 引导，亦无 tail-recall+regret/top-t 证书/退化/等预算 BoN regret/多表面 | **安全**（域不同+证据不足） | 可选（注明异常） |
| C11 | **Agentic Uncertainty Quantification (AUQ)** | Jiaxin Zhang, Prafulla Kumar Choubey, Kung-Hsiang Huang, Caiming Xiong, Chien-Sheng Wu；CoRR 2026（OR 5mnYEAeLrQ）/ ACL ARR 2026 May（sz4ULvVbrP）；2026；https://openreview.net/forum?id=5mnYEAeLrQ （全文摘要） | 双过程 AUQ：System1 不确定性感知记忆（UAM）+System2 不确定性感知反思（UAR），把言语化不确定性变成主动双向控制信号；轨迹级校准 | ① agent UQ 框架（言语化置信→控制），非统计 proxy 部署门控；② 无 conformal top-t 证书/退化 id 审计/tail-recall+regret/等预算 BoN regret；③ 域=通用 agent 推理 | **概念重叠**（agent UQ） | 可选（C 相关） |
| C12 | **Confidence Reasoning Graphs (CRG)** | Brendan King 等；arXiv 2610.07948；2026-10-06；https://arxiv.org/abs/2610.07948 （全文摘要） | 推理时从单轨迹估计 agent 任务成功概率（校准置信），决定是否信任输出/干预；无需特权模型访问/训练数据 | ① agent 置信估计→trust/intervene，非生物 proxy 部署门控；② 无 conformal 证书/退化/弃权/等预算 regret | **概念重叠** | 可选 |
| C13 | **Proxy Confidence: Auditing Black-Box LLM Agents with a Surrogate's Log-Probabilities** | Yikai Zhao, Saurabh Pandey, Pradeep Kumar Misra；arXiv 2610.03894；2026-10-02；https://arxiv.org/abs/2610.03894 （全文摘要） | 用低成本开放权重 surrogate 并行读相同上下文/拟议动作，从 log-prob 多读out 审计黑箱 agent 工具调用；「一个原则说该信哪个」 | ① **方向相反**：用 surrogate 审计 agent（我们门控 surrogate 本身）；② 无 conformal top-t 证书/退化 id 审计/弃权/等预算 BoN regret；③ 域=agent 工具调用审计 | **概念重叠**（surrogate×trust，方向相反） | 可选（C 相关，对照） |
| C14 | **SiLR: Structure-Preserving Admission and Process Reward for LLM Tool Agents** | Chenyu Zhou 等；arXiv 2609.04629；2026-09-04；https://arxiv.org/abs/2609.04629 （全文摘要） | LLM 工具 agent 运行时门=搜索算子；**证明无 scalar surrogate 对 branch-level 偏序 sound**（scalar projection trap）；shadow-execution+product order 准入 | ① 「scalar surrogate 不 sound」定理与我们「退化臂 rank 统计是 id 伪影/标量比较无意义」洞察呼应；② 域=电网恢复（Gym-ANM）agent 准入；③ 无 conformal top-t 证书/等预算 BoN regret/生物多表面 | **组件邻近**（门+scalar 不 sound 洞察，跨域） | 可选（C/B 相关） |
| C15 | **FocusGate: Knowing When to Trust a Prior — Reliability-Gated Cue Fusion for Video Gaze Prediction** | Lichen Zhu, Yueqian Lin, Yiheng Wang, Hai "Helen" Li, Yiran Chen；arXiv 2610.08663；2026-10-06；https://arxiv.org/abs/2610.08663 （全文摘要） | gaze-free prior 门控集成，成员可弃权；每帧门读 defocus 图三形状统计选「估计器平均高于机会」的帧；拒绝帧精确退回 base；all-zero prior 零参数弃权；一域预注册 scored once | ① **「高于机会才信任+弃权+预注册 scored once」**与我们 v3.2 弃权（recall>chance 检验+预注册）哲学邻近；② 域=视频 gaze 预测；③ 无 conformal top-t 证书/退化 id 审计/等预算 BoN regret/生物多表面；④ 门据=defocus 形状统计，非 tail-recall+regret 双条件 | **组件邻近**（above-chance 门+弃权+预注册，跨域） | **是（C 相关，哲学对照）** |
| C16 | **EEG-Fusion: Failure-Informed Source-Free Expert Routing** | Abdul Basit, Saim Rehman, Muhammad Shafique；arXiv 2609.33962；2026-09-27；https://arxiv.org/abs/2609.33962 （全文摘要） | 源自由 MI-EEG 解码=无标签可靠性估计；**reliability gate 在源 held-out 折训练，从 label-free 流诊断预测专家性能与 collapse 风险**，路由到神经/协方差/生理特征专家 | ① **collapse 风险检测+专家路由** ≈ 我们退化检测+臂选择，但域=EEG、gate 学习式、每受试者路由；② 无 conformal top-t 证书/等预算 BoN regret/tie-robust id 审计/弃权作为正决策；③ 无生物序列多表面 | **组件邻近**（collapse 检测+路由，跨域） | 可选（C 相关） |
| C17 | **Conservative Meta-Agent Search (CMAS)** | Ali Atiah Alzahrani；arXiv 2610.31436；2026-10-22；https://arxiv.org/abs/2610.31436 （全文摘要） | meta-agent 架构搜索=序贯 incumbent 替换（切换成本+硬风险约束）；配对 shadow replay（CRN）；**promotion 需经验校准、方差惩罚 simultaneous score 超预设 margin**+canary+rollback | ① **校准 promotion 门+CRN 配对+保守接受**纪律与我们预注册/配对 CRN/保守弃权呼应；② 域=agent 架构搜索（金融基准）；③ 无 conformal top-t 证书/退化 id 审计/等预算 BoN regret/生物多表面 | **概念重叠**（校准 promotion 纪律，跨域） | 可选 |
| C18 | **Notes2Skills: From Lab Notebooks to Certainty-Aware Scientific Agent Skills** | Shi Liu 等；arXiv 2606.11897（2026-06-10，v2）；**EMNLP 2026 Findings**；https://arxiv.org/abs/2606.11897 （全文摘要+venue） | 从实验室笔记提取 certainty-aware agent skills；区分已验证观察/暂定判断/下一步，避免把不确定判断当确认结论 | ① certainty-aware 知识提取，非 proxy 部署门控；② 无 conformal/退化/弃权/等预算 regret | **安全** | 否 |
| C19 | **Deterministic Integrity Gates for LLM-Assisted Clinical Manuscript Preparation** | Yoojin Nam, Jinhoon Jeong, Namkug Kim；arXiv 2606.09500（2026-06-08，v4）；https://arxiv.org/abs/2606.09500 （全文摘要） | 生成+验证配对；每阶段转移 halt-on-failure 门；最便宜充分机制（确定性可重执行检查优先） | ① 确定性完整性门（写作），非统计 proxy 部署门控；② 无 conformal/退化 id 审计/等预算 regret；③ 「确定性检查优先」与我们 tie-robust 实现无关性呼应 | **安全** | 否 |
| C20 | **Distribution-Free Uncertainty for Continuous Agent Evaluation / When Agents Disagree With Themselves / Sparse Binary Reward Degrades Agent UQ** | ICML 2026 Workshop **AgenticUQ**（OR PYdOAoPWy9 / 7udowPTcVM / KjwMAPLpEZ）；2026-04/05；https://openreview.net/forum?id=PYdOAoPWy9 （全文摘要） | split-conformal+ACI 用于连续 agent 质量评分；行为一致性作 black-box 不确定信号+selective classification+分布无关校准；稀疏二元奖励破坏 agent UQ 一致性（conformal/校准/风险控制隐含要求跨训练条件一致行为） | ① **agent + conformal/校准/风险控制**评价已存在（AgenticUQ workshop）；② 域=agent 评价，非生物 proxy 部署；③ 无 tail-recall+regret/top-t 证书/退化 id 审计/等预算 BoN regret；④ 「跨种子一致性要求」与我们多 seed/CRN/tie-robust 纪律呼应 | **组件邻近**（agent+conformal 评价，跨域） | 可选（C 相关，workshop 证据） |
| C21 | **LLM 共形弃权文献群**：Yadkori et al. Mitigating Hallucinations via Conformal Abstention（arXiv 2405.01563，2024）；SAFER（2510.10193）；Tail-CRC（2611.31065）；Conf-Guard（2611.35088）；ExAUL Online Conformal Abstention（2506.14067）；Learnable Conformal Abstention（2502.06884）；MASH（ICML 2026，OR d5rd1zlHTf）；Selective Omniprediction & Fair Abstention（NeurIPS 2025 spotlight，OR BoYGLpNXZd）；Trust or Abstain RAG（OR T370Kff8xJ） | 见各 URL | LLM/VLM 共形弃权、风险控制、选择性预测、help-seeking | ① 均为**语言/视觉模型输出弃权**，非生物序列 proxy 部署门控；② 无 dev tail-recall+regret 双条件/退化 id 审计/conformal top-t 精英覆盖证书/等预算 BoN regret/多表面生物基准；③ 构成「conformal+弃权」方法背景，我们的 CTC 是 coverage-first top-t 证书+两臂后选择修正，与之语义不同 | **安全**（背景，域/estimand 不同） | 可选（B 移交，conformal 背景） |
| C22 | **Learning-to-Defer 文献群**：Top-k L2D（2504.12988 / 2505.10160，Montreuil 等）；Multiple-Expert Routing H-consistency（2506.20650，Mao/Mohri/Zhong）；Online L2D Varying Experts（2605.12340）；DeCoDe（2505.19220） | 见各 URL | 每查询路由到模型/专家/协作，surrogate 损失+一致性/regret 理论 | ① **trust/defer 决策理论**背景，但每查询分类 deferral，非每表面 frozen proxy 部署门控；② 无 conformal top-t 证书/退化 id 审计/弃权作为正部署决策/等预算 BoN functional regret/生物多表面；③ 我们的门控是 dev 校准+证书+退化审计的部署决策，与 L2D 学习式 deferral 语义不同 | **安全**（决策理论背景） | 可选（B 移交，L2D 背景） |
| C23 | **Audit-Certified Conformal Routing for Reliable Hybrid Training** | Sanjeda Akter, Ibne Farabi Shihab（Iowa State/Amazon）；ICLR 2027 **Withdrawn**（OR PdyQ7TLrYT）；2026-09-17；https://openreview.net/forum?id=PdyQ7TLrYT （全文摘要） | hybrid post-training 路由：split-conformal 区间在 margin 一侧才走 reward 分支；独立 audit 界 routed 错号率；校准/audit/路由/拟合/测试 disjoint | ① conformal 路由+audit，域=RL 后训练；② 非生物 proxy 部署；③ 无 top-t 证书/退化/等预算 BoN regret | **安全**（withdrawn，跨域） | 否 |
| C24 | **A Deployment Audit of Release-Side Risk in Conformal Triage under Prevalence Shift** | Chengze Li, Xiao Liu 等 + Philip S. Yu；CoRR 2026（OR T0QImI12Q6）；2026-05-01；https://openreview.net/forum?id=T0QImI12Q6 （全文摘要） | conformal triage 三动作 release/flag/defer；prevalence shift 下 release-side 泄漏审计；三角色分离（prevalence 校正/校准/held-out release 评价）；NSCLC 队列 | ① **release/flag/defer 三决策+部署审计+分布漂移** ≈ 我们 trust/fallback/abstain+交换性审计，但域=医疗 triage、每病例；② 无 tail-recall+regret 双条件/conformal top-t 精英覆盖/退化 id 审计/等预算 BoN regret/生物多表面；③ 「低 review 可能误导」与我们「显著≠实质」呼应 | **组件邻近**（三决策+部署审计，跨域） | **是（C/B 相关）** |
| C25 | **GuardrailLoop / HARBOR / Symmetry / VerifiedLab / Symposium / FirstResearch / ACORN / Sage-Taiyi / Agentic Economies / OpenAI4S** | 见 §4 | agent 治理/审计/记录/元认知/资源经济/会话持久化 | 均为 agent 系统治理/编排/审计基础设施，**无生物 proxy 部署门控+conformal top-t 证书+退化审计+弃权+等预算 regret 组合** | **安全** | 否 |

### 3.D 生物域 conformal / reliability 邻近（非 agent，C 发现 → 移交 B 为主，但直接关系 headline）

| # | 工作 | 作者/venue/日期/URL | 做了什么 | 逐点 delta | preempt | 引用 |
|---|---|---|---|---|---|---|
| D1 | **Distribution-Constrained Optimization for Reliable ML-Guided 5′UTR Sequence Design** | Ryohei Yamaguchi, Chinatsu Mori, Sota Inoue；bioRxiv 10.64898/2026.08.03.742388；2026-08-07；https://www.biorxiv.org/content/10.64898/2026.08.03.742388v1 （全文摘要） | **同域 MRL/5′UTR proxy**：GA 优化对 offline 模型 reward hacking/OOD  exploitation；比较 KNN 嵌入距离 vs pseudo-perplexity OOD 分数（核苷酸小词表 PPPL 失效、KNN 有效）；**KNN 硬约束 trust region** 保候选在训练分布内；无约束 72–96% 候选出 trust region；硬约束较 post-hoc 过滤多 ~4.3× 低风险可选候选；明确「reliable=保持在已验证训练分布内，**非实测性能保证**」 | ① **同一生物表面（5′UTR/MRL）、同一 proxy 家族**，必须最仔细 delta；② 他们是**生成式 GA 的 OOD trust-region 约束**（防 reward hacking），我们是**固定池 frozen proxy 部署门控**（trust/fallback/abstain）；③ 无 dev tail-recall+regret 双条件/conformal top-t 证书/α/2 Bonferroni/分数秩；④ 无退化 id 并列审计/tie-robust 扰动守卫；⑤ 无弃权作为正部署决策；⑥ **无等预算 BoN functional regret vs RandomN/cluster bootstrap**（他们明言 reliable≠实测保证）；⑦ 无多表面基准/2026 外部面；⑧ 其 OOD 约束与我们 MBO 不可比实证（池外候选无 measured regret）一致互补 | **同域邻近**（同表面可靠性，机制/estimand 不同；**headline 安全但必引+重点 delta**） | **是（C/B 必引，同域最近）** |
| D2 | **PPI-Caliper: Error-Controlled Discovery of Protein Interactions via Conformal Calibration** | Yifan Yang, Dehan Li, Daoyun Ding, Lingfeng Shi, Han Zhou, Yang Young Lu；bioRxiv 10.64898/2026.11.03.764142；2026-11-04；https://www.biorxiv.org/content/10.64898/2026.11.03.764142v1 （全文摘要） | PLM 蛋白互作预测；**conformal 校准按用户 FDR 选互作**（held-out 标签、不重训）；5 物种/2 PLM 预测器/2 训练数据版本；in-distribution FDR≤目标；**分布漂移下性能改善时阈值趋保守、性能恶化时可能失控**；「强基准性能≠可靠发现」 | ① **生物 conformal 校准 + 「平均精度≠可靠」+ 漂移失控**与我们主题强呼应；② 任务=PPI 二分类互作选择（FDR），非 BoN 序列设计部署门控；③ 无两臂 trust/fallback/α/2 Bonferroni 后选择/top-t 精英覆盖证书/分数秩；④ 无退化 id 审计/弃权作为正决策/等预算 BoN regret/cluster bootstrap/tie-robust；⑤ 无多表面（mRNA/蛋白/AAV）基准；⑥ 其漂移失控发现可佐证我们交换性 C0–C3/组成漂移边界 | **组件邻近**（生物 conformal+精度≠可靠+漂移，非门控） | **是（C/B 必引）** |
| D3 | **Functional protein mining with conformal guarantees** | Ron S. Boger, Seyone Chithrananda, Anastasios N. Angelopoulos, Peter H. Yoon, Michael I. Jordan, Jennifer A. Doudna；bioRxiv 10.1101/2024.06.27.601042；2024-06-28；https://www.biorxiv.org/content/10.1101/2024.06.27.601042v1 （全文摘要） | conformal prediction 用于蛋白搜索/同源检测；用户指定风险（FDR）+任意蛋白搜索模型统计保证；酶分类 SOTA 无需新模型；预过滤结构比对 | ① **conformal 保证用于蛋白功能选择**（RCPS 风格应用），大名作者（Jordan/Doudna/Angelopoulos）；② 任务=同源搜索/功能注释 FDR，非固定池 BoN 部署门控；③ 无两臂 trust/fallback/α/2 Bonferroni 后选择修正/top-t 精英覆盖/分数秩池规模修正；④ 无退化 id 审计/弃权/等预算 BoN regret/tie-robust/多表面基准；⑤ 我们已引 RCPS/CRC/LTT 理论，但**此应用篇可能未引**→需补 | **组件邻近**（生物 conformal 选择先例，非门控） | **是（B 必引，conformal 生物应用先例）** |
| D4 | **PGPI: Preference-Graph Policy Improvement for Noisy Biological Sequence Design** | Natasa Tagasovska, Rachapun Rotrattanadumrong；ICBINB-BIO Poster（OR UKEdbkP3V9）/ RL4XS 2026；2026-08-27；https://openreview.net/forum?id=UKEdbkP3V9 （全文摘要） | 从噪声局部比较学序列编辑策略；**per-variant 测量不确定性构建 confidence-gated 局部改善图**；置信加权 behaviour cloning；calibrated confidence gate 界 misdirected edges 期望比例；7 fitness landscape/4 噪声模型 | ① **生物序列设计 + calibrated confidence gate**，但 gate 用于**训练数据图构建**（噪声比较），非 frozen proxy 部署门控；② 无 conformal top-t 证书/α/2 Bonferroni/退化 id 审计/弃权/等预算 BoN regret vs RandomN；③ 评价=策略改善 vs surrogate ascent，非部署 functional regret；④ 无多表面基准 | **组件邻近**（生物序列+confidence gate，用途不同） | **是（C/B 相关）** |
| D5 | **Selective Classification via Label Trajectory Instability for Molecular Property Prediction (LTI)** | Muhammad Ammar Khawer, Rizwan Qureshi, Debby D. Wang；BHI 2026（OR 3tuFMXvmEx）；2026-06-12；https://openreview.net/forum?id=3tuFMXvmEx （全文摘要） | 单训练轨迹 checkpoint 预测不稳定性→可靠性排名→分子选择性预测弃权；MoleculeNet BBBP/Tox21 | ① 分子性质预测**每输入弃权**，非表面级 proxy 部署门控；② 无 conformal top-t 证书/退化 id 审计/tail-recall+regret/等预算 BoN regret/多表面；③ 域=小分子性质（非序列设计） | **安全**（选择性预测背景） | 可选（B 移交） |
| D6 | **Reject-to-Protect (R2P): Dynamic Decision-Aware Adversarial Training for Selective Molecular Prediction** | 匿名；ICLR 2027 Submission（OR Dand0GuG3b）；2026-09-15；https://openreview.net/forum?id=Dand0GuG3b （全文摘要） | 决策感知对抗训练直接优化预测–接受组合策略；结构相似图+decision-aware scores 识别 unsafe acceptance/over-rejection；risk head+scaffold OOF harm 监督+target-coverage 约束；9 MoleculeNet 80% coverage 选择性风险最低 | ① 分子**accept–defer 联合训练**，非 dev 校准部署门控；② 无 conformal top-t 证书/退化 id 审计/弃权作为正部署决策/等预算 BoN regret；③ 其「retrieval/supervision/thresholding 各限自己 split 防泄漏」与我们校准卫生纪律呼应；④ 域=小分子性质 | **组件邻近**（selective molecular+防泄漏，跨域） | 可选（B 移交） |
| D7 | **Conformal Candidate Certification (CCC) for Offline MBO** | Seungjin Choi；DEMO 2026 Poster（OR NbXurfp1Pd）+ **Under review TMLR**（OR bEkbRn9BcZ）；2026-05/06；https://openreview.net/forum?id=bEkbRn9BcZ （全文摘要） | 离线 MBO 每候选附**单侧 conformal 下界**，下界超阈值才 advance；Gibbs-tilted proposal 自带 density ratio→weighted conformal；协变量漂移下有限样本边际下界有效性+近似 ratio 的 TV 覆盖损失界 | ① **conformal certificate for proxy（MBO 候选）**最接近「conformal certificate for proxy deployment」措辞；② 但**每候选阈值认证**（生成 OOD 候选），非两臂固定池部署门控；③ 无 α/2 Bonferroni 后选择修正/top-t 精英覆盖/分数秩池规模修正（他们用 weighted conformal 处理 proposal shift）；④ 无退化 id 审计/弃权/等预算 BoN regret vs RandomN/tie-robust；⑤ 无多表面生物基准；⑥ 与我们 MBO 不可比实证互补（他们认证池外候选，我们指出固定池 measured regret 对池外无定义） | **组件邻近**（conformal proxy 认证，estimand 不同） | **是（B 必引，C 相关）** |
| D8 | **crBH: Conformal Top-k Selection with False Discovery Rate Control** | 匿名；ICLR 2027 Submission（OR G7Tr0y1pyj）；2026-09-18；https://openreview.net/forum?id=G7Tr0y1pyj （全文摘要） | inductive top-k 选择+FDR；**显式处理「校准/测试池规模不同→秩空间失配」**；exact rank projection 给校准项落在 test top-k 外的概率；projected conformal 统计+null-proportion-adjusted BH step-up；渐近 FDR/power+联合交换性下保守有限样本认证变体 | ① **conformal top-k 选择 + 池规模秩失配修正**与我们 CTC v2.1 分数秩（移除 C0 等大池理想化）**机制级重叠**；② 但 error criterion=FDR of top-k membership（非被选臂边际 top-t 精英覆盖）；③ 无两臂 trust/fallback 门控/α/2 Bonferroni 后选择修正/退化 id 审计/弃权/等预算 BoN functional regret；④ rank projection（概率）≠ 我们 V=rank/n 公共单调变换；⑤ 域=科学筛选/IR（非生物序列 proxy 部署多表面）；⑥ 渐近 FDR vs 我们有限样本边际覆盖；⑦ **必须引用并逐点 delta，否则审稿人可能质疑分数秩/池规模修正 novelty** | **组件邻近（机制级，最高优先 delta）**；headline 安全 | **是（B 必引，C 标记最高优先）** |
| D9 | **Confidence on the focal: Conformal prediction with selection-conditional coverage** | Ying Jin, Zhimei Ren；2025-02-01（OR lShG8hZLgz，venue None）；https://openreview.net/forum?id=lShG8hZLgz （全文摘要） | 数据驱动选择焦点单元后，构造**条件于被选择**的有限样本精确覆盖预测集；适用任意对校准单元置换不变的选择规则（含 top-K/优化选择/conformal p-value 选择）；药物发现/健康风险应用 | ① **后选择条件覆盖**理论；我们 CTC 明确主张**边际非条件**覆盖+量词纪律；② 他们给条件覆盖（更强但不同 estimand），我们给被选臂边际 top-t 覆盖+α/2 Bonferroni；③ 无退化 id 审计/弃权/等预算 BoN regret/多表面生物基准；④ 是重要 related work（后选择语义），需引用并说明我们为何主张边际 | **组件邻近**（后选择覆盖语义） | **是（B 必引）** |
| D10 | **BRAID / ConfDock / Dependence-Aware Conformal Docking / Reliable Molecular Retrieval Mass Spectra / Conformal Triage Medical Imaging / CPSign / Conformal UQ BayesAge / Brain Age / Spatial Transcriptomics conformal** | 见 §4 | 生物/医学各任务 conformal UQ | 均为特定预测任务 conformal 区间/FDR，**非固定池 proxy 部署门控+退化审计+弃权+等预算 BoN regret+多表面基准** | **安全**（背景） | 可选（B 移交） |
| D11 | **When Simulation Bias Breaks Conformal Coverage** | AI4Mat-NeurIPS-2026（OR hbCMfiJmlJ）；2026-08-30；https://openreview.net/forum?id=hbCMfiJmlJ （片段） | DFT 标签校准/实验标签部署→交换性失效→split conformal 覆盖崩塌（形成焓/带隙，RF） | ① **交换性失效→覆盖崩塌**与我们 C0–C3/组成漂移边界呼应；② 域=材料 DFT vs 实验；③ 无门控/退化/弃权/等预算 regret | **概念重叠**（交换性边界佐证） | 可选（B 移交） |
| D12 | **Effects of sequence splitting and negative-set selection on antimicrobial peptide prediction** | Chen C, Zhou H, Li Q, Gao Z；bioRxiv 10.64898/2026.11.20.768089；2026-11-23；（Crossref 片段） | DRAMP 5.0 审计：random split MCC 0.932 vs cluster-disjoint 0.718（差 0.214）；冻结 ESM-2 分类器 | ① **cluster-disjoint vs random split 泄漏 inflation** 与我们 cluster split/校准卫生纪律强呼应；② 域=AMP 分类基准审计，非 proxy 部署门控；③ 无 conformal/退化/弃权/等预算 regret | **概念重叠**（split 泄漏佐证） | 可选（B 移交） |
| D13 | **Exploratory Biological Sequence Design on Masked Discrete Diffusion Models** | 匿名；ICLR 2027 Submission（OR etQXD4BPEt）；2026-09-19；https://openreview.net/forum?id=etQXD4BPEt （片段） | 有限实验预算下 unreliable proxy 的探索 vs 保守搜索 | ① 生成式探索（unreliable proxy），非固定池部署门控；② 无校准双条件/conformal/退化/弃权/等预算 regret | **安全** | 否（B 移交） |
| D14 | **Enhancing generative molecular design via uncertainty-guided fine-tuning of VAEs** | Molecular Systems Design & Engineering 2025（OR WXA91LbZ2F）；2025-11-06；（片段） | 不确定性引导 VAE 微调用于生成分子设计 | ① 生成模型微调，非部署门控；② 无 conformal top-t/退化/弃权/等预算 regret | **安全** | 否 |
| D15 | **TadABench-1M: Large-Scale Wet-Lab Protein Benchmark for Rigorous OOD Evaluation** | NeurIPS2025-AI4Science Spotlight（OR M8UVD9s989）/ ICLR 2026 submission；2025-08/09；https://openreview.net/forum?id=M8UVD9s989 （片段） | 湿实验蛋白 OOD 基准（进化深度/测量一致性） | ① **OOD 基准**，非门控方法；② 可引为多表面/OOD 评价背景（与我们 2026 外部面/cluster split 对照）；③ 无校准/conformal/退化/弃权/等预算 regret 方法 | **安全**（基准背景） | 可选（B 移交） |

### 3.E 评估纪律 / 决策证书邻近（C 发现 → 移交 B 为主，组件级重叠最高优先）

| # | 工作 | 作者/venue/日期/URL | 做了什么 | 逐点 delta | preempt | 引用 |
|---|---|---|---|---|---|---|
| E1 | **Returned-Predictor Audit (RPA) for Early Model Selection** | 匿名；ICLR 2027 Submission（OR ULHiHcT3JK）；2026-09-16；https://openreview.net/forum?id=ULHiHcT3JK （全文摘要） | **「total gain over random choice alone does not reveal what early selection contributes」**；分离 usage（偏好强候选，固定 portfolio 即可达）vs matching（把候选分配到合适数据集）；return rule 决定比较；审计 PDE FM/LCBench/PD1：固定两模型对=六模型池同返回态省 40% 训练；usage 解释 87% gain-over-random | ① **弱基线（random）批判 + 固定 portfolio 强基线 + usage/matching 分解**与我们 gate_increment「显著胜 RandomN 弱基线≠价值」「同时胜两盲 0/12 结构性」「oracle 匹配」逻辑**高度同构**；② 域=训练预算早期模型选择（PDE FM/学习曲线），非生物序列 proxy 部署；③ 无 conformal top-t 证书/退化 id 审计/弃权/tail-recall+regret 双条件/等预算 BoN functional regret/cluster bootstrap/tie-robust；④ 其「先测小固定 portfolio 再归功自适应选择」≈ 我们「先 always-proxy/always-fallback 强基线再归功门控」；⑤ **必须引用+delta，否则弱基线批判/强基线审计 novelty 可能被质疑** | **组件邻近（评估纪律级，最高优先 delta）**；headline 安全 | **是（B 必引，C 标记最高优先）** |
| E2 | **Auditing a Learned Admission Gate for Offline-to-Online Safe RL: Distinct Certificates and Public Comparator Failures** | 匿名；ICLR 2027 Submission（OR dtcX6uohfX）；2026-09-19；https://openreview.net/forum?id=dtcX6uohfX （全文摘要） | 审计 BC-All 提议 vs BC-Safe fallback 间**学习准入门**；区分两认证目标（fixed-time split-conformal 控 immediate-cost proxy vs weighted order-statistic 界 marginal 下一轨迹事件）；**54 公开 checkpoint 对全部 fail 冻结 joint completion–violation 准则 vs 预治疗 deployable rate-matched mixer**；置换 stress test；0/54 qualified | ① **双臂（proposal vs fallback）门 + conformal/order-statistic 证书 + 公开强对照失败 + 置换 stress test + 量词纪律**与我们 RGS 双臂门控+CTC 证书+gate_increment 强基线审计+tie-robust 扰动守卫**结构级同构**；② 域=offline-to-online safe RL（Safety-Gymnasium），非生物序列；③ estimand=轨迹 completion/violation，非等预算 BoN functional regret；④ 无退化 id 并列审计/弃权作为正部署决策/多表面生物基准/tail-recall+regret 双条件；⑤ 其「门拒绝认证+无公开联合收益」负结果 ≈ 我们学习门控 LOO 负结果/GB1 负结果诚实披露；⑥ **必须引用+delta（双臂+证书+对照失败结构最近）** | **组件邻近（结构级，最高优先 delta）**；headline 安全 | **是（B 必引，C 标记最高优先）** |
| E3 | **MarginTrace: A Protocol for Validating Near-Tie Model-Selection Reversals** | 匿名；ICLR 2027 **Desk Rejected**（OR VUfEK3CGJo）；2026-09-14；https://openreview.net/forum?id=VUfEK3CGJo （全文摘要） | 公开排行榜 sub-point margin 决定模型选择；decision-certificate 规范：固定 eligible model-pair family+registered hidden-substitution+disjoint pilot 校准 item difficulty+审计每对+family-wise inference+独立 recurrence；分离 per-model score shift vs「公开赢家是否仍赢」 | ① **near-tie 选择反转证书 + 预注册 hidden-substitution + family-wise inference** 与我们 tie-robust 扰动守卫/预注册/双 tie 口径合取哲学邻近；② 域=LLM 排行榜模型选择（MATH/MMLU），非生物 proxy；③ 无 conformal top-t 证书/退化 id 审计/等预算 BoN regret/弃权；④ desk-rejected（弱先例），但概念邻近需注明 | **组件邻近**（tie 反转证书，跨域，desk-rejected） | 可选（B 移交，注明 desk-rejected） |
| E4 | **PRIB Failure-Aware: From Plausibility to Reliability — Closed-Loop Learning for Protein Design** | 匿名；ICLR 2027 Submission（OR J3LM5jVkzt）；2026-09-19；https://openreview.net/forum?id=J3LM5jVkzt （全文摘要） | 折叠稳定性为可靠性终点；固定预算测量选择=序贯学习；acquisition=bootstrap-ensemble disagreement+failure relevance 的 scale-free rank aggregation；30000 MGnify Stability 冻结回顾 replay+ESM-2 ridge ensemble；8192 标签 low-stability recall 53.95% vs Random 27.62%/Uncertainty 27.55%；target-provenance audit 冻结 ΔG 约定 | ① **蛋白设计 + 固定预算 + 冻结回顾 replay + provenance audit + tail（low-stability）recall** 与我们纪律/尾部评价呼应；② 但为**主动测量选择（acquisition）**，非 frozen proxy 部署门控；③ 无 conformal top-t 证书/退化 id 审计/弃权/trust-fallback 双条件/等预算 BoN regret vs RandomN（其 Random 是 acquisition 基线）；④ 单终点（稳定性），非多表面；⑤ 可引为「蛋白可靠性+固定预算+冻结 replay」邻近 | **组件邻近**（蛋白可靠性+预算+冻结纪律，用途不同） | **是（C/B 相关）** |
| E5 | **Target-Budget Best-Function Identification for Scaling-Law-Guided Model Selection** | NeurIPS 2026 poster（OR RmWbG71zxj）；2026-05-04；https://openreview.net/forum?id=RmWbG71zxj （片段） | 固定未来算力预算 C* 下哪个候选最好；target-budget best-function identification（非经典 BAI/functional bandit） | ① 固定预算最优识别理论，域=scaling-law 模型选择；② 非生物 proxy 部署门控；③ 无 conformal/退化/弃权/tie-robust/多表面 | **安全**（决策理论背景） | 可选（B 移交） |
| E6 | **Where Precision Matters: Selection-Regret Learning for Quantized SAM 2** | ICLR 2027 Submission（OR xiuvspOsro）；2026-09-17；（片段） | SAM2 多 mask 候选按 predicted-IoU 选；量化目标保护选择过程；selection-regret | ① selection-regret 概念，域=分割模型量化；② 非生物 proxy 部署；③ 无 conformal/退化/弃权/等预算 BoN/多表面 | **安全** | 否 |
| E7 | **Bits Beat Tokens: A Regret Rate Distortion Theory for LLM Agents** | NeurIPS 2026 poster（OR hGYPDaFTPP）；2026-05-04；（片段） | agent 上下文 adequacy 的决策论（regret rate-distortion） | ① agent 上下文理论，非生物 proxy 部署门控 | **安全** | 否 |
| E8 | **Antibody DomainBed: OOD Generalization in Therapeutic Protein Design** | arXiv 2407.21028（2024-07-15）；（片段） | 治疗蛋白设计 OOD 泛化基准 | ① OOD 基准，非门控；② 可引为蛋白 OOD 背景 | **安全** | 可选（B 移交） |

---

## 4. 外围已扫描排除表（片段确认，域/方法不符，一句话理由）

| 工作 | 来源/日期 | 排除理由 |
|---|---|---|
| MDAgent | arXiv 2604.18622，2026-04-18 | MD 仿真工作流 agent，无部署门控 |
| CoRAgent | arXiv 2612.01886，2026-12-01 | 过渡态/机制推理 agent，无门控 |
| DynaMate | arXiv 2512.10034，2025-12-10 | 蛋白-配体 MD 自动化 agent，无门控 |
| ToPolyAgent | arXiv 2510.12091，2025-10-14 | 拓扑聚合物仿真 agent，无门控 |
| AIChatBio | bioRxiv 10.1101/2025.09.11.675485，2025-09-17 | 生物知识检索/大分子设计聊天机器人，无门控 |
| IMMUNIA | bioRxiv 10.1101/2025.11.02.686138，2025-11-04 | 免疫表面组多 LLM 推理 agent，无门控 |
| SigSpace | bioRxiv 10.64898/2025.12.02.691945，2025-12-05 | 药物反应签名解释 agent，无门控 |
| CellAgent | bioRxiv 10.1101/2024.05.13.593861，2024-05-15 | 单细胞分析多 agent，无门控 |
| CompBioAgent | bioRxiv 10.1101/2025.03.17.643771，2025-03-25 | scRNA-seq 探索 agent，无门控 |
| Talk2Biomodels | bioRxiv 10.1101/2025.03.11.642548，2025-03-12 | 动力学模型 agent 平台，无门控 |
| BioGAIP | bioRxiv 10.64898/2026.05.16.720484，2026-05-19 | 生信任务多 agent，无门控 |
| StructAgent | bioRxiv 10.64898/2026.05.18.725842，2026-05-18 | cryo-EM 建模编排 agent，无门控 |
| RNA-ligand self-improving agent | bioRxiv 10.1101/2025.09.11.675747，2025-09-17（429 未读全文，片段） | RNA-配体建模自改进 agent，无门控 |
| Biosecurity Agent | bioRxiv 10.1101/2025.09.17.676717，2025-09-20 | LLM 生物安全对齐 agent，无门控 |
| Multi-agent MARL Pareto protein design | bioRxiv 10.64898/2026.01.13.699365，2026-01-14 | MARL 蛋白生成 Pareto 优化，无门控 |
| Multi-Agent LLM Protein Seq Design & Structure-Oriented Ranking | Agents4Science 2025（OR 7qIGNFpf1C） | 多 agent 蛋白生成+结构排序，无校准部署门控 |
| Multi-target Parallel Drug Discovery Multi-agent Orchestration | Agents4Science（OR AhFsKmuaCb） | 药物发现多 agent 编排，无门控 |
| Self-Evolving Agentic Biological Protocols | CoRR 2026（OR 0j1n64Tis5） | protocol 生成/执行 agent，无门控 |
| WetBench | ICLR 2026 submission（OR SxFOEwQLMT） | 湿实验规划 LLM 仿真基准，无门控 |
| BenchBench-Protocol | NeurIPS 2026 TAE（OR ShRgF9MGh3） | protocol 修改推理基准，无门控 |
| WET-OP Bench | ICLR 2027 withdrawn（OR Z20HZcM6T7） | 湿实验操作具身基准，无门控 |
| Molarium | chemRxiv 10.26434/chemrxiv.15008528/v1，2026-09-08（片段） | agent 生成分子设计自适应软件，无门控 |
| Agent Laboratory | arXiv 2501.04227，2025-01-08 | 通用科研 agent，无生物 proxy 门控 |
| AgentRxiv | arXiv 2503.18102，2025-03-23 | agent 协作预印本框架，无门控 |
| MLReplicate | arXiv 2605.16616，2026-05-15 | ML 复现基准，无门控 |
| LAP | arXiv 2606.03755，2026-06-02 | agent-to-instrument 协议，无门控 |
| GuardrailLoop | arXiv 2609.12216，2026-09-10 | agent 治理 stress-test，无生物门控 |
| HARBOR | arXiv 2604.20938，2026-04-22 | harness 优化 BO，无生物门控 |
| Symposium | arXiv 2608.19511，2026-08-20 | agent 可审计记录框架，无门控 |
| VerifiedLab | arXiv 2610.37923，2026-10-27 | 知识机器化多 agent harness，无生物门控 |
| FirstResearch | arXiv 2607.05682，2026-07-06 | 研究问题证书框架，无生物门控 |
| ACORN | arXiv 2611.39484，2026-11-29 | AI co-scientist 报告规范，无门控 |
| Sage-Taiyi | arXiv 2611.12762，2026-11-09 | 元认知科研架构，无生物门控 |
| Agentic Economies | arXiv 2609.31562，2026-09-25 | 科研 agent 资源经济，无门控 |
| OpenAI4S | arXiv 2609.15096，2026-09-14 | 科研 agent 会话持久化，无门控 |
| Sage-Med-Harness | arXiv 2612.02356，2026-12-01 | 医疗 agent harness 生态，无生物门控 |
| ForeSCITE | arXiv 2610.38719，2026-10-28 | 生物医学发现轨迹预测，无门控 |
| TargetAgent | arXiv 2610.33003，2026-10-06 | 药物靶点数学 co-scientist，无门控 |
| Life Operators | arXiv 2609.00068，2026-08-30 | 多尺度生命建模框架，无门控 |
| ACED-Bench | arXiv 2610.14381，2026-10-09 | agent 因果证据决策基准，无生物门控 |
| Matter to Mechanism | arXiv 2606.02258，2026-06-01 | 材料/电池 co-scientist 基准，无门控 |
| HACO | arXiv 2606.22866，2026-06-22 | 晶体结构算法发现 co-scientist，无门控 |
| Federation Is Nearly Free | arXiv 2608.25215，2026-08-25 | 蛋白表征 agent 联邦拓扑权衡，无门控 |
| Personalized Auto-Research | arXiv 2608.14881，2026-08-14 | 个性化科研 agent，无门控 |
| Critique of Agent Model | arXiv 2606.23991，2026-06-22 | agency 哲学综述，无门控 |
| From Language Models to World-Acting Systems | arXiv 2609.04894，2026-09-04 | agentic AI 批判综述，无门控 |
| LLAMBO | arXiv 2402.03921，ICLR 2024 | LLM 增强 BO（surrogate/acquisition），无部署门控 |
| FGSS-BO | arXiv 2610.21246，2026-10-15 | LLAMBO 假设管理，无门控 |
| LLAMBO Reproducibility | arXiv 2511.18891，2025-11-24 | LLAMBO 复现，无门控 |
| Multi-Agent Informative Sampling GP | arXiv 2611.36756，2026-11-27 | 多 agent GP 采样（机器人/场估计），无生物门控 |
| ML-assisted ABM calibration | arXiv 2609.13247，2026-09-04 | agent-based 模型校准（surrogate GA/PSO），非 LLM agent 门控 |
| Calibrating ABM Financial Markets | arXiv 2601.06920，2026-01-11 | ABM 校准 surrogate，无生物门控 |
| KernelPro | arXiv 2606.26453，2026-06-24 | GPU kernel 多 agent 优化，无生物门控 |
| Stackelberg Resource-Aware LLM Agents | arXiv 2606.23026，2026-06-22 | agent 资源治理博弈，无生物门控 |
| ICSD Trust Is Not Enough | arXiv 2608.14945，2026-08-14 | agentic RL 自蒸馏影响校准，无生物门控 |
| FACTOR | arXiv 2608.07118，2026-08-07 | 多轮 agent RL credit 分配，无门控 |
| A False Average (CoT-Monitor) | arXiv 2608.00583，2026-08-01 | CoT 监控 pooled accuracy 掩盖脆弱性（**「false average」主题呼应**但域=reward hack 监控），无生物门控 |
| RAR² Reliability-Aware Rubrics as Rewards | arXiv 2611.39795，2026-11-29 | RL rubric 可靠性奖励，无生物门控 |
| R²LR | arXiv 2611.35658，2026-11-26 | 图像编辑奖励标签可靠性修复，无生物门控 |
| RG-BRN Wi-Fi | arXiv 2611.38734，2026-11-28 | Wi-Fi 信道估计 reliability-gated 网络（SNR proxy 门），无生物门控 |
| CRISP GNSS | arXiv 2611.32307，2026-11-24 | GNSS 定位 reliability gate，无生物门控 |
| CRAB-H | arXiv 2611.31470，2026-11-23 | 医疗自主系统认证 reliability-gated assurance，无生物序列门控 |
| StereoHand(2611.36203) / InstantHand(2611.08330) / CAST(2610.14856) / ReCoRain(2611.28717) / CurbDrive(2612.01597) / SAVER(2610.10893) / Seeing Beyond Names(2611.29735) | arXiv，2026-10/11/12 | 视觉/姿态/驾驶 reliability gating，无生物门控 |
| Reliability-Gated IMU Pose | arXiv 2609.35764，2026-09-28 | IMU 姿态 channel reliability gate，无生物门控 |
| Positive-Unlabeled Agent Safety False Alarm | arXiv 2610.02925，2026-10-02 | agent 安全监控 PU 审计，无生物门控 |
| GroundedGEO | arXiv 2609.25189，2026-09-21 | 生成搜索证据 gap 审计，无生物门控 |
| Conformal 各类（MoE-CP/GP surrogate/PDE/Calibration Transfer/Budget-First CRC/BCI gating/Fairness/Order-Preserving/Evidential/Cost-Sensitive/Weighted PDE/Copula detection） | OpenReview 2024–2027 | conformal 方法各域，非生物 proxy 部署门控+退化+弃权+等预算 regret 组合（B 移交背景） |
| Conformal Molecular Denovo Design | Sunstella 2023（OR MaLiGeTSqX） | 学生项目 conformal+分子 de novo，无门控/证书/多表面 |
| UTR-Diffusion / UTR-DynaPro / CodonBERT / mRNArchitect / Scalable Differentiable Folding / Gradient-based mRNA Optimization / ML-driven 3′UTR / Deciphering 5′UTR-3′UTR / Dual UTR / Human 5′UTR MPRA / mRNA-DNA Origami / Deoxyribonucleotide mRNA | bioRxiv/ResearchSquare 2018–2026 | UTR/mRNA 生成/预测/优化/数据，无部署门控组合（B 移交背景；Human 5′UTR MPRA=Sample19 已引） |
| V-JEPA 2 系 / La-JEPA / ReJEPA / Recursive Self-Models / SReWAM / V-JEPA-LM / ObjMimic 等 world-model | arXiv 2026 | 视频/机器人 world model，无生物设计决策门控（B6/B7 已单列 WM+gate） |
| 天体物理 degeneracy 噪声（25 命中） | arXiv | `degeneracy AND proxy` 全为宇宙学/恒星 degeneracy，与生物 proxy 退化无关 |

---

## 5. 需补引用清单

### 5.1 C 轨直接相关（建议论文 Related Work / Discussion 新增，若启用 agent 包装则必引）
1. **Compressing the Validation Bottleneck**（arXiv 2607.04508）— agent+不确定性驱动 surrogate/测量选择，最接近 C 命题。
2. **GALILEO**（NeurIPS 2026 AgenticLS，OR SmKjCrE3yT）— agent 更新 verifier，编排+验证邻近。
3. **LipoAgent**（arXiv 2605.25250）— 决策级约束（毒性前置）多 agent 脂质设计。
4. **Minibinder Lab**（ICML 2026 AIWILD，OR TfGHVHLm0r）+ **Minibinder Lab Plus/Think**（OR OrvosGnh2O）— agent 可靠性边界诊断/学习式判断（动机佐证+对照）。
5. **BioDesignBench**（bioRxiv 10.64898/2026.05.06.723381）— agent 评估太浅基准（动机佐证）。
6. **OIH**（bioRxiv 10.64898/2026.04.21.719907）— agent 决策路由（启发式）。
7. **EGBO**（NeurIPS 2026，arXiv 2611.40257）— agent vs BO 决策分工。
8. **BioDiscoveryAgent**（ICLR 2025，arXiv 2405.17631）— 生物实验设计 agent 代表。
9. **ProtAgents**（arXiv 2402.04268）— 早期 agent+surrogate 蛋白设计代表。
10. **ChatNT**（bioRxiv 10.1101/2024.04.30.591835）— 生物 FM 对话 agent+置信校准。
11. **Proteo-R1**（arXiv 2605.02937）— 推理 FM 决策×蛋白设计。
12. **Molecular LLM Agents survey**（arXiv 2608.23104）— 自主性阶梯定位（支持包装 novelty 空间论证）。
13. **KnowNo**（CoRL 2023，arXiv 2307.01928）— agent+conformal+弃权组合先例。
14. **Flexible Routing via Uncertainty Decomposition**（NeurIPS 2026，OR m7fOVAfEEw）— weak/oracle/abstain 三决策+regret 界（决策结构最近）。
15. **Safe Model Routing / CRC Under Imperfect Gate Calibration**（AISTATS 2026 workshop，OR pzkgmhNPjT）— conformal surrogate 部署门（措辞最近）。
16. **Black-Box Reliability Certification**（arXiv 2602.21368）— conformal 秩校准+coverage-or-abstain（机制邻近）。
17. **GPU Forecasters**（arXiv 2605.31464）— 选择性 surrogate+委托+等预算（概念最近）。
18. **Aegis-VLA**（arXiv 2611.33993）— world-model+reliability gate+fallback（WM+gate 组合证据）。
19. **Autonomous adaptive spectral analysis SDL**（arXiv 2610.25619）— agent+NaN 弃权（SDL 弃权组合）。
20. **FocusGate**（arXiv 2610.08663）— above-chance 门+弃权+预注册（哲学对照）。
21. **SHIFT-JEV**（arXiv 2610.34329）— LTT 认证弃权+增益门。
22. **ConformalGuard (COLM 2026)**（OR bPUdqX3pCF）— conformal 门+粗糙分数洞察（退化对照）。
23. **Retrieval and competition**（arXiv 2605.16331）— FM 统计默认电路（退化/平均≠选择主题佐证）。
24. **Cirrina**（bioRxiv 10.64898/2026.03.29.713781）— 推理式决策 framing 对照（可选）。
25. **RAC / Can AI Scientists Coordinate at Runtime**（arXiv 2610.00980）— 编排+artifact 验证（可选）。
26. **Four-Axis Decision Alignment**（arXiv 2604.19457）— calibrated abstention 评价轴（可选）。
27. **Agentic multi-fidelity**（arXiv 2606.07836）— agent+surrogate 数值脆弱性诊断（可选）。
28. **CRISPR-GPT**（Nature BME，arXiv 2404.18021）— 顶刊生物 agent 代表（可选背景）。

### 5.2 C 发现 → 移交 B 轨（conformal/评估纪律组件级重叠，**最高优先**，关系 headline 单点 novelty）
- **crBH**（ICLR 2027，OR G7Tr0y1pyj）— conformal top-k + **池规模秩失配修正**（与 CTC v2.1 分数秩机制级重叠，**必引+重点 delta**）。
- **Returned-Predictor Audit**（ICLR 2027，OR ULHiHcT3JK）— **弱基线批判+usage/matching+固定 portfolio**（与 gate_increment 评估纪律级同构，**必引+重点 delta**）。
- **Auditing Learned Admission Gate (Safe RL)**（ICLR 2027，OR dtcX6uohfX）— **双臂门+conformal/order-statistic 证书+公开对照失败+置换 stress test**（与 RGS+CTC+gate_increment+tie-robust 结构级同构，**必引+重点 delta**）。
- **Distribution-Constrained Reliable 5′UTR**（bioRxiv 10.64898/2026.08.03.742388）— **同域 MRL/UTR 可靠性**（OOD trust-region，**必引+同域 delta**）。
- **PPI-Caliper**（bioRxiv 10.64898/2026.11.03.764142）— 生物 conformal FDR+精度≠可靠+漂移失控（**必引**）。
- **Functional protein mining with conformal guarantees**（bioRxiv 10.1101/2024.06.27.601042，Jordan/Doudna/Angelopoulos）— conformal 生物选择先例（**必引**）。
- **CCC Conformal Candidate Certification MBO**（TMLR under review，OR bEkbRn9BcZ）— conformal proxy 候选认证（**必引**）。
- **Confidence on the focal**（Jin & Ren 2025，OR lShG8hZLgz）— 后选择**条件**覆盖（与我们边际主张对照，**必引**）。
- **TACR**（ICLR 2027，OR C7QOP63qf5）— conformal surrogate/simulator 路由（必引）。
- **Conformal Triage Deployment Audit**（CoRR 2026，OR T0QImI12Q6）— release/flag/defer+漂移审计（相关）。
- **PGPI**（ICBINB-BIO 2026，OR UKEdbkP3V9）— 生物序列 confidence-gated 训练图（相关）。
- **PRIB Failure-Aware**（ICLR 2027，OR J3LM5jVkzt）— 蛋白可靠性+固定预算+冻结 replay（相关）。
- **MarginTrace**（ICLR 2027 desk-rejected，OR VUfEK3CGJo）— near-tie 反转证书（注明 desk-rejected，可选）。
- **R2P / LTI**（ICLR 2027 / BHI 2026）— selective molecular prediction（B 背景）。
- **When Simulation Bias Breaks Conformal Coverage**（AI4Mat-NeurIPS 2026）/ **AMP sequence splitting audit**（bioRxiv 2026-11）— 交换性/split 泄漏佐证（B 背景）。
- **TadABench-1M / Antibody DomainBed / AssayBench** — OOD/多表面评价基准背景（B）。
- **mRNA-GPT / UTR-Diffusion / CodonBERT 等** — mRNA/UTR FM 背景（B，已引 UTR-LM/mRNA2vec/mRNAutilus 之外的新相邻）。

### 5.3 移交 A 轨（现象/命名）
- 「proxy-function gap」arXiv 0 命中、「functional regret」仅 2 篇不相关（博弈论 2014 / ITR 2026）、「CTC-Gate」0 命中、「reliability-gated」25 命中全跨域无生物序列选择——**命名/现象 headline 未被抢占**（A 轨可复核 Google Scholar/更宽来源）。
- **A False Average (CoT-Monitor)**（arXiv 2608.00583）— 「pooled accuracy 掩盖子集脆弱」主题呼应（跨域，A 可选）。

---

## 6. 名称碰撞检查（C 轨执行部分）

| 检索式 | 来源 | 命中 | 裁决 |
|---|---|---|---|
| `all:"CTC-Gate"` | arXiv 全库 | **0** | 无同名 |
| `all:"proxy-function gap"` | arXiv 全库 | **0** | 无同名 |
| `all:"functional regret"` | arXiv 全库 | 2（Waugh 2014 博弈论；Tong&Li 2026 ITR） | 均非生物序列选择，无碰撞 |
| `all:"reliability-gated"` | arXiv 全库 | 25（驾驶/gaze/IMU/EEG/VLA/Wi-Fi/GNSS/医疗认证/图像/视频） | **无生物序列 proxy 部署门控同名**；「Reliability-Gated Selection」未出现 |
| `all:"degeneracy" AND all:"proxy"` | arXiv 全库 | 25（全为天体物理/宇宙学 degeneracy） | 无生物 proxy 退化碰撞 |
| `all:"surrogate" AND all:"abstention" AND all:"deployment"` | arXiv 全库 | **0** | 无组合 |
| `proxy reliability deployment gate biological sequence` | OpenReview | 生成式序列设计论文（GFlowNet/Bidirectional/DFM/PGPI 等） | 无 RGS/CTC 同名或同组合 |
| `reliability gate`（posted-content） | Crossref | 半导体 gate 可靠性噪声 | 无生物 reliability gate 预印本 |
| `UTR design agent` / `mRNA design agent` | Crossref | UTR/mRNA 生成模型+通用 agent，**无 UTR/mRNA 专门部署门控 agent** | 域空缺 |
| `world model biological design decision` | Crossref | 企业/雷达/神经 world-model，**无生物设计 world-model 决策门控** | 域空缺 |

**结论**：RGS / CTC-Gate / Reliability-Gated Selection / proxy–function gap / functional regret（生物序列选择义）在 C 轨覆盖来源内**无同名或同组合抢先**。注意：arXiv `all:` 检索对连字符/所有格分词可能漏检（如 "UTR-LM" 不匹配 `UTR AND LLM`），A/B 轨应以 Google Scholar/全文检索复核命名。

---

## 7. 遗漏风险说明（如实记录）

1. **来源限流**：arXiv API / Crossref / Semantic Scholar / bioRxiv 多次 429。部分查询重试后成功；**MechAInistic 与 RNA-ligand self-improving agent 全文页 429 未读**（已用 Crossref 摘要片段+MechAInistic 后续重试全文确认；RNA-ligand 仅片段，已标外围排除）。S2 仅 1 查询成功（其余 429），交叉覆盖主要靠 arXiv+OpenReview+Crossref+bioRxiv 直读。
2. **bioRxiv 搜索盾**：搜索页 Cloudflare「Just a moment」，内置浏览器在本 subagent 不可用。改用 Crossref posted-content（含新前缀 10.64898）+内容页直读。**可能漏检 bioRxiv 搜索独有排序/全文匹配**；建议主会话用可登录浏览器复核 bioRxiv 站内搜索。
3. **ICLR 2027 在投匿名**：crBH / RPA / Auditing Admission Gate / TACR / R2P / MarginTrace / PRIB / Exploratory Diffusion 等为 ICLR 2027 在投（部分 desk-rejected/withdrawn），作者匿名、未必最终发表；**组件级重叠仍需引用 delta**（在投预印本/OpenReview 公开可查），但发表状态不确定。
4. **ConfAgents 题摘错配**：arXiv 2508.04915 标题 ConfAgents（conformal 多 agent 医疗）但摘要实为 HealthFlow/EHRFlowBench，**conformal 机制无法从摘要确认**；已如实标注，不凭标题判定。建议主会话核对原文 PDF。
5. **分词漏检**：arXiv `all:"X"` 对连字符词（UTR-LM、mRNA-GPT、CTC-Gate）分词敏感；`UTR AND LLM` 0 命中不代表无 UTR-LM（已引）。命名碰撞结论应以 A/B 轨 Google Scholar 全文复核为准。
6. **时间窗**：重点 2024–2026（含 2026-12-01 最新 arXiv）。**2026-12-03 之后新预印本不在覆盖内**；投稿前应再扫一次。
7. **Google Scholar / 顶会 proceedings 全文**：C 轨未直接扫 Google Scholar（反爬）与 NeurIPS/ICML/ICLR/MLCB/RECOMB 官方 proceedings 全文（用 OpenReview venue 字段+arXiv Comments 替代核验）。MLCB/RECOMB 专门 proceedings 未独立扫（OpenReview 覆盖 NeurIPS/ICML/ICLR workshop+main；MLCB/RECOMB 可能漏检），**建议 A/B 轨补 MLCB/RECOMB/Google Scholar**。
8. **外围篇片段确认**：§4 排除表多为 Crossref/OR 截断摘要（200–300 字符），足以判域/方法不符，但非全文；核心比对篇（§3.A/B/C/D/E 详表）均为全文摘要。
9. **未跑实验/未改论文**：本审计只读本地主张文件+网络检索，未触碰论文/图/PPT/实验产物；C 专属报告为新文件，未写总报告（避免与 A/B 冲突）。

---

## 8. 对编排-agent 包装的 novelty 建议（C 轨结论）

- **不要把「LLM 编排工具 + LLM-judged/artifact 验证」当 headline**：已被 GALILEO（更新 verifier）、RAC（artifact-grounded verification）、Minibinder Lab（12 agent）、OIH（tier routing）、ProtAgents/Agent Rosetta/PDAgent/ELMS/StructBioReasoner 等覆盖。
- **包装的 novelty 空间在于「把 RGS/CTC 统计门控作为 agent 的部署验证器/弃权裁决器」**：即 agent 闭环中，trust-proxy/fallback-additive/abstain 的裁决由 **dev 校准 tail-recall+regret 双条件 + conformal top-t 证书（α/2 Bonferroni+分数秩）+ 退化 id 审计 + 等预算 BoN functional regret** 给出，而非 LLM 主观判断或结构置信启发式（ipSAE/ipTM）。这与现有 agent 文献（验证=LLM/产物/启发式）形成可辩护差异，且与跨域 conformal 路由（C2/C3/C4/C5）差异在于**生物序列固定池部署 + 退化审计 + 弃权作为正决策 + 多表面 functional regret 基准**。
- **建议定位**：编排-agent 包装作为**系统贡献/未来工作**（「把已预注册验证的统计门控嵌入自主设计闭环」），headline 仍锚定 RGS/CTC 方法+多表面证据。当前 V2.7 正文无 agent 包装（grep 0 命中），包装为可选增量，不影响现有 headline novelty。
- **必引对照**（若启用包装）：GALILEO、Compressing Validation Bottleneck、Minibinder Lab、KnowNo、Flexible Routing、Safe Model Routing、GPU Forecasters、Molecular LLM Agents survey（自主性阶梯）、Aegis-VLA（WM+gate）。
- **组件级 delta 不可回避**（即使不启用包装，方法 headline 也需引用）：crBH（池规模秩）、RPA（弱基线/usage-matching）、Auditing Admission Gate（双臂+证书+对照失败）、Distribution-Constrained Reliable 5′UTR（同域）、PPI-Caliper/Functional protein mining（生物 conformal）、Confidence on the focal（后选择条件覆盖）、CCC（conformal proxy 认证）。这些不抢先完整 headline，但审稿人可能据其质疑单点 novelty，须逐点 delta（见 §3.D/§3.E）。

---

## 9. C 轨最终裁决

- **headline（RGS/CTC-Gate 完整组合）：未被 agent / 基础模型决策 / 自主实验室文献 preempt。** 三遍以上交叉检索（arXiv 7 批 + OpenReview 3 批 + Crossref 3 批 + bioRxiv 直读 + S2）未发现任何单篇实现「dev 校准双条件部署门控 + 退化/id 审计 + conformal top-t 证书（Bonferroni+分数秩）+ 弃权正决策 + 等预算 BoN functional regret + 多表面生物基准」的组合。
- **「agent+门控」组合：生物序列设计域无完整实现**；跨域（机器人/医疗/分类/SDL/材料）已存在 conformal/校准+路由/弃权+agent，但 estimand/域/机制不同。world-model+reliability gate 已在机器人域存在（Aegis-VLA/ObjMimic）；JEPA×生物设计决策空缺。
- **编排-agent 包装：有 novelty 空间，条件是以统计门控为验证器核心**；否则与现有 agent 编排+LLM 验证重叠。建议作系统贡献/未来工作，不作 headline。
- **组件级重叠（crBH/RPA/Auditing Admission Gate/同域 UTR 可靠性/生物 conformal/后选择条件覆盖/CCC）：headline 安全，但必须新增引用+逐点 delta**，已列 §5.2 移交 B 轨（最高优先）。
- **命名：RGS/CTC-Gate/Reliability-Gated Selection/proxy–function gap/functional regret（生物义）无碰撞**（C 来源内）；A/B 轨应以 Google Scholar/MLCB/RECOMB 复核。

（C 轨报告完。主会话并入总报告时，请保留 §5.2 移交清单与 §7 遗漏风险，供 A/B 轨补检。）