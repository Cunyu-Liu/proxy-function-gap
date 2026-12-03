# 先验工作 novelty 审计 · 查重 A：门控 / 选择性预测 / conformal 部署

- **审计日期**：2026-12-03（Asia/Shanghai）
- **审计角色**：独立 novelty 审计子代理（专属任务＝查重 A）
- **比对对象**：`deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`（V2.7 图统一批次定稿，md SHA `2c8d75ae…`）+ `HANDOVER_20261201.md`（R8）
- **范围声明**：本报告**只做查重 A**（selective prediction/abstention/reject option × 分子/蛋白/序列设计；conformal × ranking/top-k/selection/deployment；reliability-aware surrogate / trust-fallback model selection；calibrated gate for bio sequence selection；conformal certificate for proxy deployment；RCPS/CRC/LTT 生物应用；RGS/CTC-Gate 同名碰撞）。**不碰其他任务文件、不跑实验、不改论文**。主合并报告 `PRIOR_ART_NOVELTY_AUDIT_20261203.md` 由主会话统筹（本文件为 A 分报告，与已存在的 `PRIOR_ART_NOVELTY_AUDIT_C_AGENT_20261203.md` 同命名惯例）。
- **确认纪律**：所有 Tier 1 论文均**读完整摘要/页面确认**（arXiv abs 页、OpenReview search 端点全文摘要、Europe PMC `resultType=core` 全文摘要、Crossref 题录）；Tier 2 多数读摘要片段确认；个别仅题录者已标注"需补读"。不凭印象。

---

## 1. 我们的比对锚点（V2.7 口径，用于逐点 delta）

| 编号 | 主张 | 关键要素 |
|---|---|---|
| C1 | **RGS v3.1 退化感知校准门控** | dev 退化检测（round-1e-9 最大并列组≥0.5）→ 单退化信任非退化臂 / 双退化拒绝 / 双非退化走冻结双条件（tail recall ∧ 等预算 regret 均偏 proxy）；**per-surface** 决定 trust frozen proxy / fallback 加性模型 |
| C2 | **RGS v3.2 预注册弃权门控** | dev-only 精确超几何尾部召回检验（族 δ=0.05 Bonferroni、双 tie 口径合取）∨ R²/ρ²≥0.05 地板 ∨ 可行性帽 C(n,k)≥1/α_arm；**无臂有信号→abstain（不部署是正结果）** |
| C3 | **CTC-Gate v2/v2.1 conformal 证书** | 非一致性分数＝真精英成员的**分数秩 V=rank/n**；每臂 α/2 Bonferroni + 有限样本分位数 + cap-to-∞；**被选臂边际 top-t 精英覆盖≥0.9**（非空交集、marginal 非 conditional）+ 机会损失界 E[L_opp]≤α·Δ_max；post-selection 修正（精确反例 0.8992<0.9）；v2.1 分数秩移除 C0 等大池理想化 |
| C4 | **评价口径** | 等预算 BoN-B functional regret vs RandomN（配对 contrast）、cluster bootstrap（生物簇单元）、tie-robust 扰动守卫（1e-10/1e-12 jitter + sha256(id) tie-break）、显著≠实质（≥10% 内部锚） |
| C5 | **现象** | 平均精度≠选择价值；退化预测器 id 并列伪影伪造显著；tail 可靠性与收益**关联非优越**；多表面（mRNA UTR/TIE、蛋白 DMS、AAV）+ 2026 外部面 + analysis-prospective 第 18 面 |
| C6 | **RCPS 变体 / 学习门控 / 交换性 C0–C3** | risk-first（Bentkus）vs coverage-first（CTC）互补；学习门控不优于证书门控；C0 分数秩修正、C1 簇 cap 平凡、C3 加权支撑失败 |

**已引文献（29 条）**：Sample19、Castillo24、Ogden19、Cao21、UTR-LM、mRNA2vec、EDL(Amini NeurIPS20)、COM(Trabucco ICML21)、Design-Bench、ESM2、conformal 基础（Vovk05/Papadopoulos02/Lei18/Angelopoulos21）、RCPS(Bates23)/LTT(Angelopoulos21)/CRC(Angelopoulos22)、Barber21/23、Tibshirani19、各 GEO/bioRxiv 数据面。**缺口**：2024–2026 生物 conformal 选择、trust/fallback conformal 部署、选择性 conformal 证书、预算感知选择评价、tail 可靠性现象、conformal 排序、conformal 生物分子设计奠基作（Fannjiang PNAS22）等**均未引**。

---

## 2. 检索方法与复核轮次（≥3 遍交叉检索式，实际 5 轮 / 4 独立渠道）

**渠道**（浏览器子代理不可用、bioRxiv 网页 403、Semantic Scholar API 全程 429，故改用以下可达 API/页面）：
1. **arXiv API**（`export.arxiv.org/api/query`，自写解析脚本）+ **arXiv abs 页面**（FetchURL 读完整摘要）。
2. **OpenReview API**（`api2.openreview.net/notes/search?source=forum`，全文摘要；notes 端点需人机验证故弃用）。覆盖 NeurIPS/ICLR/ICML/workshop 在投与已发表 + Public_Article（Nat Commun 等）。
3. **Europe PMC REST**（`ebi.ac.uk/europepmc/.../search?resultType=core`，全文摘要）。覆盖 **bioRxiv 预印本（SRC:PPR）+ PubMed + Nat Commun + 多数期刊**，是 bioRxiv 网页 403 的替代主渠道。
4. **Crossref API**（`api.crossref.org/works`，题录+部分摘要）。覆盖期刊/会议 DOI、同名碰撞。

**轮次与检索式**（节选，全部实际执行）：
- **轮 1**（arXiv）：`"selective prediction" AND (protein OR molecule OR "drug discovery")`；`abstention AND ("drug discovery" OR protein OR molecular)`；`"conformal prediction" AND (protein OR "drug discovery" OR molecular)`。
- **轮 2**（arXiv）：`"conformal prediction" AND (ranking OR "top-k" OR selection)`；`"risk-controlling prediction sets" AND bio`；`"conformal risk control" AND bio`；`"learn then test" AND bio`；`"functional regret"`；`"best-of-n" AND (conformal OR certificate OR "statistical guarantee")`；`conformal AND surrogate AND (optimization OR design)`。
- **轮 3**（arXiv 同名/门控）：`"Reliability-Gated Selection"`；`ti:"RGS" AND (selection OR proxy OR conformal)`；`"CTC-Gate"`；`"reliability-aware surrogate"`；`"conformal certificate" AND (proxy OR deployment)`；`degenerate AND proxy AND selection`；`"tie-breaking" AND ("best-of" OR "model-based optimization" OR Design-Bench)`；`surrogate AND fallback AND deployment`。
- **轮 4**（OpenReview + Europe PMC + Crossref 独立交叉）：OR `conformal prediction protein design` / `selective prediction abstention molecular` / `reliability gated selection` / `conformal ranking top-k selection` / `calibrated gate sequence proxy`；EPMC `conformal AND (sequence design OR UTR OR mRNA OR capsid)` / `abstention AND (drug OR molecular OR protein)` / `"Reliability-Gated Selection" OR "CTC-Gate"` / `"functional regret" AND bio` / `conformal AND (compound screening OR virtual screening)` / `conformal AND protein` / `conformal AND (deep mutational OR variant effect OR fitness landscape)` / `gating AND (protein design OR sequence design OR surrogate)` / `best-of-n AND (protein OR molecule OR sequence)` / `degenerate AND selection AND (protein OR benchmark OR predictor)`；Crossref `Reliability-Gated Selection conformal proxy` / `CTC-Gate conformal certificate selection`。
- **轮 5**（证书语义精检索 + 补读）：arXiv `"adaptive selective conformal risk control"` / `"joint finite-sample certificate" AND conformal` / `conformal AND ("elite coverage" OR "opportunity loss")` / `"conformal risk control" AND selective` / `TxConformal` / `conformal AND ("protein fitness" OR "variant effect" OR "deep mutational")`；EPMC 全文补读 PPI-Caliper / ProbJanusDDG / scaffold-shift benchmark / ProtCOVER / TxConformal / Conformal Selection。

**复核结论**：4 个独立渠道、>40 条检索式、5 轮交叉，命中收敛（轮 4/5 新增多为轮 1–3 已见或相邻域），无单一渠道依赖。

---

## 3. 同名碰撞裁决（特别检查项）

| 名称 | arXiv 精确短语 | Europe PMC | Crossref | 裁决 |
|---|---|---|---|---|
| **"Reliability-Gated Selection"** | **0 命中** | 0（命中的是循环肿瘤细胞 CTC 等无关） | 无同名方法（最近：PSO-LSTM "Reliability-gated … WSN Cluster-head Selection"，无线传感网，非生物） | **无方法同名碰撞**。但 "Reliability-Gated" 作修饰词已被多篇 2026 ML 论文使用（Reliability-Gated Incomplete Multi-View Clustering / LESM Reliability-Gated Latent Episodic MARL / RG-TAIL Reliability-Gated Trust-Aware Imagination MBRL / Reliability-Gated Test-Time Adaptation 医学分割），**短语不独占** |
| **"CTC-Gate" / "CTC gate"** | **0 命中** | 0（CTC＝circulating tumor cells 循环肿瘤细胞，大量） | 无同名（CTC＝clinical trial certificate / CTC Turbo decoder / 循环肿瘤细胞） | **无方法同名碰撞**。但 **CTC 缩写严重过载**：生物＝循环肿瘤细胞、ML＝Connectionist Temporal Classification（语音/OCR）、临床＝clinical trial certificate。"CTC-Gate" 易被误读，建议论文消歧 |
| **"RGS"（缩写）** | `ti:RGS` 176 命中**全为物理重整化群 RG flows / XMM-Newton RGS 仪器**，无 ML 门控方法 | — | — | **无 ML 方法同名**。但 **RGS 缩写过载**：物理＝renormalization group、**生物＝Regulator of G-protein Signaling（RGS 蛋白家族，真实存在）**、天文＝XMM RGS 光谱仪。在生物序列论文里用 RGS 缩写有**与 RGS 蛋白家族混淆**的风险，建议首现全称 + 注明缩写非蛋白家族 |
| **"proxy-function gap" / "proxy function gap"** | **0 命中** | `"functional regret" AND bio` **0 命中** | — | **术语未被抢占**（arXiv/EPMC）。注意：概念相邻域已被占据（见 §4 Pricing Audits / BSDS / scaffold-shift benchmark），术语新颖≠概念新颖 |
| **"calibrated gate for biological sequence selection"** | 无精确同名 | 无精确同名 | 无 | **无同名**。最接近：PGPI（confidence-gated 生物序列编辑策略图，NeurIPS26 workshop）、CADT（confidence-gated 对接分诊，小分子）——均非部署级 trust/fallback/abstain 门控 |
| **"conformal certificate for proxy deployment"** | `"conformal certificate" AND (proxy OR deployment)` 仅 1 命中（Conformal Certification of Reasoning Trace Prefixes，LLM 推理轨迹前缀，非生物） | — | 相邻：Risk-Controlled DFT Selection / CompCRC / Joint Finite-Sample Certificate | **无生物序列 proxy 部署 conformal 证书同名**。但"conformal 证书用于 proxy/verifier 部署"在**材料/LLM/视觉/生成循环域已被占据**（§4） |

**总裁决**：**无 headline 方法同名抢先**。命名风险＝**缩写过载（RGS/CTC）+ "Reliability-Gated" 修饰词不独占**，属可搜索性/混淆风险，非 novelty 抢占。建议论文：首现拼全称、声明 RGS 非 Regulator-of-G-protein-Signaling、CTC-Gate 注明非循环肿瘤细胞/非时序分类。

---

## 4. 逐篇比对表 · Tier 1（最接近，已读完整摘要确认；必须引用 + 重点区分）

> 字段：标题 / 作者 / venue / 日期 / URL / 做了什么 / 逐点 delta（vs C1–C6）/ 是否 preempt headline / 需否新增引用。
> **preempt 判定标准**：是否单篇同时覆盖"生物序列固定池 BoN 部署 + trust-proxy/fallback-加性/abstain 三门 + 退化并列审计 + top-t 精英覆盖证书 + 等预算 functional regret 多表面 tie-robust 评价"。任一单篇均**未**整体覆盖 → headline 未被整体抢先；但宽口径子主张可能被抢占（逐篇注明）。

### T1-1 TxConformal: Controlling False Discoveries in AI-Driven Therapeutic Discovery
- **作者**：Jin Y, Huang K, Diamant N, Buchholz KR, Rutherford ST, Skelton N, Biancalani T, Scalia G, **Leskovec J, Candès EJ**（Genentech/Stanford）
- **venue/日期**：bioRxiv 预印本，2026-04-30
- **URL/DOI**：10.64898/2026.04.27.721076（Europe PMC PPR 全文摘要确认；arXiv 无镜像）
- **做了什么**：conformal selection 框架控制 AI 打分短名单的 FDR；通过平衡 AI 模型隐表示校正分布移位；给出可解释为 p-value 的置信度量 + 多重检验得选择决策；6 个真实任务（含**突变移位下选择稳定蛋白结构**，FDR 10% 时比基线多识别~10×蛋白、回收>90% 有价值候选；组合遗传扰动选择假阳性减半）；**前瞻固定预算虚拟筛选抗生素发现 campaign**，预测假阳性与实验结果吻合。
- **逐点 delta**：
  - vs C1/C2：TxConformal 是**对候选短名单的 FDR 选择**（单一打分器→选/不选），**非** per-surface trust-proxy/fallback-加性/abstain 三门部署决策；无退化并列审计、无 dev 双条件（tail recall∧regret）。
  - vs C3：误差准则＝**FDR/假阳性**（选错率），**非** top-t 精英边际覆盖 + 机会损失界；无 post-selection α/2 Bonferroni 两臂修正、无分数秩 C0 修正、无 cap-to-∞。
  - vs C4：有**前瞻固定预算**虚拟筛选（比我们 analysis-prospective 更强的前瞻证据），但估计量＝假阳性率/实验吻合，**非**等预算 BoN-B functional regret vs RandomN + cluster bootstrap + tie-robust 扰动守卫。
  - vs C5：蛋白面是**结构稳定性（foldability） under mutant shift**，非功能 assay 选择价值；无"平均精度≠选择价值/退化 id 伪影"现象量化；无 mRNA UTR/TIE/AAV 多表面。
  - vs C6：表示平衡校正移位 ≈ 我们 C2/C3 组成漂移/加权支撑问题，但用表示平衡而非分数秩/簇交换性审计。
- **preempt？**：**不整体 preempt headline**。**但抢占宽口径**："conformal 用于治疗发现选择 + 分布移位 + 蛋白 + 前瞻固定预算验证"已被占据（Candès/Leskovec 高可见度）。**禁止**主张"首个 conformal 生物选择/首个前瞻固定预算 conformal 筛选"。
- **引用**：**必须新增（最高优先级）**。Related work 生物 conformal 选择段首要引用 + 区分（FDR 选择 vs 部署门控；稳定性 vs 功能选择价值；无退化/无 functional regret）。

### T1-2 Risk-Controlled DFT Selection for Machine-Learned Interatomic Potentials
- **作者**：Yeo Jin Jung 等
- **venue/日期**：arXiv 预印本，2026-10-14（stat.ML）
- **URL**：https://arxiv.org/abs/2610.19630
- **做了什么**：材料发现中 MLIP（廉价 surrogate）近似 DFT（昂贵 oracle），误差跨构型数量级变化 → **"何时信任 MLIP 预测、何时回退 DFT"** 框为 risk-controlled selection，用 **CRC** 解；轻量预测器从几何描述符估 MLIP-DFT 分歧分数，CRC 校准成选择阈值，使未选（保留 MLIP 标签）构型的 MLIP 误差≤用户选 α 比例；8 个 dataset-MLIP 对上比 committee 基线少路由 7%/14% 构型到 DFT。
- **逐点 delta**：
  - vs C1：**概念最接近的 trust/fallback conformal 部署**——"何时信任 surrogate/何时回退"几乎与我们 trust-proxy/fallback 同框。**但**：(a) 其 fallback＝**昂贵 oracle（DFT）本身**，我们 fallback＝**train-only 廉价加性模型**（非 oracle）；(b) 其决策＝**per-configuration 路由到 DFT 标注**（主动标注/selective oracle query），我们＝**per-deployment-surface 固定池 BoN 选择臂决策**；(c) 域＝材料/interatomic potential，非生物序列。
  - vs C2：无 abstain-as-positive-result、无 dev-only 超几何尾部召回 + 拟合地板 + 可行性帽。
  - vs C3：CRC **risk-first**（未选集误差≤α，单调损失），**非** coverage-first top-t 精英覆盖 + 机会损失；无 post-selection 两臂 α/2 修正、无分数秩、无退化审计。
  - vs C4：估计量＝**预测误差（能量/力分歧）**，非选择价值 functional regret；无等预算 BoN vs RandomN、无 tie-robust。
  - vs C5/C6：无退化 id 伪影现象、无多生物表面、无交换性 C0–C3 审计。
- **preempt？**：**不整体 preempt headline**。**但抢占宽口径**："conformal risk-controlled 信任廉价 surrogate/回退昂贵 oracle 的科学发现部署决策"（材料，2026-10）。这是**最接近 RGS trust/fallback 框架的跨域工作**，审稿人极可能 raised。
- **引用**：**必须新增（最高优先级）**。明确区分：fallback＝廉价加性模型非 oracle；per-surface 固定池 BoN 非 per-config oracle 路由；coverage-first 精英覆盖 + 退化审计 + functional regret 非 risk-first 预测误差。

### T1-3 Functional protein mining with conformal guarantees
- **作者**：Boger RS, Chithrananda S, **Angelopoulos AN**, Yoon PH, **Jordan MI, Doudna JA**
- **venue/日期**：**Nature Communications 2025-01-02**（DOI 10.1038/s41467-024-55676-y，PMID 39747192）；bioRxiv 2024-06-28（10.1101/2024.06.27.601042）
- **URL**：https://openreview.net/forum?id=E7hbEQoEgH（Europe PMC 全文摘要 + 出处确认）
- **做了什么**：conformal prediction 框架为蛋白搜索/同源检测/酶分类提供统计保证（用户指定风险，如 FDR）+ 校准功能概率（替代 raw ML 分数）；无需训练新模型达 SOTA 酶分类；为结构比对预过滤蛋白。
- **逐点 delta**：
  - vs C1/C2：对**单一搜索模型**包 conformal FDR/校准概率做蛋白功能注释/检索，**非** trust-proxy/fallback/abstain 部署门控；无退化审计、无双条件。
  - vs C3：保证＝**FDR/风险控制的分类/检索选择**（RCPS/LTT 风格），**非** top-t 精英覆盖 + 机会损失证书；无 post-selection 两臂修正/分数秩。
  - vs C4：无等预算 BoN functional regret、无 tie-robust、无 cluster bootstrap 选择价值评价。
  - vs C5：域＝蛋白功能挖掘/同源（分类/检索），非序列设计固定池选择；无"精度≠选择价值/退化伪影"现象。
- **preempt？**：**不整体 preempt**。**但抢占**"conformal 保证用于蛋白选择/挖掘"（2024 预印本/2025 Nat Commun，Angelopoulos/Jordan/Doudna 高可见度）。**禁止**主张"首个 conformal 蛋白选择保证"。
- **引用**：**必须新增（最高优先级）**。这是 conformal×蛋白选择的奠基性已发表工作，且作者含 RCPS/CRC/LTT 作者 Angelopoulos——与我们 C3 理论同源，必须引并区分（FDR 检索 vs 部署门控 + 精英覆盖证书）。

### T1-4 A Joint Finite-Sample Certificate for Adaptive Selective Conformal Risk Control
- **作者**：Yu Xiaoli, Liu Jiamiao
- **venue/日期**：arXiv 2606.08517（2026-06-07）；**Neurocomputing**（2027-02 期，DOI 10.1016/j.neucom.2026.135755，已接收）
- **URL**：https://arxiv.org/abs/2606.08517
- **做了什么**：选择性预测器（自信输入作答、其余弃权）部署需**单一有限样本证书**同时：上界 selected risk、下界接受概率 p_acc≥p_min 地板、下界部署 utility；在有限网格 m 对阈值**自适应选择**下有效； bounded 可非单调损失，把 selected risk 当 ratio 直接处理（非 Hoeffding range）；耦合 empirical-Bernstein（ratio risk）+ Clopper-Pearson（接受）+ closeness（utility）三置信界；utility 绝对下界 + 距 certified set 最优 2γ 内；第三 leg 在 risk margin<α 处匹配外部 oracle（headline 操作点处 vacuous）；接受地板依赖 1/p_min→1/√p_min；ImageNet/COCO 实验。
- **逐点 delta**：
  - vs C1/C2：是**单模型 per-instance 选择性预测**（trust/abstain）证书，**非** per-surface 两臂 proxy-vs-fallback 门控；无退化审计。但其**接受概率地板 p_min** ≈ 我们 C2 可行性帽/弃权；**自适应阈值选择下有效** ≈ 我们 post-selection 修正关切。
  - vs C3：**risk-first**（selected risk 上界）+ 接受地板 + utility 下界联合证书，**非** coverage-first top-t 精英覆盖 + 机会损失；其"匹配外部 oracle 的 leg 在 headline 操作点 vacuous" ≈ 我们 oracle 上界不可部署/近平凡前缀披露；其非单调损失处理 ≈ 我们 RCPS 变体（CRC 需单调）。**但**无分数秩 C0、无两臂 α/2 union bound、无生物序列。
  - vs C4/C5：域＝视觉（ImageNet/COCO），无 functional regret/BoN/退化/多生物表面。
- **preempt？**：**不整体 preempt**。**但抢占**"自适应选择性 conformal 风险控制联合有限样本证书（risk+接受地板+utility）"通用主张。我们 CTC 是 coverage-first 两臂精英覆盖证书，语义不同（§3.3d 已区分 coverage-first vs risk-first），须引以定位。
- **引用**：**必须新增（高优先级）**。与 C3/C6 理论最近，须区分 coverage-first vs risk-first、per-surface 臂门控 vs per-instance 选择性、生物序列 vs 视觉。

### T1-5 crBH: Conformal Top-k Selection with False Discovery Rate Control
- **作者**：匿名（ICLR 2027 在投）
- **venue/日期**：ICLR 2027 Conference Submission（在投，未发表），OpenReview 2026-09-18
- **URL**：https://openreview.net/forum?id=G7Tr0y1pyj
- **做了什么**：inductive top-k 选择以 FDR 为误差准则；**明确处理"校准与测试秩在池规模不同时处于不同尺度"**（rank-space mismatch）；exact rank projection 给校准项落入测试 top-k 外的概率；projected conformal statistics + null-proportion-adjusted BH step-up 选分数序子集；刻画渐近 FDR/power；另给联合交换性下保守 certified 变体（精确有限样本）。
- **逐点 delta**：
  - vs C3：**概念相邻度极高**——其"校准/测试池规模不同→秩尺度失配→rank projection"与我们 **C0 等大池理想化违反→分数秩 V=rank/n 修正**是**同一类问题的不同解**。**但**：(a) 其误差准则＝**FDR**（选错率），我们＝**top-t 精英边际覆盖（非空交集）+ 机会损失**；(b) 其用 rank projection + BH，我们用分数秩 + 每臂 α/2 分位数 + cap-to-∞；(c) 其选**一个分数序子集**，我们**在两臂间选臂并给被选臂证书**；(d) 域＝科学筛选/IR benchmark，无生物序列部署/退化/functional regret。
  - vs C1/C2/C4/C5：无 trust/fallback/abstain 门控、无退化审计、无等预算 BoN regret、无多生物表面。
- **preempt？**：**不整体 preempt**。**但抢占**"conformal top-k 选择中校准/测试秩尺度失配的修正"通用思路（在投，2026-09，**concurrent work**）。我们 C0/分数秩修正须与之区分（coverage-first 精英覆盖 + 两臂门控 vs FDR rank projection），否则审稿人可能认为 C0 修正与 crBH rank projection 重叠。
- **引用**：**必须新增（高优先级，注明 ICLR 2027 在投/concurrent）**。在 C3/§12b C0 讨论处引并区分。

### T1-6 Certified by Abstention: Distribution-Free Guarantees for Chain-of-Thought Verifiers at Small Calibration Budgets
- **作者**：Arjun Balaji 等
- **venue/日期**：arXiv 2610.09541（2026-10-07），under submission AISTATS 2027
- **URL**：https://arxiv.org/abs/2610.09541
- **做了什么**：CoT verifier（预测推理轨迹是否正确的信号）部署需带保证的阈值；研究小校准预算（几十到几百标注）下 distribution-free 选择性保证；核心观察 **validity by abstention**：(α,δ)-valid 程序以 P_fire 发证书，则已发证书失败概率仅由 δ/P_fire 界 → 罕发证书可"有效但每次用都错"；certification floor + BH conformal selection 的 lattice 条件解释为何小预算弃权；floor-started fixed-sequence 证书（无需单调）比 Bonferroni 证书覆盖更多；**best-of-n 针对 verifier 选择时错误超目标而经验失败频率仍<δ（弃权吸收失败）**。
- **逐点 delta**：
  - vs C1/C2：域＝LLM CoT verifier（非生物序列）；是 per-trace accept/abstain 选择性证书，非 per-surface 两臂部署门控；无退化审计。**但**"小校准预算下证书弃权/可行性" ≈ 我们 C2 可行性帽 + RCPS 小 dev 不可证拒绝；"validity by abstention（δ/P_fire）" ≈ 我们弃权代价/近平凡前缀披露的统计本质。
  - vs C3：用 Bonferroni conformal selection + BH，**与我们 α/2 Bonferroni 同源**；其"best-of-n 选择破坏保证" ≈ 我们 post-selection 修正关切（但他们是 verifier 选择吸收失败，我们是两臂证书 union bound）。估计量＝接受集错误率/FDR 风格，非 top-t 精英覆盖 + 机会损失。
  - vs C4/C5：无 functional regret/BoN-B vs RandomN/退化 id 伪影/多生物表面。
- **preempt？**：**不整体 preempt**。**但抢占**"小校准预算下 proxy/verifier 部署的 distribution-free 选择性证书 + validity-by-abstention + best-of-n 破坏保证"通用主张（LLM 域，2026-10，concurrent）。
- **引用**：**必须新增（高优先级）**。与 C2/C3 小预算/弃权/post-selection 精神最近，须引并区分域与估计量。

### T1-7 Pricing Audits in Verifier-Guided Test-Time Scaling: Proxy Reliability and Budgeted Candidate Selection
- **作者**：Zhang Hanwen
- **venue/日期**：Applied and Computational Engineering（ACE 会议），2026-11-03，DOI 10.54254/2755-2721/2026.ba38553
- **URL**：https://doi.org/10.54254/2755-2721/2026.ba38553（Crossref 全文摘要确认）
- **做了什么**：verifier-guided test-time scaling 中廉价 proxy 排候选、audit 取选中输出的 target 分数；生成/audit 预算最优分配取决于**仍竞争候选中的 proxy 可靠性**；用 **decision-granularity correlation**（prompt top-ranked 短名单内 proxy–target 关联）研究；range restriction → audit-efficiency 阈值；**PickScore–HPS 相关从全池 0.84 跌到 top 10% 的 0.32**；API judge 在 near-ties 上仅 53.4% 与 target 一致；相关诊断 accept GSM8K / abstain ARC；共享生成-审计预算下候选选择，分离 ranking gains 与 allocation gains。
- **逐点 delta**：
  - vs C5：**现象级高度重叠**——"proxy 可靠性在 top 短名单/tail 崩塌（0.84→0.32）"＝我们"平均精度≠选择价值/tail 可靠性"；"near-ties 一致率 53.4%"＝我们退化/并列伪影关切；"range restriction"＝我们 tail-vs-global 失配。**但域＝扩散图像（PickScore/HPS/SDXL）+ LLM 数学（GSM8K/ARC）test-time scaling，非生物序列**。
  - vs C1/C2：有 accept/abstain 诊断（相关诊断 accept GSM8K/abstain ARC），但**非** trust-proxy/fallback-加性/abstain 三门、无退化 id 伪影审计、无 dev 超几何尾部召回检验。
  - vs C3：无 conformal 证书（用相关诊断 + range restriction 阈值），无 top-t 精英覆盖/机会损失。
  - vs C4：**预算感知候选选择 + 分离 ranking/allocation gains** ≈ 我们等预算 BoN 评价精神，但估计量＝composite preference score/audit 效率，非 functional regret vs RandomN + tie-robust。
- **preempt？**：**不整体 preempt headline**（无生物序列/无 conformal 证书/无 fallback 加性臂/无退化审计）。**但抢占现象级宽口径**："proxy 可靠性在 top/tail 崩塌（range restriction）+ near-tie 不可靠 + 预算感知选择"已在 verifier test-time scaling 域被量化（2026-11，concurrent）。我们 C5 现象主张须收窄到**生物序列多表面 + 退化 id 伪影机制 + functional regret 量化 + 门控修复**，不能主张"首次发现 tail 可靠性崩塌/精度≠选择价值"。
- **引用**：**必须新增（高优先级，现象级）**。在 C5/Introduction Failure 1 处引为跨域 concurrent 证据并区分。

### T1-8 Conformal Prediction Under Feedback Covariate Shift for Biomolecular Design
- **作者**：Fannjiang C, Bates S, **Angelopoulos AN**, Listgarten J, **Jordan MI**
- **venue/日期**：**PNAS 119(43) e2204569119 (2022)**；arXiv 2202.03613（v1 2022-02-08，v5 2025-04-03 改题匹配发表版）
- **URL**：https://arxiv.org/abs/2202.03613；DOI 10.1073/pnas.2204569119
- **做了什么**：生物分子设计中迭代协议（训练→模型输出选下一批数据）致 train/test 统计依赖（feedback covariate shift）；构造考虑该依赖的预测置信集，有限样本保证对任意预测算法成立（即使模型选择 test 输入分布）；以设计蛋白 fitness 预测为用例，**用于选择达到"高预测 fitness vs 低预测不确定性"可接受权衡的设计算法**。
- **逐点 delta**：
  - vs C1：有"选择设计算法"（≈ trust/fallback 模型选择雏形），但基于**预测不确定性置信集**权衡，**非** dev tail-recall∧regret 双条件 + 退化审计 + abstain 的预注册门控。
  - vs C3：置信集＝**预测值覆盖**（feedback shift 下），**非** top-t 精英覆盖 + 机会损失证书；无 post-selection 两臂 α/2、无分数秩。
  - vs C4/C5：无等预算 BoN functional regret vs RandomN、无 tie-robust/退化 id 伪影、无多表面部署审计；域＝蛋白 fitness 预测 UQ（设计算法选择），是**奠基性 conformal×生物分子设计**工作。
  - vs C6：feedback covariate shift ≈ 我们 C2 组成漂移/交换性违反关切，但用反馈移位置信集而非簇交换性 C0–C3 审计。
- **preempt？**：**不 preempt headline**（2022 奠基作，无门控/证书/退化/functional regret）。**但**是 conformal×生物分子设计**必引奠基文献**，当前**完全未引＝显著缺口**。
- **引用**：**必须新增（最高优先级，奠基）**。Related work conformal 生物设计段首要引用。

### T1-9 ProtCOVER: Family-Aware Conformal Prediction for Variant Effect Predictors on Unseen Protein Families
- **作者**：Fahmy W, Krikun E, Alkhateeb A
- **venue/日期**：bioRxiv 2026-11-16，DOI 10.64898/2026.11.13.766406
- **URL**：Europe PMC PPR 全文摘要确认
- **做了什么**：VEP/PLM 分类远缘蛋白 missense 变异；split conformal 对"随机变异（被充分研究家族主导）"有效，但部署需新家族覆盖；ProtCOVER 以**同源家族（非单个变异）为交换单元**，家族级校准（label-free 同源簇）给新家族边际覆盖；按估计 density ratio（序列相似/比对深度/嵌入距离）条件校准适应描述符移位（有限样本家族加权覆盖）；**低有效校准支撑时可弃权（证明不优于随机弃权）**；ProteinGym/ClinVar，预注册协议，ESM-1b。
- **逐点 delta**：
  - vs C1/C2：有**弃权选项**（低支撑）≈ 我们 C2 可行性帽/弃权；但为**per-variant 分类覆盖**，非 per-surface trust-proxy/fallback/abstain 门控；无退化 id 伪影审计、无 dev 双条件。
  - vs C3：保证＝**家族加权分类覆盖**（Mondrian/加权 conformal），非 top-t 精英覆盖 + 机会损失；无两臂 α/2/分数秩。
  - vs C6：**家族级交换单元 ≈ 我们簇交换性 C1**；**density-ratio 加权 ≈ 我们 C3 加权支撑（我们披露 weighted conformal 8/17 面不支持）**；预注册协议 ≈ 我们纪律。方法学相邻度高。
  - vs C4/C5：域＝变异致病性分类（ProteinGym/ClinVar），非设计选择价值；无 functional regret/BoN/多表面；"弃权不优于随机" ≈ 我们保守代价披露精神。
- **preempt？**：**不 preempt headline**。**但**conformal×蛋白变异×家族移位×弃权×加权交换性×预注册已占据（2026-11，concurrent）。须引并区分（分类覆盖 vs 部署门控 + 精英覆盖证书 + functional regret）。
- **引用**：**必须新增（高优先级）**。在 C6 交换性/加权 conformal 与 C2 弃权处引。

### T1-10 From ΔΔG Prediction to Mutation Prioritization with Conformal Prediction（ProbJanusDDG）
- **作者**：Barducci G, Sanavia T, Fariselli P
- **venue/日期**：bioRxiv 2026-10-28，DOI 10.64898/2026.10.27.762132
- **URL**：Europe PMC PPR 全文摘要确认
- **做了什么**：蛋白工程选突变需决定哪些预测稳定性变化值得实验跟进；点估计不足以判方向；ProbJanusDDG＝蛋白稳定性预测器 + 标准/自适应 conformal 区间；**校准给每个蛋白等总权重（考虑各蛋白测量突变数不均）**；区间全>0 或全<0 → 方向性调用（选稳定/去稳定突变），含 0 → 方向未决（弃权式）；外部低同源 S669L benchmark；50% 名义水平 34.2% 突变获方向调用、94.8% 符号准确；提供实验跟进的选择性准则。
- **逐点 delta**：
  - vs C1/C2：**有"resolved direction → 选 / unresolved → 留待进一步证据"的选择性准则**（≈ trust/abstain 雏形），但为**per-mutation 区间符号筛选**，非 per-surface trust-proxy/fallback-加性/abstain 门控；无退化审计、无 dev 双条件。
  - vs C3：conformal **区间覆盖（ΔΔG 符号方向）**，非 top-t 精英覆盖 + 机会损失；无两臂证书。
  - vs C6：**每蛋白等权校准 ≈ 我们簇加权 C3**；外部低同源 benchmark ≈ 我们外部面/组成漂移关切。
  - vs C4/C5：终点＝**ΔΔG 稳定性符号**，非功能 assay 选择价值；无等预算 BoN functional regret/tie-robust/多表面。
- **preempt？**：**不 preempt headline**。**但抢占**"conformal 用于蛋白工程突变优先化 + 选择性实验跟进准则"（2026-10，concurrent）。这是"calibrated gate for biological sequence selection"最接近的 bioRxiv 工作之一，须引并区分（per-mutation 区间符号 vs 部署级臂门控 + 精英覆盖 + functional regret）。
- **引用**：**必须新增（高优先级）**。

### T1-11 Error-Controlled Discovery of Protein Interactions via Conformal Calibration（PPI-Caliper）
- **作者**：Yang Y, Li D, Ding D, Shi L, Zhou H, Lu YY
- **venue/日期**：bioRxiv 2026-11-04，DOI 10.64898/2026.11.03.764142
- **URL**：Europe PMC PPR 全文摘要确认
- **做了什么**：PLM 预测蛋白相互作用，**"强 benchmark 性能不保证可靠发现"**；PPI-Caliper 模型无关框架，用 held-out 标签 conformal 校准在用户指定 FDR 下选相互作用、无需重训；5 物种/2 PLM 预测器/2 训练数据版本；分布移位下迁移阈值在性能改善时偏保守、性能恶化时可能失控；**"可靠生物发现需校准与预测精度并评"**。
- **逐点 delta**：
  - vs C5：**"benchmark 性能≠可靠发现" ≈ 我们"平均精度≠选择价值"**；"阈值在性能恶化时失控" ≈ 我们跨研究失效。**但**域＝PPI 选择（分类/检索 FDR），非序列设计固定池 BoN。
  - vs C1/C2/C3：conformal FDR 选择单一打分器，非 trust/fallback/abstain 门控、非 top-t 精英覆盖证书、无退化审计。
  - vs C4：无 functional regret/BoN/tie-robust。
- **preempt？**：**不 preempt headline**。**但**conformal×蛋白选择×"精度≠可靠发现"×移位已占据（2026-11，concurrent）。须引为现象级 concurrent 证据。
- **引用**：**必须新增（高优先级）**。

### T1-12 Budget-Sensitive Discovery Scoring: A Formally Verified Framework for Evaluating AI-Guided Scientific Selection（BSDS/DQS）
- **作者**：Abhinaba Basu
- **venue/日期**：arXiv 2603.12349，2026-03-12（cs.LG/q-bio.QM/stat.ML）
- **URL**：https://arxiv.org/abs/2603.12349
- **做了什么**：声称"无原则性预算感知评价框架比较选择策略"；BSDS＝Lean 4 机器验证（20 定理）指标，联合惩罚假发现（λ 加权 FDR）+ 过度弃权（γ 加权覆盖缺口）于每预算水平；预算平均形式 DQS 单汇总统计（不可被 cherry-pick 预算膨胀）；案例：LLM 对药物发现候选选择是否有边际价值，39 proposer（11 机制 + 14 zero-shot LLM + 14 few-shot LLM），MoleculeNet HIV/Tox21，random/scaffold split；发现 RF Greedy-ML 最佳、LLM 无超越。
- **逐点 delta**：
  - vs C4：**评价口径概念重叠**——预算感知选择评价 + FDR/弃权惩罚 + 防 cherry-pick 预算 ≈ 我们等预算 BoN functional regret + 显著≠实质 + 预注册纪律。**但**：(a) BSDS 是**proposer 评价指标**（FDR + 覆盖缺口），我们＝**配对 BoN−RandomN functional regret contrast + cluster bootstrap + tie-robust 扰动守卫**；(b) 域＝小分子 MoleculeNet 分类（HIV/Tox21），非生物序列固定池；(c) 无退化 id 伪影审计、无 conformal 证书、无门控。
  - vs C1/C2/C3：无门控/证书（是评价框架）。
- **preempt？**：**不 preempt headline**。**但抢占**"预算感知 AI 科学选择评价框架"宽口径（其明确声称该 gap，2026-03）。我们 C4 须收窄到**等预算配对 functional regret + tie-robust + cluster bootstrap + 生物序列多表面**，不能主张"首个预算感知选择评价"。
- **引用**：**必须新增（高优先级，评价口径）**。在 C4/评价协议处引并区分。

### T1-13 Valid Stopping in Adaptive Generator-Verifier Loops
- **作者**：Mahmoud Hegazy 等
- **venue/日期**：arXiv 2610.06432，2026-10-05（stat.ML）
- **URL**：https://arxiv.org/abs/2610.06432
- **做了什么**：generator-verifier 循环（verifier 代理昂贵 oracle，生成器自适应搜索致假接受累积）；研究何时停止循环以控制接受提案 FDR；引入 index betting e-values + **非单调损失的新 conformal risk control**；合成 + **蛋白设计 benchmark** 验证。
- **逐点 delta**：
  - vs C1/C2：是**生成循环何时停止**（FDR 控制接受提案），非 per-surface 固定池 trust-proxy/fallback/abstain 门控；无退化审计。
  - vs C3：CRC **非单调损失**扩展 ≈ 我们 RCPS 变体（CRC 需单调）；e-values/index betting ≈ 我们 Bonferroni/超几何检验的替代多重检验工具。保证＝FDR，非 top-t 精英覆盖 + 机会损失。
  - vs C4/C5：有蛋白设计 benchmark，但为**生成循环 stopping**（pool-external 候选），非固定池 BoN functional regret；无退化/多表面。
- **preempt？**：**不 preempt headline**。**但**"conformal risk control + proxy verifier + 蛋白设计 + 非单调损失"已占据（2026-10，concurrent）。须引（RCPS/CRC 生物应用 + 非单调损失）。
- **引用**：**必须新增（高优先级）**。在 C6/RCPS 变体与 related work CRC 生物应用处引。

### T1-14 Reliable Self-Evolution with Imperfect Proxy Rewards（CISE）
- **作者**：匿名（ICLR 2027 在投）
- **venue/日期**：ICLR 2027 Conference Submission，OpenReview 2026-09-17
- **URL**：https://openreview.net/forum?id=WbNqPddGbp
- **做了什么**：LLM 自演化搜索用 imperfect proxy reward 致假阳性；conformal 区间替代 proxy 点估计，但保守区间反馈排除真阳性；CISE＝条件 conformal + 假设驱动演化，构造候选特异 reward 区间，接受当且仅当所有所需 reward 区间全落在可行域内；proxy 与 LLM 冻结、不用新候选 ground-truth；**GB1 蛋白序列优化** + 3 材料发现任务，同候选生成预算下 precision/真阳性最高。
- **逐点 delta**：
  - vs C1/C2：用 conformal 区间**接受/拒绝候选**（≈ trust/abstain），但为**生成演化循环内 per-candidate 区间过滤**，非 per-surface trust-proxy/fallback-加性/abstain 门控；无退化审计。
  - vs C3：条件 conformal **reward 区间**，非 top-t 精英覆盖 + 机会损失证书；无两臂 α/2/分数秩。
  - vs C4：**同候选生成预算** ≈ 等预算精神，但估计量＝precision/真阳性数（生成任务），非固定池 BoN functional regret vs RandomN。**GB1 是我们表面之一**，但其为生成搜索（pool-external），我们 MBO 不可比论证（固定池 measured regret 对池外候选无定义）适用。
  - vs C5：域＝LLM 科学发现/材料 + GB1 蛋白生成优化，非固定池部署门控/多表面/退化现象。
- **preempt？**：**不 preempt headline**。**但**"conformal 区间 + imperfect proxy reward + GB1 蛋白 + 同预算"已占据（在投，2026-09，concurrent）。须引并区分（生成演化区间过滤 vs 固定池部署门控 + 精英覆盖证书 + functional regret）。
- **引用**：**必须新增（高优先级，注明在投/concurrent）**。GB1 面重叠须特别区分。

### T1-15 ConfHit: Conformal Generative Design with Oracle Free Guarantees
- **作者**：Siddhartha Laghuvarapu 等
- **venue/日期**：**ICLR 2026 已接收**；arXiv 2603.07371（2026-03-07）
- **URL**：https://arxiv.org/abs/2603.07371
- **做了什么**：生成分子设计需保证生成批次含≥1 hit（Certification）+ 精炼到紧凑集不削弱保证（Design）；weighted exchangeability（历史 vs 生成样本）消除实验 oracle 需求；multiple-sample density-ratio weighted conformal p-value；nested testing 认证/精炼候选集；多生成分子设计任务有效覆盖 + 紧凑认证集。
- **逐点 delta**：
  - vs C1/C2/C3：是**生成批次 hit 认证**（pool-external，oracle-free），非固定池 proxy 部署门控；保证＝批次含 hit 概率，非 top-t 精英覆盖 + 机会损失；无 trust/fallback/abstain、无退化审计。
  - vs C6：weighted exchangeability + density-ratio ≈ 我们 C3 加权支撑/交换性关切（我们披露 weighted conformal 不支持）。
  - vs C4/C5：生成设计（非固定池 BoN functional regret）；无多生物表面/退化现象。
- **preempt？**：**不 preempt headline**。**但抢占**"conformal 证书用于（生成）分子设计 + oracle-free + weighted exchangeability"（ICLR 2026 已发表）。须引并区分（生成批次 hit 认证 vs 固定池部署门控 + 精英覆盖）。
- **引用**：**必须新增（高优先级，已发表 ICLR 2026）**。

### T1-16 Conformal Selective Prediction with General Risk Control（SCoRE）
- **作者**：Ying Jin 等
- **venue/日期**：arXiv 2603.24704，2026-03-25（stat.ME）
- **URL**：https://arxiv.org/abs/2603.24704
- **做了什么**：选择性预测（不确定时弃权）需对"信任模型"情形严格精确误差控制；SCoRE＝e-values + conformal + 假设检验，对任意训练模型/任意用户定义 bounded 连续风险给**二元 trust 决策**有限样本误差控制；避免 uniform concentration；可扩展分布移位；应用于**药物发现**、健康风险、LLM 误差管理。
- **逐点 delta**：
  - vs C1/C2：**trust/abstain 二元决策 + conformal 风险控制 + 药物发现** ≈ 我们 C2 弃权门控精神。**但**：per-instance 单模型 trust/abstain，非 per-surface 两臂 proxy-vs-fallback 门控；无退化审计、无 dev 超几何尾部召回 + 拟合地板。
  - vs C3：risk-first（trusted 情形风险上界，e-values），非 coverage-first top-t 精英覆盖 + 机会损失；无两臂 α/2/分数秩。
  - vs C4/C5：无 functional regret/BoN/退化/多生物表面。
- **preempt？**：**不 preempt headline**。**但抢占**"conformal 选择性预测 trust/abstain + 一般风险控制 + 药物发现"（2026-03）。须引并区分。
- **引用**：**必须新增（高优先级）**。与 C2 弃权 + C6 risk-first 最近。

### T1-17 Confidence on the Focal: Conformal Prediction with Selection-Conditional Coverage
- **作者**：Ying Jin 等
- **venue/日期**：arXiv 2403.03868（v1 2024-03-06），**forthcoming JRSS Series B**
- **URL**：https://arxiv.org/abs/2403.03868
- **做了什么**：数据驱动方法识别特定 test 单元（focal）时，边际有效 conformal 区间因选择偏差可能对 focal 单元无效；给**条件于被给定程序选中**的有限样本精确覆盖框架；容纳任意对校准单元置换不变的选择规则，泛化 Mondrian CP 到多 test 单元/非等变分类器；高效实现 **top-K 选择**、优化选择、conformal p-value 选择等；药物发现 + 健康风险应用。
- **逐点 delta**：
  - vs C3：**post-selection 覆盖有效性**核心关切重叠——他们给**选择条件覆盖**（conditional on selection），我们给**边际覆盖 + 两臂 α/2 union bound**（marginal，post-selection 修正）。**语义不同**：他们 conditional-on-selected，我们 marginal-over-draw + 被选臂证书；他们 top-K 选择规则覆盖，我们 top-t 精英覆盖 + 机会损失 + 臂门控。
  - vs C1/C2/C4/C5：无门控/退化/functional regret/多生物表面；域＝药物发现/健康（per-unit 覆盖）。
- **preempt？**：**不 preempt headline**。**但抢占**"conformal 选择条件覆盖 / top-K 选择 post-selection 有效性"通用理论（JRSS-B 将发表）。我们 C3 post-selection 修正须引以定位（marginal 两臂 union bound vs conditional-on-selection）。
- **引用**：**必须新增（高优先级，理论）**。与 C3 post-selection 语义最近。

### T1-18 Scaffold-shift uncertainty calibration in molecular activity prediction: A multi-target benchmark of coverage, efficiency, and risk-aware selection
- **作者**：Guo Y
- **venue/日期**：Computational Biology and Chemistry，2026-08-31，DOI 10.1016/j.compbiolchem.2026.109371
- **URL**：Europe PMC 全文摘要确认
- **做了什么**：6 人蛋白靶标、20,327 ChEMBL 化合物、7731 scaffold、2 模型类、每靶 20 scaffold-disjoint train/calib/test 分区；比较 RF ensemble/split conformal/similarity-normalized/similarity-binned 区间；raw 90% ensemble 仅 9.5–11.4% 覆盖；conformal 修复平均覆盖但依赖靶/分区/模型/ weighting；**lower-confidence-bound 选择降低平均活性 0.107 pActivity、降 top-decile hit rate 0.063、增假乐观**；**"边际校准、条件可靠性、决策效用是不同性质；conformal 校准修复欠覆盖但不自动给可靠外推或更优分子排序策略"**。
- **逐点 delta**：
  - vs C5：**"校准≠决策效用/更优排序" ≈ 我们"平均精度≠选择价值/tail 关联非优越"**；多靶标 benchmark ≈ 我们多表面。**但**域＝小分子活性预测（ChEMBL），非生物序列固定池 BoN。
  - vs C4：risk-aware 选择策略 benchmark（lower-confidence-bound 选择反而降 hit rate）≈ 我们门控基线/不确定性门误回退代价精神；但无等预算配对 functional regret vs RandomN + tie-robust + cluster bootstrap。
  - vs C1/C2/C3：无门控/证书/退化审计。
- **preempt？**：**不 preempt headline**。**但抢占现象级**"conformal 校准不保证更优选择/排序 + 多靶标 risk-aware 选择 benchmark"（2026-08）。须引为 C5 现象 concurrent 证据。
- **引用**：**必须新增（高优先级，现象级）**。

---

## 5. 逐篇比对表 · Tier 2（相邻/上下文，摘要片段或题录确认；建议引用或备查）

| # | 标题 / 作者 / venue / 日期 / URL | 做了什么（确认级别） | 与我们的 delta（简） | preempt？ | 引用 |
|---|---|---|---|---|---|
| T2-1 | **Abstention Spends Its Budget on Local Label Variance More Than on Novelty** / Arnav Srivastava 等 / arXiv 2611.01512 / 2026-11-01 / [abs](https://arxiv.org/abs/2611.01512) | 审计分子 scaffold shift 下 conformal 校准 + 选择性预测；固定 assay 预算下 interval-width/variance 门控**从不改善 hit precision over point-prediction ranking**；弃权分数追踪 local label variance 非 novelty；exact conformal selection 在 training-scaffold 校准下超 FDR 目标（完整摘要） | 现象级≈我们"门控不自动改善选择/校准卫生"；域＝小分子 lipophilicity/BBBP，非序列部署门控；无证书/退化/functional regret | 否（concurrent 现象） | 建议新增（C5/校准卫生） |
| T2-2 | **A Quiet Failure in Calibrated Virtual Screening: Marginal Conformal Under-Covers the Minority Class** / Tursunbadalov 等 / arXiv 2607.06605 / 2026-07-07 / [abs](https://arxiv.org/abs/2607.06605) | 不平衡药物发现中 marginal conformal 达全局 90% 但少数类覆盖崩至 4.2–64.8%；Mondrian 修复；弃权翻转筛选效用（完整摘要） | ≈我们"边际覆盖 reassuring 但 tail/少数暴露"、marginal vs conditional；域＝小分子分类，非序列门控 | 否 | 建议新增（C3 marginal 语义/C5） |
| T2-3 | **Conformal Selection for Efficient and Accurate Compound Screening in Drug Discovery** / Bai T, …, Svetnik V, … Yang AY（疑 Merck）/ JCIM 2025-12-09 / DOI 10.1021/acs.jcim.5c01633 / PMID 41363967 | conformal p-value/分子 + 多重检验阈值，FDR/假遗漏率控制，更高 power（完整摘要） | conformal 选择×药物发现，但小分子筛选 FDR/FOmR，非序列部署门控/精英覆盖证书/functional regret | 否 | 建议新增（CRC 生物应用） |
| T2-4 | **Compositional Conformal Risk Control for Multi-Stage LLM Cascades（CompCRC）** / Yuxia Sun 等 / arXiv 2611.11114 / 2026-11-08 / [abs](https://arxiv.org/abs/2611.11114) | 多级 LLM 级联 CRC；**冻结候选预算分配+阈值→独立数据选→held-out 认证**；条件交换性下有限样本边际 accepted-error risk≤全局预算（完整摘要） | trust/fallback 级联 + freeze-select-certify 纪律≈我们；但 LLM QA 级联（fallback＝更贵模型），非生物序列固定池 BoN；accepted-error risk 非精英覆盖/functional regret；无退化 | 否（相邻域 trust/fallback） | 建议新增（C1/C6 纪律） |
| T2-5 | **A level is not a rank: empirical audit of quantile-to-index conversion in 10 conformal libraries** / Shivam Lalakiya 等 / arXiv 2611.23329 / 2026-11-16 / [abs](https://arxiv.org/abs/2611.23329) | 审计 level→rank 转换 bug；**可行性地板 n<1/α−1 下 14 调用路径 5 个静默返回有限数**（应返回无效）（完整摘要） | **直接对应我们 CTC v2 cap-to-∞ 修正 + 有限样本分位数**——他们记录同类软件失效模式；我们证明+修正在 post-selection 两臂证书中。非生物/非门控 | 否（软件审计，非抢占） | 建议新增（C3 cap-to-∞/有限样本分位数，定位我们修正 addressing 已知失效类） |
| T2-6 | **pyconformal: Exact and Fast Conformal Prediction for Tabular Data and Time Series** / arXiv 2611.36063 / 2026-11-26 / [abs](https://arxiv.org/abs/2611.36063) | 审计 13 个 Python/R conformal 包~30 处保证丢失（摘要片段） | 同 T2-5 软件保证审计类；非生物门控 | 否 | 备查（可选引） |
| T2-7 | **Preference-Graph Policy Improvement for Noisy Biological Sequence Design（PGPI）** / Tagasovska N, Rotrattanadumrong R（Genentech/Roche）/ NeurIPS 2026 Workshops ICBINB-BIO & RL4XS / 2026-08-27 / [OR](https://openreview.net/forum?id=UKEdbkP3V9) | **confidence-gated** 局部改进图学序列编辑策略；校准 confidence gate 界误向边期望比例；7 测量 fitness landscape + 4 噪声模型（完整摘要） | "calibrated/confidence gate + 生物序列设计 + 7 fitness landscape"最接近 C1 措辞；但为**编辑策略学习**（生成/迭代），非固定池部署 trust/fallback/abstain 门控；无 conformal 精英覆盖证书/functional regret/退化审计 | 否 | 建议新增（C1 生物序列 gate 相邻） |
| T2-8 | **Calibrated Abstention for Reliable TCR–pMHC Binding Prediction under Epitope Shift** / Arman Bekov 等 / arXiv 2604.13254 / 2026-04-14 / [abs](https://arxiv.org/abs/2604.13254) | TCR-pMHC 选择性预测：温度缩放 + conformal 弃权有限样本覆盖；epitope-held-out split（完整摘要） | selective prediction/abstention×蛋白序列×移位≈C2；但 per-instance 结合分类弃权，非部署臂门控/BoN/退化 | 否 | 建议新增（C2 生物选择性预测） |
| T2-9 | **Reject-to-Protect（R2P）: Dynamic Decision-Aware Adversarial Training for Selective Molecular Prediction** / 匿名 / ICLR 2027 Submission / 2026-09-15 / [OR](https://openreview.net/forum?id=Dand0GuG3b) | 决策感知对抗训练直接优化 prediction–acceptance 组合策略；unsafe acceptance/over-rejection；target-coverage 约束；9 MoleculeNet（完整摘要） | accept-defer 选择性分子预测（训练时决策感知）；非部署门控/conformal 证书/退化/functional regret | 否（在投） | 备查（可选引，注明在投） |
| T2-10 | **Transductive Conformal Inference for Full Ranking** / Fermanian J-B 等 / **NeurIPS 2025** / arXiv 2501.11384 / [abs](https://arxiv.org/abs/2501.11384) | n+m 项黑箱排序，已知 n 项相对真秩，给 m 新项秩的 distribution-free 预测集 + 假覆盖比例控制（完整摘要） | conformal 排序不确定性（秩预测集），非 top-t 精英覆盖门控证书/退化/functional regret | 否 | 建议新增（C3 conformal 排序） |
| T2-11 | **Distribution-informed Efficient Conformal Prediction for Full Ranking（DCR）** / Wenbo Liao 等 / arXiv 2601.23128 / 2026-01-30 / [abs](https://arxiv.org/abs/2601.23128) | 校准项绝对秩条件于相对秩服 Negative Hypergeometric；精确分布推非一致性分数分布定阈值，缩预测集 36%（完整摘要） | conformal 排序效率；Negative Hypergeometric 与我们 v3.2 超几何尾部检验**用途不同**（他们建模秩分布，我们检验尾部召回）；非门控 | 否 | 备查（可选引，区分超几何用途） |
| T2-12 | **Conformal ordering: Distribution-free predictive inference for orders and ranks** / Yonghoon Lee 等 / arXiv 2610.40340 / 2026-10-29 / [abs](https://arxiv.org/abs/2610.40340) | 排序推断为图推断；不确定图每边＝置信成对序；FWER/FDR 控制 + 秩的风险控制预测区间（完整摘要） | conformal 成对序图推断，非 top-t 精英覆盖门控证书 | 否 | 备查（可选引） |
| T2-13 | **Bayesian Optimization with Conformal Prediction Sets** / Stanton S 等 / **AISTATS 2023（PMLR v206）** / arXiv 2210.12496 / [abs](https://arxiv.org/abs/2210.12496) | conformal BO 把查询导向预测有保证有效区域；黑箱优化 + tabular ranking（完整摘要） | conformal×选择/优化奠基；BO 查询选择非固定池部署门控/退化/functional regret | 否 | 建议新增（C3 conformal 选择奠基） |
| T2-14 | **Conformal Tradeoffs: Operational Profiles Beyond Coverage** / Petrus Zwart 等 / arXiv 2602.18045 / 2026-02-20 / [abs](https://arxiv.org/abs/2602.18045) | 部署面向 KPI（commitment frequency/deferral/decisive error）非覆盖决定；Small-Sample Beta Correction 给 calibration-conditional PAC 语义；分子毒性/溶解度案例（完整摘要） | "覆盖≠部署价值" + 小样本校准语义≈C3/C4；二元 split conformal 部署 KPI，非两臂门控/精英覆盖/退化 | 否 | 建议新增（C3 覆盖≠部署价值） |
| T2-15 | **Confidence is the key: conformal prediction enhances generative design of permeable peptides** / Laura Van Weesep 等 / arXiv 2605.05770 / 2026-05-07 / [abs](https://arxiv.org/abs/2605.05770) | RL 生成环肽设计用 CP-informed 不确定性感知渗透性预测器作 scoring；声称"首次生成建模+CP 结合"（完整摘要） | conformal×生成肽设计（pool-external reward shaping），非固定池部署门控；其"首次"声称已被 SCOPE-Gen/ConfHit 等反例 | 否 | 备查（可选引，生成+CP） |
| T2-16 | **Audit Certainty Is a Signed Lever / A Verifier Validated on a Proxy Can Reverse in Deployment** / Bai Yingjie, Zhi Weiming / ICLR 2027 Submission（[OR](https://openreview.net/forum?id=vAMQi4NC5L)，2026-09-19）+ NeurIPS 2026 Workshop Verify-Agents（[OR](https://openreview.net/forum?id=5uf41Qgzuf)，2026-08-26） | verifier 在 proxy 任务校准后部署反转（audit certainty 升→proxy 违规降但部署违规升）；RL/LLM reward hacking（完整摘要） | "proxy 校准→部署反转"≈C5 跨研究失效精神；但 RL agent reward-hacking deterrence 域，无 conformal/生物序列/BoN | 否 | 备查（可选引，跨域 proxy 部署反转） |
| T2-17 | **Reliability-Aware Checkpoint Selection for Domain Generalization** / Jinshi Liu 等 / ICLR 2027 **Withdrawn** Submission / 2026-08-28 / [OR](https://openreview.net/forum?id=ew0j7AeLMC) | accuracy-constrained reliability selection；"accuracy alone does not measure predictive probability quality"（完整摘要） | "精度≠可靠性/选择价值"≈C5；checkpoint 选择 DG，非生物序列门控；已撤稿 | 否 | 备查（弱，已撤稿） |
| T2-18 | **Confidence-Gated Triage（CADT）** / Yalcin Ozkat G / Pharmaceuticals 2026-09-11 / DOI 10.3390/ph19091445 | confidence-gated affinity-ADME-T 对接分诊级联决定哪些化合物值得对接（摘要片段） | confidence-gated 选择×药物发现，但小分子对接分诊，非 conformal 证书/序列部署门控/退化 | 否 | 备查（可选引） |
| T2-19 | **ML & Structure-Based VS for Reliability-Aware GPCR Ligand Prioritization** / Mtambo S 等 / Pharmaceuticals 2026-11-17 / DOI 10.3390/ph19111829 | "预测性能必要但不充分"于 GPCR 配体优先化；reliability-aware（摘要片段） | "精度≠选择价值"≈C5；小分子 GPCR 对接，非序列门控 | 否 | 备查（现象级可选引） |
| T2-20 | **MIRAGE-DTA: conflict-aware multimodal evidence arbitration for DTA** / Wu S 等 / Bioinformatics 2026-11-01 / DOI 10.1093/bioinformatics/btag812 | reliability-oriented 多模态 DTA，缺失模态/cold-start/assay shift 下冲突仲裁（摘要片段） | reliability-aware 多模态仲裁≈trust/fallback 精神；DTA 预测非序列部署门控 | 否 | 备查 |
| T2-21 | **ReliST: model-agnostic risk layer for spatial transcriptomics deconvolution** / Zhang X 等 / iScience 2026-08-14 / DOI 10.1016/j.isci.2026.117206 | spot-level 风险层保留 base 预测（摘要片段） | reliability 风险层≈C1 精神；空间转录组非序列设计 | 否 | 备查 |
| T2-22 | **ConfDock: Atom-specific UQ for Molecular Docking via Conformal Prediction** / Hao H 等 / bioRxiv 2026-07-01 / DOI 10.64898/2026.06.29.735353 | conformal UQ 判"何时信任预测 pose"（摘要片段） | "何时信任"≈C1；对接 pose UQ 非序列部署门控 | 否 | 备查 |
| T2-23 | **Reliable Molecular Retrieval from Mass Spectra Using Conformal Prediction** / Rakhshaninejad M 等 / JCIM 2026-05-11 / DOI 10.1021/acs.jcim.6c00727（+bioRxiv 2026-03-16） | conformal 排序候选分子（质谱检索）（摘要片段） | conformal 排序应用；质谱检索非生物序列设计门控 | 否 | 备查 |
| T2-24 | **APOSM: Pairwise preference learning improves generative small-molecule design** / Dreisler MW 等 / bioRxiv 2026-06-10 / DOI 10.64898/2026.06.06.730554 | surrogate 可靠性受噪声/稀疏限制；成对偏好学习生成小分子设计（摘要片段） | surrogate 可靠性×生成设计≈PGPI 相邻；非部署门控 | 否 | 备查 |
| T2-25 | **Trustworthy CPI Prediction with Interpretable and Conformalized Cross-Attention Transformers** / Li P 等 / JCIM 2026-03-06 / DOI 10.1021/acs.jcim.5c02709 | conformalized CPI 预测可靠性（摘要片段） | conformal×CPI；非序列部署门控 | 否 | 备查 |
| T2-26 | **Physics-Constrained Conformal Screening: Certified ML for Dual Glycoepitope-Imprinted Polymers** / Senemoğlu Y, Altan A / Polymers 2026-10-31 / DOI 10.3390/polym18212699 | "confident but wrong pick 可.commit 数月合成"；conformal 筛选 MIP 单体选择（摘要片段） | conformal 认证选择×设计风险≈C5 精神；聚合物非序列 | 否 | 备查 |
| T2-27 | **Risk Control Certifies Rates, Not Magnitudes: An Audit of Selective Fetal Biometry** / arXiv 2611.05851 / 2026-11-04 / [abs](https://arxiv.org/abs/2611.05851) | 选择性预测有限样本保证界 gross error **率**非**幅度**（摘要片段） | "率≠幅度"≈我们"显著≠实质（≥10%）"；胎儿生物测量非序列 | 否 | 备查（C4 显著≠实质可选引） |
| T2-28 | **When Audit Quality Fails to Predict Downstream Utility: Synthetic-Data Selectors for Low-Resource African NLP** / arXiv 2609.18960 / 2026-07-15 / [abs](https://arxiv.org/abs/2609.18960) | LLM judge proxy 评"好"应助下游学习，但 proxy 破裂（摘要片段） | proxy-function gap 跨域（NLP 合成数据选择）；非生物序列 | 否 | 备查（C5 跨域） |
| T2-29 | **When a neural surrogate cannot accelerate a solver: … economics of uncertainty gating** / arXiv 2608.23075 / 2026-08-24 / [abs](https://arxiv.org/abs/2608.23075) | 神经 surrogate + uncertainty gating 在刚性耦合仿真的负结果（摘要片段） | trust/fallback uncertainty gating 负结果≈C1 精神；物理仿真非生物 | 否 | 备查 |
| T2-30 | **Multi-Objective Hyperparameter Selection via Hypothesis Testing on Reliability Graphs** / NeurIPS 2025 poster / [OR](https://openreview.net/forum?id=BiEwLgytGu) | 可靠性-成本权衡超参选择，可靠性图上假设检验（摘要片段） | 假设检验×可靠性选择≈C2 精神；超参/LLM prompt 非生物序列 | 否 | 备查 |
| T2-31 | **A uniform improvement to conformal risk control via generalization of e-closure** / arXiv 2610.35821 / 2026-10-26 / [abs](https://arxiv.org/abs/2610.35821) | e-closure 多重检验扩到一般状态/动作空间 + 连续索引风险族（摘要片段） | CRC 多重检验改进≈C6 RCPS/Bonferroni 相邻；理论非生物 | 否 | 备查（C6 可选引） |
| T2-32 | **Gene Ontology DAG-Aware Conformal FDR Control for Multi-Label Protein Function Prediction (Maize)** / STAI-X 2026 / 2026-05-10 / [OR](https://openreview.net/forum?id=zhUfNvfEbO) | GO DAG 感知 conformal FDR 多标签蛋白功能预测（摘要片段） | conformal FDR×蛋白功能注释；非序列设计部署门控 | 否 | 备查 |
| T2-33 | **Conformal Prediction of Molecule-induced Cancer Cell Growth Inhibition Challenged by Strong Distribution Shifts** / Hernandez-Hernandez S, Guo Q, Ballester PJ / bioRxiv 2024-03-17 / DOI 10.1101/2024.03.15.585269 | 强分布移位下分子致癌细胞生长抑制 conformal 预测（摘要片段） | conformal×分子×移位（2024 奠基相邻）；非序列门控 | 否 | 备查 |
| T2-34 | **Conformal Drug Property Prediction with Density Estimation under Covariate Shift** / arXiv 2310.12033 / 2023-10-18 / [abs](https://arxiv.org/abs/2310.12033) | covariate shift 下密度估计 conformal 药物性质预测（摘要片段） | conformal×药物×移位（2023）；非序列门控 | 否 | 备查 |
| T2-35 | **Development and Evaluation of Conformal Prediction Methods for QSAR** / arXiv 2304.00970 / 2023-04-03 / [abs](https://arxiv.org/abs/2304.00970) | QSAR 回归 conformal 方法开发评价（摘要片段） | conformal×QSAR（2023）；非序列门控 | 否 | 备查 |
| T2-36 | **Conformal Prediction for Uncertainty Estimation in Drug-Target Interaction Prediction** / arXiv 2505.18890 / 2025-05-24 / [abs](https://arxiv.org/abs/2505.18890) | DTI conformal UQ（摘要片段） | conformal×DTI；非序列门控 | 否 | 备查 |
| T2-37 | **Conformal Prediction for Molecular Properties under Label Shift** / arXiv 2608.17678 / 2026-08-18 / [abs](https://arxiv.org/abs/2608.17678) | label shift 下分子性质 conformal（摘要片段） | conformal×分子×label shift；非序列门控 | 否 | 备查 |
| T2-38 | **SCOPE-Gen: Conformal Generative Modeling with Improved Sample Efficiency through Sequential Greedy Filtering** / arXiv 2410.01660 / 2024-10-13 / [abs](https://arxiv.org/abs/2410.01660) | 生成模型序贯 conformal 预测集（摘要片段） | conformal×生成（2024）；非固定池部署门控 | 否 | 备查 |
| T2-39 | **CalPro: Prior-Aware Evidential–Conformal Prediction with Structure-Aware Guarantees for Protein Structures** / arXiv 2601.07201 / 2026-01-12 / [abs](https://arxiv.org/abs/2601.07201) | AlphaFold pLDDT 校准 + evidential-conformal 蛋白结构（摘要片段） | conformal×蛋白结构置信校准；非序列设计选择门控 | 否 | 备查 |
| T2-40 | **Whose Risk Is It? Session-Level Risk Control for Selective Answering When Users Rephrase After a Refusal** / arXiv 2612.03821 / 2026-12-02 / [abs](https://arxiv.org/abs/2612.03821) | 选择性回答 CRC，用户拒绝后重述的 session 级风险（摘要片段） | 选择性回答 CRC（LLM QA）；非生物序列；极新（12-02） | 否 | 备查 |
| T2-41 | **GateAudit: Exact-Rational Risk-Limiting Audits … for Executable Agent Evaluation** / arXiv 2611.39541 / 2026-11-29 / [abs](https://arxiv.org/abs/2611.39541) | M agent × N task 固定预算选择 + anytime δ-stopping（摘要片段） | 名含"Gate"但为 agent 评价审计，非 CTC-Gate 碰撞/非生物 | 否（无同名碰撞） | 备查 |
| T2-42 | **BoKDiff: best-of-K diffusion alignment for target-specific 3D molecule generation** / Bioinform Adv 2025-06-10 / DOI 10.1093/bioadv/vbaf137 | best-of-K 扩散对齐生成分子（摘要片段） | best-of-K 选择×分子生成；生成对齐非固定池部署门控/functional regret | 否 | 备查 |

---

## 6. preempt 总裁决

### 6.1 headline 是否被整体抢先？——**否**

**无任何单篇**同时覆盖以下全部要素：
1. **生物序列设计固定池 BoN 部署**（mRNA UTR/TIE、蛋白 DMS、AAV 多表面 + 2026 外部面）；
2. **per-surface trust frozen-proxy / fallback train-only 加性模型 / abstain 三门决策**（fallback 是廉价加性模型，**非**昂贵 oracle）；
3. **退化感知**（round-1e-9 最大并列组≥0.5 检测 + id 并列伪影审计 + tie-robust 扰动守卫）；
4. **coverage-first top-t 精英边际覆盖证书 + 机会损失界**（每臂 α/2 Bonferroni post-selection 修正 + 有限样本分位数 + cap-to-∞ + 分数秩 V=rank/n 移除 C0）；
5. **等预算 BoN-B functional regret vs RandomN 配对 contrast + cluster bootstrap + 显著≠实质**评价；
6. dev-only 预注册弃权（超几何尾部召回双 tie 口径合取 ∨ R²/ρ² 地板 ∨ 可行性帽）+ 弃权是正结果 + 保守代价/敏感性失败双向披露。

最接近的跨域工作各占**部分**要素：Risk-Controlled DFT Selection（trust/fallback conformal，但材料/fallback=oracle/risk-first 预测误差）、TxConformal/Functional protein mining/ProtCOVER/PPI-Caliper/ProbJanusDDG（conformal 生物选择，但 FDR/分类覆盖/区间符号，非部署臂门控+精英覆盖+functional regret）、Joint Finite-Sample Certificate/SCoRE/Certified by Abstention（选择性 conformal 证书+接受地板，但 per-instance 单模型/视觉/LLM）、crBH（conformal top-k+秩尺度失配，但 FDR/无门控）、BSDS/Pricing Audits（预算感知选择评价+tail 崩塌现象，但评价指标/verifier 域）、CompCRC/CISE（trust/fallback 级联+proxy reward conformal，但 LLM/生成）、Fannjiang PNAS22（conformal 生物分子设计奠基，但预测 UQ/设计算法选择雏形）。**组合未占据 → headline novelty 成立**。

### 6.2 被抢占/拥挤的宽口径子主张（**必须收窄 + 补引，禁止 overclaim**）

| 宽口径主张 | 抢占者 | 收窄建议 |
|---|---|---|
| "首个 conformal 保证用于蛋白/生物选择" | Functional protein mining（Nat Commun 2025）、TxConformal、ProtCOVER、PPI-Caliper、ProbJanusDDG、Conformal Selection JCIM | 改为"首个**部署级 trust/fallback/abstain 门控 + 退化感知 + top-t 精英覆盖证书**用于**生物序列固定池 BoN 选择**" |
| "首个 conformal 证书用于 proxy 部署 / trust-fallback surrogate" | Risk-Controlled DFT Selection（材料）、CompCRC（LLM 级联）、CISE（proxy reward）、Joint Finite-Sample Certificate（视觉） | 强调 fallback＝**廉价加性模型非 oracle**、per-surface 固定池 BoN 非 per-config oracle 路由/per-instance、coverage-first 精英覆盖非 risk-first 预测误差、**退化审计**独有 |
| "首个预算感知选择评价框架" | BSDS/DQS（明确声称该 gap，2026-03）、Pricing Audits | 收窄到**等预算配对 BoN−RandomN functional regret + tie-robust 扰动守卫 + cluster bootstrap + 生物序列多表面** |
| "首次发现 tail 可靠性崩塌 / 平均精度≠选择价值" | Pricing Audits（0.84→0.32 range restriction）、scaffold-shift benchmark（校准≠决策效用）、Abstention Spends Budget、PPI-Caliper、Quiet Failure | 收窄到**生物序列多表面 functional regret 量化 + 退化 id 并列伪影机制 + 门控修复 + 关联非优越的预注册证伪**；现象本身引为跨域 concurrent 证据 |
| "conformal top-k 选择秩尺度失配修正（C0）" | crBH（rank projection，ICLR 2027 在投） | 区分 coverage-first 精英覆盖 + 两臂门控 + 分数秩 vs FDR rank projection；注明 concurrent |
| "post-selection conformal 有效性 / 选择条件覆盖" | Confidence on the Focal（JRSS-B）、crBH、Joint Finite-Sample Certificate | 我们＝marginal 两臂 α/2 union bound（最简单两假设实例，related work 已自述），须引 conditional-on-selection 工作以定位 |
| "有限样本分位数 / cap-to-infinity / 可行性地板修正" | A level is not a rank、pyconformal（软件审计已记录同类失效） | 我们贡献＝在 post-selection 两臂证书中**证明+修正**，非发现 bug 类；引软件审计定位 |
| "conformal 生物分子设计 UQ" | Fannjiang PNAS 2022（奠基，**当前未引**） | 必引奠基；我们＝部署门控+精英覆盖证书+退化+functional regret，非预测置信集/设计算法选择 |

### 6.3 命名裁决
- **无方法同名抢先**（Reliability-Gated Selection / CTC-Gate / proxy-function gap 精确短语 0 命中）。
- **缩写过载风险**：RGS（物理重整化群 / **生物 Regulator of G-protein Signaling 蛋白家族** / XMM 仪器）、CTC（循环肿瘤细胞 / 时序分类 / clinical trial certificate）。建议论文首现全称 + 消歧声明。
- "Reliability-Gated" 修饰词不独占（多篇 2026 ML 论文使用），但完整方法名未碰撞。

---

## 7. 需补引用清单（按优先级）

**P0（必引，最高优先级——奠基/最接近/高可见度）**：
1. Fannjiang et al. **Conformal Prediction Under Feedback Covariate Shift for Biomolecular Design**, PNAS 2022（arXiv 2202.03613）——conformal×生物分子设计奠基，**当前完全未引**。
2. Boger, …, Angelopoulos, Jordan, Doudna. **Functional protein mining with conformal guarantees**, Nat Commun 2025（10.1038/s41467-024-55676-y；bioRxiv 2024）——conformal 蛋白选择已发表奠基。
3. Jin, …, Leskovec, **Candès**. **TxConformal**, bioRxiv 2026-04-30（10.64898/2026.04.27.721076）——conformal 生物选择+移位+前瞻固定预算，高可见度。
4. **Risk-Controlled DFT Selection for MLIPs**, arXiv 2610.19630（2026-10-14）——最接近 trust/fallback conformal 部署（材料域）。

**P1（必引，高优先级——证书/选择性/评价/现象最近）**：
5. Yu & Liu. **A Joint Finite-Sample Certificate for Adaptive Selective Conformal Risk Control**, Neurocomputing 2027（arXiv 2606.08517）。
6. **crBH: Conformal Top-k Selection with FDR Control**, ICLR 2027 在投（OpenReview G7Tr0y1pyj）——注明 concurrent/在投。
7. **Certified by Abstention**, arXiv 2610.09541（AISTATS 2027 在投）。
8. Zhang Hanwen. **Pricing Audits in Verifier-Guided Test-Time Scaling**, ACE 2026-11-03（10.54254/2755-2721/2026.ba38553）——tail 崩塌现象级。
9. Basu. **Budget-Sensitive Discovery Scoring**, arXiv 2603.12349——预算感知评价。
10. Jin et al. **Conformal Selective Prediction with General Risk Control (SCoRE)**, arXiv 2603.24704。
11. Jin et al. **Confidence on the Focal: Selection-Conditional Coverage**, JRSS-B forthcoming（arXiv 2403.03868）。
12. **ProtCOVER**, bioRxiv 2026-11-16（10.64898/2026.11.13.766406）。
13. Barducci et al. **From ΔΔG Prediction to Mutation Prioritization with Conformal Prediction (ProbJanusDDG)**, bioRxiv 2026-10-28（10.64898/2026.10.27.762132）。
14. Yang et al. **PPI-Caliper / Error-Controlled Discovery of Protein Interactions via Conformal Calibration**, bioRxiv 2026-11-04（10.64898/2026.11.03.764142）。
15. Guo. **Scaffold-shift uncertainty calibration … risk-aware selection benchmark**, Comput Biol Chem 2026（10.1016/j.compbiolchem.2026.109371）。
16. **Valid Stopping in Adaptive Generator-Verifier Loops**, arXiv 2610.06432。
17. **CISE / Reliable Self-Evolution with Imperfect Proxy Rewards**, ICLR 2027 在投（OpenReview WbNqPddGbp）——GB1 重叠，注明 concurrent。
18. **ConfHit**, ICLR 2026（arXiv 2603.07371）。
19. **A level is not a rank**, arXiv 2611.23329（cap-to-∞/可行性地板软件审计）。

**P2（建议引，相邻/上下文）**：
20. Abstention Spends Its Budget（arXiv 2611.01512）；21. A Quiet Failure in Calibrated Virtual Screening（arXiv 2607.06605）；22. Conformal Selection for Compound Screening（JCIM 2025，10.1021/acs.jcim.5c01633）；23. CompCRC（arXiv 2611.11114）；24. PGPI（NeurIPS 2026 workshops，OpenReview UKEdbkP3V9）；25. Calibrated Abstention TCR-pMHC（arXiv 2604.13254）；26. Transductive Conformal Inference for Full Ranking（NeurIPS 2025，arXiv 2501.11384）；27. Bayesian Optimization with Conformal Prediction Sets（AISTATS 2023，arXiv 2210.12496）；28. Conformal Tradeoffs（arXiv 2602.18045）。

**P3（备查/可选）**：T2-6/9/11/12/15–42 视论文篇幅与审稿需要选引（多为相邻域 conformal 应用/现象 concurrent 证据）。

> **引用纪律提醒**：ICLR 2027 在投稿（crBH/CISE/R2P/Audit Certainty/Reliability-Aware Checkpoint）为**匿名在投/concurrent**，引用须注明 OpenReview URL + "under review/concurrent"，不可当作已发表先验；其可能修改/被拒。bioRxiv 2026-09 之后预印本相对我们 2026-11 冻结多为 **concurrent work**，须区分"先验抢占"与"并行工作"。

---

## 8. 遗漏风险说明

1. **渠道限制**：子代理**内置浏览器不可用**、**bioRxiv 网页搜索 403**、**Semantic Scholar API 全程 429**、**Google Scholar 未直接查询**。已用 **Europe PMC REST**（索引 bioRxiv PPR + PubMed + Nat Commun + 多数期刊，全文摘要）替代 bioRxiv 网页，**Crossref**（DOI/题录）+ **OpenReview search 端点**（全文摘要）+ **arXiv API/abs 页**交叉覆盖。四渠道独立，命中收敛，但**非 Google Scholar 全量**，可能漏掉仅被 Scholar 索引的极 niche 来源。
2. **OpenReview notes 端点需人机验证（403）**：改用 search 端点取全文摘要，已覆盖在投/已发表/workshop；但**纯 forum 讨论/未公开摘要**可能未取全。
3. **MLCB / RECOMB proceedings（PMLR）未专用渠道直查**：多数 MLCB/RECOMB ML 论文亦在 arXiv/bioRxiv/OpenReview（已覆盖），但**仅 proceedings、无预印本/镜像**者可能漏。**建议主会话补 PMLR/DBLP sweep**（MLCB 2023–2026、RECOMB 2024–2026、AISTATS/COLT 2024–2026 conformal+selection+protein）。
4. **在投匿名稿**：ICLR 2027（2026-09 投稿）多篇为 concurrent 在投，公开于 OpenReview 但**可能后续上 arXiv/修改/被拒**；本报告以 2026-12-03 可见状态为准，投稿前须复查其最新状态。
5. **时间窗**：聚焦 2023–2026（重点 2025–2026），含奠基 pre-2023（Fannjiang PNAS22、BO conformal AISTATS23、RCPS/CRC/LTT）。**2026-11/12 极新预印本**已捕获（ProtCOVER 11-16、PPI-Caliper 11-04、Abstention Spends 11-01、A level is not a rank 11-16、pyconformal 11-26、Pricing Audits 11-03、CompCRC 11-08、Whose Risk 12-02、GateAudit 11-29）。**我们冻结（2026-11）之后**出现者属 concurrent，不构成 novelty 失效，但须讨论。
6. **paywalled 摘要**：Neurocomputing 联合证书 Crossref 无摘要，已用 arXiv 镜像（2606.08517）取全文确认；ACE Pricing Audits 用 Crossref JATS 摘要确认。个别 Tier 2 仅摘要片段（280–300 字符）确认，已标注；**Tier 1 全部完整摘要确认**。
7. **术语 vs 概念**："proxy-function gap"/"functional regret" 精确术语 arXiv/EPMC 0 命中（术语新颖），但**概念相邻域已拥挤**（Pricing Audits/BSDS/scaffold-shift/PPI-Caliper），术语新颖≠概念新颖，须按 §6.2 收窄。
8. **未跑实验/未改论文**：本任务仅读取本地主张文件 + 网络检索 + 写本分报告，**未触碰论文/图/PPT/其他任务文件、未跑任何实验**。
9. **交叉复核充分性**：≥5 轮、4 独立渠道、>40 检索式，命中收敛；但 novelty 审计本质**无法证明"不存在"**，只能证明"在可达渠道+检索式下未发现整体抢占者"。残余风险见 1/3/4。

---

## 9. 给主会话的合并建议

- 本文件＝**查重 A 分报告**（门控/选择性预测/conformal 部署）。请与 B（现象/benchmark/多表面）、C（已存在 `PRIOR_ART_NOVELTY_AUDIT_C_AGENT_20261203.md`）合并入主报告 `PRIOR_ART_NOVELTY_AUDIT_20261203.md`。
- **跨任务去重提示**：T1-7 Pricing Audits / T1-12 BSDS / T1-18 scaffold-shift / T2-1 Abstention Spends / T1-11 PPI-Caliper 的**现象级重叠**可能与 B（accuracy-selection mismatch / functional regret / tail reliability）交叉，合并时统一裁决避免重复计数。
- **最高优先级行动**：补引 P0 四篇（尤其 **Fannjiang PNAS22 当前完全未引**＝显著缺口）；按 §6.2 收窄 8 条宽口径主张；§6.3 命名消歧（RGS/CTC 缩写过载）。
- **headline 裁决**：**未被整体抢先**，novelty 成立，但须收窄子主张 + 补引 + 区分 concurrent 在投/预印本。
- **建议主会话补查**：PMLR/DBLP（MLCB/RECOMB/AISTATS/COLT）+ Google Scholar（本任务渠道受限）以闭合残余遗漏风险。

---

*报告完。所有 Tier 1 论文经完整摘要/页面确认；检索式与轮次见 §2；同名碰撞见 §3；逐篇 delta+preempt 见 §4/§5；总裁决见 §6；补引清单见 §7；遗漏风险见 §8。*