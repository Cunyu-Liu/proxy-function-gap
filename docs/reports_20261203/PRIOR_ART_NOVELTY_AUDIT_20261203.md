# 先验工作 novelty 审计 · 合并查重总报告（A/B/C 三册合并）

- **报告日期**：2026-12-03（Asia/Shanghai）
- **报告角色**：novelty 审计合并子代理（专属任务＝合并查重总报告；不碰论文/图/PPT/其他任务文件）
- **输入三册**（同目录，本报告全部题录/数字/URL 均转录自三册并复核 ≥3 遍）：
  - A 册 `PRIOR_ART_NOVELTY_AUDIT_A_AGENT_20261203.md`（门控/选择性预测/conformal 部署；431 行；Tier 1 18 篇 + Tier 2 42 篇）
  - B 册 `PRIOR_ART_NOVELTY_AUDIT_B_AGENT_20261203.md`（proxy–function gap 现象/评估口径/多表面基准；262 行；Tier A 7 篇 + Tier B 23 篇 + Tier C 背景族）
  - C 册 `PRIOR_ART_NOVELTY_AUDIT_C_AGENT_20261203.md`（LLM agent/基础模型决策×生物设计自动化；388 行；§3.A–E 详表 + §4 外围排除表）
- **比对基准**：`deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`（V2.7）+ `HANDOVER_20261201.md`（R8）。本报告只读核对论文，未修改。
- **主报告交付对象**：主会话。论文 V2.8 修改清单见 §9；统一补引清单见 §6；统一逐篇比对表见 §3；preempt 总裁决见 §5。

---

## 0. 裁决速览（TL;DR）

1. **headline 未被整体抢先**（三册独立裁决一致）。没有任何单篇同时覆盖：生物序列固定池 BoN 部署 + per-surface trust-proxy/fallback-加性/abstain 三门 + 退化/id 并列伪影审计 + coverage-first top-t 精英覆盖证书（α/2 Bonferroni 后选择修正 + 分数秩池规模修正 + cap-to-∞）+ 等预算 BoN−RandomN functional regret 配对评价（cluster bootstrap + tie-robust 扰动守卫 + 显著≠实质）+ 跨模态多表面（mRNA UTR/TIE、蛋白 DMS/荧光、AAV）+ 2026 外部面 + 预注册证伪纪律。
2. **八条宽口径子主张已被占据/拥挤，必须收窄 + 补引**（§5.2）：首个 conformal 生物选择保证、首个 proxy 部署 conformal 证书、首个预算感知选择评价、首次发现 tail 崩塌/精度≠选择价值、C0 秩尺度失配修正、post-selection 有效性、cap-to-∞/可行性地板修正、conformal 生物分子设计 UQ。
3. **统一补引清单**（§6）：**P0 必引 12 篇**（含 Fannjiang PNAS22 当前完全未引＝显著缺口；Fidelity Regret/Decision benchmarking 为 B 侧现象+评估最接近先行；crBH/RPA/Auditing Admission Gate 为 C 侧组件级最高优先；Distribution-Constrained 5′UTR 为同域最近）；**P1 强烈建议 32 篇**；**P2 建议选引 ~42 篇 + 条件性 agent 清单 23 篇**；P3 备查（§3.5）。
4. **§1.1 存在未引证主张**（已在 V2.7 正文第 39 行只读确认）："Prior work documents the accuracy–selection mismatch and recommends functional regret under equal-budget controls." References 无对应条目，且无单篇先行原文字面支持"recommends functional regret under equal-budget controls"。**必须改写 + 补引**（§7 给出推荐替换句）。
5. **命名无方法同名碰撞，但缩写过载**：RGS（生物＝Regulator of G-protein Signaling 蛋白家族；物理＝重整化群；天文＝XMM 仪器）、CTC（循环肿瘤细胞/时序分类/clinical trial certificate）。"Reliability-Gated" 修饰词不独占。论文 CTC-Gate 全文未展开缩写（只读确认）。消歧建议见 §8。
6. **措辞红线**：禁"首次发现/首次测量 proxy–function gap""首次提出等预算 functional regret 评估""首个 conformal 蛋白/生物选择保证""首个 conformal proxy 部署证书""首个预算感知选择评价""首次发现 tail 可靠性崩塌""首个前瞻固定预算 conformal 筛选"（TxConformal 已做）。可主张的 novelty＝**可部署退化感知门控 + conformal top-t 证书 + tie-robust 协议 + 跨模态固定池 BoN-vs-RandomN 等预算基准 + 预注册证伪纪律的组合**，以及 tail 关联（非优越）的诚实刻画。
7. **编排-agent 包装不作 headline**（C 册裁决）：若仅为"LLM 编排 + LLM-judged/启发式验证"已被 GALILEO/RAC/Minibinder Lab/OIH/ProtAgents 等覆盖；唯有以 RGS/CTC 统计门控为 agent 部署验证器才有可辩护差异，建议作系统贡献/未来工作。V2.7 正文无 agent 包装（C 册 grep 0 命中），不影响现有 headline。
8. **残余遗漏风险**：Google Scholar 三册均被拒、PMLR/DBLP（MLCB/RECOMB/AISTATS/COLT）未专扫、bioRxiv 站内搜索盾、S2 限流、在投匿名稿状态不确定、非英文文献未覆盖。待补扫渠道清单见 §10。

---

## 1. 比对锚点（我方主张，三册统一口径）

A 册 C1–C6、B 册 B1–B6、C 册 headline 七要素经核对**口径一致**，统一如下（编号沿用 A 册 C1–C6，括注 B/C 对应）：

| 编号 | 主张 | 关键要素 | B/C 对应 |
|---|---|---|---|
| C1 | RGS v3.1 退化感知校准门控 | dev 退化检测（round-1e-9 最大并列组≥0.5）→ 单退化信任非退化臂 / 双退化拒绝 / 双非退化走冻结双条件（tail recall ∧ 等预算 regret 均偏 proxy）；per-surface trust frozen proxy / fallback 加性模型 | B3（退化审计）/ C-1 |
| C2 | RGS v3.2 预注册弃权门控 | dev-only 精确超几何尾部召回检验（族 δ=0.05 Bonferroni、双 tie 口径合取）∨ R²/ρ²≥0.05 地板 ∨ 可行性帽 C(n,k)≥1/α_arm；无臂有信号→abstain（不部署是正结果） | C-3 |
| C3 | CTC-Gate v2/v2.1 conformal 证书 | 非一致性分数＝真精英成员分数秩 V=rank/n；每臂 α/2 Bonferroni + 有限样本分位数 + cap-to-∞；被选臂边际 top-t 精英覆盖≥0.9（非空交集、marginal 非 conditional）+ 机会损失界 E[L_opp]≤α·Δ_max；post-selection 修正（精确反例 0.8992<0.9）；v2.1 分数秩移除 C0 等大池理想化 | C-4 |
| C4 | 评价口径 | 等预算 BoN-B（B=16）functional regret vs RandomN 配对 contrast、200 种子×5000 cluster bootstrap（生物簇单元）、百分位 95% CI + sign-p、tie-robust 扰动守卫（1e-10/1e-12 jitter + sha256(id) tie-break）、显著（CI 上界<0 ∧ p<0.05）≠实质（≥10% 内部锚） | B2 / C-5 |
| C5 | 现象 | 平均精度≠选择价值（Failure 1：Cao PC3 Spearman 0.248 但 BoN-16 收益 0.38%）；退化预测器 id 并列伪影伪造显著（GBA1 18.45%→−1.62%；RBM20 12.94% 可复现但 1e-12 扰动→−2.41%）；tail 可靠性与收益关联非优越（场景级 ρ=0.879/0.864/0.818，研究级 ρ=0.927，n=18 反转、Williams p=0.88、信号消融 0 分歧）；跨研究失效/负迁移（GSE349290 正确拒绝；eTIS CNN −24.06%） | B1/B3/B4/B6 / C-6 |
| C6 | RCPS 变体 / 学习门控 / 交换性 C0–C3 | risk-first（Bentkus）vs coverage-first（CTC）互补；学习门控不优于证书门控；C0 分数秩修正、C1 簇 cap 平凡、C3 加权支撑失败（weighted conformal 8/17 面不支持） | C-2（退化）/ C-5 |
| C7 | 多表面基准 | 17 冻结面 + 第 18 analysis-prospective 面，跨 mRNA 翻译/翻译起始/蛋白功能/荧光/AAV capsid 生产与嗜性 + 2026 外部 ESM2 面（GBA1/RAD51D/GCK） | B5 / C-7 |

**已引文献（A 册核对，29 条）**：Sample19、Castillo24、Ogden19、Cao21、UTR-LM、mRNA2vec、EDL(Amini NeurIPS20)、COM(Trabucco ICML21)、Design-Bench、ESM2、conformal 基础（Vovk05/Papadopoulos02/Lei18/Angelopoulos21）、RCPS(Bates23)/LTT(Angelopoulos21)/CRC(Angelopoulos22)、Barber21/23、Tibshirani19、各 GEO/bioRxiv 数据面。**缺口**：2024–2026 生物 conformal 选择、trust/fallback conformal 部署、选择性 conformal 证书、预算感知选择评价、tail 可靠性现象、conformal 排序、conformal 生物分子设计奠基作（Fannjiang PNAS22）等均未引。

---

## 2. 检索覆盖汇总（三册渠道/轮次/确认纪律）

| 册 | 独立渠道 | 轮次/检索式 | 确认纪律 | 主要限制 |
|---|---|---|---|---|
| A | arXiv API+abs 页、OpenReview search、Europe PMC REST（bioRxiv PPR 替代）、Crossref | 5 轮、4 渠道、>40 式 | Tier 1 全部完整摘要确认；Tier 2 多数摘要片段，个别仅题录已标注 | 内置浏览器不可用；bioRxiv 网页 403；S2 全程 429；Scholar 未查 |
| B | arXiv API、Europe PMC、bioRxiv API+JATS 全文、Crossref、OpenReview、S2（部分） | 3 轮（含 submittedDate 降序补扫 5 式）；Decision benchmarking 取 JATS 全文 68k 字符关键词扫描 | 所有命中读摘要/页面确认 | Scholar 403；S2 严重限流；bioRxiv 网页 429；付费墙仅摘要 |
| C | arXiv API（7 批）、OpenReview（3 批）、Crossref posted-content（3 批，含新前缀 10.64898）、bioRxiv/chemRxiv 内容页直读、S2（1 批） | 3 遍 + venue 核验（arXiv Comments/JRef + OR venue 字段） | 核心比对篇全文摘要；外围排除篇片段（200–300 字符）已标注 | bioRxiv 搜索 Cloudflare 盾；S2 仅 1 查询成功；MechAInistic/RNA-ligand 全文页曾 429；Scholar 未查 |

**合并覆盖**：6 类独立渠道交叉（arXiv / OpenReview / Europe PMC / Crossref / bioRxiv API+JATS+内容页 / S2 部分），三册各自 ≥3 遍交叉检索式，命中收敛。**共同盲区**：Google Scholar 全量、PMLR/DBLP 专门 proceedings（MLCB/RECOMB/AISTATS/COLT）、bioRxiv 站内搜索排序、非英文文献、在审盲审全文（§10）。

---

## 3. 统一逐篇比对表（跨册去重）

**去重与编号规则**：
- 统一编号 M-01…M-109；每条注明来源册原编号（A=T1/T2-x，B=A/B-x 或 §5，C=§3.A–E 行号）。
- **真跨册重复条目已合并**（完整映射见 §4）：Functional protein mining（A T1-3 + C D3）、PPI-Caliper（A T1-11 + C D2）、crBH（A T1-5 + C D8）、Abstention Spends（A T2-1 + B A7）、PGPI（A T2-7 + C D4）、Confidence on the Focal（A T1-17 + C D9）、TCR-pMHC Calibrated Abstention（A T2-8 + B §5）、R2P（A T2-9 + C D6）、Safe Model Routing＝Proactive Routing（C C3 + B §5，同作者同方法双题录）、ConfDock/质谱检索（A T2-22/23 + C D10 提及）。
- **任务提示的潜在重复中，Pricing Audits / BSDS / scaffold-shift benchmark 经 grep 核实为 A 册独有**（B/C 无条目），无需去重，按单册条目收录；Fidelity Regret / Decision benchmarking 为 B 册独有。
- **preempt 等级**（沿用 C 册定义并扩展）：`安全`（域/方法/estimand 均不同）；`概念重叠`（共享高层动机）；`组件邻近`（个别机制与我方某组件重叠，需重点 delta）；`同域邻近`（同一生物表面/proxy 家族，最仔细 delta）；`现象级抢占宽口径`（不抢 headline 但抢占某宽口径子主张，须收窄）。**所有条目均不整体 preempt headline**。
- 优先级统一仲裁规则见 §6.0；完整题录（URL/venue/日期/状态标注）见 §6，本表只给短题录与 delta。

### 3.1 P0 重点逐篇 delta（12 篇，必引；详 delta 转录自三册）

#### M-01 Fannjiang et al., Conformal Prediction Under Feedback Covariate Shift for Biomolecular Design（PNAS 2022）〔A T1-8〕
- **做了什么**：生物分子设计迭代协议（训练→模型输出选下一批数据）致 feedback covariate shift；构造考虑该依赖的预测置信集，有限样本保证对任意预测算法成立；以蛋白 fitness 预测为用例，用于选择"高预测 fitness vs 低预测不确定性"可接受权衡的设计算法。
- **delta**：有"选择设计算法"雏形（≈trust/fallback），但基于预测不确定性置信集，非 dev tail-recall∧regret 双条件 + 退化审计 + abstain 预注册门控；置信集＝预测值覆盖，非 top-t 精英覆盖 + 机会损失；无等预算 BoN functional regret/tie-robust/多表面；feedback shift ≈ 我方 C2 组成漂移关切，但用反馈移位置信集而非簇交换性 C0–C3 审计。
- **preempt**：不 preempt（2022 奠基作）。**但 conformal×生物分子设计必引奠基文献，当前完全未引＝显著缺口**。
- **引用位置**：Related work conformal 生物设计段首要引用。

#### M-02 Boger, …, Angelopoulos, Jordan, Doudna, Functional protein mining with conformal guarantees（Nat Commun 2025）〔A T1-3 + C D3〕
- **做了什么**：conformal prediction 为蛋白搜索/同源检测/酶分类提供统计保证（用户指定风险如 FDR）+ 校准功能概率；无需训练新模型达 SOTA 酶分类；为结构比对预过滤蛋白。
- **delta**：对单一搜索模型包 conformal FDR/校准概率做功能注释/检索，非 trust/fallback/abstain 部署门控；保证＝FDR/风险控制分类检索（RCPS/LTT 风格），非 top-t 精英覆盖 + 机会损失证书；无 post-selection 两臂修正/分数秩/退化审计/functional regret/多表面。作者含 RCPS/CRC/LTT 作者 Angelopoulos，与我方 C3 理论同源。
- **preempt**：不整体 preempt。**但抢占"conformal 保证用于蛋白选择/挖掘"**（2024 预印本/2025 Nat Commun，高可见度）。禁主张"首个 conformal 蛋白选择保证"。
- **引用位置**：Related work 生物 conformal 选择段；引 Nat Commun 发表版（bioRxiv 2024 为预印本）。

#### M-03 Jin, …, Leskovec, Candès, TxConformal（bioRxiv 2026-04-30）〔A T1-1〕
- **做了什么**：conformal selection 控制 AI 打分短名单 FDR；平衡 AI 模型隐表示校正分布移位；置信度量可解释为 p-value + 多重检验；6 真实任务（含突变移位下选择稳定蛋白结构，FDR 10% 时比基线多识别~10×蛋白、回收>90% 有价值候选；组合遗传扰动假阳性减半）；**前瞻固定预算虚拟筛选抗生素发现 campaign**，预测假阳性与实验吻合。
- **delta**：对候选短名单的 FDR 选择（单一打分器→选/不选），非 per-surface 三门部署决策；误差准则＝FDR/假阳性，非 top-t 精英边际覆盖 + 机会损失；无 α/2 两臂修正/分数秩/cap-to-∞/退化审计；有前瞻固定预算（比我方 analysis-prospective 更强的前瞻证据），但估计量＝假阳性率/实验吻合，非等预算 BoN functional regret + cluster bootstrap + tie-robust；蛋白面是结构稳定性 under mutant shift，非功能 assay 选择价值；无多生物表面。
- **preempt**：不整体 preempt。**但抢占"conformal 用于治疗发现选择 + 分布移位 + 蛋白 + 前瞻固定预算验证"**（Candès/Leskovec 高可见度）。禁主张"首个 conformal 生物选择/首个前瞻固定预算 conformal 筛选"。
- **引用位置**：Related work 生物 conformal 选择段首要引用 + 区分（FDR 选择 vs 部署门控；稳定性 vs 功能选择价值）。

#### M-04 Jung et al., Risk-Controlled DFT Selection for Machine-Learned Interatomic Potentials（arXiv 2026-10-14）〔A T1-2〕
- **做了什么**：材料发现中 MLIP（廉价 surrogate）近似 DFT（昂贵 oracle），误差跨构型数量级变化→"何时信任 MLIP、何时回退 DFT"框为 risk-controlled selection，用 CRC 解；轻量预测器从几何描述符估 MLIP-DFT 分歧分数，CRC 校准成选择阈值，使未选构型 MLIP 误差≤α 比例；8 个 dataset-MLIP 对上比 committee 基线少路由 7%/14% 构型到 DFT。
- **delta**：**概念最接近的 trust/fallback conformal 部署**。但 (a) fallback＝昂贵 oracle（DFT）本身，我方 fallback＝train-only 廉价加性模型（非 oracle）；(b) per-configuration 路由到 DFT 标注（主动标注/selective oracle query），我方 per-deployment-surface 固定池 BoN 选择臂决策；(c) 域＝材料，非生物序列；CRC risk-first（单调损失），非 coverage-first 精英覆盖 + 机会损失；无 post-selection 两臂修正/分数秩/退化审计/functional regret/多表面。
- **preempt**：不整体 preempt。**但抢占"conformal risk-controlled 信任廉价 surrogate/回退昂贵 oracle 的科学发现部署决策"**（材料，2026-10）。最接近 RGS trust/fallback 框架的跨域工作，审稿人极可能 raised。
- **引用位置**：Related work trust/fallback 部署段；明确区分 fallback＝廉价加性模型非 oracle、per-surface 固定池 BoN 非 per-config oracle 路由、coverage-first 非 risk-first。

#### M-05 Flynn, Fidelity Regret: Measuring Simulator Misspecification in Verifiable Design（arXiv 2026-11-17）〔B A1〕
- **做了什么**：遗传回路设计中拓扑验证器只确认合法回路、物理性能排序需模拟器；定义 fidelity regret＝廉价模拟器选择设计相对参考的 simple regret，在 21,362 个设计组合子空间（5 实测 gate 库×3 物种，72 cells）测量；均值归一化 regret 0.369，仅 6 cells 零 regret；regret 强依赖参考轴（同一酵母库 cytometry quality 0.113 vs growth burden 0.801）；拓扑验证把所有合法 gate 赋值并列（tie），oracle whitelist 保留≥25% 设计空间仍在 30/52 cells 留正 regret；匹配 modeled-cost 预算下固定规则花 α=0.34 预算对廉价模拟器 top 设计用参考重打分，均值超额 regret 0.016（cheap-only 0.305、reference-only 0.034），330/360 cells 改善。
- **delta**：B1≈"满足 verifier/proxy 却在真实目标上差"＝proxy–function gap 广义表述，但我方命名并落到 mRNA/蛋白/AAV 具体失效机制；B2≈simple regret＋匹配预算，但我方是 BoN-B=16 vs RandomN 配对 + 相对 regret 降低 + cluster bootstrap + 显著/实质双门槛，对方是单设计 simple regret per-cell 归一化，无 BoN-vs-RandomN 等预算配对/cluster bootstrap/10% 实质锚；B3≈验证器并列致选择由排序键决定，但我方有退化检测器 + 三口径 tie-robust + keyed jitter 扰动守卫 + 可复现≠有效（RBM20 三实现逐位一致仍崩塌）的系统审计，对方未做；B4∅ 无 tail-recall↔收益关联；B5≈多库×多物种（72 cells）但限遗传回路 DNA 组合子空间，我方跨模态 17+1 面；B6∅；方法层无 dev 双条件门控/三门部署/conformal 证书/预注册证伪。
- **preempt**：不抢 headline。**但部分抢先"首次在生物设计中测量 proxy 选择 regret gap + 并列伪影 + 多表面 + 预算感知补救"**（2026-11-17 早于本稿）。**不得主张首次发现/首次测量该现象**。B 侧现象+评估组合最接近先行工作。
- **引用位置**：§1.1 未引证句补引 + Related work 现象/评估段；明确我方增量＝可部署门控+证书+tie-robust+跨模态固定池 BoN-vs-RandomN 等预算协议+预注册证伪。

#### M-06 Ding, …, Wang, Decision benchmarking reveals when protein foundation models add experimental value（bioRxiv 2026-10-20）〔B A2〕
- **做了什么**（JATS 全文 68k 字符确认）：跨 217 ProteinGym assay、2.47M 变体、95 预测器的 decision benchmarking，matched cost 下评估模型与测量是否改善决策；零样本精度（absolute Spearman）校准后解释发现变异<1/5；零样本相关与校准 top-1% recall Pearson r=0.44；calibrated priors 在 20–100 测量预算超过 budget-matched additivity，但随组分测量累积优势收窄；measured additivity 在 50–100 测量后于 top-variant discovery 反超零样本（global ranking 约 500）；指标含 top-20 enrichment of measured top-1%、discovery rate、shortfall（best measured 距 pool max＝regret 类量）、rank gap、recall；targeted selection minus random sampling on shared holdouts + 95% assay-bootstrap CI；deterministic shared splits；evidence hierarchy（四序贯证据检查、固定优先级）给 assay 级起始策略推荐，fallback 为 additive/low-data 监督模型；real vs random routing 置换检验（10,000 次）；leave-one-protein 阈值重估保留 216/217；2,000 次 protein-clustered 扰动 retention 0.877–0.963。全文无 regret/conformal/abstain/best-of/degenerate/one-hot/UTR/AAV/mRNA 字样。
- **delta**：B1≈精度≠选择价值在蛋白多 assay 已记录；B2≈matched-cost/selection-vs-random/assay-bootstrap/shortfall，但我方是固定池 BoN-B=16 vs RandomN 配对 functional regret + cluster bootstrap（pool/gene/position/tile）+ 双门槛，对方是序贯测量/主动学习语境，shortfall 是 best-measured 距 pool-max，非 BoN-B 选择 regret 等预算配对估计量；B3∅ 无退化/id 伪影/扰动守卫（其 protein-clustered 扰动是 routing 稳健性，非 score-jitter tie 守卫）；B4≈零样本相关↔top-1% recall（r=0.44），我方 tail-recall↔BoN 收益（ρ=0.879/0.927）+ 非优越证伪；B5≈蛋白 DMS 217 assay 但仅蛋白，我方跨模态；B6∅；门控≈evidence-hierarchy routing＋additive fallback ≈ trust-proxy/fallback 思路，但为基准衍生固定优先级推荐图（benchmark-level），非部署决策层、无证书、无弃权、无预注册 dev 双条件。
- **preempt**：不抢 headline。**部分抢先"精度≠选择 + matched-cost 决策基准 + proxy-vs-additive routing"在蛋白 DMS**（2026-10-20 早于本稿）。评估口径侧最接近已发预印本。
- **引用位置**：§1.1 补引 + Related work 评估口径段；区分"序贯测量 matched-cost decision benchmarking（蛋白）"vs 我方"固定池等预算 BoN functional-regret 部署门控 + 证书（跨模态）"。

#### M-07 Nagarsekar et al., A Generalisation Signal Need Not Be a Model-Selection Signal（arXiv 2026-09-30）〔B A3〕
- **做了什么**：计算生物学模型选择常用训练域内验证、部署在域外；测试 Hessian 范数启发 forward-only proxy 及常见 Hessian 度量，跨分子性质/蛋白 fitness/药物响应给候选模型排序；几何度量并不随验证 Spearman 恶化而更有用；proxy 仍与泛化 gap 相关，但不能可靠识别部署最优模型；曲率界不保跨模型排序，低几何分甚至偏好 collapsed predictors。
- **delta**：B1≈泛化/精度信号≠选择信号；B3≈collapsed/degenerate predictors 被偏好；但对方 proxy 是 Hessian 几何泛化代理、决策是跨 shift 模型选择，非序列-功能 surrogate 的 BoN 候选选择；B2/B4/B5/B6∅。
- **preempt**：不抢先（不同 estimand 与决策对象）。但"精度/泛化≠选择 + collapsed predictor"现象已被记录，我方 Failure 1/2 不得写成首次发现。
- **引用位置**：Related work 现象段（现象相邻先行）。

#### M-08 Malekpouri & Lotfi, What Conformal Selection Can Certify in CRISPR Off-Target Design（arXiv 2026-11-11）〔B A4，B 标注移交 A〕
- **做了什么**：质疑 conformal selection 作为 ML CRISPR guide 设计安全层的证书可达性；算术约束：conformal p-value 下限 1/(cohort+1)，BH 选择认证单候选需 cohort≥pool/错误率；公共 cohort 仅 10 条验证 guide，2000 池@10% 需 20000→>96% splits 接受集为空；CIRCLE-seq 文件 10 guides 挂在 80 个 on-target 字符串下，按 sequence 列分组 CV 致 train/test 同 guide（leakage），纠正后 pair-level 判别与 per-guide fidelity 崩塌；去泄漏后训练-free 位置权重分与近匹配基因组位点裸计数不被训练 oracle 击败（free baselines）；给出纠正协议、新模型须击败的基线、认证管线所需 cohort 规模。
- **delta**：B2≈calibration hygiene/leakage 审计、free baseline 对照；证书可行性算术 ≈ 我方 feasibility cap C(n,k)≥1/α_arm 精神；但对方是 FDR conformal selection（二分类 off-target），我方是 coverage-first top-t 精英覆盖证书 + 两臂 Bonferroni 后选择修正；B1/B3/B4/B5/B6∅；无 trust/fallback/abstain 门控。
- **preempt**：不抢 B 侧 headline；A 侧强相邻（conformal 证书可行性 + leakage + free baselines）。
- **引用位置**：我方 calibration-hygiene 消融（3/7→5/7）与 one-hot ridge free baseline 须引此为相邻先行；CTC feasibility cap 须与其 cohort 算术区分。

#### M-09 Yamaguchi, Mori, Inoue, Distribution-Constrained Optimization for Reliable ML-Guided 5′UTR Sequence Design（bioRxiv 2026-08-07）〔C D1〕
- **做了什么**：**同域 MRL/5′UTR proxy**：GA 优化对 offline 模型 reward hacking/OOD exploitation；比较 KNN 嵌入距离 vs pseudo-perplexity OOD 分数（核苷酸小词表 PPPL 失效、KNN 有效）；KNN 硬约束 trust region 保候选在训练分布内；无约束 72–96% 候选出 trust region；硬约束较 post-hoc 过滤多 ~4.3× 低风险可选候选；明确"reliable＝保持在已验证训练分布内，非实测性能保证"。
- **delta**：**同一生物表面（5′UTR/MRL）、同一 proxy 家族，必须最仔细 delta**。他们是生成式 GA 的 OOD trust-region 约束（防 reward hacking），我方是固定池 frozen proxy 部署门控（trust/fallback/abstain）；无 dev tail-recall+regret 双条件/conformal top-t 证书/α/2 Bonferroni/分数秩/退化 id 审计/tie-robust/弃权正决策/等预算 BoN functional regret/多表面；其 OOD 约束与我方 MBO 不可比实证（池外候选无 measured regret）一致互补。
- **preempt**：**同域邻近**（同表面可靠性，机制/estimand 不同）；headline 安全但必引 + 重点 delta。
- **引用位置**：Related work 同域生物序列可靠性段（新增）；与 PGPI（M-48）并列。

#### M-10 crBH: Conformal Top-k Selection with False Discovery Rate Control（ICLR 2027 在投）〔A T1-5 + C D8〕
- **做了什么**：inductive top-k 选择以 FDR 为误差准则；明确处理"校准与测试秩在池规模不同时处于不同尺度"（rank-space mismatch）；exact rank projection 给校准项落入测试 top-k 外的概率；projected conformal statistics + null-proportion-adjusted BH step-up；刻画渐近 FDR/power；另给联合交换性下保守 certified 变体（精确有限样本）。
- **delta**：**概念相邻度极高**——其"校准/测试池规模不同→秩尺度失配→rank projection"与我方 C0 等大池理想化违反→分数秩 V=rank/n 修正是同一类问题的不同解。但 (a) 误差准则＝FDR，我方＝top-t 精英边际覆盖（非空交集）+ 机会损失；(b) rank projection + BH vs 分数秩 + 每臂 α/2 分位数 + cap-to-∞；(c) 选一个分数序子集 vs 两臂间选臂并给被选臂证书；(d) 域＝科学筛选/IR，无生物序列部署/退化/functional regret；(e) 渐近 FDR vs 我方有限样本边际覆盖。**机制级重叠，C 册标记最高优先 delta**。
- **preempt**：不整体 preempt。**但抢占"conformal top-k 选择中校准/测试秩尺度失配的修正"通用思路**（在投，2026-09，concurrent）。我方 C0/分数秩修正须与之区分，否则审稿人可能认为重叠。
- **引用位置**：C3/§12b C0 讨论处引并区分（coverage-first 精英覆盖 + 两臂门控 vs FDR rank projection）；注明 ICLR 2027 在投/concurrent。

#### M-11 Returned-Predictor Audit (RPA) for Early Model Selection（ICLR 2027 在投）〔C E1〕
- **做了什么**："total gain over random choice alone does not reveal what early selection contributes"；分离 usage（偏好强候选，固定 portfolio 即可达）vs matching（把候选分配到合适数据集）；return rule 决定比较；审计 PDE FM/LCBench/PD1：固定两模型对＝六模型池同返回态省 40% 训练；usage 解释 87% gain-over-random。
- **delta**：**弱基线（random）批判 + 固定 portfolio 强基线 + usage/matching 分解**与我方 gate_increment"显著胜 RandomN 弱基线≠价值""同时胜两盲 0/12 结构性""oracle 匹配"逻辑高度同构；其"先测小固定 portfolio 再归功自适应选择"≈ 我方"先 always-proxy/always-fallback 强基线再归功门控"。但域＝训练预算早期模型选择（PDE FM/学习曲线），非生物序列 proxy 部署；无 conformal top-t 证书/退化 id 审计/弃权/tail-recall+regret 双条件/等预算 BoN functional regret/cluster bootstrap/tie-robust。**评估纪律级同构，C 册标记最高优先 delta**。
- **preempt**：组件邻近（评估纪律级）；headline 安全。**必须引用+delta，否则弱基线批判/强基线审计 novelty 可能被质疑**。
- **引用位置**：评价协议/gate_increment 强基线审计处；注明在投/concurrent。

#### M-12 Auditing a Learned Admission Gate for Offline-to-Online Safe RL（ICLR 2027 在投）〔C E2〕
- **做了什么**：审计 BC-All 提议 vs BC-Safe fallback 间学习准入门；区分两认证目标（fixed-time split-conformal 控 immediate-cost proxy vs weighted order-statistic 界 marginal 下一轨迹事件）；54 公开 checkpoint 对全部 fail 冻结 joint completion–violation 准则 vs 预治疗 deployable rate-matched mixer；置换 stress test；0/54 qualified。
- **delta**：**双臂（proposal vs fallback）门 + conformal/order-statistic 证书 + 公开强对照失败 + 置换 stress test + 量词纪律**与我方 RGS 双臂门控+CTC 证书+gate_increment 强基线审计+tie-robust 扰动守卫**结构级同构**；其"门拒绝认证+无公开联合收益"负结果 ≈ 我方学习门控 LOO 负结果/GB1 负结果诚实披露。但域=offline-to-online safe RL（Safety-Gymnasium），非生物序列；estimand=轨迹 completion/violation，非等预算 BoN functional regret；无退化 id 并列审计/弃权正决策/多表面生物基准/tail-recall+regret 双条件。**结构级同构，C 册标记最高优先 delta**。
- **preempt**：组件邻近（结构级）；headline 安全。必须引用+delta（双臂+证书+对照失败结构最近）。
- **引用位置**：门控+证书+强基线审计 related work；注明在投/concurrent。### 3.2 P1 统一比对表（32 篇，强烈建议必引；delta 摘要转录自三册）

| 统一# | 工作（短题） | 来源册 | 主题 | 与我方主张 delta（摘要） | preempt | 备注 |
|---|---|---|---|---|---|---|
| M-13 | Joint Finite-Sample Certificate for Adaptive Selective Conformal Risk Control（Yu & Liu） | A T1-4 | 证书 | 单模型 per-instance 选择性预测（trust/abstain）联合证书（selected risk 上界+接受地板 p_min+utility 下界），自适应阈值选择下有效；接受地板≈我方可行性帽/弃权，自适应选择≈post-selection 关切；但 risk-first 非 coverage-first 精英覆盖，无分数秩/两臂 α/2/生物序列；域＝视觉 ImageNet/COCO | 组件邻近 | Neurocomputing 2027 已接收；arXiv 镜像 |
| M-14 | Certified by Abstention（CoT verifier 小校准预算） | A T1-6 | 证书/弃权 | validity by abstention（δ/P_fire）：罕发证书可"有效但每次用都错"；certification floor + BH conformal selection lattice 解释小预算弃权；best-of-n 针对 verifier 选择时错误超目标而经验失败频率仍<δ；与我方 C2 可行性帽/弃权代价/post-selection 精神最近；域＝LLM CoT，非生物 | 组件邻近 | AISTATS 2027 在投/concurrent |
| M-15 | Pricing Audits in Verifier-Guided Test-Time Scaling（Zhang Hanwen） | A T1-7 | 现象/预算 | PickScore–HPS 相关从全池 0.84 跌到 top 10% 的 0.32（range restriction）；API judge near-ties 仅 53.4% 与 target 一致；相关诊断 accept GSM8K/abstain ARC；共享生成-审计预算分离 ranking/allocation gains；现象级≈我方 tail 崩塌/退化关切，但域＝扩散图像+LLM 数学，无 conformal 证书/fallback 加性臂/退化审计/functional regret | 现象级抢占宽口径 | ACE 会议 2026-11-03；concurrent |
| M-16 | Budget-Sensitive Discovery Scoring（BSDS/DQS，Basu） | A T1-12 | 评价 | Lean 4 机器验证（20 定理）预算感知指标，λ 加权 FDR+γ 加权覆盖缺口，预算平均 DQS 防 cherry-pick；39 proposer（11 机制+14 zero-shot+14 few-shot LLM）MoleculeNet HIV/Tox21；明确声称"无原则性预算感知评价框架"gap；但为 proposer 评价指标（FDR+覆盖缺口），非配对 BoN−RandomN functional regret+tie-robust+cluster bootstrap；域＝小分子分类 | 抢占宽口径 | 我方 C4 须收窄 |
| M-17 | Conformal Selective Prediction with General Risk Control（SCoRE，Jin et al.） | A T1-16 | 选择性 | e-values+conformal+假设检验，任意 bounded 连续风险给二元 trust 决策有限样本误差控制；可扩展分布移位；应用药物发现/健康/LLM；per-instance 单模型 trust/abstain，非 per-surface 两臂门控；risk-first 非精英覆盖；无退化审计/dev 双条件 | 组件邻近 | 与 C2 弃权+C6 risk-first 最近 |
| M-18 | Confidence on the Focal: Selection-Conditional Coverage（Jin & Ren） | A T1-17 + C D9 | 后选择理论 | 条件于被给定程序选中的有限样本精确覆盖；容纳任意对校准单元置换不变的选择规则（top-K/优化/conformal p-value）；我方＝marginal 两臂 α/2 union bound（最简单两假设实例），语义不同（conditional-on-selected vs marginal-over-draw+被选臂证书）；须引以定位 | 组件邻近 | JRSS-B forthcoming（A 册）；OR 条目 venue 空（C 册）；双题录合并 |
| M-19 | ProtCOVER: Family-Aware Conformal for VEP on Unseen Families | A T1-9 | 生物 conformal | 同源家族（非单变异）为交换单元，家族级校准给新家族边际覆盖；density-ratio 条件校准适应描述符移位；低有效支撑可弃权（证明不优于随机弃权）；ProteinGym/ClinVar 预注册 ESM-1b；家族交换单元≈我方 C1，density-ratio≈C3 加权支撑（我方披露 8/17 面不支持）；但 per-variant 分类覆盖，非部署门控/精英覆盖/functional regret | 组件邻近 | bioRxiv 2026-11-16 concurrent |
| M-20 | From ΔΔG Prediction to Mutation Prioritization（ProbJanusDDG） | A T1-10 | 生物 conformal | 蛋白稳定性 conformal 区间；每蛋白等总权重校准（测量突变数不均）；区间全>0/全<0→方向调用，含 0→未决（弃权式）；外部低同源 S669L；50% 名义水平 34.2% 突变获方向调用、94.8% 符号准确；per-mutation 区间符号筛选，非部署臂门控；每蛋白等权≈我方簇加权 C3 | 组件邻近 | "calibrated gate for bio sequence selection"最接近 bioRxiv 之一；concurrent |
| M-21 | PPI-Caliper: Error-Controlled Discovery of Protein Interactions | A T1-11 + C D2 | 生物 conformal/现象 | PLM 预测 PPI，"强 benchmark 性能不保证可靠发现"；held-out 标签 conformal 校准按用户 FDR 选互作、不重训；5 物种/2 PLM/2 训练数据版本；移位下性能改善时阈值偏保守、恶化时可能失控；"可靠生物发现需校准与预测精度并评"；≈我方精度≠选择价值/跨研究失效，但 PPI 分类 FDR 非序列设计 BoN | 现象级抢占宽口径 | bioRxiv 2026-11-04 concurrent；跨册重复已合并 |
| M-22 | Scaffold-shift uncertainty calibration multi-target benchmark（Guo） | A T1-18 | 现象/评价 | 6 人蛋白靶标、20,327 ChEMBL 化合物、7731 scaffold、2 模型类、每靶 20 scaffold-disjoint 分区；raw 90% ensemble 仅 9.5–11.4% 覆盖；lower-confidence-bound 选择降平均活性 0.107 pActivity、降 top-decile hit rate 0.063、增假乐观；"边际校准、条件可靠性、决策效用是不同性质"；≈我方校准≠决策效用，但小分子活性非序列 BoN | 现象级抢占宽口径 | Comput Biol Chem 2026-08-31 已发表 |
| M-23 | Valid Stopping in Adaptive Generator-Verifier Loops（Hegazy et al.） | A T1-13 | CRC/生成循环 | generator-verifier 循环何时停止以控接受提案 FDR；index betting e-values + 非单调损失新 conformal risk control；合成+蛋白设计 benchmark；非单调损失扩展≈我方 RCPS 变体（CRC 需单调）；但生成循环 stopping（pool-external），非固定池部署门控 | 组件邻近 | arXiv 2026-10-05 concurrent |
| M-24 | Reliable Self-Evolution with Imperfect Proxy Rewards（CISE） | A T1-14 | proxy reward/ conformal | LLM 自演化搜索 imperfect proxy reward 致假阳性；条件 conformal 候选特异 reward 区间，接受当且仅当全落可行域；proxy 与 LLM 冻结；**GB1 蛋白序列优化**+3 材料任务，同候选生成预算 precision/真阳性最高；GB1 是我方表面之一，但其为生成搜索（pool-external），我方 MBO 不可比论证适用 | 组件邻近 | ICLR 2027 在投 concurrent；GB1 重叠须特别区分 |
| M-25 | ConfHit: Conformal Generative Design with Oracle Free Guarantees | A T1-15 | 生成认证 | 生成批次含≥1 hit 认证+精炼不削弱保证；weighted exchangeability 消除实验 oracle；multiple-sample density-ratio weighted conformal p-value；nested testing；生成批次 hit 认证（pool-external oracle-free），非固定池部署门控；weighted exchangeability≈我方 C3 关切 | 组件邻近 | ICLR 2026 已接收 |
| M-26 | A level is not a rank: quantile-to-index audit in 10 conformal libraries | A T2-5 | 软件审计 | level→rank 转换 bug；可行性地板 n<1/α−1 下 14 调用路径 5 个静默返回有限数（应返回无效）；直接对应我方 CTC v2 cap-to-∞ 修正+有限样本分位数——他们记录同类软件失效模式，我方证明+修正在 post-selection 两臂证书中 | 安全（软件审计非抢占） | 定位我方修正 addressing 已知失效类；concurrent |
| M-27 | Feedback-Calibrated Protein Optimization with Batch-Aligned Tail Arbitration（BATA） | B A5 | tail 校准/arbitration | 实验反馈自适应组合 prior-informed 与 task-specific 排序做下一批选择，校准聚焦 batch-aligned 高 fitness（tail）区域；GB1/PABP/TrpB，480 测量后 final best fitness 平均 task rank 1.67；tail 校准+predictor arbitration≈我方两臂，但主动学习下一批选择（序贯测量）非固定池部署门控；无 BoN-vs-RandomN/退化/证书/abstain | 组件邻近 | GB1 表面重合；arXiv 2026-09-29 |
| M-28 | Benchmark Averages Hide the Failures That Matter（ESM-2 量化，Shao） | B A6 | 现象/评价 | 6 数值精度配置 ESM-2（650M–15B）完整 ProteinGym（201 assay、2.41M 变体），paired bootstrap clustered on protein；任何配置均值相关变化<0.007，但 INT8 动态量化 3B 与 fp32 均值不可区分（p=0.34）却把单 assay ρ 从 0.591 打到 0.223；选择须按 worst-case 非 mean；量化大模型被小模型支配（18 组合仅 3 Pareto 最优全 650M）；均值掩盖失效+cluster bootstrap≈我方，但量化精度研究非 proxy 选择 regret | 概念重叠 | bioRxiv 2026-08-15 |
| M-29 | Abstention Spends Its Budget on Local Label Variance More Than on Novelty | A T2-1 + B A7 | 现象/校准卫生 | 分子 scaffold shift（lipophilicity/BBBP）conformal 校准+选择性预测审计；训练-scaffold 校准 PICP 0.841@0.90，novel-scaffold 恢复 0.904；弃权分追踪局部标签方差非新颖性（偏 Spearman 0.067/0.047）；固定 assay 预算下区间宽度/ensemble 方差门控从不改善 hit precision 超过点预测排序；exact conformal selection 训练-scaffold 校准超 FDR 目标（0.303@q=0.2）；≈我方不确定性门 8/8 坍缩/gated 仅 3/8 显著胜精神，但小分子非序列部署门控 | 现象级相邻 | 跨册重复已合并；A 册 P2/B 册 P1→统一 P1；concurrent |
| M-30 | A systematic analysis of regression models for protein engineering（Michael et al.） | B B6 | 现象溯源 | 不同评估准则可致截然不同结论（取决于 metric 与泛化定义）；回归样本偏倚可误导性能结论；强调校准不确定性；metric 选择改变结论蛋白工程先行；无等预算 functional regret/BoN/门控 | 概念重叠 | PLOS Comput Biol 2024 已发表 |
| M-31 | Benchmarking uncertainty quantification for protein engineering（Greenman et al.） | B B5 | 现象/UQ | FLIP 上 panel 深度学习 UQ 跨 shift 比 accuracy/calibration/coverage/width/rank corr；one-hot vs 预训练表征；回顾性 AL/BO；无单一最佳 UQ，不确定性采样常无法击败 greedy；≈我方不确定性门坍缩，但无 BoN functional regret/部署门控/证书/退化 | 概念重叠 | PLOS Comput Biol 2025 已发表 |
| M-32 | Evaluating virtual screening methods: early recognition（Truchon & Bayly，BEDROC） | B B7 | 现象溯源 | BEDROC 提出；全局 ROC/AUC 不反映顶部早富集；**全局精度≠顶部选择价值早在 2007 VS 已确立**；小分子 VS 非生物序列设计、无 regret/门控/证书 | 长期先行（现象） | 现象溯源必引 |
| M-33 | Activity-specific benchmarking of antimicrobial peptide predictors | B B1 | 现象/评价 | 10 配置×7 AMP 预测器×5 活性数据集，分类指标（MCC/F1/ROC）vs VS 早富集（BEDROC α=20/AUPRC/EF 0.5–10%），1:50 active:decoy×200 迭代，配对置换检验，嵌套 CV，CD-HIT 90% 冗余控制；无单一预测器普适优越，冗余控制后排序重排；分类精度≠选择/早富集价值在 AMP/VS 已记录 | 概念重叠 | J Cheminform 2026-11-23 concurrent |
| M-34 | Evidence-aware comparison of sequence-centric ML for antibody discovery | B B3 | 评估纪律 | 2020–2026.06 抗体 ML 结构化映射；四个框架审计显示 split units、recovery metrics、computational proxies、sequence novelty 改变 headline 解读；报告 checklist；评估纪律高度相邻，但综述映射非 functional-regret BoN 基准/门控方法 | 概念重叠 | Brief Bioinform 2026-07-01 |
| M-35 | Mitigating Goodhart's law in epitope-conditioned TCR generation | B B4 | Goodhart/生成 | TCR 生成 RL 后训练 surrogate binding 预测器易 Goodhart（reward 膨胀/分布漂移/生物不合理序列）；plug-and-play 奖励设计（生物先验+ensemble+max-margin/contrastive 特异性）抑制退化序列；Goodhart/proxy-reward gap 在生物序列生成已记录，但生成/RL 奖励设计非固定池选择评估/门控 | 概念重叠 | Bioinformatics 2026-08-01 |
| M-36 | Conformal Candidate Certification（CCC）for Offline MBO（Choi） | C D7 | conformal proxy 认证 | 离线 MBO 每候选附单侧 conformal 下界，超阈值才 advance；Gibbs-tilted proposal 自带 density ratio→weighted conformal；协变量漂移下有限样本边际下界有效性+近似 ratio TV 覆盖损失界；"conformal certificate for proxy"措辞最接近，但每候选阈值认证（生成 OOD 候选）非两臂固定池部署门控；无 α/2 后选择/top-t 精英覆盖/分数秩/退化/弃权/等预算 BoN regret；与我方 MBO 不可比实证互补 | 组件邻近 | TMLR under review + DEMO 2026 Poster；concurrent |
| M-37 | Threshold-Aware Conformal Routing（TACR） | C C4 | conformal 路由 | surrogate vs 全仿真路由：conformal 区间完全在阈值一侧→用 surrogate，相交→路由仿真；阈值感知目标学习输入依赖 scale；split-conformal 保边际覆盖+上界错误阈值决策概率；减少 14–75% 仿真委托；每输入标量阈值决策，非两臂固定池部署；无后选择/分数秩/退化/弃权/等预算 BoN regret | 组件邻近 | ICLR 2027 在投 concurrent |
| M-38 | A Deployment Audit of Release-Side Risk in Conformal Triage under Prevalence Shift | C C24 | 三决策/部署审计 | conformal triage 三动作 release/flag/defer；prevalence shift 下 release-side 泄漏审计；三角色分离；NSCLC 队列；三决策+部署审计+漂移≈我方 trust/fallback/abstain+交换性审计，但医疗 triage 每病例；无 tail-recall+regret 双条件/top-t 精英覆盖/退化 id 审计/等预算 BoN regret/生物多表面 | 组件邻近 | CoRR 2026 / OR |
| M-39 | PRIB Failure-Aware: From Plausibility to Reliability（蛋白设计闭环） | C E4 | 蛋白可靠性/预算 | 折叠稳定性为可靠性终点；固定预算测量选择=序贯学习；acquisition=bootstrap-ensemble disagreement+failure relevance scale-free rank aggregation；30000 MGnify Stability 冻结回顾 replay+ESM-2 ridge ensemble；8192 标签 low-stability recall 53.95% vs Random 27.62%/Uncertainty 27.55%；target-provenance audit；蛋白+固定预算+冻结 replay+provenance audit+tail recall 呼应，但主动测量选择非部署门控；单终点非多表面 | 组件邻近 | ICLR 2027 在投 concurrent |
| M-40 | Safe Model Routing / Proactive Routing（Uddin, Khider, Bauer） | C C3 + B §5 | conformal surrogate 门 | 每输入决定 surrogate 能否安全替代昂贵黑箱（容差 τ）；轻量 gate 分类器+Clopper-Pearson conformal 阈值保证 routed 输入违反率≤α（prob 1−δ）；形式分离概率校准与分布无关安全；35 OpenML；"conformal gate for surrogate deployment"措辞最接近，但每输入路由、表格域；无两臂 α/2 后选择/分数秩/退化/弃权/等预算 BoN regret/tail-recall 双条件/生物序列 | 组件邻近 | **同工作双题录合并**：OR=AISTATS 2026 workshop 版（Safe Model Routing），arXiv=Proactive Routing 版；B 册移交 A 核对 |
| M-41 | Flexible Routing via Uncertainty Decomposition（Peale et al.） | C C2 | 三决策+regret 理论 | 不确定性分解（不可约/可约）统一路由+弃权：低不确定→weak model，可约高→oracle，不可约高→abstain；regret 相对最优 router 的界；**trust(weak)/fallback(oracle)/abstain 三决策+regret 理论已存在**，但域＝分类（多标注）、每查询路由；不确定性分解≠tail-recall+regret 双条件/conformal top-t 证书；无退化/tie-robust/等预算 BoN/生物多表面 | 组件邻近（决策结构最近） | NeurIPS 2026 poster 已发表 |
| M-42 | GPU Forecasters: LMs as Selective Surrogates for Kernel Runtime Optimization | C C9 | 选择性 surrogate+等预算 | LLM 作选择性 GPU surrogate 预测 kernel 性能；"准确+选择性：知道何时可能错并委托 GPU"；评价预测准确/校准/有限 GPU 预算下恢复快 kernel 实用性；RL 改善置信校准；等预算基线对照；**selective surrogate+trust/defer+等预算评价概念最接近**，但域＝GPU kernel、委托对象=真机测量非加性 fallback；无 dev 双条件/conformal top-t/退化/弃权；等预算=GPU 测量预算下搜索效果非固定池 BoN functional regret | 组件邻近（概念最近） | arXiv 2026-05-29 |
| M-43 | KnowNo: Robots That Ask For Help（Ren et al.） | C C1 | agent+conformal+弃权 | conformal prediction 对齐 LLM planner 不确定性，统计保证任务完成+最小化人类求助；多步规划弃权；**LLM agent+conformal+弃权组合先例**，但域＝机器人任务规划；弃权=预测集不唯一时求助，非"无臂有信号→不部署"；每步预测集覆盖≠被选臂 top-t 边际覆盖证书；无 dev 双条件/退化/等预算 BoN regret/生物多表面 | 组件邻近（组合先例） | CoRL 2023 Oral 已发表 |
| M-44 | Black-Box Reliability Certification for AI Agents（Mouzouni） | C C5 | conformal 秩+弃权 | 黑箱 AI 系统每任务一个 reliability level；K 次采样答案按频率秩排序；split-conformal 校准秩→有限样本分布无关保证（coverage-or-abstain）；v2 修正证明、弃权/silent-miss 率、Clopper-Pearson 下界；**conformal 秩校准+coverage-or-abstain 机制与 CTC 邻近**，但对象=agent 答案非生物 proxy 选择；频率秩≠精英分数秩 V=rank/n；无两臂 α/2 后选择/退化/tail-recall+regret/等预算 BoN regret | 组件邻近（机制邻近） | arXiv 2026-02-24，v2 2026-11-29 |

### 3.3 P2 统一比对表（42 篇，建议选引；一行 delta）

| 统一# | 工作（短题） | 来源册 | 主题 | delta（一句话） | preempt | 备注 |
|---|---|---|---|---|---|---|
| M-45 | A Quiet Failure in Calibrated Virtual Screening | A T2-2 | 现象 | 不平衡药物发现 marginal conformal 达全局 90% 但少数类覆盖崩至 4.2–64.8%；Mondrian 修复；弃权翻转筛选效用；≈marginal reassuring 但 tail/少数暴露 | 概念重叠 | arXiv 2026-07-07 |
| M-46 | Conformal Selection for Compound Screening（Bai, …, Svetnik, … Yang） | A T2-3 | 生物 conformal | conformal p-value/分子+多重检验阈值，FDR/假遗漏率控制更高 power；小分子筛选非序列部署门控 | 安全 | JCIM 2025-12-09；与 OptCS（M-80）同团队族但不同篇 |
| M-47 | CompCRC: Compositional Conformal Risk Control for Multi-Stage LLM Cascades | A T2-4 | trust/fallback 级联 | 冻结候选预算分配+阈值→独立数据选→held-out 认证；条件交换性下有限样本边际 accepted-error risk≤全局预算；freeze-select-certify 纪律≈我方，但 LLM QA 级联（fallback=更贵模型）非生物固定池 | 概念重叠 | arXiv 2026-11-08 concurrent |
| M-48 | PGPI: Preference-Graph Policy Improvement for Noisy Biological Sequence Design | A T2-7 + C D4 | 生物序列 gate | confidence-gated 局部改进图学序列编辑策略；校准 confidence gate 界误向边期望比例；7 fitness landscape+4 噪声模型；"calibrated/confidence gate+生物序列设计"措辞最近 C1，但编辑策略学习（生成/迭代）非固定池部署门控 | 组件邻近 | NeurIPS 2026 Workshops；跨册重复已合并 |
| M-49 | Calibrated Abstention for Reliable TCR–pMHC Binding Prediction under Epitope Shift | A T2-8 + B §5 | 生物选择性 | 温度缩放+conformal 弃权有限样本覆盖；epitope-held-out split；per-instance 结合分类弃权非部署臂门控 | 概念重叠 | arXiv 2026-04-14；跨册重复已合并 |
| M-50 | Transductive Conformal Inference for Full Ranking（Fermanian et al.） | A T2-10 | conformal 排序 | n+m 项黑箱排序，已知 n 项相对真秩，给 m 新项秩 distribution-free 预测集+假覆盖比例控制；秩预测集非 top-t 精英覆盖门控证书 | 安全 | NeurIPS 2025 |
| M-51 | Bayesian Optimization with Conformal Prediction Sets（Stanton et al.） | A T2-13 | conformal 选择奠基 | conformal BO 把查询导向预测有保证有效区域；BO 查询选择非固定池部署门控 | 安全 | AISTATS 2023（PMLR v206） |
| M-52 | Conformal Tradeoffs: Operational Profiles Beyond Coverage（Zwart et al.） | A T2-14 | 覆盖≠部署价值 | 部署面向 KPI（commitment frequency/deferral/decisive error）非覆盖决定；Small-Sample Beta Correction 给 calibration-conditional PAC 语义；分子毒性/溶解度案例；二元 split conformal 部署 KPI 非两臂门控 | 概念重叠 | arXiv 2026-02-20 |
| M-53 | ProteinGym（Notin et al.） | B B10 | 基准背景 | 蛋白 fitness/设计大规模基准（Spearman/NDCG/top-recall）；无等预算 BoN functional regret/门控/证书/跨模态 | 安全 | NeurIPS 2023 D&B |
| M-54 | RNAGym（Arora et al.） | B B11 | 基准背景 | RNA fitness/二级/三级结构基准，70 标准化 DMS assay>1M 突变、901k 化学映射、215 PDB；我方 mRNA UTR 翻译效率面非 RNA fitness DMS | 安全 | bioRxiv 2025-06-17 |
| M-55 | Fit4Function（Eid et al.） | B B12 | 基准背景 | 均匀采样 capsid 库+可复现筛选训练 6 模型，多性状设计，88% 库变体验证，跨物种预测；设计/工程非评估协议/门控；我方 AAV 面用 Ogden19/Bryant21 数据 | 安全 | Nat Commun 2024-08-04 |
| M-56 | δ-Conservative Search（Kim et al.） | B B13 | 保守 MBO | proxy OOD misspecification；δ-保守搜索限探索到可靠区，按 proxy 不确定性自适应 δ；DNA/RNA/蛋白/肽；搜索/训练方法非部署门控/评估协议 | 安全 | arXiv 2410.04461v2 |
| M-57 | Bidirectional Learning for Offline Model-based Biological Sequence Design（Chen et al.） | B B14 | 离线 MBO | 预训练 LM+线性头 proxy，双向学习+bi-level 平衡；离线 MBO 先行，无等预算 functional regret/门控/证书 | 安全 | ICML 2023 |
| M-58 | ProteinGym Framework（PGF，van der Flier et al.） | B B15 | 基准基础设施 | 标准化 VEP 数据集/模型接口/评估协议；示例实验测监督模型识别超训练集性质变体能力；无 BoN functional regret/门控 | 安全 | bioRxiv 2026-11-27 concurrent |
| M-59 | PG-LLM（Arora et al.） | B B16 | 排序基准 | 276 变体优先任务（217 ProteinGym+59 时间 held-out），13 LLM vs 95 预测器同指标 Spearman；时间 held-out 控污染；Spearman 非 functional regret | 安全 | bioRxiv 2026-07-28 |
| M-60 | How to Spend Your Oracle Budget（Kalisz et al.） | B B17 | 预算感知 BoN | oracle 预算感知 guidance 基准：FK-steering/DPO/Best K-of-N/O3，2 蛋白靶点，无单一方法跨预算/oracle 普适支配；蛋白结构预测非序列-功能选择 regret | 概念重叠 | arXiv 2608.12192 |
| M-61 | FolDE（Roberts et al.） | B B18 | AL discovery | ALDE 最大化 campaign 末成功；naturalness warm-start+constant-liar batch；20 靶点 top-10% 多 23%（p=0.005）、top-1% likelihood +55%；序贯 AL 非固定池 BoN regret | 安全 | arXiv 2510.24053 |
| M-62 | Foundation models on human 3'UTR sequences（Vilov & Heinig） | B B19 | UTR 评估 | 3'UTR 专属 FM vs 全基因组 FM，下游 RBP motif/功能变体/MPRA 表达/mRNA 半衰期；3'UTR 非 5'UTR MRL，无 regret/门控 | 安全 | NAR 2025-09-01 |
| M-63 | HydraFlow（Lee et al.） | B B20 | 5'UTR 设计评估 | 共享离散流平台比较 3 CFG+3 predictor-guided 机制，2D 闭式基准+MPRA（MRL/MFE），exact-posterior 诊断，Wasserstein-1 分布保真；分布保真非选择 functional regret | 安全 | arXiv 2612.03343（2026-12-02 极新 concurrent） |
| M-64 | VenusREM-Harness（Tan et al.） | B B21 | fitness harness | 模型无关 training-free 检索增强 mutation harness，不确定性融合 MSA 证据+gated 背景校正+score shrinkage；1211 assay/3.1M 变体，Spearman 平均+0.073；"gated"是分数校正非部署门控 | 安全 | arXiv 2609.34654v2 |
| M-65 | GraphFLA（Huang et al.） | B B22 | 景观基准 | fitness 景观地形 20 特征，跨 ProteinGym/RNAGym/CIS-BP 5300+ 景观，释 155 组合完整经验景观；地形特征非 functional regret/门控 | 安全 | arXiv 2510.24826 |
| M-66 | Decision-Centric Benchmark of Enrichment and Potency Ranking（Lai & Huang） | B B2 | 现象/docking | 同一分数同一化合物跨 5 CNS 靶点同时评 enrichment 与 potency ranking；ranking 几乎为零（中位 ρ=0.020）且多种纠正不恢复；enrichment 强基准依赖（decoy 匹配后 ΔAUC +0.153→≤0.05）；enrichment≠potency ranking 相邻，小分子 docking 非序列设计 | 概念重叠 | IJMS 2026-10-28 |
| M-67 | Deep Learning for VS: Five Reasons to Use ROC Cost Functions（Golkov et al.） | B B8 | VS 早富集 | 主张直接优化 ROC/logAUC 促早富集；VS 早富集先行族，非序列设计 regret/门控 | 安全 | arXiv 2007.07029 |
| M-68 | Inference for Hit Enrichment Curves（Ash & Hughes-Oliver） | B B9 | 富集推断 | 富集曲线跨 testing fraction 与跨算法相关、点wise CI/simultaneous confidence bands、EmProc；统计推断相邻非 BoN functional regret/cluster bootstrap 部署门控 | 安全 | arXiv 1912.09526 |
| M-69 | Budget-Constrained Compound Library Prioritization（Liang） | B B23 | 预算+conformal | 固定 Top-k 预算风险感知库压缩，2D activity proxy+split-conformal 区间+泄漏审计+EF@1%/Hit@10 decision-layer replay；小分子库非生物序列 BoN regret、无部署门控/证书 | 概念重叠 | arXiv 2606.26624 |
| M-70 | MarginTrace: Validating Near-Tie Model-Selection Reversals | C E3 | tie 反转证书 | 公开排行榜 sub-point margin 决定模型选择；decision-certificate 规范（固定 eligible model-pair family+registered hidden-substitution+disjoint pilot 校准+family-wise inference+独立 recurrence）；near-tie 反转证书+预注册哲学邻近，域＝LLM 排行榜；**desk-rejected（弱先例）** | 组件邻近 | ICLR 2027 Desk Rejected；可选引，须注明状态 |
| M-71 | Reject-to-Protect（R2P） | A T2-9 + C D6 | 选择性分子 | 决策感知对抗训练直接优化 prediction–acceptance 组合策略；unsafe acceptance/over-rejection；target-coverage 约束；9 MoleculeNet；accept-defer 训练时决策感知非部署门控；防泄漏纪律呼应 | 组件邻近 | ICLR 2027 在投；跨册重复已合并 |
| M-72 | Selective Classification via Label Trajectory Instability（LTI） | C D5 | 选择性分子 | 单训练轨迹 checkpoint 预测不稳定性→可靠性排名→分子选择性预测弃权；MoleculeNet BBBP/Tox21；每输入弃权非表面级部署门控 | 安全 | BHI 2026 |
| M-73 | When Simulation Bias Breaks Conformal Coverage | C D11 | 交换性边界 | DFT 标签校准/实验标签部署→交换性失效→split conformal 覆盖崩塌（形成焓/带隙，RF）；≈我方 C0–C3/组成漂移边界，域＝材料 | 概念重叠 | AI4Mat-NeurIPS-2026 |
| M-74 | Effects of sequence splitting and negative-set selection on AMP prediction | C D12 | split 泄漏 | DRAMP 5.0 审计：random split MCC 0.932 vs cluster-disjoint 0.718（差 0.214）；冻结 ESM-2 分类器；cluster-disjoint vs random split 泄漏 inflation≈我方 cluster split/校准卫生 | 概念重叠 | bioRxiv 2026-11-23 concurrent |
| M-75 | TadABench-1M | C D15 | OOD 基准 | 湿实验蛋白 OOD 基准（进化深度/测量一致性）；可引为多表面/OOD 评价背景（与我方 2026 外部面/cluster split 对照） | 安全 | NeurIPS2025-AI4Science Spotlight / ICLR 2026 submission |
| M-76 | Antibody DomainBed | C E8 | OOD 基准 | 治疗蛋白设计 OOD 泛化基准；蛋白 OOD 背景 | 安全 | arXiv 2407.21028 |
| M-77 | AssayBench（De Brouwer et al.） | C A36 | 预测基准 | assay 级虚拟细胞基准（1920 公开扰动 screen），表型预测；生物预测评估背景，与我方多表面功能评价对照 | 安全 | arXiv 2605.10876 |
| M-78 | mRNA-GPT（Li et al.） | C B8 | mRNA FM | 生成式全长 mRNA 设计 FM（30M 自然 mRNA 预训练）；PPO+oracle reward 联合优化 5′UTR/CDS/3′UTR；Pareto 多目标；生成 FM 无门控；oracle reward=计算 oracle 非实测 functional regret；与已引 UTR-LM/mRNA2vec/mRNAutilus 同族新相邻 | 安全 | bioRxiv 2026-04-02 |
| M-79 | Retrieval and competition: how a protein foundation model starts a protein（Jedryszek & Crook） | C B2 | FM 默认电路 | ESM2-8M 预测起始甲硫氨酸不是检测而是检索位置先验默认；真 N 端非 Met 时仍预测 Met；"匹配统计平均、在生物学偏离处失效"；**与我方退化预测器/平均≠选择价值主题强呼应**（机制可解释性 vs 门控） | 组件邻近（主题佐证） | arXiv 2605.16331 |
| M-80 | Optimized Conformal Selection（OptCS，Bai & Jin） | B §5 | 后选择 FDR | data-dependent score 构建后 valid conformal p-value+有限样本 FDR；drug discovery/LLM；后选择有效性与 CTC Bonferroni 后选择修正相邻 | 组件邻近 | arXiv 2411.17983；B 册移交 A |
| M-81 | RankCert（Kadir） | B §5 | equal-budget 认证 | equal-budget 8 辅导策略认证，多准则（model-averaged utility/probability-best/posterior regret/cross-domain rank/family coverage/LOO）一致才认证否则 abstain；1280 frozen held-out；AI tutor 域；equal-budget+abstain 措辞相邻 | 概念重叠 | arXiv 2609.26069；B 册移交 A |
| M-82 | Causal Judge Evaluation: Calibrated Surrogate Metrics for LLM Systems | B §5 | proxy 校准 | cheap LLM judge proxy 对小 oracle slice 校准+可审计 surrogate validity+拒绝 level claims；Chatbot Arena；proxy 校准审计相邻，LLM 域 | 概念重叠 | arXiv 2512.11150；B 册移交 A |
| M-83 | Audited Selective Verification for Risk-Controlled N-1 Thermal Contingency Screening | B §5 | surrogate+审计 | cheap surrogate 提议跳过+在线随机审计+校准阈值认证 thermal-violation-rate 界，部署 shift 下有效；电网；surrogate+审计+证书相邻 | 概念重叠 | arXiv 2607.13221；B 册移交 A |
| M-84 | Multifidelity Topology Optimization with Runtime Verification and Acceptance Control | B §5 | accept/reject/revert | 粗网格 surrogate 提案+细网格周期验证+accept/reject/revert best-verified；结构优化；三决策相邻 | 概念重叠 | Materials 2026-02-16；B 册移交 A |
| M-85 | Deferral-Rule Geometry, Not Multidimensional Reliability, Explains Selective-Prediction Gains in Clinical AI | B §5 | 选择性预测 | deferral 规则几何解释临床 AI 选择性预测增益；域＝临床 | 安全 | Bioengineering 2026-10-23；B 册移交 A |
| M-86 | A False Average（CoT-Monitor） | C §4/§5.3 | 现象呼应 | CoT 监控 pooled accuracy 掩盖子集脆弱性；"false average"主题呼应但域＝reward hack 监控 | 概念重叠 | arXiv 2608.00583；C 册移交 A 可选 |

### 3.4 P2-Agent 条件性清单（23 篇，C 册 §5.1；若 V2.8 启用编排-agent 包装段则核心 9 篇升级必引）

> C 册裁决：编排-agent 包装**不作 headline**；V2.7 正文无 agent 包装（grep 0 命中）。以下条目在"不启用包装"时多为可选背景；**若启用包装，M-87/88/90/93/95/96/99 + M-43/41/40/42/44（已在 P1）为必引对照**。M-105 Aegis-VLA 另用于 §8 命名讨论（"Reliability-Gated" 修饰词跨域占用证据）。

| 统一# | 工作 | 来源册 | 与我方 delta（一句话） | preempt | 状态 |
|---|---|---|---|---|---|
| M-87 | Compressing the Validation Bottleneck: An Agentic Self-Driving Lab（Hur & Lee） | C A1 | cost-aware surrogate agent 按预测不确定性在高/低成本测量间选择（生物+材料）；非 dev 双条件/无证书/无弃权/无退化审计/无等预算 regret；高/低成本测量选择≠固定池部署门控 | 组件邻近（最接近 C 命题） | arXiv 2026-07-05 |
| M-88 | GALILEO: From Wet-Lab Feedback to Therapeutic Intervention Rules | C A2 | 具身多 agent 治疗肽闭环；更新"verifier required for advancement"，但 verifier 由 LLM 推理/湿反馈更新，非统计门控；"agent 更新 verifier"是 C 命题最强邻近，verifier 性质根本不同 | 组件邻近 | NeurIPS 2026 AgenticLS Poster |
| M-89 | LipoAgent: Coordinating Fine-Tuned LLM Agents for Safer Lipid Design | C A3 | 毒性作为决策级前置约束（条件预测目标），非 dev 校准门控；多 agent 验证+人监督≠统计证书；域＝脂质/LNP 非 UTR/MRL proxy 部署 | 概念重叠 | arXiv 2026-05-24 |
| M-90 | Minibinder Lab: The Reliability Gap Of Agents For Designing High Quality Protein Binders | C A4 | 12 agent 协调 minibinder；诊断 agent 不能自纠错误工具配置→可靠性边界；只诊断不提供统计门控解法；佐证我方动机 | 概念重叠（动机佐证） | ICML 2026 AIWILD |
| M-91 | Minibinder Lab Plus / Think | C A5 | 10 agent 闭环 CoT→SFT 对齐 LLM 判断 good/bad binder；学习式 LLM 判断非统计门控；与我方"学习门控不优于证书门控"LOO 消融形成对照 | 概念重叠 | WiML@NeurIPS 2026 Submission |
| M-92 | OIH: autonomous LLM-agent platform for binder design & ADC prioritization | C A6 | 32 容器化工具动态规划；tier-based decision routing+ipSAE-guided interface filtering；结构置信启发式非 dev 校准统计门控 | 概念重叠 | bioRxiv 2026-04-23 |
| M-93 | BioDesignBench | C A7 | 76 专家 curated 蛋白设计任务基准+行为指标；agent 评估候选太浅/少比较替代/过早终止探索；佐证评估纪律动机 | 概念重叠（动机佐证） | bioRxiv 2026-05-08 |
| M-94 | EGBO: Expert-Guided Bayesian Optimization for Sustainable Protein Design | C A8 | agent 应直接提议/委托 BO/选设计空间再委托；分解 selection gap/optimization gap；决策=谁做实验/选哪个子空间，非是否信任 frozen proxy 部署；selection gap≠functional regret | 概念重叠 | NeurIPS 2026；arXiv 2026-11-30 |
| M-95 | BioDiscoveryAgent | C A16 | LLM agent 设计基因扰动实验，无需训练 ML/显式 acquisition；Claude 3.5 Sonnet 较 BO +21%（6 数据集）/非必需基因+46%；"另一 agent 批判"=LLM 验证非统计证书 | 概念重叠（生物决策 agent 代表） | ICLR 2025 Poster |
| M-96 | ProtAgents（Ghafarollahi & Buehler） | C A14 | 多 LLM agent 协作 de novo 蛋白设计，结合物理+ML surrogate；agent 协作使用 surrogate 非对 surrogate 做部署门控；早期（2024）代表 | 概念重叠 | arXiv 2024-01-27 |
| M-97 | ChatNT（Richard et al., InstaDeep/BioNTech） | C A18 | 首个多模态对话 agent 理解 DNA/RNA/蛋白序列；perplexity-based 置信校准；校准自身预测置信非对外部 frozen proxy 部署门控 | 概念重叠 | bioRxiv 2024-05-02 |
| M-98 | Proteo-R1: Reasoning Foundation Models for De Novo Protein Design | C B1 | MLLM 理解专家识别关键功能残基→残基级硬约束→扩散生成；FM 推理决策驱动生成，非 frozen proxy 部署门控 | 概念重叠 | arXiv 2026-05-01 |
| M-99 | Molecular LLM Agents: From Architectural Design to Scientific Autonomy（survey） | C A24 | 分子 LLM agent 概念框架+科学自主性阶梯 L1–L4；识别缺失能力与部署风险；可定位我方包装处于 L2/L3 并指出"部署风险/验证"是其列出的缺失能力（支持包装 novelty 空间论证） | 安全（综述） | arXiv 2026-08-24 |
| M-100 | CRISPR-GPT | C A17 | LLM agent+领域知识/工具自动化 CRISPR 编辑实验设计；实验设计自动化非 proxy 部署门控 | 安全 | Accepted Nature BME（可选背景） |
| M-101 | Autonomous adaptive spectral analysis with an LLM agent for SDL | C A29 | LLM 监督数值分析：有效结果接受、可恢复失效有界调参重分析、无可辩护值返回 NaN（弃权）；表征级弃权非 proxy 部署门控；"agent+弃权"组合在 SDL 已存在但语义/机制不同 | 组件邻近（跨域） | arXiv 2026-10-19 |
| M-102 | FocusGate: Knowing When to Trust a Prior（视频 gaze） | C C15 | "高于机会才信任+弃权+预注册 scored once"与我方 v3.2 弃权哲学邻近；门据=defocus 形状统计非 tail-recall+regret 双条件；域＝视频 gaze | 组件邻近（哲学对照） | arXiv 2026-10-06 |
| M-103 | SHIFT-JEV: Certified Abstention and Gain-Gated Continual Adaptation | C C6 | LTT 认证弃权阈值+漂移检测+期望增益门（held-out 显著改善且不损旧 regime 才接受更新）；≈我方 dev-only 检验+保守接受纪律，但域＝LLM 分类决策漂移；增益门是模型更新接受非 proxy 部署 trust/fallback | 组件邻近 | arXiv 2026-10-25 |
| M-104 | ConformalGuard: False-Positive-Controlled Action Gating for LM Classifiers | C C7 | 模型无关校准层包裹固定评分函数，有限样本控制 FPR；**零-shot LM API 分数粗糙（10–11 唯一值）使温度缩放/isotonic 与原始阈值操作等价**——与我方"退化臂 round-9 并列→校准统计是 id 伪影"强呼应 | 组件邻近（退化洞察对照） | COLM 2026 |
| M-105 | Aegis-VLA: Reliability-Gated Action Refinement via Trajectory World Model | C B6 | 轨迹世界模型预测物体运动+位置不确定性；Reliability Gate 学习何时采纳修正（demonstration-relative improvement+预测不确定性）；拒绝修正保留 base action；**WM+reliability gate+fallback 组合已存在**，但域＝机器人、gate 学习式非 dev 校准/conformal | 组件邻近（跨域） | arXiv 2026-11-25 |
| M-106 | Cirrina: LLM-driven pharmacological reasoning agent | C A20 | "不是预测问题而是推理问题"；LLM+8 机制药理工具按靶点调阈值；推理式决策非 dev 校准统计门控；"同一数值输出因上下文需不同解释"与我方动机呼应 | 概念重叠（可选） | bioRxiv 2026-03-31 |
| M-107 | Can AI Scientists Coordinate at Runtime?（RAC） | C A25 | 运行时 agent 协调：选 agent/scoped work contracts/artifact-grounded verification；验证=LLM/产物非统计 conformal 门控；与 GALILEO 同为编排+验证邻近 | 概念重叠（可选） | arXiv 2026-10-01 |
| M-108 | Four-Axis Decision Alignment for Long-Horizon Enterprise AI Agents | C A26 | calibrated abstention（CAR，分离 coverage 与 accuracy）作为评价轴；企业贷款/理赔域；与我方"显著≠实质≠值得部署"/弃权语义呼应但域/机制不同 | 概念重叠（可选） | arXiv 2026-04-21 |
| M-109 | Agentic multi-fidelity learning of quasiparticle and excitonic properties | C A30 | agent 引导多保真 GW-BSE：识别 spike/near-zero-gap collapse/跨保真不一致；structural agent 赋置信权重+选择性用高精度参考；"显式诊断数值脆弱而非直接插值"与我方退化审计先行动机呼应；域＝材料激发态 | 概念重叠（可选） | arXiv 2026-06-05 |

### 3.5 P3 备查/外围汇总（不逐条展开，指针+类别）

以下条目三册已判定为远相邻/概念背景/外围排除，**一般不必引**（除非论文做广义 related work 或审稿需要）。完整逐条信息见来源册对应章节，本报告不重复转录以控制篇幅：

| 类别 | 条目（代表） | 来源册指针 | 裁决 |
|---|---|---|---|
| conformal 软件审计/排序效率 | pyconformal（13 包~30 处保证丢失）；DCR（Negative Hypergeometric 秩分布，与我方超几何尾部检验用途不同）；Conformal ordering（成对序图推断） | A T2-6/11/12 | 备查；DCR 须区分超几何用途 |
| conformal×分子/蛋白应用（非门控） | ConfDock；质谱分子检索；cancer cell growth inhibition；density estimation covariate shift；QSAR；DTI UQ；label shift；SCOPE-Gen；CalPro；Maize GO DAG；CPI cross-attention；MIP 聚合物筛选；APOSM；permeable peptides CP（其"首次生成+CP"声称已被 SCOPE-Gen/ConfHit 反例） | A T2-15/22–26/32–39；C D10 | 备查 |
| 跨域现象/评价呼应 | Audit Certainty Is a Signed Lever（proxy 校准→部署反转，RL/LLM）；Reliability-Aware Checkpoint Selection（**withdrawn**）；CADT；GPCR reliability-aware VS；MIRAGE-DTA；ReliST；Risk Control Certifies Rates Not Magnitudes（率≠幅度≈显著≠实质）；When Audit Quality Fails（African NLP）；neural surrogate solver economics（负结果）；Reliability Graphs 超参选择；e-closure CRC；Whose Risk Is It（session 级 CRC，2026-12-02 极新）；GateAudit（名含 Gate 但 agent 评价审计，非 CTC-Gate 碰撞）；BoKDiff | A T2-16–21/27–31/40–42 | 备查 |
| LLM BoN/reward-overoptimization/Goodhart 背景族 | Gao et al. scaling laws；Best-of-N through the Smoothing Lens（2507.05913）；Best-of-Tails（2603.06797）；InfoRM；Uncertainty-Penalized DPO；RewardUQ；Goodhart's law in evolution（2503.21849）；ProteinDPO（Nat Methods 2026，"alignment gap"）；When Is Accuracy Evidence?（2610.03465）；PolyDiscover（2610.38843）；Better Call Reward（2610.06439）；Box Thirding（2602.18186） | B §5 概念背景 | 概念背景；proxy–function gap ≈ reward overoptimization/Goodhart 广义 |
| 方法学平行/工程先行/数据偏倚 | FLARE audit（2610.33604，金融评分规则伪影+degenerate predictor）；surrogate-assisted evolutionary optimization 模型管理（Array 2025，10.1016/j.array.2025.100461）；PULSE survivorship bias（2605.06879） | B §5 | 可选 |
| 生物序列设计 proxy-reward 方法背景 | RiboPO（2510.21161）；codonGPT（NAR 2025）；Codonseek（Brief Bioinform 2026）；mRNA 进化设计（2605.27986）；UTR-STCNet（2507.16801）；GROOT（2411.11265）；AAV 预训练嵌入极限（2602.14828）；RL-guided AAV capsid（2603.19473）；UTR-Diffusion/UTR-DynaPro/CodonBERT/mRNArchitect/Scalable Differentiable Folding/Gradient-based mRNA Optimization 等 | B §5；C §4 | 背景（已引 UTR-LM/mRNA2vec/mRNAutilus 之外新相邻） |
| conformal selection 族（FDR 语义） | Multi-Condition/Multivariate/Online/ACS/Neyman-Pearson/Diversifying/E-Variables 等（2025–2026） | B §5 | 与 CTC coverage-first top-t 语义不同 |
| LLM 共形弃权/Learning-to-Defer 背景群 | Yadkori et al.（2405.01563）；SAFER（2510.10193）；Tail-CRC（2611.31065）；Conf-Guard（2611.35088）；ExAUL（2506.14067）；Learnable Conformal Abstention（2502.06884）；MASH（ICML 2026）；Selective Omniprediction & Fair Abstention（NeurIPS 2025 spotlight）；Trust or Abstain RAG；Top-k L2D（2504.12988/2505.10160）；Multiple-Expert Routing H-consistency（2506.20650）；Online L2D（2605.12340）；DeCoDe（2505.19220） | C C21/C22 | 背景；域/estimand 不同 |
| agent 外围（C §3 安全/可选行 + §4 排除表 ~70 条） | ELMS；Agent Rosetta；PDAgent；PROTEAN；ABLE；Swarms；StructBioReasoner；ProtAgent；AgentFold；MechAInistic；Agentic Resource Allocation BO；SDL soft matter survey；PULSES；HEA ReAct；DED-Agent；Octopus；AUQ；CRG；Proxy Confidence（方向相反：用 surrogate 审计 agent）；SiLR（scalar surrogate 不 sound 定理呼应）；EEG-Fusion（collapse 检测+路由）；CMAS（校准 promotion+CRN）；Notes2Skills；Deterministic Integrity Gates；AgenticUQ workshop 三篇；Audit-Certified Conformal Routing（**withdrawn**）；ConfAgents（**题摘错配**，见 §10）；ConformalGuard ARR 多 agent 版（8EjiMo1ISU）；ProteinJEPA/IsoAlign（JEPA 仅表征）；V-JEPA 系（视频/机器人）；ObjMimic（WM+学习门，机器人）；Target-Budget Best-Function Identification；Selection-Regret Quantized SAM2；Bits Beat Tokens；MDAgent/CoRAgent/DynaMate/ToPolyAgent/AIChatBio/IMMUNIA/SigSpace/CellAgent/CompBioAgent/Talk2Biomodels/BioGAIP/StructAgent/RNA-ligand/Biosecurity Agent/MARL Pareto protein/Multi-Agent Protein Ranking/Drug Discovery Orchestration/Self-Evolving Protocols/WetBench/BenchBench-Protocol/WET-OP/Molarium/Agent Laboratory/AgentRxiv/MLReplicate/LAP/GuardrailLoop/HARBOR/Symposium/VerifiedLab/FirstResearch/ACORN/Sage-Taiyi/Agentic Economies/OpenAI4S/Sage-Med-Harness/ForeSCITE/TargetAgent/Life Operators/ACED-Bench/Matter to Mechanism/HACO/Federation Is Nearly Free/Personalized Auto-Research/Critique of Agent Model/From Language Models to World-Acting Systems/LLAMBO/FGSS-BO/LLAMBO Reproducibility/Multi-Agent Informative Sampling GP/ML-assisted ABM/Calibrating ABM/KernelPro/Stackelberg/ICSD Trust/FACTOR/RAR²/R²LR/RG-BRN Wi-Fi/CRISP GNSS/CRAB-H/StereoHand/InstantHand/CAST/ReCoRain/CurbDrive/SAVER/Seeing Beyond Names/Reliability-Gated IMU/PU Agent Safety/GroundedGEO/Conformal 各类/Conformal Molecular Denovo Design（Sunstella 2023 学生项目）/UTR-mRNA 生成预测族/天体物理 degeneracy 噪声 | C §3.A9–A35/C10–C25/B3–B5/B7/B9/E5–E7 + §4 | 安全/外围；域/方法不符，无 headline 组合 |

---

## 4. 跨册去重映射表（合并审计轨迹）

### 4.1 真跨册重复（已合并为单一 M 条目）

| 统一# | 工作 | A 册原编号 | B 册原编号 | C 册原编号 | 合并说明 |
|---|---|---|---|---|---|
| M-02 | Functional protein mining | T1-3 | — | D3（+§1 直读清单） | A 给 Nat Commun 2025 发表版（DOI 10.1038/s41467-024-55676-y，PMID 39747192）+ bioRxiv 2024 + OR E7hbEQoEgH；C 仅 bioRxiv 版。**统一引 Nat Commun 发表版**，bioRxiv 为预印本 |
| M-10 | crBH | T1-5 | — | D8（+§2/§5.2/§8 最高优先标记） | 两册题录一致（OR G7Tr0y1pyj，2026-09-18，ICLR 2027 在投）；A 列 P1，C 标记组件级最高优先→**统一升 P0** |
| M-18 | Confidence on the Focal | T1-17 | — | D9 | A：arXiv 2403.03868（v1 2024-03-06），JRSS-B forthcoming，"Ying Jin 等"；C：OR lShG8hZLgz（2025-02-01，venue 空），"Ying Jin, Zhimei Ren"。**同工作双题录**；venue 以 A 册 arXiv 页确认（JRSS-B forthcoming）为准，C 册 OR 条目 venue 空已注明 |
| M-21 | PPI-Caliper | T1-11 | — | D2（+§1 直读清单） | 两册 DOI/日期一致（10.64898/2026.11.03.764142，2026-11-04）；C 给作者全名（Yifan Yang, Dehan Li, Daoyun Ding, Lingfeng Shi, Han Zhou, Yang Young Lu），A 给缩写；合并取 C 全名 |
| M-29 | Abstention Spends Its Budget | T2-1 | A7 | — | A 列 P2、B 列 P1→**统一 P1**（B 侧现象/校准卫生相邻更强）；题录一致（arXiv 2611.01512，2026-11-01）；A 作者"Arnav Srivastava 等"、B"Srivastava A, Kassetty K"一致 |
| M-40 | Safe Model Routing ＝ Proactive Routing | — | §5 移交 A（Proactive Routing，arXiv 2603.14623，2026-03-15） | C3（OR pzkgmhNPjT，2026-02-22，AISTATS 2026 workshop） | **同作者（Uddin/Khider/Bauer）同方法（Clopper-Pearson conformal gate，35 OpenML）双题录**：OR 版标题"When Does Calibration Matter for Safe Model Routing?"，arXiv 版标题"Proactive Routing to Interpretable Surrogates with Distribution-Free Safety Guarantees"。合并为一条，两 URL 并列；B 册"移交 A 必核"已由本合并完成 |
| M-48 | PGPI | T2-7 | — | D4 | 题录一致（OR UKEdbkP3V9，2026-08-27，NeurIPS 2026 Workshops ICBINB-BIO & RL4XS）；A 列 P2、C"相关"→统一 P2 |
| M-49 | Calibrated Abstention TCR–pMHC | T2-8 | §5 移交 A | — | 题录一致（arXiv 2604.13254，2026-04-14，Bekov 等）；统一 P2 |
| M-71 | R2P | T2-9 | — | D6 | 题录一致（OR Dand0GuG3b，2026-09-15，ICLR 2027 在投）；A 备查/C 可选→统一 P2（注明在投） |
| （并入 M-21 等） | ConfDock / 质谱分子检索 | T2-22 / T2-23 | — | D10（提及） | C D10 为打包提及，A 有独立条目；保留 A 题录于 P3 备查，不另立 M 条目 |

### 4.2 任务提示的潜在重复中，经核实为单册独有（无需去重）

| 工作 | 提示来源 | 核实结果（grep 三册） | 处理 |
|---|---|---|---|
| Pricing Audits | 任务提示列为跨册重复 | **仅 A 册**（T1-7）；B/C 无条目 | 按 A 单册收录 M-15 |
| BSDS/DQS | 任务提示列为跨册重复 | **仅 A 册**（T1-12）；B/C 无条目 | 按 A 单册收录 M-16 |
| scaffold-shift benchmark（Guo） | 任务提示列为跨册重复 | **仅 A 册**（T1-18）；B A7 是 Abstention Spends（分子 scaffold shift 审计，不同篇）；C 无 | 按 A 单册收录 M-22；注意与 M-29 区分 |
| Fidelity Regret | — | 仅 B 册（A1） | M-05 |
| Decision benchmarking | — | 仅 B 册（A2） | M-06 |

### 4.3 易混淆但确为不同篇（保留独立条目）

- **M-22 scaffold-shift benchmark（Guo，Comput Biol Chem 2026）** vs **M-29 Abstention Spends（Srivastava，arXiv 2026-11-01）**：均涉分子 scaffold shift，但前者多靶标 coverage/efficiency/risk-aware selection benchmark，后者弃权预算/校准来源审计；不同作者/venue/DOI。
- **M-46 Conformal Selection JCIM（Bai, …, Svetnik, … Yang，2025-12-09）** vs **M-80 OptCS（Bai & Jin，arXiv 2411.17983，2024-11-27）**：同团队族（Merck 系）但不同篇；JCIM 为 conformal selection 化合物筛选应用，OptCS 为 data-dependent score 后选择 valid p-value 方法。
- **M-33 AMP activity-specific benchmarking（J Cheminform 2026-11-23，10.1186/s13321-026-01339-7）** vs **M-74 AMP sequence splitting audit（bioRxiv 2026-11-23，10.64898/2026.11.20.768089）**：同日不同篇；前者分类 vs VS 效用 divergence，后者 split/负样本泄漏审计。
- **M-104 ConformalGuard（COLM 2026，bPUdqX3pCF，Bista 等）** vs **C C8 ConformalGuard（ACL ARR 2026 October，8EjiMo1ISU，匿名，多 agent 安全）**：**同名不同篇**（C 册已分别列条目）；前者 LM 分类器 FPR 门+粗糙分数洞察（P2），后者多 agent 恶意隔离 CRC（P3 外围）。引用时须区分，避免混淆。
- **M-04 Risk-Controlled DFT Selection（材料 MLIP）** vs **M-73 When Simulation Bias Breaks Conformal Coverage（材料 DFT vs 实验）**：均材料域 conformal，但前者 trust/fallback 路由 CRC，后者交换性失效覆盖崩塌；不同篇。---

## 5. 统一 preempt 裁决

### 5.1 headline 是否被整体抢先？——**否**（三册独立裁决一致）

**无任何单篇**同时覆盖以下全部要素（合并 A §6.1 / B §0.2 / C §2）：
1. 生物序列设计**固定池 BoN 部署**（mRNA UTR/TIE、蛋白 DMS/荧光、AAV 多表面 + 2026 外部面 + 第 18 analysis-prospective 面）；
2. **per-surface trust frozen-proxy / fallback train-only 加性模型 / abstain 三门决策**（fallback 是廉价加性模型，**非**昂贵 oracle）；
3. **退化感知**（round-1e-9 最大并列组≥0.5 检测 + id 并列伪影审计 + tie-robust 扰动守卫 + 可复现≠有效）；
4. **coverage-first top-t 精英边际覆盖证书 + 机会损失界**（每臂 α/2 Bonferroni post-selection 修正 + 有限样本分位数 + cap-to-∞ + 分数秩 V=rank/n 移除 C0）；
5. **等预算 BoN-B functional regret vs RandomN 配对 contrast + cluster bootstrap + 显著≠实质**评价；
6. dev-only 预注册弃权（超几何尾部召回双 tie 口径合取 ∨ R²/ρ² 地板 ∨ 可行性帽）+ 弃权是正结果 + 保守代价/敏感性失败双向披露；
7. 预注册证伪纪律（七预测确认 + 免疫预测证伪披露 + 学习门控 LOO 负结果 + GB1 负结果诚实披露）。

最接近的跨域/同域工作各占**部分**要素（详见 §3.1）：Risk-Controlled DFT（trust/fallback conformal，材料/fallback=oracle/risk-first）、TxConformal/Functional protein mining/ProtCOVER/PPI-Caliper/ProbJanusDDG（conformal 生物选择，FDR/分类覆盖/区间符号）、Joint Finite-Sample/SCoRE/Certified by Abstention（选择性证书+接受地板，per-instance/视觉/LLM）、crBH（top-k+秩尺度失配，FDR/无门控）、BSDS/Pricing Audits/Fidelity Regret/Decision benchmarking（预算感知评价+tail 崩塌现象，评价指标/verifier/遗传回路/蛋白序贯测量）、CompCRC/CISE（trust/fallback 级联+proxy reward conformal，LLM/生成）、Fannjiang PNAS22（conformal 生物设计奠基，预测 UQ）、Safe Model Routing/TACR/CCC/Flexible Routing/GPU Forecasters/KnowNo/Black-Box Reliability Certification（跨域 conformal 路由/三决策/认证）、RPA/Auditing Admission Gate（评估纪律/双臂+证书结构同构，训练预算/safe RL）、Distribution-Constrained 5′UTR（同域 OOD trust-region，生成式 GA）。**组合未占据 → headline novelty 成立**。

### 5.2 被抢占/拥挤的八条宽口径子主张（**必须收窄 + 补引，禁止 overclaim**）

> 合并 A §6.2 八条，并以 B/C 册证据充实抢占者列。收窄建议为三册统一口径。

| # | 宽口径主张（禁止） | 抢占者（合并三册） | 收窄建议（可主张） |
|---|---|---|---|
| 1 | "首个 conformal 保证用于蛋白/生物选择" | Functional protein mining（Nat Commun 2025，M-02）、TxConformal（M-03）、ProtCOVER（M-19）、PPI-Caliper（M-21）、ProbJanusDDG（M-20）、Conformal Selection JCIM（M-46）、CRISPR conformal（M-08）、ConfHit（M-25）、CISE（M-24，GB1） | 改为"首个**部署级 trust/fallback/abstain 门控 + 退化感知 + top-t 精英覆盖证书**用于**生物序列固定池 BoN 选择**" |
| 2 | "首个 conformal 证书用于 proxy 部署 / trust-fallback surrogate" | Risk-Controlled DFT（M-04，材料）、CompCRC（M-47，LLM 级联）、CISE（M-24，proxy reward）、Joint Finite-Sample（M-13，视觉）、Safe Model Routing/Proactive Routing（M-40）、TACR（M-37）、CCC（M-36）、Flexible Routing（M-41）、GPU Forecasters（M-42）、KnowNo（M-43）、Black-Box Reliability Certification（M-44）、Auditing Admission Gate（M-12） | 强调 fallback＝**廉价加性模型非 oracle**、per-surface 固定池 BoN 非 per-config oracle 路由/per-instance/per-query、coverage-first 精英覆盖非 risk-first 预测误差/违反率、**退化审计**独有 |
| 3 | "首个预算感知选择评价框架" | BSDS/DQS（M-16，明确声称该 gap，2026-03）、Pricing Audits（M-15）、Fidelity Regret（M-05，matched-budget simple regret）、Decision benchmarking（M-06，matched-cost）、Oracle Budget（M-60）、Budget-Constrained Compound（M-69）、RankCert（M-81，equal-budget） | 收窄到**等预算配对 BoN−RandomN functional regret + tie-robust 扰动守卫 + cluster bootstrap + 生物序列多表面**；不得主张"首个预算感知选择评价" |
| 4 | "首次发现 tail 可靠性崩塌 / 平均精度≠选择价值 / proxy–function gap 现象" | Pricing Audits（M-15，0.84→0.32 range restriction）、scaffold-shift benchmark（M-22，校准≠决策效用）、Abstention Spends（M-29）、PPI-Caliper（M-21）、Quiet Failure（M-45）、**BEDROC 2007（M-32，长期先行）**、Michael 2024（M-30）、Greenman 2025（M-31）、Generalisation Signal（M-07）、Fidelity Regret（M-05）、Decision benchmarking（M-06，<1/5）、Benchmark Averages（M-28）、AMP benchmarking（M-33）、Goodhart TCR（M-35）、Retrieval-and-competition（M-79，FM 统计默认） | 收窄到**生物序列多表面 functional regret 量化 + 退化 id 并列伪影机制 + 门控修复 + 关联非优越的预注册证伪**；现象本身引为跨域 concurrent/先行证据；**禁"首次发现/首次测量 proxy–function gap"** |
| 5 | "conformal top-k 选择秩尺度失配修正（C0）" | crBH（M-10，rank projection，ICLR 2027 在投 concurrent） | 区分 coverage-first 精英覆盖 + 两臂门控 + 分数秩 V=rank/n vs FDR rank projection；注明 concurrent；C 册标记机制级最高优先 delta |
| 6 | "post-selection conformal 有效性 / 选择条件覆盖" | Confidence on the Focal（M-18，JRSS-B）、crBH（M-10）、Joint Finite-Sample（M-13）、OptCS（M-80）、CCC（M-36） | 我方＝marginal 两臂 α/2 union bound（最简单两假设实例，related work 已自述），须引 conditional-on-selection 工作以定位（marginal vs conditional 语义不同） |
| 7 | "有限样本分位数 / cap-to-infinity / 可行性地板修正" | A level is not a rank（M-26）、pyconformal（P3）、CRISPR cohort 算术（M-08） | 我方贡献＝在 post-selection 两臂证书中**证明+修正**，非发现 bug 类；引软件审计定位；feasibility cap C(n,k)≥1/α_arm 须与 CRISPR cohort≥pool/错误率算术区分 |
| 8 | "conformal 生物分子设计 UQ" | Fannjiang PNAS 2022（M-01，奠基，**当前未引**） | 必引奠基；我方＝部署门控+精英覆盖证书+退化+functional regret，非预测置信集/设计算法选择 |

### 5.3 C 册补充组件级警示（不另立宽口径主张，但单点 novelty 须 delta）

- **弱基线批判/强基线审计**（RPA，M-11）：我方 gate_increment"显著胜 RandomN 弱基线≠价值""同时胜两盲 0/12 结构性""oracle 匹配 10/12"须引 RPA usage/matching 分解并区分域（训练预算早期模型选择 vs 生物序列部署）。
- **双臂+证书+公开对照失败结构**（Auditing Admission Gate，M-12）：我方 RGS 双臂门控+CTC 证书+强基线审计+置换 stress test 结构级同构，须引并区分 estimand（轨迹 completion/violation vs 等预算 BoN functional regret）与域（safe RL vs 生物序列）。
- **同域 5′UTR/MRL 可靠性**（Distribution-Constrained，M-09）：同表面同 proxy 家族，须最仔细 delta（生成式 GA OOD trust-region vs 固定池部署门控；其明言 reliable≠实测保证）。
- **conformal proxy 候选认证**（CCC，M-36）：措辞"conformal certificate for proxy"最接近，须区分每候选阈值认证（pool-external）vs 两臂固定池部署门控。
- **编排-agent 包装**：不作 headline（§0.7）；若启用，以统计门控为验证器核心才有可辩护差异，必引对照见 §3.4。

---

## 6. 统一补引清单（P0/P1/P2，含 URL/venue/日期/状态标注）

### 6.0 优先级统一仲裁规则（三册冲突解决）

- **P0**＝必引，直接影响 headline 措辞/§1.1 未引证句/同域最近/奠基/组件级最高优先。来源：A 册 P0 四篇 + B 册 P0 四篇 + C 册同域最近（D1）+ C 册标记"组件级最高优先 delta"三篇（crBH/RPA/Auditing Admission Gate）。**crBH 由 A 册 P1 升 P0**（C 册机制级最高优先）；**Distribution-Constrained 5′UTR 由 C 册"必引"升 P0**（同域最近）。
- **P1**＝强烈建议必引，证书/选择性/评价/现象/跨域门控组合最近。来源：A 册 P1 剩余 14 篇（crBH 已升 P0）+ B 册 P1 九篇 + C 册 §5.2 必引/相关（CCC/TACR/Conformal Triage/PRIB）+ C 册跨域门控组合先例（Safe Model Routing/Flexible Routing/GPU Forecasters/KnowNo/Black-Box）。**Abstention Spends 由 A 册 P2 升 P1**（B 册 P1，现象/校准卫生相邻更强）。
- **P2**＝建议选引，相邻/上下文/基准背景/条件性 agent。来源：A 册 P2 剩余 + B 册 P2 + C 册"相关/可选" + B 册 §5 移交 A 项。**PGPI 维持 P2**（A P2/C 相关）。
- **P2-Agent**＝条件性清单（C §5.1），不启用包装时多为可选；启用时核心 9 篇升级必引。
- **P3**＝备查/外围（§3.5），一般不引。
- **状态标注纪律**：已发表（期刊/会议正式接收）/ 预印本（arXiv/bioRxiv）/ 在投（under review，OpenReview 匿名）/ concurrent（相对我方 2026-11 冻结）/ withdrawn / desk-rejected / forthcoming（已接收未刊出）。**在投稿引用须注明 OpenReview URL + "under review/concurrent"，不可当作已发表先验**；withdrawn/desk-rejected 须注明状态或排除。

### 6.1 P0 必引（12 篇）

| 统一# | 完整标题 | 作者 | venue/日期 | URL/DOI | 状态 | 建议引用位置 |
|---|---|---|---|---|---|---|
| M-01 | Conformal Prediction Under Feedback Covariate Shift for Biomolecular Design | Fannjiang C, Bates S, Angelopoulos AN, Listgarten J, Jordan MI | PNAS 119(43) e2204569119（2022）；arXiv v1 2022-02-08，v5 2025-04-03 | https://arxiv.org/abs/2202.03613 ；DOI 10.1073/pnas.2204569119 | 已发表（奠基） | Related work conformal 生物设计段首要；**当前完全未引＝显著缺口** |
| M-02 | Functional protein mining with conformal guarantees | Boger RS, Chithrananda S, Angelopoulos AN, Yoon PH, Jordan MI, Doudna JA | Nature Communications 2025-01-02；bioRxiv 2024-06-28 | DOI 10.1038/s41467-024-55676-y（PMID 39747192）；bioRxiv DOI 10.1101/2024.06.27.601042；https://openreview.net/forum?id=E7hbEQoEgH | 已发表 | Related work 生物 conformal 选择段；引 Nat Commun 版 |
| M-03 | TxConformal: Controlling False Discoveries in AI-Driven Therapeutic Discovery | Jin Y, Huang K, Diamant N, Buchholz KR, Rutherford ST, Skelton N, Biancalani T, Scalia G, Leskovec J, Candès EJ | bioRxiv 2026-04-30 | DOI 10.64898/2026.04.27.721076（Europe PMC PPR 确认；arXiv 无镜像） | 预印本 | Related work 生物 conformal 选择段首要 + 区分；禁"首个前瞻固定预算 conformal 筛选" |
| M-04 | Risk-Controlled DFT Selection for Machine-Learned Interatomic Potentials | Yeo Jin Jung 等 | arXiv 2026-10-14（stat.ML） | https://arxiv.org/abs/2610.19630 | 预印本（concurrent） | Related work trust/fallback 部署段；区分 fallback=oracle vs 加性模型 |
| M-05 | Fidelity Regret: Measuring Simulator Misspecification in Verifiable Design | Noah Flynn | arXiv 2611.22263v1，2026-11-17（q-bio） | https://arxiv.org/abs/2611.22263 | 预印本（早于本稿） | §1.1 补引 + Related work 现象/评估段；禁"首次测量 proxy 选择 regret gap" |
| M-06 | Decision benchmarking reveals when protein foundation models add experimental value | Ding W, Lu C, Li Y, Gong H, Wang Z（Zhiyong Wang, U Sydney） | bioRxiv 2026-10-20 | DOI 10.64898/2026.10.13.758966；https://www.biorxiv.org/content/10.64898/2026.10.13.758966v1 | 预印本（JATS 全文确认） | §1.1 补引 + Related work 评估口径段；区分序贯测量 vs 固定池部署 |
| M-07 | A Generalisation Signal Need Not Be a Model-Selection Signal | Nagarsekar A, Bhat MPA, Nesarkar A, Godhwani V, Yedida R, Challa A, Sravan D, Saha S | arXiv 2609.39099v2，2026-09-30 | https://arxiv.org/abs/2609.39099 | 预印本 | Related work 现象段；Failure 1/2 不得写成首次发现 |
| M-08 | What Conformal Selection Can Certify in CRISPR Off-Target Design: Benchmark Leakage, Free Baselines, and a Finite-Sample Cohort Requirement | Malekpouri M, Lotfi S | arXiv 2611.15555v1，2026-11-11 | https://arxiv.org/abs/2611.15555 | 预印本（concurrent） | calibration-hygiene 消融 + one-hot ridge free baseline 相邻先行；CTC feasibility cap 区分 cohort 算术 |
| M-09 | Distribution-Constrained Optimization for Reliable ML-Guided 5′UTR Sequence Design | Ryohei Yamaguchi, Chinatsu Mori, Sota Inoue | bioRxiv 2026-08-07 | DOI 10.64898/2026.08.03.742388；https://www.biorxiv.org/content/10.64898/2026.08.03.742388v1 | 预印本（**同域最近**） | Related work 同域生物序列可靠性段（新增）；最仔细 delta |
| M-10 | crBH: Conformal Top-k Selection with False Discovery Rate Control | 匿名 | ICLR 2027 Conference Submission，OpenReview 2026-09-18 | https://openreview.net/forum?id=G7Tr0y1pyj | **在投/concurrent** | C3/§12b C0 讨论处；注明 under review；机制级最高优先 delta |
| M-11 | Returned-Predictor Audit (RPA) for Early Model Selection | 匿名 | ICLR 2027 Submission，OpenReview 2026-09-16 | https://openreview.net/forum?id=ULHiHcT3JK | **在投/concurrent** | gate_increment 强基线审计处；注明 under review；评估纪律级最高优先 delta |
| M-12 | Auditing a Learned Admission Gate for Offline-to-Online Safe RL: Distinct Certificates and Public Comparator Failures | 匿名 | ICLR 2027 Submission，OpenReview 2026-09-19 | https://openreview.net/forum?id=dtcX6uohfX | **在投/concurrent** | 门控+证书+强基线审计 related work；注明 under review；结构级最高优先 delta |

### 6.2 P1 强烈建议必引（32 篇）

| 统一# | 完整标题 | 作者 | venue/日期 | URL/DOI | 状态 | 建议引用位置 |
|---|---|---|---|---|---|---|
| M-13 | A Joint Finite-Sample Certificate for Adaptive Selective Conformal Risk Control | Yu Xiaoli, Liu Jiamiao | arXiv 2606.08517（2026-06-07）；Neurocomputing 2027-02 期 | https://arxiv.org/abs/2606.08517 ；DOI 10.1016/j.neucom.2026.135755 | 已接收（forthcoming） | C3/C6 理论定位；coverage-first vs risk-first |
| M-14 | Certified by Abstention: Distribution-Free Guarantees for Chain-of-Thought Verifiers at Small Calibration Budgets | Arjun Balaji 等 | arXiv 2610.09541（2026-10-07） | https://arxiv.org/abs/2610.09541 | 预印本，under submission AISTATS 2027（concurrent） | C2/C3 小预算/弃权/post-selection |
| M-15 | Pricing Audits in Verifier-Guided Test-Time Scaling: Proxy Reliability and Budgeted Candidate Selection | Zhang Hanwen | Applied and Computational Engineering（ACE），2026-11-03 | https://doi.org/10.54254/2755-2721/2026.ba38553 | 会议已发表（concurrent） | C5/Introduction Failure 1 跨域 concurrent 现象证据 |
| M-16 | Budget-Sensitive Discovery Scoring: A Formally Verified Framework for Evaluating AI-Guided Scientific Selection（BSDS/DQS） | Abhinaba Basu | arXiv 2603.12349，2026-03-12 | https://arxiv.org/abs/2603.12349 | 预印本 | C4/评价协议；收窄"首个预算感知评价" |
| M-17 | Conformal Selective Prediction with General Risk Control（SCoRE） | Ying Jin 等 | arXiv 2603.24704，2026-03-25（stat.ME） | https://arxiv.org/abs/2603.24704 | 预印本 | C2 弃权 + C6 risk-first |
| M-18 | Confidence on the Focal: Conformal Prediction with Selection-Conditional Coverage | Ying Jin, Zhimei Ren | arXiv 2403.03868（v1 2024-03-06）；JRSS Series B forthcoming（A 册）；OR 2025-02-01（C 册，venue 空） | https://arxiv.org/abs/2403.03868 ；https://openreview.net/forum?id=lShG8hZLgz | forthcoming（JRSS-B） | C3 post-selection 语义定位（marginal vs conditional） |
| M-19 | ProtCOVER: Family-Aware Conformal Prediction for Variant Effect Predictors on Unseen Protein Families | Fahmy W, Krikun E, Alkhateeb A | bioRxiv 2026-11-16 | DOI 10.64898/2026.11.13.766406（Europe PMC PPR 确认） | 预印本（concurrent） | C6 交换性/加权 conformal + C2 弃权 |
| M-20 | From ΔΔG Prediction to Mutation Prioritization with Conformal Prediction（ProbJanusDDG） | Barducci G, Sanavia T, Fariselli P | bioRxiv 2026-10-28 | DOI 10.64898/2026.10.27.762132（Europe PMC PPR 确认） | 预印本（concurrent） | C1/C2 选择性准则 + C6 簇加权 |
| M-21 | Error-Controlled Discovery of Protein Interactions via Conformal Calibration（PPI-Caliper） | Yifan Yang, Dehan Li, Daoyun Ding, Lingfeng Shi, Han Zhou, Yang Young Lu | bioRxiv 2026-11-04 | DOI 10.64898/2026.11.03.764142；https://www.biorxiv.org/content/10.64898/2026.11.03.764142v1 | 预印本（concurrent） | C5 现象级 concurrent + C6 漂移边界 |
| M-22 | Scaffold-shift uncertainty calibration in molecular activity prediction: A multi-target benchmark of coverage, efficiency, and risk-aware selection | Guo Y | Computational Biology and Chemistry，2026-08-31 | DOI 10.1016/j.compbiolchem.2026.109371（Europe PMC 确认） | 期刊已发表 | C5 现象 concurrent（校准≠决策效用） |
| M-23 | Valid Stopping in Adaptive Generator-Verifier Loops | Mahmoud Hegazy 等 | arXiv 2610.06432，2026-10-05（stat.ML） | https://arxiv.org/abs/2610.06432 | 预印本（concurrent） | C6/RCPS 变体 + CRC 生物应用（非单调损失） |
| M-24 | Reliable Self-Evolution with Imperfect Proxy Rewards（CISE） | 匿名 | ICLR 2027 Submission，OpenReview 2026-09-17 | https://openreview.net/forum?id=WbNqPddGbp | **在投/concurrent** | GB1 面重叠特别区分；注明 under review |
| M-25 | ConfHit: Conformal Generative Design with Oracle Free Guarantees | Siddhartha Laghuvarapu 等 | ICLR 2026 已接收；arXiv 2603.07371（2026-03-07） | https://arxiv.org/abs/2603.07371 | 已发表（ICLR 2026） | 生成批次 hit 认证 vs 固定池部署门控；C6 weighted exchangeability |
| M-26 | A level is not a rank: empirical audit of quantile-to-index conversion in 10 conformal libraries | Shivam Lalakiya 等 | arXiv 2611.23329，2026-11-16 | https://arxiv.org/abs/2611.23329 | 预印本（concurrent） | C3 cap-to-∞/有限样本分位数（定位我方修正 addressing 已知失效类） |
| M-27 | Feedback-Calibrated Protein Optimization with Batch-Aligned Tail Arbitration（BATA） | Lin Z, Fang X, Fu T, Xu X | arXiv 2609.37808v1，2026-09-29 | https://arxiv.org/abs/2609.37808 | 预印本 | tail 校准 + predictor arbitration；区分序贯 AL vs 固定池部署 |
| M-28 | Benchmark Averages Hide the Failures That Matter: Quantizing ESM-2 for Protein Variant-Effect Prediction | Shao Q | bioRxiv 2026-08-15 | DOI 10.64898/2026.08.10.744024 | 预印本 | B1/B2 均值≠可部署性 + cluster bootstrap 相邻 |
| M-29 | Abstention Spends Its Budget on Local Label Variance More Than on Novelty: Auditing Conformal Calibration and Selective Prediction under Molecular Scaffold Shift | Arnav Srivastava, Kassetty K | arXiv 2611.01512v1，2026-11-01 | https://arxiv.org/abs/2611.01512 | 预印本（concurrent） | C5/校准卫生；支撑"活性成分＝校准纪律+退化鲁棒，非不确定性门" |
| M-30 | A systematic analysis of regression models for protein engineering | Michael R 等 | PLOS Comput Biol 2024-05-03 | DOI 10.1371/journal.pcbi.1012061 | 已发表 | §1.1 补引 + 现象溯源（metric 选择改变结论） |
| M-31 | Benchmarking uncertainty quantification for protein engineering | Greenman KP, Amini AP, Yang KK | PLOS Comput Biol 2025-01-07 | DOI 10.1371/journal.pcbi.1012639 | 已发表 | §1.1 补引 + UQ/不确定性采样不增益相邻 |
| M-32 | Evaluating virtual screening methods: good and bad metrics for the "early recognition" problem | Truchon JF, Bayly CI | J Chem Inf Model 2007-02-09 | DOI 10.1021/ci600426e | 已发表（长期先行） | §1.1 补引 + 现象溯源必引（BEDROC） |
| M-33 | Activity-specific benchmarking of antimicrobial peptide predictors: when classification performance and virtual screening utility diverge | Cabezas-Mera F 等 | J Cheminform 2026-11-23 | DOI 10.1186/s13321-026-01339-7 | 已发表（concurrent） | 现象/评价相邻（分类精度≠早富集价值） |
| M-34 | Evidence-aware comparison of sequence-centric machine learning for antibody discovery and optimization | Zhao J, Yan X, Han J, Xie H | Brief Bioinform 2026-07-01 | DOI 10.1093/bib/bbag459 | 已发表 | 评估纪律相邻（split/recovery/proxy/novelty 改变结论 + checklist） |
| M-35 | Mitigating Goodhart's law in epitope-conditioned TCR generation using plug-and-play reward designs | Zhang P 等 | Bioinformatics 2026-08-01 | DOI 10.1093/bioinformatics/btag499 | 已发表 | Goodhart/proxy-reward gap 生物序列生成先行 |
| M-36 | Conformal Candidate Certification（CCC）for Offline MBO | Seungjin Choi | DEMO 2026 Poster（OR NbXurfp1Pd）+ TMLR under review（OR bEkbRn9BcZ），2026-05/06 | https://openreview.net/forum?id=bEkbRn9BcZ | **在投（TMLR）/concurrent** | conformal proxy 认证措辞最近；区分每候选 vs 两臂固定池 |
| M-37 | Threshold-Aware Conformal Routing（TACR） | 匿名 | ICLR 2027 Submission，OpenReview 2026-09-14 | https://openreview.net/forum?id=C7QOP63qf5 | **在投/concurrent** | conformal trust/fallback 路由跨域对照 |
| M-38 | A Deployment Audit of Release-Side Risk in Conformal Triage under Prevalence Shift | Chengze Li, Xiao Liu 等 + Philip S. Yu | CoRR 2026，OpenReview 2026-05-01 | https://openreview.net/forum?id=T0QImI12Q6 | 预印本/OR | 三决策+部署审计+漂移跨域对照 |
| M-39 | PRIB Failure-Aware: From Plausibility to Reliability — Closed-Loop Learning for Protein Design | 匿名 | ICLR 2027 Submission，OpenReview 2026-09-19 | https://openreview.net/forum?id=J3LM5jVkzt | **在投/concurrent** | 蛋白可靠性+固定预算+冻结 replay+tail recall 相邻 |
| M-40 | When Does Calibration Matter for Safe Model Routing? CRC Under Imperfect Gate Calibration（OR 版）／Proactive Routing to Interpretable Surrogates with Distribution-Free Safety Guarantees（arXiv 版） | Iqtedar Uddin, Mazin Khider, André Bauer | AISTATS 2026 workshop（Calibration for Modern AI），OR 2026-02-22；arXiv 2603.14623，2026-03-15 | https://openreview.net/forum?id=pzkgmhNPjT ；https://arxiv.org/abs/2603.14623 | workshop 已发表 + 预印本（同工作双题录） | conformal surrogate 部署门措辞最近；每输入路由 vs per-surface 固定池 |
| M-41 | Flexible Routing via Uncertainty Decomposition | Charlotte Peale, Siddartha Devic, Parikshit Gopalan, Udi Wieder, Aravind Gollakota | NeurIPS 2026 poster，OpenReview 2026-05-05 | https://openreview.net/forum?id=m7fOVAfEEw | 已发表（NeurIPS 2026） | trust/fallback/abstain 三决策+regret 界决策结构对照 |
| M-42 | GPU Forecasters: Language Models as Selective Surrogates for Kernel Runtime Optimization | Zaid Khan, Justin Chih-Yao Chen, Jaemin Cho, Elias Stengel-Eskin, Mohit Bansal | arXiv 2605.31464，2026-05-29 | https://arxiv.org/abs/2605.31464 | 预印本 | 选择性 surrogate+委托+等预算概念对照 |
| M-43 | KnowNo: Robots That Ask For Help | Allen Z. Ren, Anushri Dixit, Alexandra Bodrova, Sumeet Singh, Stephen Tu, Noah Brown 等 | arXiv 2307.01928，2023-07-04（v2 2023-09-04）；CoRL 2023 Oral | https://arxiv.org/abs/2307.01928 | 已发表（CoRL 2023 Oral） | agent+conformal+弃权组合先例 |
| M-44 | Black-Box Reliability Certification for AI Agents via Self-Consistency Sampling and Conformal Calibration | Charafeddine Mouzouni | arXiv 2602.21368（2026-02-24，v2 2026-11-29） | https://arxiv.org/abs/2602.21368 | 预印本 | conformal 秩校准+coverage-or-abstain 机制邻近 |

### 6.3 P2 建议选引（42 篇）

| 统一# | 完整标题（短） | 作者 | venue/日期 | URL/DOI | 状态 |
|---|---|---|---|---|---|
| M-45 | A Quiet Failure in Calibrated Virtual Screening: Marginal Conformal Under-Covers the Minority Class | Tursunbadalov 等 | arXiv 2607.06605，2026-07-07 | https://arxiv.org/abs/2607.06605 | 预印本 |
| M-46 | Conformal Selection for Efficient and Accurate Compound Screening in Drug Discovery | Bai T, …, Svetnik V, … Yang AY（疑 Merck） | JCIM 2025-12-09 | DOI 10.1021/acs.jcim.5c01633（PMID 41363967） | 已发表 |
| M-47 | Compositional Conformal Risk Control for Multi-Stage LLM Cascades（CompCRC） | Yuxia Sun 等 | arXiv 2611.11114，2026-11-08 | https://arxiv.org/abs/2611.11114 | 预印本（concurrent） |
| M-48 | Preference-Graph Policy Improvement for Noisy Biological Sequence Design（PGPI） | Tagasovska N, Rotrattanadumrong R（Genentech/Roche） | NeurIPS 2026 Workshops ICBINB-BIO & RL4XS，2026-08-27 | https://openreview.net/forum?id=UKEdbkP3V9 | workshop 已发表 |
| M-49 | Calibrated Abstention for Reliable TCR–pMHC Binding Prediction under Epitope Shift | Arman Bekov 等 | arXiv 2604.13254，2026-04-14 | https://arxiv.org/abs/2604.13254 | 预印本 |
| M-50 | Transductive Conformal Inference for Full Ranking | Fermanian J-B 等 | NeurIPS 2025；arXiv 2501.11384 | https://arxiv.org/abs/2501.11384 | 已发表 |
| M-51 | Bayesian Optimization with Conformal Prediction Sets | Stanton S 等 | AISTATS 2023（PMLR v206）；arXiv 2210.12496 | https://arxiv.org/abs/2210.12496 | 已发表 |
| M-52 | Conformal Tradeoffs: Operational Profiles Beyond Coverage | Petrus Zwart 等 | arXiv 2602.18045，2026-02-20 | https://arxiv.org/abs/2602.18045 | 预印本 |
| M-53 | ProteinGym: Large-Scale Benchmarks for Protein Design and Fitness Prediction | Notin P 等 | NeurIPS 2023 D&B；bioRxiv 2023-12-08 | DOI 10.1101/2023.12.07.570727 | 已发表 |
| M-54 | RNAGym: Large-scale Benchmarks for RNA Fitness and Structure Prediction | Arora R 等（Marks DS, Notin P） | bioRxiv 2025-06-17 | DOI 10.1101/2025.06.16.660049 | 预印本 |
| M-55 | Systematic multi-trait AAV capsid engineering for efficient gene delivery（Fit4Function） | Eid FE 等 | Nat Commun 2024-08-04 | DOI 10.1038/s41467-024-50555-y | 已发表 |
| M-56 | Improved Off-policy Reinforcement Learning in Biological Sequence Design（δ-Conservative Search） | Kim H 等（Bengio E, Hernández-García A, Park J） | arXiv 2410.04461v2，2024-10-06 | https://arxiv.org/abs/2410.04461 | 预印本 |
| M-57 | Bidirectional Learning for Offline Model-based Biological Sequence Design | Chen C, Zhang Y, Liu X, Coates M | ICML 2023；arXiv 2301.02931v3 | https://arxiv.org/abs/2301.02931 | 已发表 |
| M-58 | Automated benchmarking with structured variant effect data（ProteinGym Framework, PGF） | van der Flier FJ 等（Frazer J） | bioRxiv 2026-11-27 | DOI 10.64898/2026.11.27.769673 | 预印本（concurrent） |
| M-59 | PG-LLM: Benchmarking General-Purpose Language Models for Protein Variant Ranking | Arora R, Chen LT, Du M, Marks DS, Church GM | bioRxiv 2026-07-28 | DOI 10.64898/2026.07.27.741045 | 预印本 |
| M-60 | How to Spend Your Oracle Budget: Practical Guidance for Protein Structure Prediction Models | Kalisz A 等 | arXiv 2608.12192v1，2026-08-12 | https://arxiv.org/abs/2608.12192 | 预印本 |
| M-61 | Low-N Protein Activity Optimization with FolDE | Roberts JB 等 | arXiv 2510.24053v1，2025-10-28 | https://arxiv.org/abs/2510.24053 | 预印本 |
| M-62 | Investigating the performance of foundation models on human 3'UTR sequences | Vilov S, Heinig M | NAR 2025-09-01 | DOI 10.1093/nar/gkaf871 | 已发表 |
| M-63 | HydraFlow: A Controlled Comparison of Guidance Mechanisms for 5'UTR Design | Lee JW, Lee SH, Choi S, Shin H | arXiv 2612.03343v1，2026-12-02 | https://arxiv.org/abs/2612.03343 | 预印本（极新 concurrent） |
| M-64 | A General Harness for Protein Foundation Model Fitness Prediction（VenusREM-Harness） | Tan Y 等 | arXiv 2609.34654v2，2026-09-28 | https://arxiv.org/abs/2609.34654 | 预印本 |
| M-65 | Augmenting Biological Fitness Prediction Benchmarks with Landscapes Features from GraphFLA | Huang M, Zhou S, Li K | arXiv 2510.24826v1，2025-10-28 | https://arxiv.org/abs/2510.24826 | 预印本 |
| M-66 | A Decision-Centric Benchmark of Enrichment and Potency Ranking in CNN-Rescored Molecular Docking | Lai YH, Huang HC | IJMS 2026-10-28 | DOI 10.3390/ijms27219652 | 已发表 |
| M-67 | Deep Learning for Virtual Screening: Five Reasons to Use ROC Cost Functions | Golkov V 等 | arXiv 2007.07029，2020-06-25 | https://arxiv.org/abs/2007.07029 | 预印本 |
| M-68 | Inference for Hit Enrichment Curves, with Applications to Drug Discovery | Ash JR, Hughes-Oliver JM | arXiv 1912.09526，2019-12-19 | https://arxiv.org/abs/1912.09526 | 预印本 |
| M-69 | Budget-Constrained Compound Library Prioritization with Risk Awareness and Uncertainty Quantification | Liang S | arXiv 2606.26624v1，2026-06-25 | https://arxiv.org/abs/2606.26624 | 预印本 |
| M-70 | MarginTrace: A Protocol for Validating Near-Tie Model-Selection Reversals | 匿名 | ICLR 2027 **Desk Rejected**，OpenReview 2026-09-14 | https://openreview.net/forum?id=VUfEK3CGJo | **desk-rejected**（弱先例，可选引须注明） |
| M-71 | Reject-to-Protect（R2P）: Dynamic Decision-Aware Adversarial Training for Selective Molecular Prediction | 匿名 | ICLR 2027 Submission，OpenReview 2026-09-15 | https://openreview.net/forum?id=Dand0GuG3b | **在投** |
| M-72 | Selective Classification via Label Trajectory Instability for Molecular Property Prediction（LTI） | Muhammad Ammar Khawer, Rizwan Qureshi, Debby D. Wang | BHI 2026，OpenReview 2026-06-12 | https://openreview.net/forum?id=3tuFMXvmEx | 会议/OR |
| M-73 | When Simulation Bias Breaks Conformal Coverage | （C 册未列作者） | AI4Mat-NeurIPS-2026，OpenReview 2026-08-30 | https://openreview.net/forum?id=hbCMfiJmlJ | workshop |
| M-74 | Effects of sequence splitting and negative-set selection on antimicrobial peptide prediction | Chen C, Zhou H, Li Q, Gao Z | bioRxiv 2026-11-23 | DOI 10.64898/2026.11.20.768089 | 预印本（concurrent） |
| M-75 | TadABench-1M: Large-Scale Wet-Lab Protein Benchmark for Rigorous OOD Evaluation | （C 册未列作者） | NeurIPS2025-AI4Science Spotlight（OR M8UVD9s989）/ ICLR 2026 submission；2025-08/09 | https://openreview.net/forum?id=M8UVD9s989 | workshop spotlight / 在投 |
| M-76 | Antibody DomainBed: OOD Generalization in Therapeutic Protein Design | （C 册未列作者） | arXiv 2407.21028，2024-07-15 | https://arxiv.org/abs/2407.21028 | 预印本 |
| M-77 | AssayBench | Edward De Brouwer, Carl Edwards 等 | arXiv 2605.10876，2026-05-11 | https://arxiv.org/abs/2605.10876 | 预印本 |
| M-78 | mRNA-GPT | Sizhen Li, Paul Chauvin, Ofek Gross, Michael Bailey, Sven Jager | bioRxiv 2026-04-02 | DOI 10.64898/2026.03.31.715707；https://www.biorxiv.org/content/10.64898/2026.03.31.715707v1 | 预印本 |
| M-79 | Retrieval and competition: how a protein foundation model starts a protein | Piotr Jedryszek, Oliver M. Crook | arXiv 2605.16331（2026-05-05，v2 2026-06-03） | https://arxiv.org/abs/2605.16331 | 预印本 |
| M-80 | Optimized Conformal Selection（OptCS） | Bai T, Jin Y | arXiv 2411.17983，2024-11-27 | https://arxiv.org/abs/2411.17983 | 预印本 |
| M-81 | RankCert | Kadir N | arXiv 2609.26069，2026-08-02 | https://arxiv.org/abs/2609.26069 | 预印本 |
| M-82 | Causal Judge Evaluation: Calibrated Surrogate Metrics for LLM Systems | Landesberg E, Narayan M | arXiv 2512.11150，2025-12-11 | https://arxiv.org/abs/2512.11150 | 预印本 |
| M-83 | Audited Selective Verification for Risk-Controlled N-1 Thermal Contingency Screening | Manoharan J | arXiv 2607.13221，2026-07-14 | https://arxiv.org/abs/2607.13221 | 预印本 |
| M-84 | Multifidelity Topology Optimization with Runtime Verification and Acceptance Control | Tatke N, Kaczmarczyk J | Materials 2026-02-16 | DOI 10.3390/ma19040769 | 已发表 |
| M-85 | Deferral-Rule Geometry, Not Multidimensional Reliability, Explains Selective-Prediction Gains in Clinical AI | （B 册未列作者） | Bioengineering 2026-10-23 | DOI 10.3390/bioengineering13111255 | 已发表 |
| M-86 | A False Average（CoT-Monitor） | （C 册未列作者） | arXiv 2608.00583，2026-08-01 | https://arxiv.org/abs/2608.00583 | 预印本 |

### 6.4 P2-Agent 条件性清单（23 篇；启用编排-agent 包装段时核心 9 篇升级必引）

> 核心 9 篇（启用包装时必引）：M-87 Compressing Validation Bottleneck、M-88 GALILEO、M-90 Minibinder Lab、M-93 BioDesignBench、M-95 BioDiscoveryAgent、M-96 ProtAgents、M-99 Molecular LLM Agents survey，加上已在 P1 的 M-43 KnowNo、M-41 Flexible Routing（决策结构对照）。M-40/42/44 亦为跨域门控组合必引对照（已在 P1）。

| 统一# | 完整标题 | 作者 | venue/日期 | URL/DOI | 状态 |
|---|---|---|---|---|---|
| M-87 | Compressing the Validation Bottleneck: An Agentic Self-Driving Lab | Kyunghoon Hur, Chihun Lee | arXiv 2607.04508，2026-07-05 | https://arxiv.org/abs/2607.04508 | 预印本 |
| M-88 | GALILEO: From Wet-Lab Feedback to Therapeutic Intervention Rules | Nan Jiang, Hao Xiao, Yingcheng Wu, Qiang Gao | NeurIPS 2026 Workshop AgenticLS Poster，2026-08-26 | https://openreview.net/forum?id=SmKjCrE3yT | workshop 已发表 |
| M-89 | LipoAgent: Coordinating Fine-Tuned LLM Agents for Safer Lipid Design | Leshu Li, An Lu, Haiyu Wang 等（NYU SAI-Lab） | arXiv 2605.25250，2026-05-24 | https://arxiv.org/abs/2605.25250 | 预印本 |
| M-90 | Minibinder Lab: The Reliability Gap Of Agents For Designing High Quality Protein Binders | Anda-Raluca Epure, Deepa Mal Korani, Jonathan G. Hedley, Maxim Secor, Alejo Nevado-Holgado, Philip Torr（Oxford/Novo Nordisk） | ICML 2026 AIWILD，2026-05-08 | https://openreview.net/forum?id=TfGHVHLm0r | workshop 已发表 |
| M-91 | Minibinder Lab Plus / Think | 同 M-90 组 | WiML@NeurIPS 2026 Submission，2026-08-18 | https://openreview.net/forum?id=OrvosGnh2O | 在投（workshop） |
| M-92 | OIH (Open Intelligence Hub): autonomous LLM-agent platform for binder design & ADC prioritization | Ganggang Liu, Mingjie He, Liang Sun, Fuxian Chen, Yu Zhang | bioRxiv 2026-04-23 | DOI 10.64898/2026.04.21.719907；https://www.biorxiv.org/content/10.64898/2026.04.21.719907v1 | 预印本 |
| M-93 | BioDesignBench: Benchmarking & behavioral characterization of LLM agents for protein design | Jeonghyeon Kim, Philip Romero | bioRxiv 2026-05-08 | DOI 10.64898/2026.05.06.723381；https://www.biorxiv.org/content/10.64898/2026.05.06.723381v1 | 预印本 |
| M-94 | EGBO: Expert-Guided Bayesian Optimization for Sustainable Protein Design | Anna T. Thomas, Georgios Zaverdinos, Petros Mandalis 等 | arXiv 2611.40257，2026-11-30；NeurIPS 2026 | https://arxiv.org/abs/2611.40257 | 已发表（NeurIPS 2026） |
| M-95 | BioDiscoveryAgent | Yusuf Roohani, Andrew Lee, Qian Huang, Jian Vora, Zachary Steinhart, Kexin Huang 等 | arXiv 2405.17631（2024-05-27，v3 2025-03-09）；ICLR 2025 Poster（OR HAwZGLcye3） | https://arxiv.org/abs/2405.17631 | 已发表（ICLR 2025） |
| M-96 | ProtAgents | A. Ghafarollahi, M.J. Buehler | arXiv 2402.04268，2024-01-27 | https://arxiv.org/abs/2402.04268 | 预印本 |
| M-97 | ChatNT | Guillaume Richard, Bernardo P. de Almeida, Hugo Dalla-Torre 等（InstaDeep/BioNTech） | bioRxiv 2024-05-02 | DOI 10.1101/2024.04.30.591835；https://www.biorxiv.org/content/10.1101/2024.04.30.591835v1 | 预印本 |
| M-98 | Proteo-R1: Reasoning Foundation Models for De Novo Protein Design | Fang Wu, Weihao Xuan, Heli Qi 等 | arXiv 2605.02937（2026-05-01，v2 2026-08-10） | https://arxiv.org/abs/2605.02937 | 预印本 |
| M-99 | Molecular LLM Agents: From Architectural Design to Scientific Autonomy（survey） | Jiatong Li, Wengyu Zhang, Weida Wang 等 | arXiv 2608.23104（2026-08-24，v2） | https://arxiv.org/abs/2608.23104 | 预印本（综述） |
| M-100 | CRISPR-GPT | Yuanhao Qu, Kaixuan Huang, Ming Yin 等 | arXiv 2404.18021（2024-04-27，v2 2025-08-21）；Accepted Nature Biomedical Engineering | https://arxiv.org/abs/2404.18021 | 已接收（Nature BME） |
| M-101 | Autonomous adaptive spectral analysis with an LLM agent for SDL | Yuki K. Wakabayashi, Yui Ogawa | arXiv 2610.25619，2026-10-19 | https://arxiv.org/abs/2610.25619 | 预印本 |
| M-102 | FocusGate: Knowing When to Trust a Prior — Reliability-Gated Cue Fusion for Video Gaze Prediction | Lichen Zhu, Yueqian Lin, Yiheng Wang, Hai "Helen" Li, Yiran Chen | arXiv 2610.08663，2026-10-06 | https://arxiv.org/abs/2610.08663 | 预印本 |
| M-103 | SHIFT-JEV: Certified Abstention and Gain-Gated Continual Adaptation for LLM Decision Models under Shift | Muhammad Atif Saeed 等 | arXiv 2610.34329，2026-10-25 | https://arxiv.org/abs/2610.34329 | 预印本 |
| M-104 | ConformalGuard: False-Positive-Controlled Action Gating for LM Classifiers | Bishnu Bista 等 | COLM 2026，OpenReview 2026-03-26 | https://openreview.net/forum?id=bPUdqX3pCF | 已发表（COLM 2026） |
| M-105 | Aegis-VLA: Reliability-Gated Action Refinement via Trajectory World Model | Lennox Wei, Jiaqi Yao 等 | arXiv 2611.33993，2026-11-25 | https://arxiv.org/abs/2611.33993 | 预印本（concurrent） |
| M-106 | Cirrina: LLM-driven pharmacological reasoning agent for preclinical CNS drug evaluation | Binita Rajbanshi, Khalid Iqbal, Anuj Guruacharya | bioRxiv 2026-03-31 | DOI 10.64898/2026.03.29.713781；https://www.biorxiv.org/content/10.64898/2026.03.29.713781v1 | 预印本 |
| M-107 | Can AI Scientists Coordinate at Runtime?（RAC） | Zijian Liu, Yangzhixin Luo, Junyu Lu 等 | arXiv 2610.00980，2026-10-01 | https://arxiv.org/abs/2610.00980 | 预印本 |
| M-108 | Four-Axis Decision Alignment for Long-Horizon Enterprise AI Agents | Vasundra Srininvasan | arXiv 2604.19457，2026-04-21 | https://arxiv.org/abs/2604.19457 | 预印本 |
| M-109 | Agentic multi-fidelity learning of quasiparticle and excitonic properties | Arnab Neogi, Aaron Forde 等（LANL） | arXiv 2606.07836，2026-06-05 | https://arxiv.org/abs/2606.07836 | 预印本 |

### 6.5 引用纪律提醒（三册统一）

1. **在投匿名稿**（ICLR 2027：crBH/CISE/R2P/TACR/RPA/Auditing Admission Gate/PRIB/MarginTrace/Exploratory Diffusion；TMLR：CCC；AISTATS 2027：Certified by Abstention；WiML：Minibinder Plus）为**匿名在投/concurrent**，引用须注明 OpenReview URL + "under review/concurrent"，**不可当作已发表先验**；其可能修改/被拒。**MarginTrace 已 desk-rejected、Reliability-Aware Checkpoint Selection 与 Audit-Certified Conformal Routing 已 withdrawn**——若引用须注明状态，否则建议排除。
2. **concurrent 界定**：bioRxiv/arXiv 2026-09 之后预印本相对我方 2026-11 冻结多为 **concurrent work**，须区分"先验抢占"与"并行工作"；2026-11/12 极新者（ProtCOVER 11-16、PPI-Caliper 11-04、Abstention Spends 11-01、A level is not a rank 11-16、Pricing Audits 11-03、CompCRC 11-08、PGF 11-27、HydraFlow 12-02、Whose Risk 12-02、GateAudit 11-29、EGBO 11-30、Aegis-VLA 11-25、ObjMimic 11-29）不构成 novelty 失效，但须讨论。
3. **奠基/已发表优先**：Functional protein mining 引 Nat Commun 2025 发表版（非仅 bioRxiv）；Fannjiang 引 PNAS 2022；ConfHit 引 ICLR 2026；KnowNo 引 CoRL 2023；Flexible Routing 引 NeurIPS 2026；EGBO 引 NeurIPS 2026；BioDiscoveryAgent 引 ICLR 2025；CRISPR-GPT 引 Nature BME（已接收）。
4. **同工作双题录**：M-40（Safe Model Routing OR 版 + Proactive Routing arXiv 版）、M-18（Confidence on the Focal arXiv + OR）引用时合并为一条，避免重复计数。
5. **同名不同篇须区分**：ConformalGuard COLM 2026（M-104）≠ ConformalGuard ACL ARR 2026（C C8，多 agent 安全，P3）；scaffold-shift benchmark（M-22）≠ Abstention Spends scaffold shift 审计（M-29）；AMP activity-specific（M-33）≠ AMP splitting audit（M-74）。
6. **题摘错配**：ConfAgents（arXiv 2508.04915）标题声称 conformal 多 agent 医疗，摘要实为 HealthFlow/EHRFlowBench，conformal 机制无法从摘要确认（C 册如实标注）；**若引用须先核对原文 PDF**（§10）。

---

## 7. §1.1 未引证主张修复建议

### 7.1 问题确认（只读核对）

- **位置**：`deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md` 第 39 行（§1.1 Related work 第三段"Proxy evaluation in biological design"）；同句亦见于 `deliverables/paper/neurips_submission_20261201/body_main.tex` 第 25 行。
- **原句**："Prior work documents the accuracy–selection mismatch and recommends functional regret under equal-budget controls."
- **问题**：(a) References 无对应条目＝**未引证主张**（B 册 §0.4 判定）；(b) 经三册检索，**无单篇先行原文字面支持"recommends functional regret under equal-budget controls"**——Fidelity Regret 用 matched modeled-cost 预算下的 simple regret（非 functional regret 术语、非 BoN-vs-RandomN），Decision benchmarking 用 matched-cost 下 shortfall（regret 类量，序贯测量语境），BEDROC/Michael/Greenman 记录精度≠选择价值但未提"functional regret under equal-budget controls"。原句若保留并补引，引文并不字面支持该措辞，构成过度归因。

### 7.2 修复方案（推荐方案 B：改写 + 补引）

**方案 A（保留原句 + 补引，不推荐）**：补引 M-05 Fidelity Regret、M-06 Decision benchmarking、M-30 Michael 2024、M-31 Greenman 2025、M-32 BEDROC 2007。风险：这些先行工作并未字面"recommends functional regret under equal-budget controls"，补引后仍属过度归因，审稿人可质疑。

**方案 B（改写为诚实归因 + 补引，推荐）**：将原句替换为（英文供 V2.8 直接采用）：

> "Prior work in adjacent domains documents that average accuracy need not translate into selection value: early-enrichment metrics in virtual screening [Truchon & Bayly 2007], metric-dependence audits in protein engineering [Michael et al. 2024; Greenman et al. 2025], matched-cost decision benchmarking of protein foundation models [Ding et al. 2026], and fidelity regret under matched budgets in genetic-circuit design [Flynn 2026]. We operationalize this observation for biological sequence deployment as a pre-registered, degeneracy-aware gate with a conformal top-t certificate, evaluated by equal-budget paired BoN−RandomN functional regret across modalities, with tie-robust significance auditing."

- 补引条目：M-32（BEDROC 2007）、M-30（Michael 2024）、M-31（Greenman 2025）、M-06（Decision benchmarking）、M-05（Fidelity Regret）。可选再加 M-07（Generalisation Signal）、M-15（Pricing Audits）、M-22（scaffold-shift）作为跨域 concurrent 现象证据。
- 该改写把"recommends functional regret under equal-budget controls"这一无字面先行支持的主张，改为"相邻领域已记录精度≠选择价值，我方将其操作化为可部署门控+证书+跨模态固定池 BoN 等预算协议"，与 B 册 §9.1 建议一致，且消除未引证状态。
- **同步修改 neurips_submission tex**（若 V2.8 沿用该投稿模板）。

### 7.3 关联措辞修复

- Introduction Failure 1/2 不得写成"首次发现精度≠选择价值/退化伪影"（M-07/M-30/M-31/M-32/M-05/M-06 等已记录）；改为"在生物序列多表面以 functional regret 量化 + 退化 id 并列伪影机制 + 门控修复"。
- §2.1 functional regret 定义处建议加一句与 simple regret/bandit regret 的术语区分（B 册 §7："functional regret" arXiv 仅 2 篇不相关命中——poker CFR 2014、ITR 2026；Fidelity Regret 用 fidelity/reference simple regret 概念同而名异），避免审稿人混淆。

---

## 8. 命名消歧建议

### 8.1 同名碰撞裁决（三册合并）

| 名称 | arXiv | Europe PMC | Crossref | OpenReview | S2 | 裁决 |
|---|---|---|---|---|---|---|
| "Reliability-Gated Selection" | 0（A） | 0（A） | 无同名方法（A） | 0（B/C） | — | **无方法同名碰撞** |
| "CTC-Gate" / "CTC gate" | 0（A/C） | 0（A；命中＝循环肿瘤细胞） | 无同名（A） | 0（B/C） | — | **无方法同名碰撞** |
| "RGS"（缩写） | ti:RGS 176 命中全为物理 RG flows/XMM RGS 仪器（A） | reliability-gated 命中均非生物（B） | — | 0 生物（B） | — | **无 ML 方法同名** |
| "proxy-function gap" / "proxy function gap" | 0（A/B/C） | 0（A/B） | 0 相关（B） | 0（B） | 模糊无 exact（B） | **术语未被抢占** |
| "functional regret"（生物义） | 2（poker CFR 2014 Waugh；ITR 2026 Tong&Li）（B/C） | 0（A/B） | 仅心理/哲学（B） | 0（B） | 限流未完成（B） | **生物术语未占用**；注意与 ITR/bandit simple regret 区分 |
| "accuracy-selection mismatch" | 0（B） | 0（B） | 0 相关（B） | 0（B） | 模糊无 exact（B） | 术语未占用，现象已被多篇记录 |
| "top-decile recall" / "equal-budget"（生物义） | 0（B） | 0（B） | 0 相关（B） | — | — | 术语未占用；top-1% recall/NDCG/EF@1%/matched cost 为相邻既有指标/用语 |
| "reliability-gated"（修饰词） | 25 命中全跨域（驾驶/gaze/IMU/EEG/VLA/Wi-Fi/GNSS/医疗认证/图像/视频）（C） | — | — | — | — | **修饰词不独占**，但完整方法名未碰撞 |
| "calibrated gate for biological sequence selection" | 无精确同名（A） | 无精确同名（A） | 无（A） | — | — | 无同名；最近 PGPI（M-48）/CADT（P3）均非部署级三门 |
| "conformal certificate for proxy deployment" | 仅 1 命中（LLM 推理轨迹前缀，非生物）（A） | — | 相邻 Risk-Controlled DFT/CompCRC/Joint Certificate（A） | — | — | 无生物序列 proxy 部署 conformal 证书同名；但跨域已被占据（§5.2 行 2） |

**总裁决**：**无 headline 方法同名抢先**。命名风险＝**缩写过载（RGS/CTC）+ "Reliability-Gated" 修饰词不独占**，属可搜索性/混淆风险，非 novelty 抢占。

### 8.2 缩写过载与消歧建议（论文 V2.8 须做）

1. **RGS**：
   - 过载：物理＝renormalization group；**生物＝Regulator of G-protein Signaling（RGS 蛋白家族，真实存在）**；天文＝XMM-Newton RGS 光谱仪。
   - **在生物序列论文里用 RGS 缩写有与 RGS 蛋白家族混淆的风险**（A 册特别警示）。
   - 现状（只读核对）：V2.7 摘要首现已写"Reliability-Gated Selection (RGS)"，但**无消歧声明**。
   - 建议：首现全称保留 + 加脚注/括号声明"RGS here denotes Reliability-Gated Selection, not the Regulator of G-protein Signaling protein family"；或考虑在生物语境改用更不易混淆的缩写（如 RelGate），但改名成本需主会话权衡（三册均建议保留全名+消歧，非强制改名）。
2. **CTC / CTC-Gate**：
   - 过载：生物＝circulating tumor cells（循环肿瘤细胞，大量文献）；ML＝Connectionist Temporal Classification（语音/OCR）；临床＝clinical trial certificate。
   - 现状（只读核对）：V2.7 摘要/§2.4 标题用"CTC-Gate v2"但**全文未展开 CTC 缩写**（§2.4 标题仅"a corrected conformal gate"）。
   - 建议：首现处展开为"Conformal Top-t Certificate gate (CTC-Gate)"（或论文实际全称，B 册建议），并加消歧声明"CTC here denotes Conformal Top-t Certificate, not circulating tumor cells or Connectionist Temporal Classification"。
3. **"Reliability-Gated" 修饰词**：不独占（C 册 25 跨域命中；A 册多篇 2026 ML 论文使用，含 Aegis-VLA M-105"Reliability-Gated Action Refinement"）。完整方法名"Reliability-Gated Selection"未碰撞，建议保留全名，不依赖修饰词独占性。
4. **"proxy-function gap" / "functional regret"**：术语新颖（arXiv/EPMC 0 生物命中），但**概念相邻域已拥挤**（§5.2 行 4）；术语新颖≠概念新颖，须按 §5.2 收窄。functional regret 定义处加与 simple regret/bandit regret 区分（§7.3）。
5. **arXiv 分词漏检警示**（C 册）：`all:"X"` 对连字符词（UTR-LM、mRNA-GPT、CTC-Gate）分词敏感，0 命中不代表绝对无碰撞；命名结论应以 Google Scholar/全文检索复核为准（§10 待补扫）。---

## 9. 论文 V2.8 需做的修改清单（给主会话）

> 本清单为合并审计的交付建议，**本子代理未修改论文/图/PPT**。所有 M-# 指向 §3/§6 统一条目。优先级：🔴 必须（影响 novelty 诚实性/未引证主张）；🟡 强烈建议；🟢 可选/条件。

### 9.1 Related work 增段/扩段（§1.1）

| # | 段落 | 动作 | 必引/建议引（M-#） | 优先级 |
|---|---|---|---|---|
| RW-1 | §1.1 第三段"Proxy evaluation in biological design" | **改写未引证句**（§7.2 方案 B 推荐替换句）+ 补引 | M-32 BEDROC、M-30 Michael、M-31 Greenman、M-06 Decision benchmarking、M-05 Fidelity Regret；可选 M-07/M-15/M-22 | 🔴 |
| RW-2 | §1.1 第二段"Uncertainty-aware selection and conformal prediction" | **扩段**：补 conformal 生物设计奠基与应用先例，并逐点区分 | M-01 Fannjiang（奠基，当前未引）、M-02 Functional protein mining、M-03 TxConformal、M-19 ProtCOVER、M-20 ProbJanusDDG、M-21 PPI-Caliper、M-46 JCIM Conformal Selection、M-08 CRISPR conformal | 🔴 |
| RW-3 | §1.1 第二段（续）或新增"trust/fallback/abstain 部署门控"段 | **新增/扩段**：跨域 conformal 路由/三决策/认证先例 + 区分 fallback=加性模型非 oracle、per-surface 固定池非 per-instance/per-query、coverage-first 非 risk-first | M-04 Risk-Controlled DFT、M-40 Safe Model Routing、M-37 TACR、M-36 CCC、M-41 Flexible Routing、M-42 GPU Forecasters、M-43 KnowNo、M-44 Black-Box Reliability Certification、M-13 Joint Certificate、M-14 Certified by Abstention、M-17 SCoRE、M-47 CompCRC、M-23 Valid Stopping、M-24 CISE、M-25 ConfHit | 🔴（M-04/40/36/41）🟡（其余） |
| RW-4 | §1.1 第二段（续）post-selection/秩尺度/可行性理论定位 | **扩段**：C0 分数秩修正、post-selection marginal vs conditional、cap-to-∞ 软件失效类定位 | M-10 crBH（注明在投）、M-18 Confidence on the Focal、M-26 A level is not a rank、M-80 OptCS | 🔴（M-10/18）🟡（M-26/80） |
| RW-5 | 新增"现象溯源与评估口径"段（或并入 RW-1） | **新增**：精度≠选择价值长期先行 + 预算感知评价相邻 + 评价纪律 | M-32/30/31/07/15/22/29/45/33/35/05/06/16/28；评价纪律 M-11 RPA、M-12 Auditing Admission Gate、M-39 PRIB（均注明在投） | 🔴（M-11/12/05/06/16）🟡（其余） |
| RW-6 | 新增"同域生物序列可靠性"段 | **新增**：同表面同 proxy 家族最仔细 delta | M-09 Distribution-Constrained 5′UTR（同域最近）、M-48 PGPI、M-49 TCR-pMHC、M-27 BATA | 🔴（M-09）🟡（其余） |
| RW-7 | 基准背景段（或附录） | **扩段**：多表面基准先行 | M-53 ProteinGym、M-54 RNAGym、M-55 Fit4Function、M-58 PGF、M-59 PG-LLM、M-75 TadABench、M-76 Antibody DomainBed、M-77 AssayBench；Design-Bench 已引 | 🟡 |
| RW-8 | 编排-agent 段（**条件性**） | **仅当 V2.8 启用 agent 包装时新增**；否则不加。包装不作 headline，作系统贡献/未来工作 | 核心必引 M-87/88/90/93/95/96/99 + M-43/41/40/42/44；动机佐证 M-90 Minibinder Lab/M-93 BioDesignBench；定位 M-99 survey；WM+gate M-105 Aegis-VLA | 🟢（条件） |

### 9.2 措辞红线（🔴 全文扫描替换）

**禁止主张（overclaim 红线）**：
1. "首次发现/首次测量 proxy–function gap 现象"／"首次发现 tail 可靠性崩塌／平均精度≠选择价值"（M-05/06/07/15/22/29/30/31/32/33/35/45/79 等已记录；BEDROC 2007 长期先行）。
2. "首次提出等预算 functional regret 评估"／"首个预算感知选择评价框架"（M-16 BSDS 明确声称该 gap；M-05/06/15/60/69/81 相邻）。
3. "首个 conformal 保证用于蛋白/生物选择"（M-02 Nat Commun 2025、M-03、M-19/20/21、M-46、M-08、M-25、M-24）。
4. "首个 conformal 证书用于 proxy 部署／trust-fallback surrogate"（M-04/40/37/36/41/42/43/44/13/14/17/47/23/24/12）。
5. "首个前瞻固定预算 conformal 筛选"（M-03 TxConformal 已做前瞻固定预算抗生素 campaign）。
6. "C0 分数秩/池规模修正为首创"（M-10 crBH rank projection 同类问题不同解，须注明 concurrent 并区分）。
7. "post-selection conformal 有效性为首创"（M-18 conditional-on-selection、M-80 OptCS、M-13 自适应阈值；我方＝marginal 两臂 α/2 union bound 最简单两假设实例，须引以定位）。
8. "cap-to-∞/可行性地板修正为发现新 bug 类"（M-26/pyconformal 软件审计已记录同类失效；我方贡献＝在 post-selection 两臂证书中证明+修正）。
9. "conformal 生物分子设计 UQ 为首创"（M-01 Fannjiang PNAS22 奠基）。
10. 把"LLM 编排工具 + LLM-judged/启发式验证"当 headline（C 册：已被 GALILEO/RAC/Minibinder Lab/OIH/ProtAgents 等覆盖）。

**可主张的 novelty（组合 + 诚实刻画）**：
- "首个**可部署 dev 校准退化感知门控（trust-proxy/fallback-加性/abstain 三门）+ conformal top-t 精英覆盖证书（α/2 Bonferroni 后选择修正 + 分数秩池规模修正 + cap-to-∞）+ tie-robust 扰动守卫协议 + 跨模态（mRNA UTR/TIE、蛋白 DMS/荧光、AAV）固定池 BoN-vs-RandomN 等预算 functional regret 基准 + 预注册证伪纪律**的组合，用于生物序列 proxy 部署。"
- tail 可靠性与收益**关联（非优越）**的诚实刻画（n=18 反转、Williams p=0.88、信号消融 0 分歧）＋保守代价/敏感性失败双向披露。
- 退化 id 并列伪影**机制审计 + 可复现≠有效**（RBM20 三实现逐位一致仍崩塌）＋门控修复，作为现象的**生物序列多表面 operationalization**（非首次发现现象本身）。
- 若启用 agent 包装：以 RGS/CTC **统计门控为 agent 部署验证器/弃权裁决器**（非 LLM 主观判断/结构置信启发式），作系统贡献/未来工作。

### 9.3 补引（🔴 P0 12 篇必须；🟡 P1 32 篇强烈建议；🟢 P2 选引）

- **P0 12 篇全部新增**（§6.1）：M-01…M-12。其中 **M-01 Fannjiang PNAS22 当前完全未引＝显著缺口**，最优先。
- **P1 32 篇**（§6.2）：按 RW-2…RW-6 段落分配新增；在投稿（M-10/11/12/24/36/37/39）注明 OpenReview URL + under review/concurrent。
- **P2 42 篇 + P2-Agent 23 篇**（§6.3/6.4）：按篇幅与审稿需要选引；M-70 MarginTrace（desk-rejected）若引须注明状态或排除。
- **§1.1 未引证句补引**见 RW-1/§7.2。
- 引用纪律见 §6.5（在投/concurrent/双题录/同名不同篇/题摘错配）。

### 9.4 命名（🔴 首现消歧）

- **RGS**：首现全称保留 + 消歧声明（非 Regulator of G-protein Signaling 蛋白家族）；生物语境混淆风险高（§8.2.1）。
- **CTC-Gate**：首现展开"Conformal Top-t Certificate gate (CTC-Gate)"（当前全文未展开）+ 消歧声明（非循环肿瘤细胞/非时序分类）（§8.2.2）。
- **functional regret**：§2.1 定义处加与 simple regret/bandit regret 术语区分（§7.3）。
- "Reliability-Gated" 修饰词不独占，保留完整方法名，不依赖修饰词独占性。

### 9.5 投稿前复查（🟡）

- ICLR 2027 在投稿（crBH/CISE/R2P/TACR/RPA/Auditing Admission Gate/PRIB/MarginTrace）最新状态复查（可能修改/被拒/接收）；TMLR CCC 状态复查。
- 2026-12-03 之后新预印本再扫一次（时间窗外）。
- 待补扫渠道闭合（§10）：Google Scholar、PMLR/DBLP（MLCB/RECOMB/AISTATS/COLT）、bioRxiv 站内搜索、ConfAgents 原文 PDF 核对。

---

## 10. 遗漏风险汇总与待补扫渠道

### 10.1 三册共同/各自遗漏风险（合并）

| # | 风险 | 来源册 | 影响 | 缓解/待补扫 |
|---|---|---|---|---|
| 1 | **Google Scholar 未直接扫描**（FetchURL/curl 均 403/网络拒绝；内置浏览器在三子代理不可用） | A/B/C | Scholar 独有索引（部分会议/工作坊/学位论文/非 DOI 文献）可能漏 | **主会话补 Google Scholar sweep**（命名复核 + 现象/评估同义词） |
| 2 | **PMLR/DBLP 专门 proceedings 未直查**（MLCB/RECOMB/AISTATS/COLT） | A/C | 仅 proceedings、无预印本/镜像者可能漏 | **主会话补 PMLR/DBLP sweep**：MLCB 2023–2026、RECOMB 2024–2026、AISTATS/COLT 2024–2026 conformal+selection+protein |
| 3 | **bioRxiv 站内搜索盾**（Cloudflare/403/429） | A/B/C | 搜索独有排序/全文匹配可能漏；已用 Europe PMC PPR + Crossref posted-content（含新前缀 10.64898）+ API/JATS + 内容页直读替代 | **主会话用可登录浏览器复核 bioRxiv 站内搜索** |
| 4 | **Semantic Scholar 严重限流**（A 全程 429；B 部分成功后 900s 超时；C 仅 1 查询成功） | A/B/C | S2 覆盖不完整 | 已用 arXiv+EPMC+Crossref+OR 交叉替代；主会话可重试 S2 |
| 5 | **OpenReview 盲审在审全文不可见**（notes 端点人机验证；NeurIPS 2026 在审全文未公开） | A/B/C | 在审稿件重合无法排除；纯 forum 讨论/未公开摘要可能未取全 | 以 2026-12-03 可见状态为准；**投稿前复查在投稿状态** |
| 6 | **ICLR 2027 在投匿名稿状态不确定**（部分 desk-rejected/withdrawn） | A/C | 可能后续上 arXiv/修改/被拒；组件级重叠仍需引用 delta | 引用注明 under review/concurrent；MarginTrace desk-rejected、Checkpoint/Audit-Certified Routing withdrawn 须注明或排除 |
| 7 | **非英文文献未覆盖**（中文预印本/学位论文/期刊） | B | 可能漏 | 主会话酌情补 |
| 8 | **付费墙全文未读**（期刊仅摘要；个别 Tier 2 仅 280–300 字符片段） | A/B/C | 正文细节重合可能漏判（如对方是否在某附录做了 tie 守卫） | Tier 1/核心比对篇均完整摘要确认；Decision benchmarking 取 JATS 全文；其余以已读文本为限 |
| 9 | **ConfAgents 题摘错配**（arXiv 2508.04915 标题 conformal 多 agent 医疗，摘要实为 HealthFlow/EHRFlowBench） | C | conformal 机制无法从摘要确认 | **主会话核对原文 PDF**；不凭标题判定 |
| 10 | **arXiv 分词漏检**（`all:"X"` 对连字符词 UTR-LM/mRNA-GPT/CTC-Gate 敏感） | C | 命名 0 命中不代表绝对无碰撞 | 命名结论以 Google Scholar/全文检索复核为准 |
| 11 | **时间窗**（重点 2023–2026；2026-12-03 之后新预印本不在覆盖内） | A/B/C | 极新者可能漏 | **投稿前再扫一次**；2026-11/12 极新已捕获（§6.5.2） |
| 12 | **同义措辞可能未尽** | B | 已覆盖 surrogate-function mismatch/predictor-utility/score-fitness/fidelity regret/alignment gap/reward overoptimization/Goodhart 等，仍可能有未想到表达 | 主会话补同义词 sweep |
| 13 | **术语新颖≠概念新颖** | A | "proxy-function gap"/"functional regret" 精确术语 0 命中，但概念相邻域已拥挤 | 按 §5.2 收窄八条宽口径 |
| 14 | **novelty 审计本质无法证明"不存在"** | A | 只能证明"在可达渠道+检索式下未发现整体抢占者" | 残余风险见 1/2/3/5；headline 裁决为"未被整体抢先"而非"绝对首创" |

### 10.2 待补扫渠道清单（主会话行动）

1. **Google Scholar**：命名复核（"Reliability-Gated Selection"/"CTC-Gate"/"proxy-function gap"/"functional regret" 生物义）+ 现象/评估同义词 sweep。
2. **PMLR/DBLP**：MLCB 2023–2026、RECOMB 2024–2026、AISTATS/COLT 2024–2026（conformal+selection+protein+regret+gating）。
3. **bioRxiv 站内搜索**（可登录浏览器）：conformal selection protein/UTR/AAV、reliability gate deployment、functional regret equal-budget、degenerate predictor tie。
4. **Semantic Scholar 重试**（限流恢复后）：补全 B/C 册未完成查询。
5. **ConfAgents 原文 PDF**（arXiv 2508.04915）：核对题摘错配，确认 conformal 机制是否存在。
6. **在投稿状态复查**（投稿前）：ICLR 2027 crBH/CISE/R2P/TACR/RPA/Auditing Admission Gate/PRIB/MarginTrace；TMLR CCC；AISTATS 2027 Certified by Abstention。
7. **2026-12-03 之后新预印本再扫**（arXiv submittedDate 降序 + bioRxiv/EPMC）。

---

## 11. 复核记录（≥3 遍，数字/URL 对照三册）

> 本节记录合并子代理对主报告所做的复核（对照 A/B/C 三册原文，脚本化逐条核验）。共执行 4 遍（标识符 / 数字 / 结构覆盖 / 日期venue），满足 ≥3 遍要求。

**第 1 遍 · 标识符存在性（URL/DOI/arXiv ID/OpenReview ID）**
- 方法：正则提取主报告全部 arXiv ID（`\d{4}\.\d{4,5}`）、DOI（`10.\d{4,9}/…`）、OpenReview forum ID，逐一检查是否见于三册合并原文。
- 结果：**85 个 arXiv ID、44 个 DOI、22 个 OpenReview forum ID 全部在三册中存在，0 缺失**（DOI 初查 5 个"缺失"系正则把中文括号注释并入，修正归一化后 0 缺失）。无臆造标识符。

**第 2 遍 · 关键数字对照**
- 方法： curated 117 个数字串（逐篇 delta 中的样本量/相关系数/百分比/计数/阈值），逐一检查是否见于三册；三册未见者再对照论文 V2.7。
- 结果：**117 个数字全部命中三册**，唯一例外锚点数字 **"10/12"（oracle 匹配）来自论文 V2.7 摘要/贡献（已只读确认）**——三册仅写"oracle 匹配"未带计数（C E1），故该数字以论文为准。其余如 21,362/72 cells/0.369/0.113/0.801/30/52/330/360（M-05）、217/2.47M/<1/5/r=0.44/216/217/0.877–0.963（M-06）、0.84→0.32/53.4%（M-15）、20,327/7731/9.5–11.4%/0.107/0.063（M-22）、0.841@0.90/0.904/0.303@q=0.2（M-29）、53.95%/27.62%/27.55%（M-39）、0.932/0.718/0.214（M-74）、0.8992<0.9/0.248/0.38%/18.45%/−2.41%/ρ=0.879/0.927（锚点）等均逐字命中三册。

**第 3 遍 · 结构完整性与三册覆盖**
- M 编号：**M-01…M-109 无缺号**（109 个唯一条目）；P0=12（#### 标题）、P1=32、P2=42、P2-Agent=23，与 §6.0 仲裁规则计数一致（P1=A 剩 14+B 9+C 4+C 跨域 5=32；P2=A 剩 8+B 17+C 10+B§5 移交 6+C§5.3 1=42）。
- 表格行一致性：每个 P1/P2/P2-Agent 条目恰在 §3 比对表与 §6 题录表各出现一次（无意外重复）；M-02/M-10 另在 §4.1 去重表出现。
- **§9 修改清单引用闭合：57 个唯一 M 引用全部有定义（max M-105 ≤ 109），0 未定义**。
- 三册覆盖：A 册 **T1-1…18 全部字面收录**；**T2-1…42 全覆盖**（16 条字面 + 其余经 §3.5 范围指针 T2-6/11/12、T2-15/22–26/32–39、T2-16–21/27–31/40–42 覆盖，脚本验证 missing=[]）；B 册 **A1…A7、B1…B23 来源标签全部字面收录**，§5 背景族/移交 A 项经 §3.5/§3.3 收录；C 册核心条目（§3.A–E）经 M 条目或 §3.5 范围指针（C10–C25/B3–B5/B7/B9/E5–E7）+ 名称收录，名称抽查（ConfAgents/ObjMimic/ProteinJEPA/IsoAlign/V-JEPA/Target-Budget/Selection-Regret/Bits Beat Tokens/Audit-Certified Routing/Learning-to-Defer/FLARE/ProteinDPO/Box Thirding/PULSE/RiboPO/codonGPT/GROOT 等）**全部在文**。
- **§5.2 八条宽口径主张齐全（行 1–8）**。
- 作者标注修正：M-73/75/76/85/86 原误标"（匿名）/（见 X 册）/Cao D D"，经核对 C/B 册未列作者（Cao D D 实为 FLARE 作者，非 A False Average），**已统一改为"（X 册未列作者）"**，不臆造。

**第 3b 遍 · 日期/venue/状态抽查**
- 方法：抽取 P0/P1/P2 全部 76 个日期/venue 字符串（含 arXiv v1/v2 日期、期刊日期、OR 日期、PMID、卷期），逐一检查见于三册。
- 结果：**76 个日期/venue 字符串全部命中三册，0 缺失**。状态标注（在投/concurrent/withdrawn/desk-rejected/forthcoming/已发表）与三册一致；同名不同篇（ConformalGuard COLM≠ARR）、双题录（M-18/M-40）、题摘错配（ConfAgents）均已注明。

**复核结论**：主报告题录/数字/URL/日期均转录自三册并经 4 遍脚本化对照，无臆造；唯一论文来源锚点数字（10/12）已只读核实并标注。结构完整、引用闭合、去重与覆盖无遗漏。

---

## 12. 附录：三册文件信息与合并审计轨迹

| 册 | 文件名 | 行数 | 大小 | 核心交付 |
|---|---|---|---|---|
| A | PRIOR_ART_NOVELTY_AUDIT_A_AGENT_20261203.md | 431 | 76,720 B | 门控/选择性/conformal 部署；Tier 1 18 + Tier 2 42；P0 4/P1 15/P2 9；八条宽口径收窄；命名裁决 |
| B | PRIOR_ART_NOVELTY_AUDIT_B_AGENT_20261203.md | 262 | 47,844 B | 现象/评估/多表面；Tier A 7 + Tier B 23 + Tier C 背景；P0 4/P1 9/P2 9 组；§1.1 未引证句判定；名称查重 |
| C | PRIOR_ART_NOVELTY_AUDIT_C_AGENT_20261203.md | 388 | 103,744 B | agent/FM 决策×生物设计；§3.A–E 详表 + §4 外围 ~70；C 直接相关 28 + 移交 B 最高优先 + 移交 A；agent 包装 novelty 裁决 |

**合并审计轨迹**：
- 真跨册重复 10 组已合并（§4.1）；任务提示潜在重复中 3 项核实为 A 册独有（§4.2）；易混淆不同篇 5 组保留独立（§4.3）。
- 优先级仲裁：crBH A-P1→P0；Distribution-Constrained 5′UTR C-必引→P0；Abstention Spends A-P2/B-P1→P1；PGPI A-P2/C-相关→P2；Confidence on the Focal 双题录合并（venue 以 A 册 JRSS-B forthcoming 为准）；Safe Model Routing=Proactive Routing 双题录合并。
- 八条宽口径收窄以 A §6.2 为骨架，B/C 证据充实抢占者列（§5.2）；C 册组件级警示另列 §5.3（不另立宽口径）。
- 本报告仅合并三册 + 只读核对论文（§1.1 句/CTC 展开/RGS 首现），**未修改论文/图/PPT/其他任务文件，未跑实验**。

*主报告完。统一逐篇比对表见 §3；去重映射见 §4；preempt 裁决见 §5；补引清单见 §6；§1.1 修复见 §7；命名消歧见 §8；论文 V2.8 修改清单见 §9；遗漏风险/待补扫见 §10；复核记录见 §11。*