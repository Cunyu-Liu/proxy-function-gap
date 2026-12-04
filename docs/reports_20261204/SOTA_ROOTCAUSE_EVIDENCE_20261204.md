# SOTA / 基线对照表 + 根因树证据审计 · 2026-12-04

> **审计立场：独立研究尽调（ICML 资深审稿人 + ML 实验审计员），只读取证、不辩护、不编造。**
> 本报告回答两问：(1) 本项目方法相对各类基线/外部 SOTA 的真实位置与统计意义；(2)「性能没有明显提升」的根因树证据，以及哪个实验最能区分**实现问题**与**科学假设问题**。
> **性质：只读审计。** 未跑任何高成本实验、未改任何代码/数据/checkpoint/冻结工件。所有「重算」均为对冻结 JSON 的只读提取/描述性推导，不构成新 test 评价、非预注册。唯一新建产物＝本文件。
> **审计对象（只读）**：`HANDOVER_20261201.md`（R9 + R10/R11 增补）、`deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`（V2.8）、`deliverables/reports/docs/PRIOR_ART_NOVELTY_AUDIT_20261203.md`、`GATE_INCREMENT_AUDIT_20261202.md`、`NARRATIVE_EVIDENCE_AUDIT_20261202.md`、`deliverables/reports/docs/gate_cross_task_20261204/{RESULTS,RESULTS_TABLES,STRONG_ARM_ABLATION}.md` 及 `.pool_staging/` 冻结 JSON。

## 证据类型 legend（每条结论必带）

| 标签 | 含义 | 可信度口径 |
|---|---|---|
| **F** | 冻结工件，本审计**直接只读重算/提取**核对 | 高（逐位/逐字段） |
| **D** | 项目文档转录，已被先前独立审计对照冻结件核验，本审计抽查 | 高（依赖先前核验链） |
| **L** | **外部文献报告值，论文原文未复现**；转录链＝原文→A/B/C 三册→合并审计→本报告 | 中（未读原始 PDF，仅转录） |
| **I** | 本审计**推断 / 描述性重算**（非新检验、非预注册） | 标注为推断，不作主张 |
| **U** | **未知 / 未验证** | 不编造 |

置信度另标：**高**（F 逐位核对）/ **中**（D/L 转录链完整但原文未复现）/ **低**（I 推断）/ **未知**（U）。

---

## 1. SOTA / 基线对照表

### 1.0 总口径（先读，否则下表会被误读）

- **估计量**：等预算 BoN-16 functional regret vs RandomN 配对 contrast；`regret = max_x Y(x) − Y(x_sel)`；200 算法种子 × 5000 簇 bootstrap（生物簇单元＝pool/gene/position/tile/suffix50），百分位 95% CI + 双侧 sign-p。**显著**＝CI 上界<0 ∧ p<0.05；**实质**＝额外 rel≥10%（项目内部先验锚，非领域标准）。〔F：论文 §2.1，`PAPER1_RGS_METHODS_V2_2_20261201.md:59`；10% 锚出处见 §1.5〕
- **数据设置**：17 冻结面中 16 面回顾性（test 半区曾被更早冻结协议评价）；ESM2 面是已见 split 上的新模型族；eTIS 准前瞻（先冻结后一次 test）但数据先公开；第 18 面 analysis-prospective（冻结先于标签**访问**，非下载）。**没有任何面是 publication-prospective 盲测。**〔D：论文 Draft status `:9`、§5 `:355-359`〕
- **预算**：B=16 提案/选择；R11 九库＝每域 200 目标先导标签 + 16 候选；GFP R10＝1410 校准标签 / 16,000 测试池。
- **公平性总则**：gated 与 always-proxy/always-fallback 用**同一冻结 test、同一 bootstrap 重采样流**配对，公平；但**两臂选择器 gated 恒等于一个盲策略**（结构性，见 §1.5）。oracle 用 test 知识，**不可部署，仅上界**。外部文献**不同数据集/指标/预算，无 head-to-head，不可直接比数值**。

### 1.1 部署策略 / 门控基线（12 部署面口径，gate_increment 冻结审计）

冻结源：`.pool_staging/gate_increment_staging/results/{summary,per_surface}.json`（协议 SHA `0393ae21…4d57`，52 输入哈希前后复验；R2 695 + R3 224 = 919 项复核 0 失败）。**回顾性、非盲测、零新 test/零重训/零重打分/零新 bootstrap 随机性。**〔F：summary.json `nature`/`inputs_verified`/`protocol_sha256`〕

| 方法 | 来源 | 数据集 | 指标 | 结果（12 部署面） | 预算 | 数据设置 | 是否公平 | 是否已复现 | 备注 |
|---|---|---|---|---|---|---|---|---|---|
| **gated（RGS v3.2 部署）** | 本项目 v3.2 弃权门控 + v3.1 选臂 | 17 面中 12 部署面（mRNA/蛋白/AAV/eTIS） | rel% vs RandomN；显著/实质 | **12/12 显著、7/12 实质（≥10%）**；5 面显著但<10% | B=16，200 种子×5000 boot | 回顾性非盲 | 与盲策略同 test 配对＝公平；但 vs RandomN 是**弱基线** | **是**（F 逐位） | headline 双数字铁律；不得写「100%」无限定 |
| **always-proxy（恒主臂）** | 盲策略基线 | 同上 | 同上 | **11/12 显著、7 实质**（I 描述性重算，见 §1.5）；oracle 匹配 **10/12**（I） | 同上 | 同上 | 公平 | 是（F arm 均值） | 与 gated 在 10 面**逐位同值**（trust 时等价）；差异仅 eTIS/GB1 |
| **always-fallback（恒回退）** | 盲策略基线 | 同上 | 同上 | **6/12 显著、3 实质**（I 描述性重算）；oracle 匹配 **2/12**（I） | 同上 | 同上 | 公平 | 是（F） | gated 显著胜它仅 **5/12** |
| **oracle-gate** | test 知识上界 | 同上 | 同上 | **12/12 显著、8 实质**（I）；gated 匹配 **10/12** | 同上 | 同上 | **不可部署**（用 test 标签选臂） | 是（F argmin） | 17 面口径上界被 RBM20 id 伪影臂污染；12 部署面口径干净 |
| **uncertainty-gate（ensemble-disagreement）** | 朴素自适应基线 | **仅 8/16 面有定义** | 同上 | **8/8 坍缩为 always-fallback**（trust=False）；gated 显著胜 **3/8** | 同上 | 同上 | 公平但**覆盖局限**（8 面 N/A 不编造） | 是（F policy_audit） | 该基线偏弱（几乎从不信任 proxy）；非所有不确定性门的代表 |
| **learned-gate（LOO 线性 logit）** | 学习门控消融 | 17 面元样本（5 dev 特征） | 机械选对/显著且选对 | **13/17 选对、12/17 显著且选对**；坍缩为基率+eTIS 例外 | 同上 | 跨面元学习**非前瞻**（训练标签＝已冻结 test 更优臂） | 计数口径奖励忽略退化保护 | 是（F learned_gate summary） | **不优于 CTC v2（14/13）**；+2 净选对来自翻转刻意保守决策 |
| **CTC-Gate v2/v2.1（证书门）** | conformal 证书 | 19 行（12 共有面 + eTIS + ESM 等） | 机械选对；top-t 覆盖 | **10/12 共有面选对**（含 eTIS 11/13）；6/6 ESM 结构性正确；19/19 决策 v2.1 不变 | 同上 | 回顾性 | 公平 | 是（F ctc_gate_v2_1 summary） | 证书界 **top-t 前缀≠BoN-16 遗憾**；13/19 前缀>80% 池近平凡 |
| **RCPS 变体（Bentkus risk-first）** | 证书语义消融 | 18 冻结面 | trust 计数；risk 控制 | trust **9/18**（CTC 15/18）；一致 12/18；机械选对 12/18 | 同上 | 回顾性 | 公平 | 是（F rcps summary） | 小 dev 不可证（k≥45）→拒绝是**样本复杂度陈述非信号否定**；Ogden 保守翻转（P2 证伪） |

**gated vs 强基线逐面配对差（F，`per_surface.json` 直接提取，负＝gated 更优）：**

| 面 | gated 臂 | oracle 臂 | gated−always-proxy Δ [CI] (p) | gated−always-fallback Δ [CI] (p) | gated−oracle Δ (p) |
|---|---|---|---|---|---|
| T-cell r1 | primary | primary | 0（重合） | −0.642 [−1.531,−0.486] (0.0004) **优** | 0 |
| T-cell r2 | primary | primary | 0 | −0.642 [−1.702,+0.063] (0.0752) ns | 0 |
| HepG2 | primary | primary | 0 | −1.007 [−2.536,+0.006] (0.0532) ns | 0 |
| Ogden | primary | primary | 0 | −1.282 [−1.849,−0.795] (0.0004) **优** | 0 |
| **GB1** | fallback | **primary** | **+1.053 [+0.460,+1.457] (0.0008) 差** | 0 | **+1.053 (0.0008)** |
| GFP | primary | primary | 0 | −0.954 [−1.098,−0.747] (0.0004) **优** | 0 |
| AAV9 | primary | primary | 0 | −1.131 [−2.643,−0.727] (0.0012) **优** | 0 |
| Cao EDL | primary | **fallback** | 0 | +0.123 [−1.126,+0.771] (0.8738) ns | +0.123 ns |
| GBA1 | primary | primary | 0 | −0.237 [−0.334,−0.101] (0.0004) **优** | 0 |
| RAD51D | primary | primary | 0 | −0.135 [−0.284,+0.030] (0.1084) ns | 0 |
| GCK 错义 | primary | primary | 0 | −0.133 [−0.351,+0.064] (0.2915) ns | 0 |
| eTIS | fallback(ridge) | fallback | **−559.678 [−698.056,−296.946] (0.0004) 优** | 0 | 0 |

〔F：本审计逐面提取 `per_surface.json` `contrasts.gated_minus_*`，与 `GATE_INCREMENT_AUDIT_20261202.md:62-75`、论文 §3.1c `:176-189`、HANDOVER §3.1d `:220-233` 三处一致。〕

**计数（F，summary.json `aggregates`）**：胜 always-fallback **5/12**、胜 always-proxy **1/12**（eTIS）、显著差于 always-proxy **1/12**（GB1）、差于 always-fallback **0/12**、oracle 匹配 **10/12**、oracle 差距显著 **1/12**、同时胜两盲 **0/12（结构性）**、不确定性门有定义 8/16、gated 显著胜不确定性门 3/8。**P1 未达成（5/10<6）、P6 证伪判据成立（0/12）。**

### 1.2 打分器（proxy 臂）基线对照

| 方法 | 来源 | 数据集 | 指标 | 结果 | 预算/设置 | 是否公平 | 已复现 | 备注 |
|---|---|---|---|---|---|---|---|---|
| **plain CNN proxy（MSE）** | 本项目冻结代理 | Sample 5′UTR 四 mRNA 上下文 | rel% vs RandomN | T-cell r1 22.76 / r2 6.82 / HepG2 20.53 / HEK(v1) 2.60 ns | B=16，position/gene 簇 split | 同数据同协议＝公平 | 是（F） | 训练家族内强；跨家族失效（Cao/eTIS） |
| **one-hot ridge** | 自由基线 | 同上四上下文 | ridge−CNN 遗憾差 | **3/4 落后 CNN**（r1 +1.136 / r2 +0.439 / HepG2 +0.133），HEK 优（−0.301）；四上下文均胜 RandomN | alpha=1000，同 Sample train | 公平（固定池） | 是（F onehot_ridge_summary） | held-out 位置无训练支撑→近常数→id 伪影风险（GBA1/RBM20） |
| **COM-style 保守目标** | COM 适配（**非官方权重**） | 同上四上下文 | COM−CNN p | **全 ns**（p=0.2294/0.4318/0.9751/0.6555）；com_wins=[] cnn_wins=[] | 同 Sample train/dev manifest | **公平性限定：`official_com_weights=false`**，是 COM-style 适配非原版 COM | 是（F com_comparison_summary） | 保守性买不到固定池选择价值；**不得读作「击败原版 COM」** |
| **ESM2 t6_8M + ridge** | 预训练表征 | GBA1 GSE346421 / RAD51D GSE312720 / GCK 错义 GSE304851 | rel% vs RandomN | **29.78 (p=0.0004) / 24.67 (p=0.0088) / 9.79 (p=0.0004)** | position 簇 split，已见 split 新模型族 | 公平（同 split 同 head）；**非盲** | 是（F esm_scale + rgs_v31） | 三外部收益面；零并列、三口径逐位不变 |
| **ESM2 t12_35M + ridge** | 规模消融 | 同上三面 | rel%；配对 35M−8M | **31.50 / 32.72 / 5.82**（p=0.0004/0.0004/0.0076）；配对 p=**0.335/0.386/0.076 全 ns** | 同 read-only split，train-internal alpha | 公平；非盲已见 split | 是（F esm_scale summary） | **只主张「不低于 8M+显著性保持」，不主张 35M 显著优于 8M**；GCK 单调性证伪 |
| **k-mer 组成 ridge（长度无关）** | 插入面修复 | Ogden 插入变体池 | rel% | **11.92 (p=0.0044)**；门控选 padded one-hot 14.83 (p=0.0028)；配对 +0.247 p=0.466 ns | 平衡 split 7243/1552/1552 | 公平 | 是（F ogden_insertion_v2） | 不主张长度无关优于 padded；test R²=−0.371 但排序有价值 |
| **transformer-MSE / EDL** | 架构梯 | Cao PC3（基因隔离 split） | rel% | **1.595 / 2.2006 (p=0.0228)**；adapted_mlp −0.063 / adapted_ridge 1.026 | test 2138/707 基因 | 公平；**与全池旧代理 0.384% 是不同估计量非配对** | 是（F arch/cao_pc3 + p1c） | 四架构均<10%；同架构 Ogden EDL 40.28≈CNN 39.51 (p=0.67) |
| **加性核 / 二阶交互核 / XGBoost** | R11 B 卡架构比较 | avGFP 7046 训练 / 16000 测试 | BoN-16 效用；对 CNN 增量 SD | CNN **3.1160**；加性 3.1085（−0.0089 SD，9/16 池）；交互 3.0370（−0.0930，2/16）；XGB 3.0113（−0.1233，1/16）；历史 ridge 2.1983 | 新模型 train-internal 80/20 选超参 | **资源不对称披露**：历史 CNN 曾用 dev 选模/早停，新模型 train-internal；禁止架构普适优势主张 | 是（F architecture_summary） | 三者均不达升级门槛（≥0.02 SD ∧ ≥12/16 池）；交互 vs 加性 −0.0841 SD、0/16 |

〔F 来源：`com_comparison_summary.json`、`onehot_ridge_summary.json`、`esm_scale_staging/results/summary.json`、`paper_v2_staging/arch/{cao_pc3,ogden}_summary.json`、`v11_round2/p1c_cao_adaptation_summary.json`、`ogden_insertion_v2_staging/results/summary.json`、`gate_cross_task_20261204/architecture_summary.json`。本审计逐字段提取核对。〕

### 1.3 R11 九库跨任务门控对照（2026-12-04 新冻结，A/D 卡）

冻结源：`deliverables/reports/docs/gate_cross_task_20261204/{gate_summary,scale_summary}.json`、`RESULTS_TABLES.md`。**历史数据重放，非盲测、非前瞻。** 指标＝六家族等权选对率 + 距余池 oracle 损失（SD，越低越好）；每域 200 目标先导标签、16 候选、200 种子（0–199）。〔F〕

**A 卡·九库六家族 macro（`gate_summary.json` `macro`，F 提取）：**

| 政策 | 新目标标签 | 选对率 | 损失（SD） |
|---|---:|---:|---:|
| 源校准·双条件 | 0 | 71.25% | 0.0752 |
| 源校准·双条件+历史退化保护 | 0 | 79.58% | 0.0215 |
| 源校准·仅实际效用 | 0 | 78.67% | 0.0225 |
| 目标校准·双条件 | 200 | 80.58% | 0.0539 |
| 目标校准·双条件+保护 | 200 | 86.92% | 0.0160 |
| **目标校准·仅实际效用** | 200 | **88.67%** | **0.0148** |
| 源校准·CTC | 0 | 63.06% | 0.1185 |
| 目标校准·CTC | 200 | 65.17% | 0.1176 |
| 恒选主臂 | 0 | 66.17% | 0.1855 |
| 恒选回退 | 0 | 33.83% | 0.3572 |

**预注册判据裁决（F，`gate_summary.json`）：**
- 门头消融（目标·仅效用 vs 目标·无保护双条件）：+8.08pp / −0.03906 SD → **通过**（`head_effect.passed=true`）。
- 校准来源（目标·仅效用 vs 源·仅效用）：+10.00pp / −0.00772 SD → **损失降幅未达 0.01 SD，不通过**（`source_effect.passed=false`）。
- 工程外测额外损失：混凝土 **+0.04294 SD > 0.02 容忍** → **通用升级否决**（`upgrade=false`）；翼型 −0.0833 SD。
- 混凝土反例诊断（`engineering_complement.json`，F）：先导/余池主−回退效用差 Spearman **−0.923**、赢家相反 **105/200**；翼型 −0.963、31/200。**事后诊断，未识别抽样比例 vs 臂间距的独立因果。**

**D 卡·双强臂（ESM2 35M primary vs 8M fallback，GBA1/RAD51D/GCK 错义 A，`scale_summary.json`，F）：**

| 政策 | 选对率 | 损失（SD） |
|---|---:|---:|
| 源·仅效用 | 69.67% | 0.0478 |
| 目标·保护双条件 | 65.67% | 0.0462 |
| **目标·仅效用** | **88.33%** | **0.0150** |
| 恒 35M | 66.67% | 0.0735 |
| 恒 8M | 33.33% | 0.0775 |

- 同目标标签删尾部召回条件：**+22.67pp / −0.03114 SD → 通过**（`head.passed=true`）。
- 固定门头换目标先导：**+18.67pp / −0.03275 SD → 通过**（`source.passed=true`）。
- 目标·仅效用损失低于恒 35M/恒 8M（`beats_fixed=true`）。
- **限定（D，RESULTS.md:43）：仅适用三套既有 ESM 对照，不回填历史 17 面，不删除 A 在简单对手上的零增量，非跨领域 SOTA。**

### 1.4 外部文献报告值（**全部标『论文原文未复现』**，L）

> 转录源：`PRIOR_ART_NOVELTY_AUDIT_20261203.md`（其 §11 记录 117 数字串已对照 A/B/C 三册 4 遍核验）。**本审计未读任何原始 PDF/全文**；下列数值仅转录，置信度＝中，**不可作为本项目复现结果引用，不可与本项目 rel% 直接比大小**（数据集/指标/预算均不同）。

| 工作（统一编号） | 来源/venue | 数据集 | 指标 | 报告值（L，原文未复现） | 与本项目可比性 | 备注 |
|---|---|---|---|---|---|---|
| **Fannjiang et al.**（M-01） | PNAS 2022 | 蛋白 fitness 预测 | feedback covariate shift 置信集覆盖 | 无直接可比数值；构造考虑反馈移位的预测置信集，有限样本保证 | **不可比**（预测 UQ≠部署门控/精英覆盖） | conformal×生物设计奠基；审计行 68-72 |
| **TxConformal**（M-03） | bioRxiv 2026-04-30 | 6 真实任务（含突变移位蛋白结构稳定性） | FDR 控制短名单 | FDR 10% 时比基线**多识别 ~10× 蛋白**、回收 **>90%** 有价值候选；组合遗传扰动假阳性减半；**前瞻固定预算抗生素 campaign** 预测假阳性与实验吻合 | **不可比**（FDR≠top-t 精英覆盖；稳定性≠功能选择价值） | 抢占「首个前瞻固定预算 conformal 筛选」；审计行 80-84 |
| **Functional protein mining**（M-02） | Nat Commun 2025 | 蛋白搜索/同源/酶分类 | FDR + 校准功能概率 | 无需训练新模型达 SOTA 酶分类（**定性，无统一数值**） | **不可比**（分类检索 FDR≠部署门控） | 抢占「conformal 保证用于蛋白选择」；审计行 74-78 |
| **Decision benchmarking**（M-06） | bioRxiv 2026-10-20 | 217 ProteinGym assay / 2.47M 变体 / 95 预测器 | matched-cost 决策基准 | 校准后零样本精度解释发现变异 **<1/5**；零样本相关 vs 校准 top-1% recall **Pearson r=0.44**；calibrated priors 在 20–100 测量超 budget-matched additivity；measured additivity 在 50–100 测量后 top-variant discovery 反超零样本（global ranking ~500）；leave-one-protein 216/217；扰动 retention 0.877–0.963 | **部分相邻**（matched-cost/selection-vs-random/assay-bootstrap），但序贯测量≠固定池 BoN | 评估口径侧最接近先行；审计行 98-102 |
| **Fidelity Regret**（M-05） | arXiv 2026-11-17 | 遗传回路 21,362 设计（5 gate 库×3 物种，72 cells） | 归一化 simple regret | 均值 **0.369**，仅 6 cells 零 regret；同一酵母库 cytometry quality **0.113** vs growth burden **0.801**；oracle whitelist 保留≥25% 空间仍 30/52 cells 正 regret；α=0.34 预算重打分均值超额 regret **0.016**（cheap-only 0.305 / reference-only 0.034），330/360 cells 改善 | **部分相邻**（matched-budget simple regret），但单设计 per-cell≠BoN-vs-RandomN 配对 | 现象+评估组合最接近先行；审计行 92-96 |
| **Risk-Controlled DFT**（M-04） | arXiv 2026-10-14 | 8 dataset-MLIP 对（材料） | CRC 路由 | 比 committee 基线**少路由 7%/14%** 构型到 DFT | **不可比**（fallback=昂贵 oracle DFT≠廉价加性模型；材料≠生物） | 概念最接近 trust/fallback conformal 部署；审计行 86-90 |
| **PRIB Failure-Aware**（M-39） | ICLR 2027 在投 | 30000 MGnify Stability 冻结 replay | 固定预算 low-stability recall | 8192 标签 recall **53.95%** vs Random **27.62%** / Uncertainty **27.55%** | **部分相邻**（蛋白+固定预算+冻结 replay+tail recall），但主动测量选择≠部署门控 | 在投/concurrent；审计行 168 |
| **BATA**（M-27） | arXiv 2026-09-29 | GB1/PABP/TrpB | 序贯 AL final best fitness | 480 测量后 final best 平均 task rank **1.67** | **不可比**（序贯 AL≠固定池）；GB1 表面重合 | 审计行 156 |
| **Abstention Spends**（M-29） | arXiv 2026-11-01 | 分子 scaffold shift（lipophilicity/BBBP） | conformal 校准 + 选择性预测 | train-scaffold PICP **0.841@0.90**，novel-scaffold 恢复 **0.904**；弃权分追踪局部标签方差（偏 Spearman 0.067/0.047）；区间宽度/ensemble 方差门控**从不改善 hit precision 超过点预测排序**；exact conformal selection FDR **0.303@q=0.2** | **现象相邻**（不确定性门不增益≈本项目 8/8 坍缩） | 审计行 158 |
| **scaffold-shift benchmark**（M-22） | Comput Biol Chem 2026 | 6 靶标 / 20,327 化合物 / 7731 scaffold | 覆盖/效率/风险选择 | raw 90% ensemble 仅 **9.5–11.4%** 覆盖；LCB 选择降平均活性 **0.107 pActivity**、降 top-decile hit rate **0.063** | **现象相邻**（校准≠决策效用） | 审计行 151 |
| **RPA**（M-11） | ICLR 2027 在投 | PDE FM/LCBench/PD1 | usage vs matching 分解 | usage 解释 **87%** gain-over-random；固定两模型对＝六模型池同返回态**省 40% 训练** | **评估纪律同构**（弱基线批判+固定 portfolio 强基线） | 须引以定位 gate_increment novelty；审计行 128-132 |
| **Auditing Admission Gate**（M-12） | ICLR 2027 在投 | 54 公开 checkpoint 对（safe RL） | 联合 completion–violation 准则 | **0/54 qualified** vs 预治疗 deployable rate-matched mixer | **结构级同构**（双臂门+证书+公开对照失败+置换 stress） | 审计行 134-137 |
| **AMP split audit**（M-74） | bioRxiv 2026-11-23 | DRAMP 5.0 | random vs cluster-disjoint MCC | random split MCC **0.932** vs cluster-disjoint **0.718**（差 **0.214**） | **split 泄漏相邻** | 审计行 208 |
| **ESM-2 量化**（M-28） | bioRxiv 2026-08-15 | 201 assay / 2.41M 变体 | 均值 vs 单 assay | INT8 3B vs fp32 均值不可区分（p=0.34）却把单 assay ρ **0.591→0.223** | **现象相邻**（均值掩盖失效+cluster bootstrap） | 审计行 157 |
| **Pricing Audits**（M-15） | ACE 2026-11-03 | 扩散图像 + LLM 数学 | proxy 相关 range restriction | PickScore–HPS 相关全池 **0.84→top 10% 0.32**；API judge near-ties 仅 **53.4%** 与 target 一致 | **现象级抢占宽口径**（tail 崩塌） | 审计行 144 |
| **BEDROC**（M-32） | J Chem Inf Model 2007 | 小分子 VS | 早富集 | 全局 ROC/AUC 不反映顶部早富集（**现象，无统一数值**） | **长期先行**（精度≠顶部选择价值 2007 已确立） | 现象溯源必引；审计行 161 |
| **CRISPR conformal**（M-08） | arXiv 2026-11-11 | CIRCLE-seq off-target | 证书可行性 + 泄漏 | cohort 仅 10 guides，2000 池@10% 需 20000→**>96% splits 接受集为空**；按 sequence 分组 CV 致 train/test 同 guide 泄漏，纠正后 per-guide fidelity 崩塌；free baselines 不被训练 oracle 击败 | **证书可行性+校准卫生相邻** | 审计行 110-114 |

**外部对照总裁决（I，基于 L 转录）**：没有任何外部工作在本项目的**同一固定池、同一等预算 BoN-vs-RandomN、同一 tie-robust 口径**下被复现或直接比较。外部数值**只能用于定位 novelty 与现象先行性，不能用于「我们比 SOTA 高/低 X%」的主张**。本项目相对外部最接近先行（Decision benchmarking / Fidelity Regret / RPA / Auditing Admission Gate）的增量＝**可部署退化感知三门 + coverage-first top-t 证书 + tie-robust + 跨模态固定池等预算基准 + 预注册证伪纪律的组合**（D：PRIOR_ART §5.1，审计行 307-318）。

### 1.5 四个 headline 计数的统计意义（审稿人视角）

**(a) 「gated 12/12 显著 vs RandomN」——弱基线主张，统计上真实但解释力有限。**
- 显著性来自冻结 contrast，sign-p 地板＝2/5001≈**0.0004**（5000 bootstrap）；7 面达地板。〔F：per_surface p 值〕
- **RandomN 是弱基线**：任何携带排序信号的臂都大概率胜它。胜 RandomN **不蕴含**胜强基线。〔D：GATE_INCREMENT_AUDIT:24,90-91〕
- **跨面 FWER 敏感性**：Bonferroni 0.05/17=0.00294 下，13 显著缩至 **7/17**（GCK 全池 p=0.0032、GB1 p=0.0036 出局）。辩护＝每面独立预注册，但应主动披露。〔D：NARRATIVE_AUDIT:318；论文 §5 `:357`〕
- **5/12 显著但<10%**（AAV9 0.81 / Cao 2.20 / GB1 3.42 / T-cell r2 6.82 / GCK 错义 9.79）：**显著≠实质≠值得部署**。〔F：v3.2 rows test_rel_pct〕
- **10% 门槛是项目内部先验锚**：Cao 冻结协议明文「the weakest positive V10 scenario is 17.7%」，10% 锚于其下，**非外部/领域标准**；阈值敏感性 ≥9%→8 实质（GCK 错义恰在边界）。〔F：`p1a_cao_pc3_summary.json` `primary.pre_registered_success_rule` 原文核对〕

**(b) 「胜 always-fallback 5/12」——强基线增量真实但有限，P1 未达成。**
- 预注册 P1（强 proxy 面≥6/10 胜 fallback）**未达成（5/10）**。〔F：summary predictions.P1〕
- **4 面胜 RandomN 显著但胜 fallback ns**（T-cell r2 p=0.0752 / HepG2 p=0.0532 / RAD51D p=0.1084 / GCK 错义 p=0.2915）；HepG2 仅差 0.0032 过 0.05。**「显著胜弱基线」与「显著胜强基线」之间存在真实裂缝。**〔F：per_surface〕

**(c) 「GB1 显著差于 always-proxy」——最硬的真实负面，非伪影。**
- Δ=+1.0527 [+0.4597,+1.4575]，p=0.0008；proxy 34.188% vs fallback 3.423%＝**30.7656pp** 代价。〔F：per_surface scenario_gb1〕
- **1e-10/1e-12 扰动 oracle 不翻转＝真实选错**（dev 仅 5 位置代表性不足）；K=20 重复校准 trust **0/20**、4/5 dev 位置本征偏回退、LOO 翻转 **0/25** → **组成漂移非子采样噪声，修复需新 dev 位置**。〔F：gb1_repeated_split summary.gb1_diagnosis〕

**(d) 「oracle 匹配 10/12」——描述性 sanity check，不是优越性证据。**
- gated 匹配 oracle 10/12；2 面选错（GB1 显著、Cao EDL ns）。〔F〕
- **本审计描述性重算（I，非预注册、非新检验）**：从同一 `per_surface.json` 重推，**always-proxy 也匹配 oracle 10/12**（miss＝Cao EDL + eTIS），always-fallback 匹配 2/12（Cao EDL + eTIS）。**即「oracle 匹配 10/12」这一计数本身不能把 gated 与 always-proxy 区分开**——两者同为 10/12，只是 miss 的面不同。真正区分二者的是**带符号的配对 contrast**：gated 在 eTIS 显著优（−559.678，拒有害 proxy）、在 GB1 显著差（+1.053，错拒强 proxy）。**净增量＝eTIS 一面大幅避害 − GB1 一面真实代价，而非「全面更会选臂」。**
- **17 面机械选对 11/17 < always-trust 基率 12/17**：选对计数只能作「门控没有系统性选错」的 sanity check，**不作优越性证据**（计数在退化/伪影面奖励忽略退化保护）。〔D：NARRATIVE_AUDIT:92,112；F：learned_gate counts〕
- **「同时显著胜两盲 0/12」是两臂选择器的定义性质**（gated 恒等于一个盲策略），**非缺陷亦非优势**，不得写成「门控失败」或「门控压倒盲策略」。〔D：GATE_INCREMENT_AUDIT:113-121〕
- **未知（U）**：项目**没有**预注册的「gated vs always-proxy 跨 12 面聚合」正式检验；现有证据全是逐面 contrast。任何「门控总体优于直接用代理」的聚合主张**缺乏冻结统计支撑**。

---## 2. 根因树证据：为什么「性能没有明显提升」

### 2.0 先把「没有明显提升」拆成四个可检验子问题

「性能没有明显提升」不是单一命题。本审计将其分解（I）：

- **Q1**：门控相对**强基线**增量小（胜 fallback 仅 5/12、胜 proxy 仅 1/12、同时胜两盲 0/12）。
- **Q2**：12 部署面中 **5 面收益<10%**（显著但非实质）。
- **Q3**：边界面（Cao / RBM20 / GSE349290 / HEK）**无实质收益**。
- **Q4**：R11 **通用升级被否决**；学习门控不优于规则/证书门控。

下列根因 RC1–RC9 各给：**可能性 × 影响（解释哪个 Q）× 当前证据 × 缺证据 × 最小诊断实验 × 成功/失败判据 × 成本 × 下一步**。可能性/影响评级为本审计推断（I），证据标 F/D/L/U。

### RC1 · endpoint 本征尾部信号弱（数据侧信噪比天花板）

- **可能性：高（边界 Q3）；中（Q2 部分）。影响：Q3 主因、Q2 部分。**（I）
- **当前证据（F/D）**：
  - Cao 四架构梯均<10%：adapted_mlp −0.063 / adapted_ridge 1.026 / transformer-MSE 1.595 / transformer-EDL **2.2006 (p=0.0228)**；全池旧代理 0.384% (p=0.0898)。〔F：`arch/cao_pc3_summary.json`、`p1c_cao_adaptation_summary.json`、`p1a_cao_pc3_summary.json`〕
  - RBM20 三代 null：v1 ESM 8.36% (p=0.171)；v2 重 split **−2.768% (p=0.972)，test R²=−0.499**；35M 双 split **5.510% (p=0.291) / −1.246% (p=0.419)**，R²=0.030/−0.168。〔F：`rbm20_splice_v2_staging`、`rbm20_splice_35m_staging`〕
  - GSE349290：v1 三臂全 null（blind 1.10% p=0.37 / fallback 2.45% p=0.58）；v2 表面自身 CNN **0.748% (p=0.442)**，inner-val R² **0.0236 / −0.0047**（<0.05 地板）。〔F：`gse349290_v2_staging/results/summary.json`、v3.2 sensitivities.S2〕
  - 跨终点解耦：RBM20 splice vs localization Spearman **0.034**（n=1850）；Cao PC3/HEK/muscle 0.38/0.03/0.17%。〔D：论文 §3.5 `:280`〕
- **缺证据（U）**：未测 **UTR 专用语言模型（如 Chu 5′UTR LM）/ 微调范式**在 Cao/RBM20 上的表现；「本征」是**所测架构×冻结嵌入线性头范式相对**的归纳，非对一切模型的否定。〔D：NARRATIVE_AUDIT:293-300〕
- **最小诊断实验**：在 Cao/RBM20 冻结 frame 上做**信号注入回收（spike-in recovery）**——向标签注入已知幅度的合成尾部信号，跑同一冻结管线，看能否回收（详见 §3，CPU-only）。或：补一个 UTR-LM/微调臂在**同一冻结 split** 上评价（需 GPU，成本中）。
- **成功/失败判据**：spike-in 若回收≥10% 且 p<0.05 → 管线无盲点，观测 null 是**本征**（支持 RC1）；若回收失败 → 管线有实现/表征盲点（转向 RC7/RC9）。UTR-LM 臂若≥10% 显著 → RC1「本征」被限定为「范式相对」，需收窄措辞。
- **成本**：spike-in＝CPU 分钟级、零新数据、零 GPU；UTR-LM 臂＝GPU 小时级 + 新冻结协议。
- **下一步**：先做 spike-in（ cheapest 区分 RC1 vs RC7）；若确认本征，论文措辞保持「under the current data and frozen-embedding linear-head paradigm」限定，不写「一切模型不可跨越」。

### RC2 · dev 代表性不足 / dev→test 组成漂移

- **可能性：高（GB1/Cao upgrade/混凝土已实证）。影响：Q1（GB1 30.77pp）、Q4（混凝土否决）。**（I）
- **当前证据（F）**：
  - GB1：dev 仅 **5 位置**；K=20 重复校准 trust **0/20**（40 折全 reject）；**4/5 dev 位置 {231,232,234,256} 两条件本征偏回退**，唯一偏 proxy 位置 249 被淹没；**LOO 翻转 0/25**；proxy test 更优来自与 dev 组成不同的 test 位置。〔F：`gb1_repeated_split_staging/results/summary.json` `gb1_diagnosis`〕
  - Cao upgrade：dev 边际信号选错臂（+0.123 ns）；重复校准 **0/20** 破坏该弱显著面。〔F：gb1_repeated_split flips〕
  - R11 混凝土：目标库存仅 348，取走 200 先导后余 148；先导/余池主−回退效用差 Spearman **−0.923**、赢家相反 **105/200**；全池臂间距仅 0.0631 SD。〔F：`engineering_complement.json`〕
  - 交换性 C2：GFP TV=**1.000**（大小构成偏移）；C3 加权支撑缺失 **8/17**。〔D：NARRATIVE_AUDIT:184；HANDOVER §3.5〕
- **缺证据（U）**：混凝土失效中「抽样比例」vs「两臂间距」的**独立因果效应未识别**（事后诊断，仅相关）；GB1 修复需**新标注 dev 位置/前瞻数据**，dev 内任何重分区不可恢复缺失信号。〔D：RESULTS.md:29；HANDOVER:320〕
- **最小诊断实验**：GB1——**新标注 dev 位置**（湿实验，高成本，唯一真修复）；或 cheap 代理：在冻结 GB1 frame 上按 test 位置组成**重加权 dev**（importance weighting）看选臂是否翻转（CPU-only，但属外推、非保证）。混凝土——**分离抽样比例与臂间距**的 2×2 受控重放（固定臂间距变抽样比例 / 固定比例变间距），CPU-only。
- **成功/失败判据**：重加权 dev 若使 GB1 选臂翻向 proxy 且与 test 一致 → 证实组成漂移机制（支持 RC2）；2×2 若损失主要由抽样比例驱动 → 混凝土失效归因于先导占比过大（支持 RC2 而非 RC8）。
- **成本**：重加权/2×2＝CPU 分钟级；新 dev 位置＝湿实验（高，超出本审计范围）。
- **下一步**：论文引用 GB1 30.77pp **必须携带**「重复校准证伪 0/20、本征 dev 不足、修复需新数据」；不得把重复校准写成通用稳健化。

### RC3 · 评价精度不足（种子噪声 / 小簇 / CI 偏态）

- **可能性：高（HEK 已实证修复）；中（4 面 ns 部分功效）。影响：Q2（HEK/AAV9）、Q1 部分 ns。**（I）
- **当前证据（F）**：
  - HEK：BoN 提案种子噪声地板 **SE=0.3081**（K=200，per-seed sd=4.357）不随 construct 数缩减；v4 唯一变更 K=200→1000 配对 CRN，**SE→0.1427**（比值 **2.159≈√5**），同一冻结 test 由 ns 转显著 **8.655% (p=0.0004)**。〔F：`HEK_N50_V4_20261201_evidence/summary.json` `per_seed_SE`/`SE_ratio_200_over_1000`〕
  - HEK 仅 **4 test 簇** → cluster-bootstrap CI 宽，所有强基线对比 ns 是**功效陈述非信号否定**。〔D：GATE_INCREMENT_AUDIT:225〕
  - AAV9 0.81% 是 **opportunity-dominated**（覆盖分解：scored 覆盖 16→64 机会损失单调归零 p=0.0002，尾部内反升）。〔D：论文 §3.2 `:205`〕
  - eTIS/GB1 百分位 CI **不含点估计**（73.75>72.21；GB1 Δ=−0.117 在 [−0.955,−0.191] 外）＝小簇百分位偏态，原样呈现未修正。〔D：NARRATIVE_AUDIT:224,339〕
- **缺证据（U）**：未做 **BCa/studentized CI 或簇级置换**复核偏态区间；未做簇级置换信号检验（超几何变元级交换性是建模近似）。〔D：论文 §5 `:359`〕
- **最小诊断实验**：对 eTIS/GB1 冻结 bootstrap 数组做 **BCa 或簇级置换**重算 CI（CPU-only，零新随机性需用冻结流或新协议）；对其余 ns 面在 **no-escalation 规则**下增种子 K（CPU/GPU 视臂而定）。
- **成功/失败判据**：BCa/置换若使 CI 含点估计且显著性不变 → 偏态是百分位方法伪象非信号问题；增种子若 ns→显著且效应量稳定 → 原 ns 是功效不足（支持 RC3）；若效应量随 K 漂移 → 警惕小样本上行波动（如 HEK v2 10.54% 被 v3 证伪先例）。
- **成本**：BCa/置换＝CPU 分钟级；增种子＝CPU 分钟至 GPU 小时（HEK v4 实测 29.5s）。
- **下一步**：HEK v4 已证明精度修复路径；引用 v3 5.84% ns / v2 10.54% 必须带 v4；no-escalation 铁律（禁事后加种子挑显著）。

### RC4 · 弱基线 framing + 指标口径错位

- **可能性：高（审计已量化）。影响：Q1 的「表观强 vs 实际增量小」落差。**（I）
- **当前证据（D/F）**：
  - headline 12/12 全部 vs **RandomN 弱基线**；强基线口径胜 fallback 仅 5/12。〔F：gate_increment〕
  - **证书对象错位**：CTC 界的是 **top-t 前缀**（t≫B=16）机会损失分量，**不是 headline 的 BoN-16 遗憾**；12/12 显著收益无一被证书直接保障。〔D：NARRATIVE_AUDIT:191〕
  - **rel% vs 绝对效用**：rel% 是相对 RandomN 遗憾的百分比，跨面不可比部署效用（终点单位/实验成本不同）；R11 改用**距 oracle 损失（SD）**才使跨任务可比。〔D：论文 §5 `:357`；F：R11 gate_summary〕
  - 13/19 证书前缀>80% 测试池（近平凡）；信息量前缀仅 GB1 0.235/GFP 0.072/AAV9 0.042/Ogden 0.552。〔D：NARRATIVE_AUDIT:186〕
- **缺证据（U）**：无「绝对测量效用/实验成本」口径的跨面部署价值比较（论文明确不主张）。
- **最小诊断实验**：**无需新实验**——这是 framing/口径问题，已由 gate_increment + R11 SD 口径解决。诊断＝把 headline 从「12/12 胜 RandomN」改双数字 + 强基线表（已落实 V2.5）。
- **成功/失败判据**：叙事是否携带「vs RandomN 弱基线」「7/12 实质」「oracle 匹配≠优越」「证书≠BoN 保障」四限定。
- **成本**：零（写作/披露）。
- **下一步**：保持双数字 headline 铁律；任何「门控保证部署成功/优于直接用代理」读法均被 S1/S3 与 §1.5(d) 证伪。

### RC5 · 标签噪声 / 测量误差 / 删失

- **可能性：高（eTIS/HEK/GSE349290 已实证）。影响：Q3、Q2 部分。**（I）
- **当前证据（F/D）**：
  - eTIS library1：**62.3% 合格行堆叠在 FACS 上门天花板**（~1037.5），堆内 spread ~0.03 vs **重复噪声中位 0.024** → 门内排序噪声受限；73.75% 收益是**天花板分离非门内精细判别**。〔F：`etis_frozen_protocol.json:95` 原文「62.3%…replicate noise median 0.024」〕
  - HEK：**离散标签精英边界并列**（hits 195 vs 191）致召回信号非 tie-robust（canonical p=0.00468 过、guard p=0.01172 不过）→ v3.2 弃权是多重性/tie 稳健性陈述。〔D：HANDOVER:210；论文 §3.1b `:160`〕
  - GSE349290：inner-val R²≈**0.024**（CNN）/−0.005（ridge），表面自身表征亦 null。〔F：v3.2 S2〕
  - 第 18 面（library4-sub1）**无天花板删失**（众数带底部 [0,10) 20.6%），16.88% 是连续终点排序判别（ridge test ρ=0.729）——**与 library1 机制不可合并叙事**。〔F：prospective summary；D：论文 §3.5e `:339`〕
- **缺证据（U）**：标签噪声的**独立重复测量方差分解**未系统做（eTIS 有 replicate noise 中位数，但多数面无重复测量误差模型）；测量误差对 rel% 的衰减校正未做。
- **最小诊断实验**：对有重复测量的面（eTIS）做**噪声天花板分析**——估计标签信度（replicate ICC），计算 rel% 的衰减上界（CPU-only）；对离散标签面（HEK）做**连续化/jitter 标签敏感性**（需新协议，慎防调参）。
- **成功/失败判据**：若标签信度低到使≥10% 效应在测量噪声下不可分辨 → Q3 部分归因于测量误差（支持 RC5）而非纯生物 null；若信度高而效应仍 null → 支持 RC1。
- **成本**：CPU 分钟级（用冻结重复测量）。
- **下一步**：引用 eTIS 73.75% 必须带「天花板分离/62.3% 删失/短类排除/同家族/非盲」五限定；不得与 library4-sub1 连续判别合并。

### RC6 · split / 泄漏（已审计排除？——大部分排除，残留假设违反）

- **可能性：低（主 headline 泄漏已排除）；中（残留假设违反真实存在）。影响：对当前 headline 影响小；S3 属 RC2 家族非泄漏。**（I）
- **当前证据（F/D）——已排除部分**：
  - 校准卫生负对照：fallback 偷看 dev 的泄漏版选对 **3/7**，train-only 修复 **5/7**；缺陷运行保留为负对照。〔F：`rgs_multisurface_summary.json` count=5；D：协议 amendment〕
  - 第 18 面与全部已触数据**零精确序列/零 suffix50 重叠**（0/5215 簇）。〔D：HANDOVER:306〕
  - Ogden 插入 v2：平衡 split **零 Hamming≤1 跨 split 违反**。〔D：论文 §3.5d `:315`〕
  - 簇 split（position/gene/tile/suffix50）+ 确定性 hash 排序；gate 审计先于任何 test。〔D：论文 §2.2/§2.7〕
- **残留（U/已知未修复）**：
  - **CTC fallback 正则在 dev 上选**，违反定理假设 (i)「selector frozen before dev/test」——**显式未修复假设违反**，0.9 主张条件于该近似，train-only 重跑列 future work。〔D：NARRATIVE_AUDIT:196,341；论文 §5 `:359`〕
  - 5 个 v2 面 primary 曾有 **dev-based 标量超参/早停选择**（无 dev 梯度训练）。〔D：论文 §5 `:359`〕
  - 交换性 **C1 簇级 cap 平凡 11/17、C2 组成漂移、C3 加权支撑缺失 8/17** 未修复（分数秩只移除 C0）。〔D：HANDOVER §3.5〕
- **缺证据（U）**：train-only 重跑 CTC fallback 未做；簇级置换信号检验未做。
- **最小诊断实验**：**CTC fallback train-only 重跑**（新冻结协议，CPU/GPU 视臂）——把正则选择移入 train-internal sub-split，看 19 行决策/0.9 覆盖是否保持。
- **成功/失败判据**：若决策 19/19 不变且 MC 覆盖仍近名义 → 假设 (i) 违反是 mild，0.9 主张稳健；若决策翻转 → 0.9 主张需降级。
- **成本**：CPU 分钟至 GPU 小时（重拟合 ridge）。
- **下一步**：论文已自认该违反；审稿人可据此质疑 0.9 严格性，应优先补 train-only 重跑而非辩护。

### RC7 · 实现 bug（已排除？——大部分排除，历史 bug 已修复留痕）

- **可能性：低（当前 headline 实现 bug 已被多重排除）。影响：对当前 headline 影响极小。**（I）
- **当前证据（F/D）——排除依据**：
  - **正对照锚点逐位复现**：同一管线在强信号面产出大显著效应（GFP 58.87%、Ogden 47.43%），且 Ogden canonical CNN 锚点 **39.512360407150595% Δ=0.0**、MBO 双锚点 Δ=0.0、ESM 8M 锚点最大偏差 0.0。**若管线有 gross bug，正对照不可能逐位复现。**〔F：ogden_insertion_v2 / mbo_incomparability / esm_scale summary〕
  - **三轮独立数值路径**：gate_increment 919 项、v3.2 647 项、CTC v2.1 1200 项、GB1 重复 2869 项、prospective 241 项等，多套独立实现（numpy lexsort / fsum 手工百分位 / sorted-key + pandas round_trip / Fraction 精确 / 整数 comb 超几何）0 失败。〔D：HANDOVER §3.6〕
  - **GPU 重推理 maxdiff=0**（eTIS / prospective / ESM 规模 batch-4 重提取）。〔D：HANDOVER §3.6〕
  - **tie-robust 扰动守卫**：真信号跨口径逐位不变，id 伪影全部暴露（GBA1 18.45→−1.62、RBM20 12.94→−2.41）。〔F/D〕
  - **历史 bug 已修复并保留为负对照**：EDL NIG-NLL 第三项符号写反发散（已修）；簇 split 贪心填充过冲致插入 v1 test 仅 27 条（v2 平衡 split 修复）；CTC v1 cap-to-m 静默返回无效有限证书（v2 cap-to-∞ 修复）；HEK v3「B=4 优于 B=16」更正为种子噪声伪象。〔D：HANDOVER §6 坑清单〕
- **残留数值 caveat（已知非 bug）**：pandas 回读浮点帧需 `float_precision="round_trip"`（默认 C 解析器 ~7% 值 1-ULP 差）；macOS numpy 链接 Accelerate 大 matmul 不可靠（走 scipy OpenBLAS）。〔D：HANDOVER §4/§6〕
- **缺证据（U）**：边界面 null 是否含**管线特异性盲点**（非 gross bug，而是表征/窗口结构性盲区）尚未用 spike-in 回收排除（见 RC1/§3）。eTIS CNN 50nt 窗口盲区是**已知结构性限制**（非 bug），但是否还有未识别的管线盲点＝未知。
- **最小诊断实验**：**spike-in 信号回收**（§3）——在边界面冻结 frame 注入已知信号，跑同一管线回收。这是区分「本征 null（RC1）」与「管线盲点（RC7）」的最 cheap 实验。
- **成功/失败判据**：回收≥10% p<0.05 → 管线无盲点，null 本征（排除 RC7）；回收失败 → 存在管线/表征盲点（RC7/RC9 成立，需定位）。
- **成本**：CPU 分钟级、零新数据、零 GPU。
- **下一步**：当前 headline 实现可信度高（正对照+三轮+GPU maxdiff=0）；但「边界 null 本征性」仍需 spike-in 正面排除管线盲点，不能仅凭「多轮核验 0 失败」推断 null 一定是生物本征。

### RC8 · 科学假设本身（tail 优越被证伪 → 关联 only；双条件门头次优；门控价值=拒绝非选臂）

- **可能性：高（多重证伪已冻结）。影响：Q1、Q4 核心。**（I）
- **当前证据（F/D）——假设被证伪/限定**：
  - **tail 召回优越性多重证伪**：n=10/14 预注册成功规则双 False；n=18 点估计反转（ρ_tail **0.8178** vs ρ_global **0.8308**，Williams p=0.88）；研究级差值 CI 含 0（ρ_tail 0.927 vs ρ_global 0.830，Williams p=0.621，superiority_confirmed=False）；v1 七面信号消融 **0 分歧**。〔F：`v11_round3_delivery.json` checks v3_rho_tail/global；`study_level_summary.json`；D：NARRATIVE_AUDIT:63-69〕
  - **活性成分＝校准纪律+退化鲁棒，非特定信号**：3/12 部署面靠**全局拟合通道**过关（GFP R²=0.179、RAD51D ρ²=0.102、eTIS ridge R²=0.142）。〔D：NARRATIVE_AUDIT:72；论文 §3.2 `:199`〕
  - **门控价值=拒绝+保护，非更会选臂**：机械选对 11/17<基率 12/17；12 部署面 gated 与 always-proxy 差异仅 eTIS（避害）/GB1（代价）两面。〔D：NARRATIVE_AUDIT:105-119〕
  - **R11 D 卡直接证据：双条件门头在双强臂下次优**——同 200 目标标签，删去「尾部召回也须胜出」条件，选对率 65.67%→**88.33%**（+22.67pp）、损失 0.0462→**0.0150 SD**（−0.0311），过预注册双门槛。**即「tail 召回作为门控必要条件」这一假设在强臂竞争中被证伪为次优设计。**〔F：`scale_summary.json` head〕
  - 学习门控 P1/P3 证伪（13/12>预期≤11/≤10），但坍缩为基率+eTIS 例外，+2 来自翻转刻意保守决策。〔F：learned_gate summary〕
- **缺证据（U）**：D 卡结论仅适用**三套既有 ESM 对照**，不回填 17 面；「仅效用门」是否在**所有**面优于双条件未全测（A 卡九库中简单对手上源双条件已 200/200，零增量）。
- **最小诊断实验**：**已执行**（R11 A/D 门头消融）。无需新实验即可定位 Q1/Q4 部分归因于**假设/设计**（双条件门头）而非实现。
- **成功/失败判据**：D 卡 head_effect 过门槛（+22.67pp/−0.0311 SD）＝假设问题成立；A 卡 source_effect 损失未达 0.01 SD + 混凝土否决＝通用替换不成立。
- **成本**：已沉没（R11 已跑）。
- **下一步**：论文应把「tail 可靠性决定选择价值」收窄为「**可校准 dev 信号（尾部召回或拟合地板）+ 退化审计**决定部署；尾部信号优越性未确立」；门控价值主张＝拒绝有害/退化臂 + 部分胜强回退，**非压倒盲策略**。R11 D 卡可作独立批次验证候选，但**不删除 A 在简单对手上的零增量**。

### RC9 · 打分器表征天花板（所测家族内无更高上界）

- **可能性：中（avGFP 所测家族内成立）；低（作为 Cao/RBM20 null 的主因，RC1 更主导）。影响：Q3 部分。**（I）
- **当前证据（F）**：
  - R11 B 卡 avGFP：加性核/二阶交互核/XGBoost 相对 CNN 效用差 **−0.0089/−0.0930/−0.1233 SD**，技术分池胜 9/2/1（均<12/16），**三者均不达升级门槛**；交互 vs 加性 −0.0841 SD、0/16。加性核全池 Spearman 最高（0.4566 vs CNN 0.4340）但**筛查效用仍 CNN 最高**。〔F：`architecture_summary.json`、RESULTS_TABLES.md:38-46〕
  - **特征支撑边界**：三个新模型共用训练集出现过的 953 个精确替换标记；原 dev 1410 行**无一含训练见过的精确替换**→各模型对全 dev 只产生一个分数（Spearman 无定义）；test 16000 中 15980 含已见替换、7237 含已见双替换。**零覆盖解释 dev 常量分数，但不能单独解释二阶模型为何在整个 test 退步。**〔D：RESULTS.md:39〕
  - Cao/RBM20 null **跨表征持续**（one-hot/k-mer/ESM 8M/35M/transformer 均 null）→ 更支持 RC1（数据侧）而非 RC9（表征侧）。〔F：RC1 证据〕
- **缺证据（U）**：未测**跨位置复用信息的表征**（如蛋白 LM 微调、UTR-LM）能否在**未见替换**处恢复区分力；B 卡结论限 avGFP 所测五方案，**不能推断 CNN 对所有表示/任务最优**。〔D：RESULTS.md:37,45〕
- **最小诊断实验**：在 avGFP **整组未见替换**验证折上比较「跨位置复用表征」vs 加性核（需新冻结协议 + GPU）；或 cheap：用冻结 B 卡分数做**特征支撑分层分析**（已见 vs 未见替换子集的效用差），CPU-only。
- **成功/失败判据**：若跨位置表征在未见替换子集显著恢复区分力且效用≥CNN+0.02 SD → RC9 天花板被突破（限定为「所测家族」）；若仍 null → 支持 RC1 数据侧主导。
- **成本**：分层分析＝CPU 分钟级；新表征＝GPU 小时级。
- **下一步**：论文不得写「CNN/ridge 最优」；B 卡只支持「停止在原测试池追逐交互阶数/树深」，改进方向＝让表征在新替换处复用跨位置信息（RESULTS.md:45）。

### 2.10 根因树汇总（可能性 × 影响 × 证据强度）

| 根因 | 可能性（I） | 主要解释 | 当前证据强度 | 是否已被实验区分 | 最 cheap 下一步 |
|---|---|---|---|---|---|
| RC1 本征尾部信号弱 | 高（边界） | Q3/Q2 | F 多表征收敛 | 部分（spike-in 未做） | spike-in 回收（CPU） |
| RC2 dev 代表性/漂移 | 高（GB1/混凝土） | Q1/Q4 | F 0/20+LOO+相关 | 是（GB1 已区分非噪声） | 重加权 dev / 2×2（CPU） |
| RC3 评价精度 | 高（HEK） | Q2/Q1ns | F SE 0.308→0.143 | 是（HEK v4 已修复） | BCa/置换 CI（CPU） |
| RC4 弱基线 framing | 高 | Q1 落差 | F/D 审计量化 | 是（口径问题） | 零（披露已落实） |
| RC5 标签噪声/删失 | 高（eTIS/HEK） | Q3/Q2 | F 62.3%+0.024 | 部分 | 噪声天花板/ICC（CPU） |
| RC6 split/泄漏 | 低（主）/中（残留） | 小 | F 负对照+零重叠 | 大部分排除 | CTC train-only 重跑 |
| RC7 实现 bug | 低 | 极小 | F 正对照+三轮+maxdiff0 | 大部分排除 | spike-in 排除管线盲点 |
| RC8 假设本身 | 高 | Q1/Q4 | F 多重证伪+D 卡 | **是（R11 已区分）** | 已执行，收窄措辞 |
| RC9 表征天花板 | 中（avGFP） | Q3 部分 | F B 卡 | 部分（所测家族） | 特征支撑分层（CPU） |

**总裁决（I）**：「性能没有明显提升」**不是单一根因**，而是**数据侧（RC1/RC5）+ dev 代表性（RC2）+ 评价精度（RC3）+ 假设/设计（RC8）+ framing（RC4）的叠加**；**实现 bug（RC7）与泄漏（RC6）对当前 headline 已被多重排除**（残留假设违反真实但影响小）。其中 **RC8 已被 R11 D 卡正面区分**（双条件门头在强臂下次优＝假设问题非实现问题），**RC1 vs RC7 在边界面上的最终区分尚缺 spike-in 回收实验**（§3）。

---## 3. 哪个实验最能区分「实现问题」vs「科学假设问题」

### 3.1 区分逻辑

- **实现问题（RC7/RC6）**：管线/代码/数值有缺陷 → **换决策规则或换假设，缺陷仍在**；正对照会失败；注入已知信号无法回收。
- **科学假设问题（RC8/RC1/RC2）**：管线正确，但**假设/设计/数据**限制性能 → **固定模型与标签、只换决策规则/校准来源，性能随规则变化**；正对照通过；注入信号可回收，但真实信号本征弱。

**最有力的区分＝「固定模型+标签，只变门控规则/校准来源」的受控消融**：实现 bug 对所有规则一视同仁，假设问题则表现为规则依赖的增益。

### 3.2 已执行的区分性实验（按区分力排序）

**① R11 A/D 卡门头消融（最强，已执行，F）——直接区分 Q1/Q4 的假设 vs 实现。**
- 设计：**同一批 200 目标标签、同一冻结打分器、同一余池**，只变 (a) 门头（双条件 vs 仅效用）与 (b) 校准来源（源 dev vs 目标先导）。〔D：RESULTS.md:13；HANDOVER R11 A/D 卡 `:591,607`〕
- 结果：**D 卡双强臂（35M vs 8M）下，仅效用门比保护双条件门选对率 +22.67pp、损失 −0.0311 SD，过预注册双门槛**；A 卡九库门头消融 +8.08pp/−0.03906 SD 过门槛。〔F：`scale_summary.json` head、`gate_summary.json` head_effect〕
- **裁决**：模型与标签固定时，**换门头显著改善决策** → 「性能没有明显提升」在强臂竞争下**部分是假设/设计问题（双条件门头次优），不是实现问题**。实现 bug 不可能因删去一个召回条件而消失。
- **限定**：D 卡仅三套 ESM 对照；A 卡简单对手上源双条件已 200/200（零增量），混凝土通用升级否决。**不能外推为「所有面都应删召回条件」。**

**② 正对照锚点逐位复现（强，已执行，F）——排除 gross 实现 bug。**
- 同一管线在强信号面产出大显著效应且锚点 Δ=0.0：GFP 58.87%、Ogden 47.43%、Ogden canonical CNN 39.512360407150595%、MBO 双锚点、ESM 8M 锚点最大偏差 0.0。〔F：ogden_insertion_v2 / mbo / esm_scale summary〕
- **裁决**：若管线有 gross 实现 bug，正对照不可能逐位复现 → **当前 headline 的实现可信度高**。
- **局限**：正对照通过**不能排除边界面特异性盲点**（如 eTIS 50nt 窗口盲区是已知结构性限制）；需 ③ 正面排除。

**③ 三轮独立数值路径 + GPU 重推理 maxdiff=0（强，已执行，D/F）——排除数值/实现不一致。**
- gate_increment 919 项、CTC v2.1 1200 项、GB1 重复 2869 项、v3.2 647 项、prospective 241 项等多套独立实现 0 失败；eTIS/prospective/ESM GPU 重推理 maxdiff=0。〔D：HANDOVER §3.6〕
- **裁决**：数值实现一致性高；但**「多轮核验 0 失败」证明的是计算正确，不证明边界 null 是生物本征**（管线可能正确地计算了一个本征弱信号，也可能正确地计算了一个因表征盲点而弱的信号）。

**④ GB1 重复校准 + 逐位置审计 + LOO（强，已执行，F）——区分 GB1 选错是噪声/实现 vs 组成漂移。**
- K=20 重复 trust 0/20、4/5 dev 位置本征偏回退、LOO 翻转 0/25、扰动稳定。〔F：gb1_repeated_split summary〕
- **裁决**：GB1 30.77pp 代价**非子采样噪声、非实现 bug，而是 dev→test 位置组成漂移（RC2）**；dev 内重分区不可修复，需新数据。

**⑤ HEK v4 种子精度修复（强，已执行，F）——区分 HEK ns 是信号否定 vs 评价精度。**
- 唯一变更 K=200→1000，SE 0.308→0.143，同一冻结 test ns→显著 8.655%。〔F：HEK_N50_V4 evidence〕
- **裁决**：HEK 原 ns 是**评价精度不足（RC3）非信号否定**；no-escalation 规则下修复。

### 3.3 尚缺、最 cheap 且区分力最高的新实验：**spike-in 信号回收（区分 RC1 vs RC7）**

- **问题**：边界面（GSE349290 / RBM20 v2 / Cao）观测 null，究竟是**endpoint 本征尾部信号弱（RC1，科学/数据问题）**，还是**管线/表征存在未识别盲点（RC7，实现问题）**？现有正对照+三轮核验**排除了 gross bug，但未正面排除边界特异性盲点**。
- **设计（最小、CPU-only、零新数据、零 GPU、不改冻结件）**：
  1. 取一个边界面冻结 frame（如 GSE349290 v2 或 RBM20 v2，含标签 Y 与两臂分数）。
  2. **注入已知合成尾部信号**：构造 Y' = Y + β·（某臂分数的尾部指示），使注入后该臂在 top-decile 携带已知幅度（如≥10% rel）的可回收信号；β 先冻结。
  3. 跑**同一冻结评价管线**（BoN-16 vs RandomN、簇 bootstrap、tie-robust），看能否回收注入信号。
  4. 同时跑**标签置换负对照**（shuffle Y）确认管线在纯噪声下不产生假显著。
- **成功/失败判据（预注册）**：
  - 回收≥10% 且 p<0.05，且置换负对照 ns → **管线无盲点，观测 null 是本征（支持 RC1，排除 RC7）**。
  - 回收失败（注入信号也测不出）→ **管线/表征存在盲点（RC7/RC9 成立）**，需定位（窗口/特征/数值）。
- **成本**：CPU 分钟级（用冻结 frame，无重训、无 GPU、无新数据）。**符合「不跑高成本实验」约束。**
- **为何最能区分**：它**固定管线、只变标签中是否存在已知信号**——实现盲点会使已知信号也无法回收，本征 null 则管线能回收注入信号但真实信号弱。这是 RC1 vs RC7 的**正面、受控、cheap** 区分，补上现有证据链的唯一缺口。
- **注意**：spike-in 是**诊断性合成实验**，不是新 test 评价、不得回填 headline、不得当作生物收益主张；需新冻结协议、双向判据、置换负对照。

### 3.4 区分力总排序（回答任务 (3)）

| 排序 | 实验 | 区分对象 | 状态 | 成本 | 裁决 |
|---|---|---|---|---|---|
| **1** | **R11 A/D 门头消融** | 假设/设计（RC8）vs 实现（RC7），Q1/Q4 | **已执行** | 沉没 | 强臂下换门头 +22.67pp → **假设问题成立** |
| **2** | **spike-in 信号回收** | 本征 null（RC1）vs 管线盲点（RC7），Q3 | **未做（建议）** | CPU 分钟 | 补唯一缺口；回收成功→本征，失败→盲点 |
| 3 | 正对照锚点复现 | gross 实现 bug vs 一切 | 已执行 | 沉没 | 正对照 Δ=0.0 → 排除 gross bug |
| 4 | GB1 重复+逐位置+LOO | 噪声/实现 vs 组成漂移（RC2） | 已执行 | 沉没 | 0/20+4/5+0/25 → 组成漂移 |
| 5 | HEK v4 种子修复 | 信号否定 vs 精度（RC3） | 已执行 | 沉没 | SE↓→ns 转显著 → 精度问题 |
| 6 | CTC fallback train-only 重跑 | 假设 (i) 违反（RC6）影响 | 未做 | CPU/GPU | 0.9 主张稳健性 |

**一句话结论**：**已执行的 R11 A/D 门头消融是区分「实现 vs 假设」最有力的实验**——它在固定模型与标签下证明「删去尾部召回条件」显著改善强臂选臂（+22.67pp），把 Q1/Q4 的「没有明显提升」定位为**假设/设计问题（双条件门头次优）而非实现问题**；**尚缺的 spike-in 信号回收**是区分边界面「本征 null（RC1）vs 管线盲点（RC7）」最 cheap 且正面的实验，建议作为下一步（CPU-only，符合只读/低成本约束）。

---

## 4. 未知 / 未验证清单（U，不编造）

1. **无聚合强基线检验**：项目无预注册「gated vs always-proxy 跨 12 面聚合」正式检验；§1.5(d) always-proxy oracle 匹配 10/12 是本审计**描述性重算（I）**，非冻结/发表结果。
2. **外部文献原文未复现（L）**：§1.4 全部数值转录自 PRIOR_ART 审计（其转录自 A/B/C 三册），**本审计未读任何原始 PDF**；不可作为复现结果或「比 SOTA 高/低 X%」主张。
3. **UTR-LM / 微调范式未测**：Cao/RBM20「本征边界」是所测架构×冻结嵌入线性头范式相对，未测 UTR 专用 LM/微调（RC1/RC9 缺证据）。
4. **publication-prospective 盲测缺失**：结构性缺口，任何事后加强（含第 18 面 analysis-prospective）不能替代。
5. **簇级置换信号检验未做**：超几何变元级交换性是建模近似；C1/C2/C3 未修复。
6. **BCa/studentized CI 未做**：eTIS/GB1 百分位 CI 不含点估计的偏态未用替代区间复核。
7. **CTC fallback train-only 重跑未做**：假设 (i) 违反未修复，0.9 主张条件于该近似。
8. **spike-in 回收未做**：边界面 null 的本征性 vs 管线盲点未正面区分（§3.3 建议）。
9. **混凝土失效因果未识别**：抽样比例 vs 臂间距的独立效应仅事后相关（−0.923），未受控分离。
10. **「偏倚 +1.064」溯源缺失**：NARRATIVE_AUDIT §11-2 指出该数字本地冻结件无对应字段，仅硬编码于构建脚本；本审计未登远端核查，标 U。
11. **标签噪声衰减校正未做**：多数面无重复测量误差模型，rel% 的测量误差衰减上界未知（eTIS 有 replicate noise 中位 0.024 除外）。
12. **R11 B 卡特征支撑边界**：dev 零已见替换→常量分数，不能单独解释二阶模型 test 退步；跨位置复用表征能否恢复区分力＝未知。

---

## 5. 复核记录（≥3 遍）

> 本审计对**本报告全部数字与结论**执行三遍独立复核。复核脚本为只读提取/对照，未改任何冻结件。

### 第 1 遍 · 数字 ↔ 冻结 JSON 直接重算（F）

本审计用 `/usr/bin/python3` 只读加载下列冻结件并逐字段提取/重算，与报告声明值对照（关键项逐位）：

| 冻结件 | 核对内容 | 结果 |
|---|---|---|
| `gate_increment_staging/results/summary.json` | aggregates 计数（5/12、1/12、10/12、0/12、3/8、8/16）、P1=5/10 met=false、P6 n_beats_both=0、协议 SHA、inputs_verified=52 | 吻合 |
| `gate_increment_staging/results/per_surface.json` | 12 部署面 gated/oracle 臂、rel%、gated−proxy/fallback/oracle 的 Δ/CI/p；GB1 proxy 34.188/fallback 3.423；eTIS −559.678 | 逐位吻合 |
| `rgs_v3_2_abstain_staging/results/summary.json` | n_deployed=12、n_abstained=4、all_deployed_significant=True、7 面≥10%、costs HEK 8.655/GCK 4.198、S1 legacy Cao 0.319 ns、S2 inner-val R² 0.0236/−0.0047 | 吻合 |
| `esm_scale_staging/results/summary.json` | GBA1 29.78→31.50、RAD51D 24.67→32.72、GCK 9.79→5.82；p35m 0.0004/0.0004/0.0076；paired_p 0.335/0.386/0.076；S1=2/3、sig 3/3 | 吻合 |
| `HEK_N50_V4_20261201_evidence/summary.json` | per_seed_SE 0.3081→0.1427、SE_ratio 2.1589、cnn_trainonly 8.655% | 吻合 |
| `gb1_repeated_split_staging/results/summary.json` | gb1 n_trust_votes=0/20、fold 0/40、diagnosis 4/5 位置、LOO flip=0、broken=[tcell_r2,cao_upgrade]、gated−proxy +1.0527 p=0.0008 | 吻合 |
| `rbm20_splice_v2_staging/.../splice_summary.json` | esm rel −2.7678、p=0.9722、test_r2 −0.4987 | 吻合 |
| `rbm20_splice_35m_staging/.../splice_35m_summary.json` | split_v1 5.5104 p=0.2907 R²=0.0303；split_v2 −1.2459 p=0.4191 R²=−0.1680 | 吻合 |
| `gse349290_v2_staging/results/summary.json` | cnn 0.7483 p=0.4416、frozen 1.1026 p=0.3676、kmer 1.9260 p=0.8071、S1=False | 吻合 |
| `v11_methods/com_comparison_summary.json` | 四上下文 com−cnn p=0.2294/0.4318/0.9751/0.6555、official_com_weights=false、com_wins=[] | 吻合 |
| `v11_methods/onehot_ridge_summary.json` | ridge−cnn r1+1.136/r2+0.439/HEK−0.301/HepG2+0.133（3/4 落后） | 吻合 |
| `v11_methods/gate_baselines_summary.json` | rgs=oracle 5/7、beats fallback 4/7、beats proxy 1/7 | 吻合 |
| `v11_methods/study_level_summary.json` | rho_tail 0.9273 p=0.00013、rho_global 0.8303、williams_p 0.6213、superiority_confirmed=False | 吻合 |
| `learned_gate_staging/results/summary.json` | learned 13/12、rule 11/10、ctc 14/13 | 吻合 |
| `rcps_staging/results/summary.json` | bentkus trust 9、ctc 15、agreement 12、mechanical 12、hoeffding 2、matched 7 | 吻合 |
| `paper_v2_staging/arch/cao_pc3_summary.json` | transformer_mse 1.5950、edl 2.2006 p=0.0228、frozen 0.2143 | 吻合 |
| `v11_round2/p1c_cao_adaptation_summary.json` | adapted_mlp −0.0627、adapted_ridge 1.0260 | 吻合 |
| `paper_v2_staging/arch/ogden_summary.json` | edl 40.2801、cnn 39.5124 | 吻合 |
| `v11_downloads/.../p1a_cao_pc3_summary.json` | rel 0.3841 p=0.0898、success_rule 原文「weakest positive V10 scenario is 17.7%」 | 吻合 |
| `prospective_firsteval_staging/results/summary.json` | cnn −5.1826、ridge/gated 16.8823、gated−cnn −337.9597 p=0.0004、t/n_test 0.663、prefix 521/822 | 吻合 |
| `etis_staging/round3/summary.json` | blind −24.0625 p=0.064、rgs/ridge 73.7474、rgs−blind −559.6782 p=0.0004 | 吻合 |
| `etis_staging/round3/etis_frozen_protocol.json:95` | 原文「62.3%…replicate noise median 0.024…eta2 suffix30 = 0.972」 | 吻合 |
| `ctc_gate_v2_1_staging/results/summary.json` | n_rows 19、decision_agreement 19、trusts 15、mc17 agreement 17 | 吻合 |
| `v11_round3/.../v11_round3_delivery.json` | v3_rho_tail 0.8178、v3_rho_global 0.8308、extension_rho 0.8637 | 吻合 |
| `rgs_v31_staging/results/summary.json` + rows | 16 面 sig 12/better 10/sig&better 9/material 6；+eTIS → 13/11/10/7 | 吻合 |
| `gate_cross_task_20261204/scale_summary.json` | D 卡 target_utility 0.8833/0.01503、target_guarded_dual 0.6567/0.04617、source_utility 0.6967/0.04778、恒 35M 0.0735/恒 8M 0.0775、head/source pass=true、beats_fixed=true | 吻合 |
| `gate_cross_task_20261204/gate_summary.json` | A macro 10 政策选对率/损失、head_effect +8.08pp/−0.03906 passed=true、source_effect +10pp/−0.00772 passed=false、concrete +0.04294、upgrade=false | 吻合 |
| `gate_cross_task_20261204/architecture_summary.json` | additive −0.0089/9 池、interaction −0.0930/2 池、boost −0.1233/1 池、interaction_vs_additive −0.0841/0 池、passes 全 false | 吻合 |
| `gate_cross_task_20261204/engineering_complement.json` | concrete spearman −0.9234/opposite 105、airfoil −0.9628/opposite 31 | 吻合 |

**第 1 遍结论**：报告全部 F 类数字与冻结件逐位/逐字段吻合，0 失败。描述性重算（I：always-proxy/fallback/oracle 的 12 面显著/实质/oracle 匹配计数）由同一 `per_surface.json` arm 均值独立重推，标注为 I 非冻结主张。

### 第 2 遍 · 跨文档一致性（D）

报告数字与下列文档交叉对照（三处以上一致）：
- §1.1 表 ↔ `GATE_INCREMENT_AUDIT_20261202.md:62-84` ↔ 论文 §3.1c `:176-195` ↔ HANDOVER §3.1d `:220-239`：12 面 Δ/CI/p 与计数一致。
- §1.2 ESM/架构 ↔ 论文 §3.5/§3.5b `:278-299` ↔ HANDOVER §3.3/§3.4 `:280-300`：一致。
- §1.3 R11 ↔ `RESULTS.md:19-31` ↔ `RESULTS_TABLES.md:5-46` ↔ HANDOVER R11 `:605-615`：判据/数值一致。
- §1.4 外部值 ↔ `PRIOR_ART_NOVELTY_AUDIT_20261203.md` 对应行（M-01…M-74）：转录一致，全部标 L『原文未复现』。
- §1.5 统计意义 ↔ `NARRATIVE_EVIDENCE_AUDIT_20261202.md:92,105-119,186,191,224,308-318` ↔ 论文 §5 `:357-359`：FWER 7/17、10% 锚、CI 偏态、证书错位一致。
- §2 根因证据 ↔ HANDOVER §3.4/§3.4b/§3.4c/§6 ↔ 论文 §3.1b/§3.2f/§3.5：一致。

**第 2 遍结论**：跨文档一致；发现并保留的口径差异均已标注（如 Cao EDL p=0.0208 v3.1 重跑 vs 0.0228 arch 原始运行＝两次冻结评价，NARRATIVE_AUDIT §11-8 已解释；COM 非官方权重；always-proxy oracle 匹配 10/12 为本审计 I 重算非发表）。

### 第 3 遍 · 披露守卫 + 结构完整性 + 推断/未知分离

- **披露守卫**（逐条检查报告是否携带）：
  - 12/12 必带「vs RandomN 弱基线」+「7/12 实质」✓（§1.1/§1.5a）
  - GB1 30.77pp 必带「重复校准证伪 0/20、本征 dev 不足、修复需新数据」✓（§1.5c/RC2）
  - oracle 匹配≠优越、同时胜两盲 0/12 结构性✓（§1.5d）
  - eTIS 73.75% 必带天花板/删失/短类/同家族/非盲✓（RC5）；负迁移 −24.06% 带 ns（p=0.064）✓
  - 35M 只主张「不低于 8M+显著性保持」不主张显著优于✓（§1.2）
  - COM 非官方权重✓（§1.2）；R11 B 卡资源不对称+不主张 CNN 普适最优✓（§1.2/RC9）
  - 外部值全部『论文原文未复现』✓（§1.4）；第 18 面 analysis-prospective≠publication-prospective✓（§1.0/RC5）
  - RBM20 v1 8.36% 引用带 v2/35M 反证✓（RC1）；RBM20 12.935% id 伪影不作收益✓（§1.1 备注/RC7）
- **结构完整性**：§1 对照表含任务要求全部条目（always-proxy/always-fallback/oracle/不确定性门/learned-gate/RCPS/COM/one-hot ridge/plain CNN/ESM2-8M/35M + 外部 Fannjiang/TxConformal/Functional protein mining/Decision benchmarking/Fidelity Regret）✓；§2 根因树含任务要求全部根因（endpoint 本征尾部信号弱含 Cao 四架构<10%/RBM20 三代 null/GSE349290 R²≈0.024、dev 代表性 GB1 0/20、评价精度 HEK SE0.308→0.143、弱基线 framing、标签噪声/测量误差、split/泄漏、实现 bug、假设本身 tail 证伪→关联 only）✓；每根因 8 字段齐全✓；§3 区分性实验✓。
- **推断/未知分离**：所有 I（可能性评级、always-proxy 10/12 重算、总裁决）显式标注；所有 U 列入 §4；外部 L 不与本项目 F 混比。

**第 3 遍结论**：披露守卫全过、结构完整、F/D/L/I/U 分离清晰。三遍复核 0 未解释失败。

---

## 6. 一句话审计结论

**本项目方法在「等预算 BoN-vs-RandomN」弱基线口径下 12/12 显著真实（F），但相对强基线的增量有限且带真实代价（胜 fallback 5/12、胜 proxy 1/12、GB1 −30.77pp、同时胜两盲 0/12 结构性）；「性能没有明显提升」是数据侧本征弱信号（RC1）+ dev 代表性漂移（RC2）+ 评价精度（RC3）+ 假设/设计次优（RC8）+ 弱基线 framing（RC4）的叠加，实现 bug（RC7）与泄漏（RC6）对当前 headline 已被正对照+三轮核验+GPU maxdiff=0 多重排除。R11 D 卡门头消融已正面证明「双条件门头在强臂下次优」是假设问题非实现问题（+22.67pp）；尚缺的 spike-in 信号回收是区分边界面「本征 null vs 管线盲点」最 cheap 的正面实验。外部 SOTA 数值全部『论文原文未复现』，仅可定位 novelty，不可作高低比较。所有聚合优越性主张缺乏冻结统计支撑（U），论文须保持双数字 headline + 强基线披露 + 关联非优越 + 范式相对限定。**

*审计者：独立 SOTA/根因树证据审计（只读）。三遍复核：R1 数字↔冻结件逐位重算 0 失败、R2 跨文档一致、R3 披露守卫+结构+推断分离。唯一新建文件：本报告。冻结工件/代码/数据/checkpoint 零改动。*