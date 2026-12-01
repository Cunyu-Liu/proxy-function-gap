# Ogden 插入变体长度无关代理 + 有功效评价（v2）· 2026-12-01

> 任务：把 AAV2 capsid 插入变体面从**仅描述性表征**升级为**有功效的等预算评价**。冻结 MRL/固定窗口 CNN 对长度变化的插入变体结构性无法打分；v1 敏感性分析用 padded one-hot ridge + 贪心填充簇 split，巨簇过冲致 test 仅 27 条（插入 14 条），欠功效无推断价值。
> **定位结论（先说）：预注册主成功规则 S1 达成。长度无关全序列 k-mer 组成 ridge 在 963 条插入 test 变体（868 簇）上取得 BoN-16 显著实质收益 11.92%（p=0.0044，CI [−1.462, −0.229]），tie-robust 扰动逐位不变。插入面正式升级为有功效评价。** 门控正确选对更优臂（padded one-hot 14.83%，p=0.0028）；k-mer 与 padded 配对差异不显著（p=0.466）。
> **诚实定位：非盲测、回顾性。** Ogden GSE139657 库 2019 已公开，canonical 子集已被 p1b 与 RGS v3.1 评价；插入子集此前仅描述性表征。本 v2 是新预注册有功效评价，设计先验冻结、test 一次评价、见 test 后不调参。

---

## 1. Headline

- **S1 主成功规则达成**：长度无关 k-mer 组成 ridge（k=2/α=0.1，train 内部选）插入 test **11.92%**，95% CI [−1.462, −0.229]，p=0.0044，显著（CI 上界<0 ∧ p<0.05）且实质（≥10%）。**插入面从描述升级为有功效评价。**
- **门控选对（S2）**：RGS v3.1 在插入 dev（942 条）上先于 test 审计，双非退化走冻结双条件，选 padded one-hot；test 上 padded（14.83%）确为机械更优臂 → 门控选对。
- **两臂统计不可区分**：k-mer − padded 配对 Δ=+0.247（k-mer 略差），CI [−0.237, +0.526]，p=0.466 ns。**不得主张"长度无关显著优于 padded"**；可主张"长度无关代理能打分插入变体并交付显著实质收益"。
- **tie-robust**：两臂最小非零 raw 间隔 6.93e-7 / 8.69e-6 ≫ 2e-10 → 选择不变性证书成立；1e-10/1e-12 keyed jitter 下 rel% 逐位不变（11.918771514991484 / 14.826991021444465）→ 真信号，非 id 伪影。
- **CNN 结构性盲区确认**：冻结 p1b CNN 需恰 28 token 输入，插入变体长 29–36 全部无法打分（失效点）；可打分子集（canonical）对照锚点**逐位复现冻结 p1b 39.512360407150595%（Δ=0.0）**。
- **P1 保守度可预测性 null**：逐插入位点收益 vs 位点保守度 Spearman ρ=0.014，置换 p=0.472（15 位点有选择、保守度区间窄 0.667–0.745）→ 未确认，如实记边界（次级、欠功效）。
- **平衡 split 修复过冲**：train/dev/test=7243/1552/1552（偏差全 0，容差≤46），插入 test 963 条/868 簇（v1 仅 14），Hamming≤1 跨隔离 0 违例。

## 2. 四问审计（写入冻结协议）

| 问 | 内容 |
|---|---|
| 失效点 | 固定窗口 SequenceCNN（p1b）需恰 28 one-hot token；插入变体长 29–36 结构性不可打分（输入形状不匹配）。v1 用 padded-to-36 位置加性 one-hot ridge + 贪心行填充簇 split：巨 canonical Hamming 簇（1921 行）在 hash 序中恰跨 train/dev 边界被整体塞入 train，train 过冲到 8768、test 饿死到 27 行（插入 14）→ 欠功效。长度依赖表征与过冲 split 均为已测量失效点。 |
| 问题独立性 | AAV capsid 插入设计是真实工程任务（VP1 561–588 环区插入调制 tropism/受体结合/免疫逃逸；Ogden 库刻意含 1–8 残基插入）。廉价代理能否在等预算下排序插入设计，是独立于 RGS 命名的部署问题。 |
| 机制 | 长度无关全序列 k-mer 组成 ridge（k-mer 计数除以 (L−k+1) → 组成分数，任意长度映射同一单纯形）可统一打分插入变体，并从 canonical 长度训练行转接组成→终点信号。朴素 padded 位置加性 one-hot（v1 表征）在插入位点后错位 backbone 位置，预期排序更差。退化感知门控应偏好更优臂。 |
| 可预测性 | P1：收益应在插入位点局部保守度更高处更大（保守 backbone 位点施加更均匀/可预测的插入效应 → 代理排序更好）。保守度由 canonical 池逐位置氨基酸 Shannon 熵无标签测得。次级诊断，置换 p，披露功效限制。 |

## 3. 数据审计（只读，冻结前结构 + 终点边际）

- **来源**：Ogden et al. 2019 Science，GSE139657，AAV2 VP1 561–588 多突变库，in vivo 小鼠肝 tropism。原始 `GSE139657_LiverTropism.csv.gz` SHA-256 `290d16ad…78ebc8`（与 p1b 协议一致，只读）。
- **终点语义**：`log2_mean_sel_m1m2` = 两小鼠重复肝选择 log2 均值。**不是 AAV production、不是 infectivity、不是 transgene 表达、不是临床疗效。**
- **纳入**：有限终点 + 大写 20 字母 alphabet；按大写序列聚合重复行（算术均值，变体为生物单元）。插入变体 = 源 aa_seq 带 (length−28) 个小写残基标记插入（审计：全部 5519 非 28 行恰有 length−28 个小写残基；6377 个 28 行无小写）。
- **池规模**：raw 11,897 行；排除 1 非有限；11,896 有限有效行；**10,347 unique 变体**（canonical 5,305 + 插入 5,042）。
- **长度分布（unique）**：28→5305、29→1850、30→1692、31→889、32→411、33→118、34→63、35→11、36→8。
- **插入终点**：mean −4.697、std 1.127、min −6.967、max 4.098（canonical：mean −3.939、std 2.393）。插入分布压缩（std 1.13 vs 2.39），多数插入有害。
- **簇结构**：全池 Hamming≤1（等长）连通分量 7,905 个，巨簇 1,921（全 canonical）；插入-only 分量 4,594 个（巨簇 46，无过冲风险）。
- **backbone 结构**：5,042 插入变体含 4,088 个不同 backbone（删除小写插入残基后的 28-mer）；每个插入序列恰一 backbone；仅 139/4088 backbone 出现在 canonical 池；主导 backbone `DEEEIRTTNPVATEQYGSVSTNLQRGNR` 承载 306 个插入变体。
- **插入位点**：小写位置富集于 14–27（C 端半区），0–13 各 ~200–250、14–27 各 ~500–700。

## 4. v1 欠功效根因（已复现确认）

复现 v1 `run_ogden_insertion_sensitivity.py` 的贪心填充：目标 train/dev/test=7243/1552/1552；hash 序中 train 填到 6847 时遇到巨簇（1921），整体塞入 → train=8768（过冲 +1525），dev=1552，**test=27（插入 14）**。v1 报告 72.14% 实算在 27 条全 test（非插入子集）上，且 α 在 dev 选（轻度泄漏）。**无推断价值，仅作描述性历史保留。**

## 5. 协议冻结（先于任何臂分数/门控/test）

- 协议：`checks/v11_methods/ogden_insertion_v2_frozen_protocol.json`，**现行 SHA-256 `b5bfa751e7749a5948021b552c8dae72cab81dc7406123c34d1d59d6f48d25ec`**；远端 `protocol/protocol_sha256.txt` 先记录后计算；仓库与结果目录两份副本哈希一致。
- **freeze_history 留痕（计算前审计更正）**：初始冻结 SHA `2a8170ff…cf38a40`。初始数值锚点 expected_insertion_test_rows=928/components=856 源自一次冻结前本地审计，该审计误用 test 优先并列打破，与协议文本"ties broken train<dev<test"（train 优先）不一致；runner 正确实现 train 优先。**在尚未计算任何臂分数/门控统计/test 遗憾时**（prepare 在 split 锚点断言中止），更正锚点为 963 行/868 簇（canonical-test 589、length-29 test ~353）以匹配协议文本。分配规则/salt/目标/容差/臂/门控/成功规则**均未变**。重冻先于任何打分。
- 冻结前仅做结构审计、终点边际分布、无标签 hash split 平衡检查；未计算任何臂分数/dev 门控统计/test 遗憾。

## 6. 方法

### 6.1 精确平衡簇 split（修复贪心过冲）

- 簇单元 = 全池 Hamming≤1（等长）连通分量（与 v1/p1b 隔离语义一致），7,905 簇。
- 巨簇（1,921，全 canonical）**先验分配 train**（同 p1b 约定）。
- 其余分量按 `sha256('ogden-ins-v2-20261201:'+min(sequence))` hexdigest 排序；每簇整体分配给**当前行缺口最大**的 split（target−current），并列打破 train<dev<test（train 优先）。这是预注册的过冲修复。
- 目标 train/dev/test=7243/1552/1552（70/15/15）；**容差≤46 行**（最大非巨簇分量尺寸）；断言每 split |偏差|≤46。
- 实测：train/dev/test=7243/1552/1552，**偏差全 0**；插入 train 3137/dev 942/**test 963**；插入 test 868 簇；Hamming≤1 跨隔离 **0 违例**。
- 交换性披露：固定有限池簇 hash split、dev/test 不等长，交换性为建模近似（同论文）；分量 bootstrap 为主推断。

### 6.2 臂

- **primary = kmer_ridge（长度无关）**：全序列 k-mer 组成分数（计数/(L−k+1)），无截距。k∈{2,3}（400/8000 维）× α∈{0.1,1,10,100,1000}，**train 内部子分裂**（80/20 分量 hash，salt `ogden-ins-v2-sub`，sub_train 6189/sub_val 1054）按 subval MSE 联合选 (k,α)，全 train 重 fit。**选中 k=2/α=0.1**（subval 2.1244；k=3/α=0.1 为 2.1947）。dev/test 绝不参与。
- **fallback = padded_onehot（长度依赖朴素）**：位置加性 one-hot padded-to-36（720 维），v1 表征；α 在**同一 train 内部子分裂**选（修复 v1 dev 泄漏），**选中 α=100**（subval 2.1226）。
- random_n = 冻结排列首行；rgs = 门控选臂。
- 求解：闭式 ridge `w=solve(XᵀX+αI, Xᵀy)`，float64。

### 6.3 门控（RGS v3.1，先于 test 写审计）

插入 dev（942 条）round9 退化审计：两臂 max_tie_frac9=0.00106（全非退化）→ 冻结双条件（dev 尾部召回更高 ∧ dev BoN-16 遗憾更低）。k-mer 召回 0.2316/遗憾 8.112；padded 召回 0.3053/遗憾 7.779 → 双条件均favor padded → **选 padded_onehot**（rule `two_condition_fallback`）。审计先于任何 test 计算写入 `audit/gate_audit.json`。

### 6.4 评价（tie-robust 主口径，一次 test）

- 主面 = 插入 test（963 条/868 簇）；BoN-16 vs RandomN；分数 round-1e-9 + 选择键 (−score9, id, row)；oracle 同键（种子无关）；200 PCG64 种子 `range(20261205,20261405)`。
- **5000 配对 Hamming 分量 bootstrap**（seed 20261206，全臂共享重采样与置换）；百分位 CI95 + 双侧 sign p；显著=CI 上界<0 ∧ p<0.05；实质≥10%。
- 向量化 lexsort 选择器先过 200 例随机并列自检（vs 纯 Python sorted-key）。
- 扰动守卫：sha256('ogden-ins-v2-perturb:'+id) keyed jitter 1e-10/1e-12；选臂最小非零 raw 间隔 >2e-10 → 选择不变性证书。
- one-shot 守卫：summary.json 存在即拒绝重评（test_evaluations=1）。

## 7. 结果主表（插入 test，tie-robust 主口径；Δ=臂−random，负=收益）

| 臂 | 平均遗憾 | Rel.% | 95% CI (Δ) | p | 显著 | 实质 | test Spearman | test R² | 尾部召回 |
|---|---|---|---|---|---|---|---|---|---|
| **kmer_ridge（长度无关）** | 7.4710 | **11.92** | [−1.4624, −0.2288] | 0.0044 | 是 | 是 | 0.1059 | −0.371 | 0.299 |
| padded_onehot / rgs（选臂） | 7.2244 | **14.83** | [−1.6651, −0.3109] | 0.0028 | 是 | 是 | 0.1646 | 0.023 | 0.237 |
| random_n | 8.4820 | 0 | – | – | – | – | – | – | – |

**配对对比（共享 bootstrap）**：

| 对比 | Δ | 95% CI | p | 显著 |
|---|---|---|---|---|
| kmer − random | −1.0109 | [−1.4624, −0.2288] | 0.0044 | 是 |
| padded − random | −1.2576 | [−1.6651, −0.3109] | 0.0028 | 是 |
| kmer − padded | +0.2467 | [−0.2366, +0.5265] | 0.4655 | 否 |

- **S1=TRUE**（kmer 显著且实质）；**S2=TRUE**（门控选 padded=机械更优臂）；**P2=TRUE**（kmer test Spearman 0.106>0，表征携带排序信号）。
- kmer test R²=−0.371（绝对拟合差，因插入终点压缩 + 组成特征丢失位置信息）但 Spearman>0、尾部召回 0.299 → 排序信号真实，等预算收益显著。**绝对拟合差 ≠ 无选择价值**（与论文 Failure 1 一致）。
- 扰动守卫：kmer 最小非零间隔 6.93e-7、padded 8.69e-6，证书成立；jitter 1e-10/1e-12 rel% 逐位不变。

## 8. CNN 可打分子集对照与结构性盲区

- **结构性盲区断言**：全部插入变体长度≠28；CNN forward 需 (N,28) token 张量 → 对任何插入变体产生**无有效分数**。插入面因此无 CNN 臂；门控在插入面的 primary 代理是长度无关 ridge。
- **可打分子集对照**：冻结 p1b CNN 集成（seeds 11/23/37 best.pt，只读，checkpoint SHA 已核验）在 **p1b 冻结 canonical test（796 变体/778 簇，CNN 未见）**上真实 CUDA 重推理 + BoN-16 点估计（p1b 种子 20261129–20261328 + raw 分数选择，复现冻结口径）。
- **锚点逐位复现**：bon_minus_random=−3.684572577619548、rel=39.512360407150595%，**与冻结 p1b summary 偏差 0.0**；CI/p 引用冻结件 [−4.504, −3.095]、p=0.0009995。
- 对照含义：固定窗口代理在可打分处（canonical）交付 39.51% 强收益，但对插入变体结构性失明；长度无关代理在插入面交付 11.92% 显著实质收益。**不是冻结 CNN 向插入的迁移**（CNN 无法打分插入）。

## 9. 可预测性 P1（次级，null 边界）

- 保守度 c_p=1−H_p/log(20)（canonical 池逐位置氨基酸 Shannon 熵，无标签）；单位点插入（length-29）test 353 条，位点保守度=两翼 backbone 位点 c_p 均值。
- 逐位点收益 = 200 种子 BoN-16 实现遗憾降低按被选变体位点归因的均值；15 个位点有选择。
- **Spearman ρ=0.0143，置换 p（10000，seed 20261207）=0.472 → 未确认**。
- 诊断：保守度区间窄（0.667–0.745，canonical 库为设计多突变库，各位点多样性均较高）、逐位点选择次数小（1–61）→ 欠功效 + 保守度对比不足。**如实记边界：本面保守度不预测逐位点收益。** 非主成功判据。

## 10. 三轮复核（关键步骤 ≥3 遍）

| 轮 | 实现 | 检查数 | 结果 |
|---|---|---|---|
| R1 | runner 内建锚点：raw 哈希、池/split 平衡+隔离断言、CNN 锚点 vs 冻结 p1b（Δ=0.0）、门控先于 test、one-shot 守卫、200 例并列选择器自检、输入清单前后复验 | 锚点全过 | PASS |
| R2 | 远端独立（不 import runner）：scipy sparse connected_components 重建簇、独立平衡 split（逐位一致）、scipy cho_factor ridge 重 fit（kmer/padded round9 逐位一致）、纯 Python sorted-key 选择、**全量 5000 bootstrap 重算逐位一致（maxdiff=0）**、CI/p/门控/扰动/锚点/清单全过 | **43** | **0 失败** |
| R3 | 本地 macOS 第三实现：scipy OpenBLAS（blas.dgemm/dgemv+cho_factor，避开 Apple Accelerate）ridge 重 fit（kmer maxdiff 3.4e-13、padded 5.1e-13，padded round9 匹配 99.99%）、max-then-min-tied 独立选择、np.quantile(method='linear') 独立分位数、**全量 5000 bootstrap 重算逐位一致（maxdiff=0）**、冻结哈希链、披露语义守卫 | **43** | **0 失败** |

- **跨平台 ULP 披露**：R3 本地 pandas groupby-mean 重建终点与冻结 labels 差 ≤8.88e-16（1 ULP，跨 pandas 版本）；按项目 round_trip 约定，R3 用**冻结 labels/scores**做精确选择/bootstrap 复现（逐位一致），独立部分在 ridge 求解器/选择算法/分位数 API/bootstrap 方法。padded 720 维 gram 病态（高位列近空），OpenBLAS dgemm 累加 + cho_factor vs runner np.linalg.solve 差 ~5e-13，round9 匹配 99.99%（1 行跨界），按文档容差校验。
- 产物：远端 `verification/round{2,3}_results.json`；本地 `.pool_staging/ogden_insertion_v2_staging/{verification/round2_results.json, round3_data/round3_results.json}`。

## 11. 产物路径

**远端结果** `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_ogden_insertion_v2/`：
- `protocol/`（冻结协议副本 + protocol_sha256.txt，SHA b5bfa751…d25ec）
- `derived/`：`pool.tsv.gz`、`scores.npz`、`conservation.npz`、`split_audit.json`、`ridge_audit.json`
- `audit/gate_audit.json`（先于 test）
- `results/`：`summary.json`、`base_effects.npz`、`boot.npz`、`cnn_anchor.json`、`input_manifest{,_after}.json`
- `verification/round{2,3}_results.json`
- `logs/`：`eval.log`、`round2.log`

**远端仓库** `/home/proxy-function-gap`（分支 paper23-gates-v1，**仅 add 未 commit/push**）：
- `checks/v11_methods/ogden_insertion_v2_frozen_protocol.json`
- `checks/v11_methods/run_ogden_insertion_v2.py`
- `checks/v11_methods/verify_ogden_insertion_round2.py`
- `checks/v11_methods/verify_ogden_insertion_round3.py`

**本地**：
- 报告：`deliverables/reports/docs/OGDEN_INSERTION_V2_20261201.md`
- staging：`.pool_staging/ogden_insertion_v2_staging/`（data/原始 CSV 只读副本、protocol/、scripts/、derived/、audit/、results/ 冻结副本、verification/、round3_data/、verify_ogden_insertion_round3.py、round3_local.log）

## 12. 诚实限定（引用本面必须携带）

1. **非盲测、回顾性**：库 2019 公开，canonical 子集已见；本 v2 是 seen-data 上的新预注册有功效评价，设计先验冻结、test 一次，但不得称盲测/前瞻。
2. **长度无关 vs padded 不显著**：kmer−padded 配对 p=0.466；主张限于"长度无关代理能打分插入并交付显著实质收益（11.92%）"，**不主张长度无关显著优于 padded**（padded 点估计更优 14.83%，门控选 padded）。
3. **kmer 绝对拟合差**：test R²=−0.371（组成特征丢位置信息 + 插入终点压缩）；收益是排序/尾部判别（Spearman 0.106、尾部召回 0.299），不是精确效应预测。
4. **P1 保守度预测 null**：ρ=0.014、p=0.472，欠功效 + 保守度区间窄；记边界，不作机制确认。
5. **CNN 对照非迁移**：CNN 结构性无法打分插入；39.51% 是 canonical 可打分子集冻结参考，不是插入面收益。
6. **终点语义**：in vivo 肝 tropism 选择，不是 production/临床。
7. **v1 72.14%（test n=27）无推断价值**，仅描述性历史保留，不得作为有功效结果引用。
8. **交换性近似**：簇 hash split 固定有限池、dev/test 不等长，交换性为建模假设；分量 bootstrap 主推断。
9. **冻结前审计更正已留痕**：初始锚点 928 系审计并列打破方向 bug，计算前更正为 963（freeze_history 在案，规则未变）。

## 13. 遗留问题

- 本面**不增加冻结代理外部收益面计数**（CNN 无法打分插入）；是**插入设计面的有功效等预算评价**，可作为论文"长度无关代理修复长度依赖失效"的加强证据（交接 §5 可选加强项落地）。
- 若要进一步抬升插入面收益：需位置感知 + 长度无关的表征（如全局池化 CNN / 比对无关架构），属新方法、新冻结协议，非本任务范围。
- P1 保守度预测若要补功效：需更大插入库或更宽保守度对比（如跨物种保守度），新协议。
- 远端仓库 staging 区含并行任务文件（`rcps_gate_variant*`，由并行任务同时 add），非本任务所 add，未触碰；本任务仅 add 自己四个新文件，未 commit/push。
- 主会话待办不变：push 远端 ahead commit（本任务仅 add）。