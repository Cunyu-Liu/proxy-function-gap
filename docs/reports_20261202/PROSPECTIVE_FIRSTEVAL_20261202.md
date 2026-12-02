# 预注册先行的首次评价（analysis-prospective）· eTIS GSE324577 library4-sublibrary1 · 2026-12-02

> 任务：补「真正前瞻」的可执行形态——**协议冻结先于任何标签查看的首次评价**（analysis-prospective，区别于 publication-prospective，须披露）。在**从未评价过、从未查看过标签**的公共数据上，冻结 MRL proxy 零样本 + train-only 回退，RGS v3.2 弃权门控 + CTC v2.1 证书，tie-robust，一次 test 评价。
>
> **结论先行：**
> 1. 选面 **RiboScan_HEK_library4-sublibrary1**（GSE324577，与全部已触数据零精确序列重叠、零 suffix50 家族重叠）：合格 4,226 行，test 822 行 / 789 簇。
> 2. **v3.2 门控 deploy ridge**（dev 双 tie 召回 30/86 p=1.36e-11、R²=0.291、ρ²=0.509 三通道全过；CNN 无 dev 信号：召回 3/86 p=0.995、ρ²=0.038<0.05）；v3.1 双条件正确拒绝 CNN。
> 3. **一次 test 评价：gated=ridge 相对遗憾降低 16.88%**（Δ=−258.580，CI95 [−385.933, −201.309]，p=0.0004）——**显著且实质（≥10%）→ 新收益面（S1 gated TRUE）**。
> 4. **冻结 MRL CNN 零样本迁移再次失败**：−5.18%（p=0.119 ns，点估计有害；test ρ=−0.128）→ **不是第四个冻结代理外部收益面**（S1 cnn FALSE）；与 library1（−24.06% ns、ρ=−0.171）方向一致，负迁移在新库设计（ATG+32nt 下游）上复现。
> 5. 预注册预测 **P1/P2/P3/P4 全命中**，P5 证伪判据未触发，P6 不适用（deploy）。tie-robust：选择不变性证书（最小非零间隔 5.78e-4）+ 两臂 jitter 点估计逐位不变。
> 6. 三轮复核 **R1 内建断言 + R2 远端独立 132 项 + R3 本地第三路径 109 项 = 241 项 0 失败**；R3 确定性复跑逐字节一致。
>
> **性质披露（引用必须携带）：analysis-prospective，非 publication-prospective，非盲测。** 协议 SHA-256 **`cec621f94941426aaa30dd577e89e0add4e3392bd97895da1aea8dcdbfb183c0`** 先于本表面任何标签值读取冻结；test 恰评价一次（one-shot 守卫）；test 后零调参。数据 2026-05-13 已公开；标签文件 2026-12-01 已随 eTIS 全系列下载（**下载先于冻结，但标签从未被查看**——冻结先于标签**访问**）；终点与冻结代理训练数据同属翻译起始家族。
>
> 远端结果：`/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_prospective_firsteval_v1/`。
> 脚本：`checks/v11_methods/run_prospective_firsteval.py`（+ 协议 + R2/R3 验证器，共 4 个新文件已 git add、未 commit、未 push，HEAD `ea0b976`）。

---

## 1. 四问审计（写入冻结协议）

| 问 | 内容 |
|---|---|
| ①失效点 | 冻结 MRL proxy 能否零样本迁移到**从未评价过**的新库设计（设计 ATG 在 len-35、下游 32nt，区别于训练/library1 的 len-20+17nt）？候选失效机制（label-free 审计已识别）：CNN 仅看 ATG 上游 50nt 窗口，32nt 下游在窗口外；上游长度类 50–95nt 可能分层；终点天花板/删失结构冻结前未知（未看任何标签值）。 |
| ②问题独立性 | 「协议冻结先于任何标签访问的首次评价」是项目结构性缺口（真正前瞻）在无新湿实验条件下的可执行形态；独立于 RGS 命名与任何单面结果。从未触库消除了 16 个回顾性面的「seen splits」限定。 |
| ③机制 | 序列编码的起始信号（uAUG、Kozak、二级结构、下游 entry-channel 残基）可能跨库共享；冻结 CNN 捕获上游分量；全序列 4-mer ridge 捕获窗口外下游/核心组成；dev-only v3.2 门控决定 deploy/abstain 与选臂。 |
| ④可预测性 | P1–P6 预注册、双向执行、证伪保留（§6）。 |

## 2. 候选数据筛选（只读结构审计，未看标签）

**候选池**：GSE324577 其余 library（13 张 processed 表 2026-12-01 已全下载；当时结构审计 TSV 仅对 library1 记录标签统计 `nan_mean/mean_med`，其余库只有序列数/长度/列名；sub6 三细胞系曾在 eTIS 次口径中描述性查看标签）。

| 候选 | 裁决 | 依据（label-free） |
|---|---|---|
| library2-30/70/90/30x300 | **排除** | 与已评价 library1 精确序列重叠 8.4–12.2%（324/480/367/153 条）——这些行标签已知，不满足「从未查看」 |
| library1-30+stop | 排除 | 99.1% 序列与 library1 重叠；且上游 31–35nt 短类 CNN 不可打分 |
| library4-sub6（HEK/CHO/COS7） | 排除 | 标签已被 eTIS 次口径描述性查看（n=154 共享） |
| **library4-sub1（HEK）** | **选为主面** | 与全部已触表**零精确序列重叠、零 suffix50 重叠**（0/5,215 簇）；5,741 行、合格 4,226；终点列 `mean GFP intensity` 清晰；序列可重构 |
| library4-sub1（CHO） | 预注册描述性次口径 | 3,000 行全合格；与 HEK sub1 共享 2,986 条原始序列（合格共享 2,782）→ **非独立**，仅作跨细胞系方向性检验 |
| Main_Frame_HEK_library4-sub1 | 未选 | 不同 reading-frame 设计（3,057 行），主面已足 n≥1000；留作未来新协议候选 |

**结构审计发现（冻结前，仅 Sequence 列 + 缺失计数）**：sub1 设计起始密码子在 **len-35**（5,378/5,741 行 ATG；last-ATG 距 3' 端众数 35，5,040/5,665 唯一序列），下游 32nt——与 library1 的 len-20+17nt 设计不同。近同源设计起始 CTG 171、GTG 159、其他 33。76 条序列出现 2 行（152 行）。suffix50 簇近行级（合格 4,226 行 / 3,939 簇），家族结构弱于 library1（7,319/3,774），如实披露。

## 3. 冻结时间线与诚实披露

1. **2026-12-01（前任务）**：13 张 processed 表下载（含本表面标签文件）；结构审计仅 Sequence 列；**本表面标签值从未读取**（证据：审计 TSV 标签统计列仅 library1 有值；全项目脚本 grep 无 `sublibrary1`/`library2` 引用；eTIS 次口径只触 sub6）。
2. **2026-12-02 冻结前**：本任务只读结构审计（Sequence 列：长度/设计起始/ATG 结构/重复计数/suffix50 簇/与已触库重叠）+ **mean 列 NaN 缺失计数**（466；只计数、未看任何值——与 eTIS v1 先例一致，缺失属结构审计）。split 规则（salt/比例/簇键）与全部合格性规则先于缺失计数固定；计数只用于钉死期望锚点，未条件化任何设计选择。
3. **冻结**：`build_prospective_protocol.py` 生成协议，SHA-256 `cec621f9…83c0`；上传远端 `protocol/`，`protocol_sha256.txt` **先记录后计算**。
4. **计算**：audit（首次标签访问，在协议哈希校验之后）→ scores（GPU 零样本 + train-only ridge + dev 门控/CTC 先于 test 写入）→ **test 一次** → CHO 描述性 → 边界诊断 → 输入哈希前后复验 PASS。

**与理想形态的偏差（如实披露）**：理想 analysis-prospective 是「冻结后才下载标签」；本表面标签文件下载先于冻结（2026-12-01 全系列下载），冻结先于**标签访问**。缓解证据链见上；该偏差写入协议 `prospective_disclosure.not_publication_prospective` 与本报告，不得隐瞒。

**协议 prose 计数勘误（冻结协议零改动、SHA 不变）**：
- 合格性级联 step (ii) prose 写「exclude 253 rows」，权威计数为 **608**（ATG 行中上游<50；253 是冻结前算术笔误）。规则（上游≥50）、全部锚点、n_eligible=4226 正确，audit PASS。
- `design_audit_label_free` prose 写近同源「other 9」，权威为 **33**（363 非 ATG = CTG 171 + GTG 159 + other 33；9 只是 top-6 余数）。
- 权威排除计数以 `results/input_manifest.json` 为准；无任何规则/锚点/臂/阈值/决策条件化于这两个 prose 计数。勘误留痕 `logs/bugfix_note.txt`。

**实现修复留痕（均先于任何分数/test 计算或属验证器侧，冻结口径零改动）**：
- runner `cmd_audit` 字段路径笔误（`eligibility.n_raw` → `design_audit_label_free.n_raw`），KeyError 于 audit 阶段、任何分数之前修复。
- 环境：包在 repo `src/` 下未安装进 env，启动 `PYTHONPATH=checks:src`（eTIS 先例同）；非科学配置改动。
- GPU 共享 OOM（31/32.6GB 占用）：按纪律挂等待器（每分钟查显存，空闲>1.5GB 自动重启，OOM 再等再试），**未改任何科学配置**；等待器首轮即遇 5,422MiB 空闲，全管线 exit=0。
- R2/R3 验证器披露守卫字符串大小写（"SAME" vs 协议 "Same"）各修 1 处后重跑全过；R3 `dgemv` 关键字与权重路径 2 处脚本侧修复。

## 4. 冻结口径（协议摘要）

- **合格性级联（固定顺序）**：ATG@len-35（排除 363）→ 上游 len-35≥50（排除 608）→ **排除全部重复序列**（76 条/152 行；label-free 保守规则，不做任意重复标签选择；其中 148 行在 ATG+长类）→ mean 非 NaN（排除 396）。**合格 4,226**。
- **id**=Sequence；**簇键**=suffix50；**win50**=Sequence[-85:-35]（设计 ATG 上游恰 50nt，one-hot (4,50)，trainer `encode_50nt` 布局，不附加起始密码子）。
- **split**：簇键按 `sha256('prospective-firsteval-20261202:'+key)` 排序，60/20/20（按簇数）→ **train 2,544 行/2,363 簇、dev 860/787、test 822/789**（锚点逐位通过）。
- **臂**：primary=冻结 `fresh_proxy_cnn_v2` FreshSampleCNN 零样本集成均值（seeds 11/23/37 best.pt 只读，checkpoint SHA 冻结核验，各 checkpoint scaler 反归一化后平均；真实 CUDA、确定性算法、tf32 关）；fallback=train-only 4-mer ridge（259 维全序列，alpha 网格 [0.1,1,10,100,1000] 由 train 内部簇 80/20 选，**选中 0.1**，全 train 重拟合，无 dev/test 标签接触）；random_n=冻结排列首元素；gated=deploy→v3.1 选臂 / abstain→回退（带退化审计披露）。
- **门控 RGS v3.2**（dev-only，先于 test 写入）：round9 退化审计（max_tie_frac9≥0.5）→ 非退化臂双 tie 口径精确超几何召回检验**合取**（canonical raw stable argsort ∧ guard round9+id；族 δ=0.05 Bonferroni，本面双臂非退化 α_arm=0.025）**或** R²/ρ²≥0.05 拟合地板；可行性帽 C(n,k)≥1/α_arm；k=max(3,ceil(0.1·n_dev))=86；无臂有信号→弃权；否则冻结 v3.1 选臂零改动。
- **CTC v2.1**：每臂 α/2=0.05，m=86，q=ceil(87×0.95)=83，t=第 q 小 elite 秩，V=t/n_dev 分数秩；trust primary iff t_p≤t_f（Fraction 精确）；部署前缀 ceil(V_sel·n_test)。
- **test**：tie-robust round9+(-score9,id,row)；BoN-16，200 种子 `range(20261202,20261402)`；5000 配对 suffix50 簇 bootstrap（seed 20261262）；百分位 CI95 + 双侧 sign-p；显著收益=CI 上界<0 ∧ p<0.05；实质≥10%（**项目内部先验锚**，非外部标准）；向量化 lexsort 估计量先过 200 例随机并列自检；one-shot 守卫（summary 存在即拒绝重评）。
- **扰动守卫**：选臂最小非零 raw 间隔>2e-10→选择不变性证书；两臂 keyed jitter 1e-10/1e-12 点估计表（salt `prospective-jitter-20261202:`）。

## 5. 结果（一次 test 评价，冻结 `results/summary.json`）

### 5.1 dev 门控审计（先于 test 写入 `gate_audit.json`）

| 臂 | 退化? (max_tie_frac9) | 召回 hits/k | canonical p | guard p | dev R² | dev ρ | ρ² | 信号 |
|---|---|---|---|---|---|---|---|---|
| CNN | 否 (0.004651) | 3/86 (0.0349) | 0.995255 | 0.995255 | −0.484690 | −0.193994 | 0.037634 | **无**（三通道全不过） |
| ridge | 否 (0.001163) | 30/86 (0.3488) | **1.36007e-11** | **1.36007e-11** | **0.290672** | 0.713241 | **0.508713** | **有**（召回+拟合双通道） |

- dev BoN-16 遗憾：CNN 1518.7029 vs ridge 1113.9090。
- **v3.2 决策 = deploy**（ridge 承载面级信号）；**v3.1 双条件**：召回 0.3488>0.0349 ∧ 遗憾 1113.9<1518.7 → **拒绝 CNN，选 ridge**。
- **CTC v2.1**：t_CNN=828（V=207/215≈0.963）、t_ridge=545（V=109/172≈0.634）→ trust_primary=False，**与 RGS 同向拒绝**；选臂 t/n_test=545/822=**0.663**，重标度部署前缀 **ceil(109/172×822)=521**（信息量高于 eTIS library1 的 0.968 近平凡前缀）。

### 5.2 test 主表（n=822，789 簇）

| 臂 | 平均遗憾 | 95% CI | Rel.% | 尾部召回 | Spearman |
|---|---|---|---|---|---|
| blind_frozen（CNN） | 1611.0401 | [1305.428, 1634.405] | **−5.18** | 0.0602 | **−0.1276** |
| ridge / gated（选臂） | 1273.0803 | [991.011, 1330.819] | **16.88** | 0.3494 | **0.7290** |
| random_n | 1531.6605 | [1260.232, 1588.678] | 0 | – | – |

| 对比 | Δ | 95% CI | p | 显著收益 |
|---|---|---|---|---|
| cnn − random | +79.3795 | [−12.039, +98.094] | 0.1188 | 否（ns，点估计有害） |
| **gated − random** | **−258.5802** | **[−385.933, −201.309]** | **0.0004** | **是** |
| ridge − random | −258.5802 | [−385.933, −201.309] | 0.0004 | 是（与 gated 重合） |
| gated − cnn | −337.9597 | [−429.434, −241.913] | 0.0004 | 是（门控拒有害增量） |
| cnn − ridge | +337.9597 | [+241.913, +429.434] | 0.0004 | 是（CNN 更差） |

- **S1 gated = TRUE**：16.88%≥10% 且显著 → **新收益面**（analysis-prospective，携带同家族/非盲/先下载三披露）。
- **S1 cnn = FALSE**：CNN 不显著且点估计有害 → **不计入第四个冻结代理外部收益面**（外部收益面计数仍为 3：GBA1/RAD51D/GCK 错义；本面收益由 train-only ridge 回退承接，与 eTIS library1 同构）。
- **门控正确**：选臂 ridge = 机械更优臂；gated−cnn −337.96（p=0.0004）是「门控在新表面避免有害部署」的显著增量证据（eTIS 式拒绝案例的第二独立复现）。
- **tie-robust**：选臂最小非零间隔 **5.7844e-4** > 2e-10 → 选择不变性证书；jitter 1e-10/1e-12 点估计：CNN −5.182580208674605（两 eps 相同）、ridge 16.88234341324441（两 eps 相同，逐位不变）→ **负迁移与收益都是真信号，不是 id 伪影**。
- **CI 偏态检查**：本面所有点估计均落在自身百分位 CI 内（gated Δ=−258.58 ∈ [−385.93,−201.31]；random 1531.66 ∈ [1260.23,1588.68]）——无 eTIS/GB1 式「CI 不含点估计」异常。

### 5.3 CHO 跨细胞系次口径（预注册，仅描述，非独立）

| 量 | 值 |
|---|---|
| n_eligible / 与 HEK 合格共享 | 2,997 / 2,782 |
| CNN 零样本 Spearman（全/共享） | **−0.1758 / −0.1798** |
| CNN 尾部召回 | 0.0333 |
| HEK-train ridge 迁移 Spearman（全/共享） | **0.5701 / 0.5679** |
| ridge 尾部召回 | 0.2833 |
| CHO 终点分位 | median 19.51、max 60.46（细胞系强度标度不同，秩比较适当） |

**P4 确认**：CHO CNN ρ 与 HEK test CNN ρ（−0.1276）**同号**——负迁移跨细胞系系统性成立（sub6 n=154 描述性证据的 n≈3,000 功效升级）。HEK-train ridge 向 CHO 正迁移（ρ=0.570）是回退臂跨细胞系可迁移性的描述性佐证。**共享序列 → 非独立面，不作收益主张、无 BoN/门控推断。**

### 5.4 边界诊断（test 后描述性，无协议/臂/阈值改动）

- **无 library1 式天花板删失**：test 终点 min 5.09 / median 81.03 / max 1731.59；众数 10 单位带是 **[0,10) 底部带（20.6%）**，不是顶部堆积；重复 |差| 中位 6.09 / p90 50.99（ assay 动态范围与 library1 不同）。16.88% 收益**不是**天花板分离机制，是连续终点上的排序判别（ridge test ρ=0.729）。
- **家族结构主导**：eta²(suffix50)=**0.9976**（test 终点几乎完全被 3' 核心家族解释）；上游长度类 eta²=**0.0190**（弱分层，区别于 library1 的强长度类分层）。
- **CNN 结构性盲区复现**：CNN 均值在各长度类几乎平坦（6.095–6.237 MRL 单位），而终点类均值 128.6–211.1 变化；CNN 对终点变异无判别（ρ=−0.128）。
- ridge 权重顶部正 4-mer `TTAT/TATT/GGGC/ATGT/GATG`、负 4-mer `ATGG/CATG/TGGC/AAAA`（scipy OpenBLAS 重拟合，仅描述；机制与 library1 不同——`ATGG` 起始上下文在本面为负权重，不作因果主张）。

## 6. 预注册预测核验（双向，含证伪判据）

| 预测 | 内容 | 结果 |
|---|---|---|
| P1 | CNN test Spearman ≤ 0（点估计方向） | **命中**（−0.1276） |
| P2 | 门控不选 CNN（弃权或拒绝） | **命中**（deploy ridge，v3.1 拒绝 CNN） |
| P3 | 若 deploy：gated−random 显著 | **命中**（p=0.0004，CI 上界 −201.3<0） |
| P4 | CHO CNN ρ 与 HEK test CNN ρ 同号 | **命中**（−0.1758 vs −0.1276） |
| P5 | 证伪判据：若 CNN rel≥10% 且显著 → S1 迁移 TRUE，如实报为新收益面 | **未触发**（CNN −5.18% ns） |
| P6 | 若弃权：primary ns/负→正确弃权；显著正→保守代价 | **不适用**（deploy） |

## 7. 三轮复核（241 项独立检查，0 失败）

| 轮 | 实现 | 检查数 | 结果 |
|---|---|---|---|
| R1 主运行内建 | 协议 SHA + 8 输入哈希前后复验；合格性/split 锚点逐位；checkpoint/scaler/model-state 哈希；200 例并列选择器自检；gate/CTC 先于 test 写入；one-shot 守卫 | 断言全过 | PASS |
| R2 远端独立 | pandas 合格性/split 重建；**GPU 重推理（batch 512）maxdiff=0**；scipy cho_factor ridge 重拟合（maxdiff<1e-8）；纯 Python sorted-key dev 门控 + **整数 comb 精确 sf + lgamma logsumexp 双路径**；手工平均秩 Spearman；Fraction 精确 CTC 分位数；纯 Python BoN 逐种子 regret 与冻结数组逐位相等；手工线性插值百分位 CI + sign-p；jitter 重算；CHO GPU 重推理 + ridge 重算；披露语义守卫 | **132** | **0 失败** |
| R3 本地 macOS 第三路径 | 纯 Python csv 合格性/split；**scipy OpenBLAS dgemm+cho_factor** ridge 重拟合（避开 Accelerate，maxdiff<1e-8）；**对数递推超几何 sf**（无 scipy.stats、无 comb 求和）；itertools.groupby 平均秩 + fsum Pearson；**pandas 稳定排序 BoN** 第三选择路径；searchsorted 百分位；**pandas round_trip TSV 序列化第三数值路径**重算全部 contrast；keyed jitter 重算；Fraction CTC；CHO ridge 路径 + 共享计数；边界诊断 eta²/众数带重算；冻结哈希链 + 披露守卫 | **109** | **0 失败** |

- R3 确定性复跑：`round3_results.json` 两次运行**逐字节一致**。
- 三套独立数值路径（R1 numpy lexsort / R2 纯 Python sorted-key + comb/lgamma / R3 pandas mergesort + 对数递推 + round_trip）全部 contrast delta/CI/p 一致（<1e-9，p 精确）。
- 结果 JSON：远端 `verification/round2_results.json`、`verification/round3_results.json`；本地镜像 `.pool_staging/prospective_firsteval_staging/results/`。

## 8. 与 eTIS library1 的关系（引用对照）

| 量 | library1（2026-12-01 冻结） | **library4-sub1（本面）** |
|---|---|---|
| 设计 | ATG@len-20 + 17nt 下游 | ATG@len-35 + 32nt 下游 |
| CNN 零样本 | −24.06% p=0.064 ns，ρ=−0.171 | **−5.18% p=0.119 ns，ρ=−0.128** |
| ridge 回退 | 73.75% p=0.0004（天花板分离主导，62.3% 删失） | **16.88% p=0.0004（连续终点排序判别，无天花板堆积）** |
| 门控 | 双门控拒绝 CNN | **v3.2 deploy ridge + v3.1/CTC 同向拒绝 CNN** |
| CTC 前缀 | t/n_test=0.968 近平凡 | **0.663，重标度前缀 521/822** |
| 性质 | 准前瞻首次评价、非盲测 | **analysis-prospective 首次评价、非 publication-prospective、非盲测** |

负迁移方向在**新库设计 + 新细胞系（CHO）**上复现；回退收益机制不同（无天花板删失），两面不可合并计数。本面是「门控正确拒绝 + 回退显著收益」的**第二个独立 analysis-prospective 证据**，且首次满足「协议冻结先于任何标签访问」。

## 9. 诚实限定（引用本表面必须携带）

1. **analysis-prospective ≠ publication-prospective**：数据 2026-05-13 已公开；标签文件 2026-12-01 已下载（下载先于冻结，标签访问后于冻结）；不是出版意义盲测。
2. **同翻译起始家族**：TIE/RiboScan GFP 输出，不是 MRL、不是 polysome 载量、不是蛋白产量；「新表面」= 从未评价的新库设计，不是新终点家族。
3. **不是第四冻结代理外部收益面**：CNN 迁移 S1=FALSE；16.88% 由 train-only ridge 回退承接（外部收益面计数仍 3）。
4. **CNN「有害」是点估计陈述**（−5.18%，p=0.119 ns，CI 含 0）；CHO 同号与 library1/sub6 负 ρ 是系统性佐证，非本面显著性确立。
5. **CHO 次口径非独立**（共享 2,782 合格序列），仅描述，无收益/显著性主张。
6. **10% 实质门槛是项目内部先验锚**（最弱历史正场景 17.7% 之下），非外部/领域标准；显著≠实质≠值得部署。
7. **dev-only 门控结构性边界继承**：挡得住无 dev 信号的本征 null，挡不住弱信号转移失败（S1 家族）与 dev→test 组成漂移（S3 家族）；不得把本面成功写成「门控保证未来部署显著」。
8. **交换性建模近似**：超几何零假设变元级交换性在簇依赖下是近似（与 CTC/RCPS 同源）；CTC 证书是边际 top-t 前缀覆盖语义，**不是 BoN-16 收益保证**；C1 簇级 cap/C2 组成偏移限定继承。
9. **短类/缺失/重复排除**：608 上游<50nt ATG 行（CNN 输入约束）、396 NaN mean、76 重复序列（148 行，保守全排除）——本面是长上下文唯一序列子集，不是全库。
10. **单面独立预注册**，无跨面 FWER 主张；suffix50 簇近行级（3,939/4,226），簇 bootstrap 的簇依赖结构弱于 library1，如实披露。
11. **协议 prose 两处计数勘误**（253→608、9→33）已留痕披露；冻结协议 SHA 不变，权威计数以 input_manifest 为准。
12. **ridge 权重机制仅描述**（ATGG 负权重等），无因果主张；本面收益机制与 library1 不同，不可跨面外推同一机制叙事。

## 10. 产物路径

**远端仓库**（分支 paper23-gates-v1，4 个新文件**已 git add、未 commit、未 push**；add 时 HEAD=`ea0b976`，工作树含并行任务 gb1_repeated_split 文件，非本任务所 add、未触碰）：
- `checks/v11_methods/prospective_firsteval_frozen_protocol.json`（SHA `cec621f9…83c0`）
- `checks/v11_methods/run_prospective_firsteval.py`
- `checks/v11_methods/verify_prospective_round2.py` / `verify_prospective_round3.py`

**远端结果** `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_prospective_firsteval_v1/`：
- `protocol/`（冻结协议 + protocol_sha256.txt）
- `derived/`（train/dev/test/eligible_full frames、ridge_weights.npz）
- `results/`（summary.json、gate_audit.json、ctc_audit.json、ridge_audit.json、cuda_inference.json、input_manifest.json、input_manifest_after.json、secondary_cho.json、boundary_diagnosis.json、scores_all.npz、boot/prospective.npz）
- `verification/round2_results.json`（132/0）、`verification/round3_results.json`（109/0）
- `logs/`（run.log、round2.log、waiter.log、wait_and_run.sh、bugfix_note.txt）

**本地**：
- 本报告：`deliverables/reports/docs/PROSPECTIVE_FIRSTEVAL_20261202.md`
- staging：`.pool_staging/prospective_firsteval_staging/`（协议构建器、冻结协议、runner、R2/R3 验证器、results 镜像含 round2/round3 JSON、derived/ridge_weights.npz）
- 原始数据（只读复用）：`.pool_staging/etis_staging/data/GSE324577_RiboScan_{HEK,CHO}_library4-sublibrary1_processed_data.txt.gz`

## 11. 遗留问题

1. **git commit/push 归属主会话统筹**（本任务只 add 4 个新文件）；推送后更新交接 HEAD。
2. **论文纳入是主会话编辑决策**：本面可作为「门控正确拒绝 + 回退收益」的第二个 analysis-prospective 证据纳入边界/外部效度节；若纳入，headline 计数口径（12/12 部署面等）**不变**——本面是新增第 18 个评价面，不回填 17 面主表；引用必须携带 §9 全部限定。
3. **publication-prospective 仍是结构性缺口**：本任务补的是 analysis-prospective 可执行形态；真正出版意义前瞻（数据公开前冻结协议）或湿实验前瞻验证不可被本面替代。
4. Main_Frame_HEK_library4-sub1（不同 reading-frame 设计，3,057 行）与 library2 非重叠子集是未来新协议候选；本任务未触碰。
5. CHO 次口径若升级为完整评价面（独立 BoN + 门控），须新冻结协议并披露与 HEK 的序列共享非独立性。
6. 环境事实：SSH 间歇重置频繁（≤5 重试纪律下全部操作最终成功）；GPU 共享 OOM 等待重试纪律执行（未改科学配置）；pandas round_trip；macOS 统计复核走 scipy OpenBLAS。

---

*执行记录：协议冻结（SHA cec621f9…）先于任何标签访问；test 恰一次；test 后零调参；负面结果（CNN −5.18% ns）如实保留；三轮复核 241 项 0 失败；R3 确定性复跑逐字节一致。*