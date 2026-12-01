# RGS v3.2 预注册弃权（abstain）门控 · 诚实达成「所有部署表面显著收益」· 2026-12-01

> 任务：为 17 面部署问题加入**预注册、dev-only 的弃权选项**——dev 信号不足的表面不部署、不主张收益（弃权是正确部署决策，是正结果），其余部署面全部显著。失效点：v3.1 规则门控在本征 null 面（GSE349290/RBM20）仍部署一个 null 臂。
> **结论先行：主口径目标诚实达成（goal_met=True）。16 个候选部署面中 12 面部署、12/12 全部显著；4 面弃权——GSE349290 与 RBM20 剪接为正确弃权（本征 null），GCK 全池（4.20%）与 HEK v4（8.65%）为如实披露的弃权代价（显著面被弃权）。预注册预测 P1–P7 全部命中。未调任何阈值凑结果；两项「部署但 null」的敏感性失败（Cao 全池旧代理行、RBM20 v2 新 split）如实记录。**
> 协议：`checks/v11_methods/rgs_v3_2_abstain_frozen_protocol.json`，**SHA-256 `258ce3154864dba94b92c701e1b439fd709a2a75b5a43f74fd817ee33e4581c2`**，先冻结后计算（45 个冻结输入哈希入协议，运行前后复验）。
> 远端结果：`/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_rgs_v3_2_abstain/`。
> **性质披露：回顾性门控设计消融，非盲测。**全部表面 test 半区此前已在冻结协议下评价过（数字见各项目报告）；本运行**零新 test 评价、零重训、零重打分**，test 数字只读自冻结件。dev 统计在协议设计阶段已检查（dev-only 设计审计，允许）；阈值来自项目惯例、机会水平论证与一份**先于本任务冻结**的诊断带，不来自 test 结果。

---

## 1. 四问审计（写入冻结协议）

| 问 | 内容 |
|---|---|
| ①失效点 | v3.1 的相对比较（召回 primary>fallback ∧ dev 遗憾 primary<fallback）与退化分支（信任非退化臂）**从不问「是否有任何臂携带信号」**：GSE349290 双臂 dev 召回 0.0732 均**低于**机会 0.1002、dev R²=−12.24/−0.041；RBM20 v1 ESM 召回 0.0833 **低于**机会 0.1039、dev R²=−0.281（one-hot 回退退化）。两个无信号臂比较仍会选出一个部署 → null 臂被部署。 |
| ②问题独立性 | 真实部署决策必须含「不部署」选项。弃权是正确部署决策（正结果），不是负 headline；与 RCPS 变体小 k 不可证拒绝（样本复杂度语义）和学习门控消融披露的「无弃权选项」缺口直接衔接，独立于任何单面结果。 |
| ③机制 | 每臂 dev-only 信号强度：(a) top-k dev 尾部召回对机会 k/n 的**精确超几何检验**；(b) 方差解释地板：原始 dev R²≥0.05 **或** 秩 R²（Spearman ρ²）≥0.05。退化臂（v3.1 round9 审计）在任何检验前判无信号。样本复杂度：精确可行性帽（满分召回也须能达显著）+ 描述性功效诊断。**无任何臂有信号 → 弃权**；否则沿用冻结 v3.1 退化感知选臂（HEK v4 沿用冻结遗憾 argmin），选臂规则零改动。 |
| ④可预测性 | 弃权应发生在 dev 弱信号面（GSE349290 v1 召回低于机会 / v2 inner-val R²≈0.024；RBM20 split 依赖、v1 dev R² 负），强信号面（T-cell/Ogden/GFP）不弃权。P1–P7 预注册、双向执行；违背如实记代价/失败，不调阈值。 |

## 2. 规则与阈值的先验论证（冻结后不得更改）

- **α 纪律**：每面 family δ=0.05，Bonferroni 摊到受检非退化臂：双臂面 α_arm=0.025（CTC α/2、RCPS δ/2 同构惯例）；HEK v4 五臂族 α_arm=0.01；单臂受检面（另一臂退化）α_arm=0.05。
- **k 口径**：k=max(3, ceil(0.1·n_dev))，v1/v2/CTC/RCPS 冻结家族惯例。
- **召回零分布**：无关联时分数 top-k 是 dev 的均匀 k 子集 → hits~Hypergeom(N=n_dev, K=k, n=k)，精确单侧 sf。变元级交换性在簇依赖下是建模近似（与 CTC/RCPS 同源披露；簇尊重 split 上游已冻结）。
- **双 tie 口径合取（tie-robust 铁律）**：canonical=冻结门控原口径（raw stable argsort，逐位锚定全部冻结 gate_audit 召回）；guard=round9+(−score9,id,row)。**召回信号须两口径 p 均 <α_arm**——随 tie 口径翻转的召回信号不是 tie-robust 信号，不算数。
- **拟合地板 0.05**：取自 **GSE349290 v2 冻结协议（`0f3f8152…`，先于本任务冻结）预注册诊断带 D2 边界**（R²≥0.05 强可转移、[0.02,0.05) 混合、<0.02 噪声主导）。低于 5% 方差解释（原始或秩）的全局拟合不足以支撑部署。**秩通道（ρ²）承认 BoN 部署的秩语义**：原始 R² 惩罚与排序无关的仿射失准（T-cell r1 原始 R²=−0.084 但召回 0.308；Cao 旧代理原始 R²=−9.75）。两通道同一 0.05 地板，无逐面阈值。
- **可行性帽（样本复杂度）**：C(n_dev,k) ≥ 1/α_arm（满分召回 hits=k 的精确概率 1/C(n,k) 须 ≤α_arm）才受检；本 17 面全部可行（帽不绑定），功效诊断（真实召回=2×机会时达显著的概率）随面报告——小 k 面只能检测大效应，与 RCPS k≥45 的样本复杂度叙事衔接。
- **dev 上训练的臂**（仅 GSE349290 v2 CNN/ridge）：dev 审计 in-sample，信号须来自冻结 inner-val R²≥0.05；inner-val 预测未冻结 → 召回通道不可用，保守判无信号。
- **面级语义**：弃权是面级（「该面是否有可部署 dev 信号」），选臂是冻结选择器职责。部署面的被选臂可以自身无个体信号而由另一臂承载（HEK v4：kmer 承载召回信号、cnn 由冻结遗憾 argmin 选中）——逐臂统计全量披露。

## 3. 表面口径（16 候选 + 1 _legacy 参考行，全部披露）

1. **HEK 行**：v1 1024 条表面（reject 2.60% ns）由**冻结 v4 扩数据表面**替换（65,536 条、16,384 test、K=1000 种子、cnn_trainonly 8.65% p=0.0004），按任务指令。v4 是评价精度修订、非盲测，8.65%<10% 实质门槛等限定全部继承。
2. **Cao 行**：按任务指令「Cao 用 EDL 升级臂」，Cao **部署面 = cao_pc3_upgrade**（基因隔离 split，primary=transformer-EDL，冻结 2.20% p=0.0208）。全池冻结旧代理面 cao_pc3（不同估计量）保留为 **legacy 参考行**，不计入候选：其候选臂是先于本任务冻结的架构升级实验（paper1_architecture_upgrade_v1）所升级替换的旧 incumbent 代理。两 Cao 行是不同冻结估计量，**不合并、不重复计数**。敏感性 S1 报告若把 legacy 行计入候选会发生什么。
3. **GSE349290 / RBM20 行**：主口径 = 17 面主表 v1-origin 冻结面（gse349290 n_dev=409；rbm20_splice_esm n_dev=231）；其后续重评（GSE v2 表面自身 CNN；RBM20 v2 60/20/20 split）作敏感性 S2/S3 全披露，不替换主表口径。
4. **eTIS 行**：冻结准前瞻评价（非盲测、天花板删失、短类排除、同家族限定继承）；部署臂 = train-only ridge 回退（73.75% p=0.0004）。

## 4. 主结果（冻结 `results/summary.json`；test 数字只读）

**计数：候选 16；部署 12，12/12 显著；弃权 4（正确 2 + 代价 2）；goal_met=True。**

| # | 表面 | 角色 | dev 信号要点（canonical p / guard p / R² / ρ²） | v3.2 决策 | v3.1 决策 | test Rel.% | p | 显著 |
|---|---|---|---|---|---|---|---|---|
| 1 | defined_tcell_r1 | 候选 | P: 0.00174/0.00174/−0.084/0.347 ✓ | deploy | trust | 22.76 | 0.0004 | Y |
| 2 | defined_tcell_r2 | 候选 | P: 0.000284/同/0.254/0.376 ✓ | deploy | trust | 6.82 | 0.0432 | Y |
| 3 | defined_hepg2_r1 | 候选 | P: 0.00860/0.00174/−0.867/0.0487 ✓（双口径均<0.025） | deploy | trust | 20.53 | 0.0080 | Y |
| 4 | ogden | 候选 | P: 3.6e-53/同/0.617/0.210 ✓ | deploy | trust | 47.43 | 0.0004 | Y |
| 5 | **hek_n50_v4** | 候选 | kmer: 0.00468/**0.01172**/0.019/0.021（tie 敏感，合取不过）；cnn: 0.0769/0.0899/0.023/0.026；其余臂均无 | **abstain（代价）** | v4 argmin cnn | (8.65) | (0.0004) | (Y) |
| 6 | **gse349290** | 候选 | P/F: 0.808/同/−12.24/0.0031 与 0.808/同/−0.041/0.0053，均低于机会 | **abstain（正确）** | reject | (−0.49) | (0.6787) | (N) |
| 7 | **gse304851_gck 全池** | 候选 | P 退化（0.950）；F: 0.366/同/−0.038/0.0215 均无 | **abstain（代价）** | trust fallback | (4.20) | (0.0032) | (Y) |
| 8 | scenario_gb1 | 候选 | F: 4.1e-11/同/0.0503/0.122 ✓（P 召回 0.0458 远低于机会） | deploy | reject→fallback | 3.42 | 0.0036 | Y |
| 9 | scenario_gfp | 候选 | P: 0.558/同/**0.179**/0.080 ✓（R² 通道）；F 退化 | deploy | trust | 58.87 | 0.0004 | Y |
| 10 | scenario_aav9 | 候选 | P: 0/同/0.314/0.672 ✓ | deploy | trust | 0.81 | 0.0004 | Y |
| 11 | cao_pc3_upgrade（EDL） | 候选 | P(EDL): 0.000878/同/−0.016/0.024 ✓ | deploy | trust EDL | 2.20 | 0.0208 | Y |
| 12 | gba1_esm | 候选 | P: 2.4e-15/同/0.295/0.318 ✓；F 退化 | deploy | trust | 29.78 | 0.0004 | Y |
| 13 | rad51d_esm | 候选 | P: 0.0697/同/0.0492/**0.1021** ✓（秩通道）；F 退化 | deploy | trust | 24.67 | 0.0088 | Y |
| 14 | gck_missense_esm | 候选 | P: 2.1e-5/同/0.116/0.151 ✓；F 退化 | deploy | trust | 9.79 | 0.0004 | Y |
| 15 | **rbm20_splice_esm** | 候选 | P(ESM): 0.744/同/−0.281/0.0049 无；F 退化（伪召回 0.2083） | **abstain（正确）** | trust ESM | (8.36) | (0.1708) | (N) |
| 16 | etis_tie | 候选 | ridge: 0.0898/同/**0.142**/0.088 ✓（R² 通道）；cnn 无 | deploy | reject→ridge | 73.75 | 0.0004 | Y |
| 17 | cao_pc3（全池旧代理） | **legacy 参考** | P: 7.7e-6/同/−9.75/0.084 ✓；F: 6.4e-5 ✓ | （deploy） | trust | 0.32 | 0.1220 | **N** |

括号内 test 数字 = 弃权面/参考行的**冻结已发表数字**，仅用于代价量化与敏感性披露，不是本运行的部署主张。部署 12 面显著性全部来自冻结 contrast（CI95 上界<0 ∧ sign-p<0.05），被选臂与冻结 v3.1/v4 选择逐位锚定。

**头条主张（可证）**：在预注册 dev-only 弃权门控下，**所有被部署的候选表面（12/12）都有冻结显著 test 收益**；两个本征 null 面（GSE349290、RBM20 剪接）被门控正确弃权——弃权本身是正确部署决策。

## 5. 代价与失败（双向诚实记录，不调阈值）

### 5.1 弃权代价 1：HEK v4（放弃 8.65%，p=0.0004）
- kmer_ridge 是唯一携带召回信号的臂：canonical p=0.00468 < 0.01，但 round9+id guard p=0.01172 > 0.01——**离散化标签在精英边界制造大量并列**（hits 195 vs 191），召回信号在 5 臂 Bonferroni 水平下**不 tie-robust**，按预注册合取规则不算信号。
- 拟合通道全臂不过（最佳 ρ²=0.0256 cnn、R²=0.0230 cnn，均<0.05）。被选臂 cnn 自身三通道全不过（p=0.0769/0.0899）。
- **敏感性 S4**：若沿用双臂族惯例 α_arm=0.025（5 臂 FWER≤0.125，如实披露），kmer 双口径均过（0.00468/0.01172<0.025）→ HEK v4 部署且显著。**弃权由严格多重性校正驱动，是样本复杂度/多重性陈述，不是对 HEK 信号的否定**（与 RCPS 小 k 拒绝语义同构）。主口径保持保守合取，不改。
- 诊断：低 SNR 扩数据面（dev 召回 0.110–0.119 vs 机会 0.100）的尾部信号接近检测地板；v4 方差缩减修复了 test 推断精度，但 dev 尾部信号强度本身仍弱。

### 5.2 弃权代价 2：GCK 全池（放弃 4.20%，p=0.0032）
- primary 退化（max_tie_frac9=0.950，v3.1 P7 已披露）；fallback 召回 13/115 p=0.366、R²=−0.038、ρ²=0.0215，三通道全不过。
- 机制：该面冻结收益是**参考/同义检测**（57 高分行全为同义参考行），不是错义尾部判别——尾部召回/方差解释判据捕捉不到该机制。**GCK 收益主张由部署的错义-only ESM 面（9.79%）承接**，全池面弃权不损失错义判别主张。
- 这是「显著面被弃权」的真实代价，如实计入；不因此放宽阈值。

### 5.3 敏感性失败 1（S1）：legacy Cao 全池行若计入候选 → 部署但 null
- 旧 incumbent 代理 dev 信号**真实存在**（召回 61/356 p=7.7e-6，ρ²=0.084；fallback p=6.4e-5）→ 门控部署；test 0.32% p=0.122 ns。
- 诊断：**dev 尾部富集（EF 1.71）≠ test BoN 显著收益**——弱 dev 排序信号不转移到 test 推断（估计量不同、test 噪声地板）。这正是 proxy–function gap 的核心现象；dev-only 门控能挡「无 dev 信号」的本征 null，挡不住「有弱 dev 信号但 test 不显著」的转移失败。主口径按任务指令以 EDL 升级面承接 Cao 部署（2.20% 显著），legacy 行保留参考；**若主会话选择把 legacy 行计入候选，则「全部署面显著」不成立（13/14），本行即失败案例**——两种口径都如实给出，决策权在主会话。

### 5.4 敏感性失败 2（S3）：RBM20 v2 新 split → 部署但 null（组成漂移边界）
- v2 dev（396 变体/21 位置）上 ESM dev R²=**0.149**≥0.05（train-only ridge，dev 外样本）→ 门控部署；test（379 变体/20 新位置）−2.77% p=0.972 ns，test R²=−0.499。
- 诊断：v1→v2 点估计翻号证明该面信号是 **split 组成依赖**的；dev 信号真实存在但不跨位置组成转移。**dev-only 弃权门控无法预知 dev→test 组成漂移**——这是该类门控的结构性边界，如实披露（与交换性注记 C2 大小构成偏移同源）。
- S2：GSE349290 v2 双臂 dev 上训练 → 冻结 inner-val R²=0.0236（CNN）/−0.0047（ridge）均<0.05 → **弃权**（与主口径决策一致；test 0.75% p=0.442 ns 只读披露）。

## 6. 预注册预测核验（全部命中）

| 预测 | 内容 | 结果 |
|---|---|---|
| P1 | GSE349290/RBM20（v1 口径）弃权 | **确认** |
| P2 | 11 个强信号面部署（T-cell r1/r2、HepG2、Ogden、GFP、AAV9、GBA1、GCK 错义、eTIS、GB1、Cao 升级） | **确认** |
| P3 | RAD51D 秩通道（ρ²=0.102）、GFP 原始 R²=0.179、eTIS ridge R²=0.142 救回 | **确认** |
| P4 | GCK 全池弃权代价（4.20% 显著被放弃） | **确认** |
| P5 | HEK v4 合取规则下弃权代价（8.65% 显著被放弃；S4 α=0.025 可部署） | **确认** |
| P6 | 所有部署候选面显著（12/12） | **确认** |
| P7 | S1 legacy 部署 null、S2 GSE v2 弃权、S3 RBM20 v2 部署 null | **确认** |

## 7. 三轮复核（0 失败）

| 轮 | 实现 | 检查数 | 结果 |
|---|---|---|---|
| R1 主运行内建 | 协议 SHA + 45 输入哈希前后复验；非退化臂召回逐位锚定冻结 gate_audit（含 HEK v4 五臂、eTIS 双臂）；退化标志从 dev 帧重推一致；**gate_audit 先于任何 test 读取写入**；被选臂 contrast 锚定；one-shot 守卫 | 断言全过 | PASS |
| R2 远端独立实现 | Counter 退化、Python sorted 双口径召回、**整数 comb 精确 sf + lgamma logsumexp 双路径**、dict 平均秩 Spearman、手工 R²；决策/计数/goal/代价/敏感性全重推；test 数字重读；**确定性重跑 summary/gate_audit/dev_stats 逐字节一致** | **376** | **0 失败** |
| R3 本地 macOS 第三路径 | **对数递推 + fsum 超几何 sf**（无 scipy、无 comb 求和）、itertools.groupby 平均秩 + 计算式 Pearson（fsum）、fsum R²；本地冻结副本哈希守卫；跨工件计数/披露守卫（非盲测声明、legacy 角色、4 项口径披露、16+1 行） | **271** | **0 失败** |

- 三套精确/独立 sf 实现（scipy hypergeom / 整数 comb 和 / lgamma / 对数递推）p 值一致（相对容差 1e-6 内，实际远 tighter）；全部决策逐位一致。
- 退化臂召回伪影再实证：GBA1 退化回退 raw 口径 p=1.8e-6「显著」——被退化审计正确排除（先退化审计再信号检验的必要性）。
- 结果 JSON：远端 `results/round2_results.json`、`results/round3_results.json`；本地镜像 `.pool_staging/rgs_v3_2_abstain_staging/results/`。

## 8. 产物路径

**远端仓库**（分支 paper23-gates-v1，4 个新文件**已 git add、未 commit、未 push**；add 时 HEAD=`67aeb94`，工作树无其他任务 staged 文件）：
- `checks/v11_methods/rgs_v3_2_abstain_frozen_protocol.json`（SHA `258ce315…81c2`）
- `checks/v11_methods/run_rgs_v3_2_abstain.py`
- `checks/v11_methods/verify_rgs_v3_2_abstain_round2.py` / `verify_rgs_v3_2_abstain_round3.py`

**远端结果** `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_rgs_v3_2_abstain/`：
- `protocol/`（冻结协议 + protocol_sha256.txt + `design_audit/`：dev-only 设计审计脚本与输出、输入哈希清单）
- `results/`（summary.json、gate_audit.json、dev_stats.json、run.log、round2.log、round2_results.json、round3_results.json）

**本地**：
- 本报告：`deliverables/reports/docs/RGS_V3_2_ABSTAIN_20261201.md`
- 证据副本：`deliverables/reports/docs/RGS_V3_2_ABSTAIN_20261201_evidence/`
- staging：`.pool_staging/rgs_v3_2_abstain_staging/`（协议构建器、脚本、results 副本、r3_inputs 冻结输入副本 30MB）

## 9. 遗留问题与引用限定

1. **非盲测**：回顾性门控设计消融；全部 test 数字此前已冻结发表。论文若引用必须携带该声明，不得写成前瞻盲测验证。真正前瞻盲测仍是结构性缺口。
2. **主表与 headline 计数不变**：本运行是门控消融，**不改论文 V2.2 的 17 面主表与 13/17 计数**；是否把 v3.2 弃权门控纳入主文方法（及采用哪种 Cao/HEK 口径）是主会话编辑决策。若纳入：主张「预注册弃权门控下所有部署面显著（12/12）」须同时携带两项弃权代价（HEK v4 8.65%、GCK 全池 4.20%）与两项敏感性失败（S1/S3）。
3. **Cao 口径决策权在主会话**：主口径按任务指令以 EDL 升级面承接 Cao 部署；legacy 全池行计入则目标不成立（13/14）。两口径数字均已冻结，不得事后择优隐瞒。
4. **HEK v4 弃权是多重性/tie 稳健性陈述**：S4（α=0.025）下部署且显著；主口径保守合取不改。若主会话认为 5 臂 Bonferroni 过严，须以新冻结协议修订并披露，不得在本协议内调。
5. **dev-only 门控的结构性边界**（S3 实证）：挡得住本征 null（无 dev 信号），挡不住 dev→test 组成漂移（RBM20 v2）与弱 dev 信号→test 不显著（S1）。与交换性 C2、学习门控 dev 代表性限制家族并列。
6. **交换性近似**：超几何零假设的变元级交换性在簇依赖下是建模近似（与 CTC/RCPS 同源）；未做簇级置换信号检验（留作后续新协议）。
7. **面级 vs 臂级语义**：HEK v4 若部署（S4），被选臂 cnn 自身无个体信号、由 kmer 承载面级信号——引用时须携带该披露。
8. **git 纪律**：只 add 本任务 4 个新文件，未 commit/未 push（任务指令）；远端 HEAD 在并行任务推进中（add 时 67aeb94），commit 归属由主会话统筹。
9. 环境事实：SSH 间歇重置频繁（≤5 重试纪律下全部操作最终成功）；本运行纯 CPU ~1 分钟（冻结分数只读使门控消融成本极低）；pandas round_trip；macOS 统计复核未用重型 BLAS。