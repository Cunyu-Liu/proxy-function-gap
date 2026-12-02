# GB1 dev 代表性修复 · 重复 hash split 校准（K=20）· 2026-12-02

> **任务**：检验「GB1 dev 仅 5 位置 → 单 split 校准不代表 → 门控错拒更优 proxy 臂」这一根因能否用**多 hash split 重复校准平均 dev 统计**修复；同时在其余 16 个冻结 v3.1 面上做预注册敏感性，看重复校准是否破坏已显著面。
>
> **结论先行（含负面，不隐瞒）**：
> 1. **GB1 焦点：机制假设被证伪（P1=FALSIFIED）。** K=20 个预注册 hash split 下，GB1 的 trust 票 **0/20**（40 个折全部 reject），重复校准决策 = reject = 与 v3.1 单 split 决策**完全一致**；成功规则（选 proxy 且显著）= **False**。proxy 的冻结 test 更优（34.19% vs 回退 3.42%，代价 30.77pp）**不是 dev 内子采样噪声**，而是 **dev→test 位置组成漂移**：5 个 dev 位置中 **4/5 在两条件上本征偏向回退臂**，留一簇翻转 **0/25**。dev 内任何重分区都无法恢复 dev 位置本身缺失的信号；修复需要**更多/更有代表性的 dev 位置（新标注数据）**，不是统计聚合技巧。**K 未调。**
> 2. **16 面敏感性：P3=FALSIFIED。** 重复校准**破坏 2 个弱显著 trust 面**：`defined_tcell_r2`（7/20→reject，6.82% p=0.0432）与 `cao_pc3_upgrade`（0/20→reject，2.20% p=0.0208）；另 `n50_hek293t_r1` reject→trust（20/20，但 test ns 2.60%，属**null 面上的假信任**）。强显著面稳健（tcell_r1/hepg2/ogden/aav9 全 20/20 trust）。
> 3. **P4=命中**：6 个退化臂面决策按构造锁定；`gse304851_gck` 全池双条件票 19/20 trust 但锁定 reject——**再证退化审计必要**（双条件本身会信任退化 primary）。eTIS 0/20 正确维持拒绝有害 proxy。
> 4. **方法学限定（关键）**：折平均双条件是**与全 dev 双条件不同的估计量**（半召回均值≠全召回；半池 BoN 遗憾均值≠全池遗憾）。弱显著面的翻转主要反映**边际全 dev 信号对估计量切换的敏感性**，而非单纯「降噪」。重复校准**不是保持决策的免费稳健化**，不建议作为部署修复手段。
>
> **性质披露：回顾性校准稳健性消融，非盲测。** 零重训、零重打分、**零新 test 评价、零新 bootstrap 随机性**——test 臂遗憾与 5000 次簇 bootstrap 数组只读自冻结件；反事实 contrast 是冻结配对数组的确定性符号变换并逐位锚定。dev-only 结构审计先于协议冻结（v3.2 先例，允许）。
>
> 协议：`checks/v11_methods/gb1_repeated_split_frozen_protocol.json`，**SHA-256 `87aad2916f91cf4896cdd4451b4ca4689e09c1b905fa2581c609eee58fb25b04`**，先冻结后计算（**68 个冻结输入哈希**，运行前后复验通过）。
> 远端结果：`/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_gb1_repeated_split_v1/`。
> 复核：R1 主运行内建锚定 + **R2 远端独立纯 Python 2740 项** + **R3 本地第三路径 129 项** = **2869 项独立复核 0 失败**。

---

## 1. 四问审计（写入冻结协议）

| 问 | 内容 |
|---|---|
| ①失效点 | GB1 dev 仅 **5 位置**（3,705 行、25 簇）。v3.1 双条件门控在这一个冻结 dev split 上校准：recall_p=0.045822 < recall_f=0.207547 **且** dev regret_p=3.204888 > regret_f=2.595371 → reject（回退）。冻结 test 上 proxy 实为更优臂（34.19% vs 3.42%；gate_increment 代价 +1.053 遗憾、p=0.0008、1e-10/1e-12 扰动稳定=**真实选错**）。5 位置 dev 的单 split 校准不代表。 |
| ②问题独立性 | 校准代表性是独立于 GB1 的真实部署问题：任何 dev 校准的选择器都继承其校准所用 dev split 的噪声/组成。重复 split 校准是 dev 校准门控的通用稳健性诊断。 |
| ③机制 | 假设：对冻结 dev 做 K=20 个预注册簇尊重 hash 重分区，平均 dev 统计可降低单 split 噪声，应选更优（proxy）臂。每 split 把 dev 簇分两折；逐折按 origin 口径算 tail-recall 与 BoN-16 遗憾；split 级统计=两折等权均值；对均值施加双条件；最终决策=20 split 多数 trust（预注册平局规则）。 |
| ④可预测性 | 预注册 P1：重复校准选 proxy（trust）。成功规则要求 **trust ∧ 冻结 proxy−random 显著**，双向执行。若仍 reject，如实记证伪并诊断 dev 位置结构是否本征不足（dev-only 审计：4/5 位置两条件偏回退、LOO 翻转 0/25）。**K 固定 20，不调 K/种子/平局规则/阈值凑翻转。** |

## 2. 步骤 1：dev 结构只读审计（先于协议冻结）

审计脚本 `checks/v11_methods/audit_gb1_dev_structure.py`（只读，零 test 读取），输出 `audit/gb1_dev_structure.json`（哈希入协议）。全 dev 双条件与冻结 v3.1 `gate_audit.json` **逐位锚定（diff=0.0）**。

- **结构**：n_dev=3,705；**25 簇**（位置对池 + 单突变位置键）；**5 位置 {231, 232, 234, 249, 256}**，每位置恰 1,463 行。簇键复用冻结交换性审计工件 `paper1_exchangeability_note_v1/scenario_gb1_clusters.npz`（已经 514+168 项复核），并逐元素锚定 v2 cache dev 簇。
- **逐位置双条件**（位置内 standalone 池）：

| 位置 | n | recall_p | recall_f | regret_p | regret_f | 位置内 trust |
|---|---|---|---|---|---|---|
| 231 | 1463 | 0.0408 | 0.2925 | 3.2080 | 2.4302 | False |
| 232 | 1463 | 0.0068 | 0.1905 | 2.4878 | 2.1455 | False |
| 234 | 1463 | 0.0272 | 0.1837 | 2.2701 | 1.9169 | False |
| **249** | 1463 | **0.2653** | 0.0748 | **2.3974** | 3.3093 | **True** |
| 256 | 1463 | 0.0476 | 0.2517 | 3.5100 | 2.8136 | False |

  → **4/5 位置两条件本征偏向回退**；唯一偏 proxy 的位置 249 不足以主导全 dev。
- **留一簇（LOO）**：移除任一簇后全 dev 双条件翻转数 = **0/25**——reject 对任何单簇移除稳健。
- **17 面退化分支普查**：双非退化 11 面（tcell_r1/r2、hepg2、ogden、hek、cao_pc3、gse349290、gb1、aav9、cao_upgrade、etis）；退化臂 6 面（gck 全池 primary 退化；gfp/gba1/rad51d/gck 错义/rbm20 fallback 退化）。

## 3. 预注册协议设计（冻结后不得更改）

- **K=20**，种子列表 `range(20261501, 20261521)`（20261501…20261520），冻结于协议。
- **split 过程**：对 seed s，将 dev 簇键按 `sha256(f"{s}:{cluster}").hexdigest()` 升序排序；前 `ceil(n_cl/2)` 簇→折 A，其余→折 B（项目冻结 hash-split 惯例，同 `v1_split_and_fallback`）。17 面最小 dev 簇数=4，两折恒非空。折内行保持冻结 dev 帧行序（tie-break 确定性）。每折作 standalone 校准池：oracle=折内最大标签（id,row tie-break）；BoN-16 排列=`default_rng(seed).permutation(n_fold)`；true-top 折内。
- **逐 split 统计**：**精确 origin 口径**（v1/v2：raw 分数、stable-argsort 召回、sorted-key (-score,id,row) BoN-16；esm：round9、sorted-key；etis：round9、sorted-key 召回 + lexsort select_batch）。算法种子列表与 origin 逐位相同（v1/v2 `range(20261129,20261329)`；esm `range(20261130,20261330)`；etis `range(20261201,20261401)`，各 200）。k=max(3, ceil(0.1·n_fold))。split 级统计=两折**等权均值**；双条件 `trust_split = (recall_p̄ > recall_f̄) ∧ (regret_p̄ < regret_f̄)`（严格不等号）。
- **门控决策**：20 split **多数 trust**；**平局 10:10 → reject（回退）**，保守、全面统一、冻结。**退化分支锁定**：v3.1 面级退化审计（全 dev，max_tie_frac9≥0.5）保持固定；重复校准仅作用于双非退化双条件分支；退化臂面决策锁定为 v3.1 决策，双条件票仅作诊断。
- **test 只读**：零新 test 评价。GB1 反事实 contrast 由冻结 boot 数组（`paper1_rgs_v3/results/boot/scenario_gb1.npz`，bootstrap_seed 20261412，5000 次）计算并锚定 gate_increment `per_surface.json`（delta/CI<1e-9、p 精确）。敏感性面 test rel%/p/显著旗标只读自冻结 v3.1 结果。
- **成功规则（GB1）**：`success = (repeated_decision==trust) ∧ (冻结 proxy−random CI95[1]<0 ∧ p<0.05)`，双向执行；证伪则强制诊断，不调 K。

## 4. GB1 焦点结果（P1 证伪）

冻结源 `results/{repeated_calibration,gb1_test_readonly,summary}.json`。

- **投票**：trust **0/20**，reject 20/20，无平局；**40 折全部 reject**（fold_trust_count_of_40=0）。重复决策 = **reject** = v3.1 决策（无翻转）。
- **折均值统计范围**（20 split）：recall_p̄ ∈ [0.0242, 0.1290] **恒 <** recall_f̄ ∈ [0.1717, 0.2726]；regret_p̄ ∈ [2.5346, 3.2744] **恒 >** regret_f̄ ∈ [2.2977, 2.8218]。两条件在每个 split 都偏向回退。
- **test 只读**（冻结臂均值）：proxy 2.251889（rel **34.188%**）、fallback 3.304601（rel **3.423%**）、random 3.421720。
  - proxy−random：Δ=−1.169832，CI [−2.089654, −0.986936]，p=0.0004 → **显著**（P2 命中）。
  - fallback−proxy：Δ=+1.052712，CI [+0.459735, +1.457464]，p=0.0008（= gate_increment GB1 代价，逐位锚定）。
  - **代价 30.77pp**（34.18841181716274 − 3.422831302452723 = 30.765580514710017）。
- **反事实**：若重复校准选 trust，则 gated=proxy → rel 34.19%、gated−random 显著、gated−always-fallback=−1.053（显著优）、gated−oracle=0。**但实际决策 reject**，故 gated=fallback（rel 3.42%），gated−always-proxy=+1.053（显著差）、gated−oracle=+1.053。
- **成功规则 = False**（决策非 trust）。**P1 = FALSIFIED。**

### 4.1 诊断（强制，证伪路径）

**根因不是单 split 子采样噪声，而是 dev 位置组成本征不足 / dev→test 组成漂移：**

1. **4/5 dev 位置两条件本征偏回退**（§2），唯一偏 proxy 的位置 249 在全 dev 中被其余 4 位置淹没。
2. **LOO 翻转 0/25**：reject 对任何单簇移除稳健——不存在「某个坏簇驱动错拒」的可修复结构。
3. **簇尊重折混合位置**：hash split 按簇（位置对池/单突变键）分区，每折含来自多个位置的簇；位置 249 从未单独主导任何折，故 40 折全 reject。
4. proxy 的 test 更优来自 **11 个 test 位置**（55 个位置对池），与 5 个 dev 位置组成不同。dev 位置本身缺失 proxy 优势信号 → **dev 内任何重分区/平均都无法恢复不存在的信号**。
5. **修复方向**：需要更多/更有代表性的 dev 位置（新标注数据、前瞻协议），而非统计聚合技巧。这与交换性注记 C2（大小/组成偏移）、v3.2 S3（RBM20 组成漂移）同属 dev-only 门控的结构性边界。**K 未调；不做事后阈值/规则修改。**

## 5. 16 面敏感性（P3 证伪）

冻结源 `results/summary.json` rows；test 旗标只读自冻结 v3.1 结果。决策=重复校准（退化面锁定）；票=双条件 trust 票/20。

| 表面 | 双非退化 | 锁定 | v3.1 | 票/20 | 重复决策 | 翻转 | test rel% | p | 显著 | 破坏 |
|---|---|---|---|---|---|---|---|---|---|---|
| defined_tcell_r1 | Y | N | trust | 20 | trust | N | 22.761 | 0.0004 | Y | N |
| **defined_tcell_r2** | Y | N | trust | **7** | **reject** | **Y** | 6.821 | 0.0432 | Y | **Y** |
| defined_hepg2_r1 | Y | N | trust | 20 | trust | N | 20.530 | 0.0080 | Y | N |
| ogden | Y | N | trust | 20 | trust | N | 47.431 | 0.0004 | Y | N |
| **n50_hek293t_r1** | Y | N | reject | **20** | **trust** | **Y** | 2.603 | 0.4299 | N | N（假信任） |
| cao_pc3（legacy） | Y | N | trust | 11 | trust | N | 0.319 | 0.1220 | N | N |
| gse349290 | Y | N | reject | 3 | reject | N | −0.492 | 0.6787 | N | N |
| gse304851_gck 全池 | N | **Y** | reject | (19) | reject | N | 4.198 | 0.0032 | Y | N |
| **scenario_gb1** | Y | N | reject | **0** | reject | N | 3.423 | 0.0036 | Y | N |
| scenario_gfp | N | **Y** | trust | (12) | trust | N | 58.869 | 0.0004 | Y | N |
| scenario_aav9 | Y | N | trust | 20 | trust | N | 0.807 | 0.0004 | Y | N |
| **cao_pc3_upgrade** | Y | N | trust | **0** | **reject** | **Y** | 2.201 | 0.0208 | Y | **Y** |
| gba1_esm | N | **Y** | trust | (20) | trust | N | 29.776 | 0.0004 | Y | N |
| rad51d_esm | N | **Y** | trust | (13) | trust | N | 24.674 | 0.0088 | Y | N |
| gck_missense_esm | N | **Y** | trust | (20) | trust | N | 9.786 | 0.0004 | Y | N |
| rbm20_splice_esm | N | **Y** | trust | (1) | trust | N | 8.359 | 0.1708 | N | N |
| etis_tie | Y | N | reject | 0 | reject | N | 73.747 | 0.0004 | Y | N |

括号内票=退化面双条件诊断票（决策锁定，不参与翻转）。**破坏定义** = v3.1 trust ∧ 冻结显著 ∧ 重复 reject。

- **破坏 2 面（P3 证伪）**：`defined_tcell_r2`、`cao_pc3_upgrade`——恰是 12 部署面中**显著性最弱的两个 trust 面**（p=0.0432 / 0.0208）。
- **额外翻转**：`n50_hek293t_r1` reject→trust（20/20），但 test ns（2.60% p=0.43）→ 重复校准在 **null 面制造假信任**（部署 null 臂），是另一类代价。
- **强面稳健**：tcell_r1/hepg2/ogden/aav9 全 20/20 trust，无破坏。
- **退化面锁定（P4 命中）**：6 面决策不变。`gck` 全池双条件票 **19/20 trust** 但锁定 reject——双条件本身会信任退化 primary（id 伪影），**退化审计不可省**；`rbm20` 双条件票 1/20 但锁定 trust（回退退化）。
- **eTIS**：0/20 reject，正确维持拒绝有害 proxy（−24.06% ns→回退 73.75%）。

### 5.1 方法学限定：折平均双条件是不同估计量

翻转**主要反映边际全 dev 信号对估计量切换的敏感性**，非单纯降噪：

- **tcell_r2**：全 dev recall_p=0.3462 > recall_f=0.3077（边际差 0.0385≈1 命中/k=26），regret_p=4.4879 < regret_f=5.0062。折均值 recall_p̄∈[0.3077,0.3462]、recall_f̄∈[0.2308,0.3077]——多 split 出现 recall_p̄==recall_f̄（**严格 > 失败**）；regret 条件虽恒过，召回平局使 13/20 split reject → 7/20 trust。
- **cao_upgrade**：全 dev regret_p=15.3521 < regret_f=15.4100（**边际差仅 0.058**）。折均值 regret_p̄∈[9.46,11.46] 与 regret_f̄∈[9.46,11.38] 大幅重叠 → 20/20 split regret 条件失败 → 0/20 trust。
- **hek v1**：全 dev regret_p=5.9818 **>** regret_f=5.8958（regret 条件失败→reject）；折均值 regret_p̄∈[5.53,5.68] **<** regret_f̄∈[5.58,6.13]（小池改变遗憾排序）→ 20/20 trust（假信任）。

**结论**：半召回均值≠全召回、半池 BoN 遗憾均值≠全池遗憾；折平均双条件是一个**不同估计量**，对边际全 dev 信号不稳定。重复校准**不是保持决策的免费稳健化**：它既不能修复 GB1（信号本征缺失），又会破坏弱显著面/在 null 面制造假信任。**不建议作为部署修复手段。**

## 6. 预注册预测核验（双向，含证伪）

| 预测 | 内容 | 结果 |
|---|---|---|
| **P1** | GB1 重复校准选 proxy（trust） | **证伪（0/20，reject）** ⚠️ |
| **P2** | GB1 冻结 proxy−random 显著（34.19% p=0.0004） | **命中** |
| **P3** | 无显著 trust 双非退化面被重复校准破坏 | **证伪（2 面：tcell_r2/cao_upgrade）** ⚠️ |
| **P4** | 6 退化面决策锁定不变 | **命中** |
| **P5** | dev-only 诊断预期：LOO 0/25 ∧ ≥4/5 位置偏回退 | **命中**（4/5、0/25） |

`all_predictions_met=False`。**P1/P3 证伪如实记录，不调 K/阈值/规则凑结果。** 本运行是诚实负结果：机制假设（重复校准平均降噪→选更优臂）对 GB1 不成立，且程序对弱显著面非决策保持。

## 7. 三轮复核（0 失败）

| 轮 | 实现 | 检查数 | 结果 |
|---|---|---|---|
| R1 主运行内建 | 协议 SHA + 68 输入哈希前后复验；17 面全 dev 双条件逐位锚定冻结 gate_audit（diff=0.0）；退化旗标重推一致；GB1 簇逐元素锚定 v2 cache；簇大小剖面锚定 cluster_structure.json；GB1 只读 contrast 锚定 gate_increment（delta/CI<1e-9、p 精确）+ 符号变换恒等式；gate_audit 先于 test；one-shot 守卫 | 断言全过 | PASS |
| R2 远端独立 | **不导入 origin 模块**；纯 Python sorted-key 召回（v1/v2 stable-row vs esm/etis sorted-key）+ BoN-16 选择 + `math.fsum` 均值 + 手工线性插值百分位 + 手工 sign_p；重算 17 面全 dev 锚定 + 17×20×2 折统计 + 投票/决策/锁定/翻转 + GB1 四 contrast + summary 预测/破坏/翻转；68 输入哈希 | **2740** | **0 失败** |
| R3 本地第三路径 | **pandas round_trip TSV 序列化**冻结 GB1 dev 帧与 boot/reg 数组（第三数值路径）+ sorted-key + fsum + 手工百分位/sign_p；重推 GB1 0/20、逐位置 4/5、LOO 0/25、四 contrast 锚定 gate_increment、代价 30.77pp；敏感性交叉工件（本地冻结 v3.1 结果独立确认 2 破坏面显著性）；披露守卫（非盲/零新 test/K=20/平局/锁定/双向成功规则/负结果保留）；本地冻结副本哈希 vs 协议 | **129** | **0 失败** |

合计 **2869 项独立复核 0 失败**；三套数值路径（R1 numpy origin 模块；R2 纯 Python fsum+手工百分位；R3 pandas round_trip+sorted-key）GB1 contrast delta/CI/p 一致（<1e-9，p 精确）。结果 JSON：远端 `results/round2_results.json`、本地 `results/round3_results.json`。

## 8. 产物路径

**远端仓库**（分支 paper23-gates-v1，本任务 6 个新文件**已 git add、未 commit、未 push**；HEAD `ea0b976`）：
- `checks/v11_methods/gb1_repeated_split_frozen_protocol.json`（SHA `87aad291…b04`）
- `checks/v11_methods/build_gb1_repeated_split_protocol.py`
- `checks/v11_methods/audit_gb1_dev_structure.py`
- `checks/v11_methods/run_gb1_repeated_split.py`
- `checks/v11_methods/verify_gb1_repeated_split_round2.py` / `verify_gb1_repeated_split_round3.py`

**远端结果** `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_gb1_repeated_split_v1/`：
- `protocol/`（冻结协议 + protocol_sha256.txt）
- `audit/gb1_dev_structure.json`（dev-only 设计审计）
- `results/`（summary.json、repeated_calibration.json、dev_audit_anchor.json、gb1_test_readonly.json、input_manifest_after.json、run.log、round2.log、round2_results.json、round3_results.json）

**本地**：
- 本报告：`deliverables/reports/docs/GB1_REPEATED_SPLIT_20261202.md`
- staging：`.pool_staging/gb1_repeated_split_staging/`（scripts/、protocol/、audit/、frozen_inputs/、results/ 副本）

## 9. 遗留问题与引用限定

1. **非盲测**：回顾性校准稳健性消融；全部 test 数字此前已冻结发表。引用必须携带该声明。真正前瞻盲测仍是结构性缺口。
2. **GB1 修复未达成（诚实负结果）**：重复校准不能修复 GB1 错拒；根因是 dev 位置组成本征不足（4/5 偏回退、LOO 0/25），属 dev→test 组成漂移。**修复需新标注 dev 位置/前瞻协议**，非统计聚合。引用 GB1 30.77pp 代价时须携带「重复校准证伪、本征 dev 不足」诊断。
3. **重复校准非决策保持**：破坏 2 弱显著面（tcell_r2/cao_upgrade）、在 hek null 面制造假信任。**不得把重复校准写成通用稳健化改进**；它是诊断工具，暴露边际全 dev 信号对估计量切换的敏感性。
4. **折平均≠全 dev 估计量**：半召回均值/半池遗憾均值与全 dev 口径不同；翻转部分源于估计量切换而非纯降噪。强显著面（p≤0.008）稳健 20/20。
5. **退化分支锁定是设计性质**：6 退化面决策不变；GCK 全池双条件票 19/20 trust 但锁定 reject——退化审计必要性的再实证。
6. **K/规则未调**：K=20、种子、平局 10:10→reject、退化锁定、成功规则均先冻结；证伪后未做任何事后修改。
7. **headline 计数不变**：本运行是门控消融，**不改论文 17 面主表、v3.2 12/12 部署计数、gate_increment 强基线计数**。是否纳入论文（作为「重复校准不能修复 dev 代表性」的负结果消融）是主会话编辑决策。
8. **git 纪律**：只 add 本任务新文件，未 commit/未 push；commit 归属主会话统筹。
9. **环境事实**：SSH 间歇重置（≤5 重试纪律下全部成功）；本运行纯 CPU（冻结分数只读）；pandas round_trip；macOS 统计复核未用重型 BLAS。

## 10. 一句话结论

**「多 hash split 重复校准平均 dev 统计可修复 GB1 错拒」的机制假设被证伪：GB1 0/20 trust（40 折全 reject），因为 4/5 dev 位置本征偏向回退、proxy 的 test 更优是 dev→test 位置组成漂移而非子采样噪声——dev 内重分区无法恢复缺失信号。同时重复校准破坏 2 个弱显著面（tcell_r2/cao_upgrade）并在 hek null 面制造假信任，证明它不是保持决策的免费稳健化。GB1 的真正修复需要更多/更有代表性的 dev 位置（新数据、前瞻协议），不是统计聚合技巧。K 未调，负结果如实保留。**