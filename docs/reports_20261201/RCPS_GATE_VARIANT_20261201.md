# RCPS 风格门控变体消融（理论加强）· 2026-12-01

> 任务：CTC 附录 §11 讨论了与 RCPS/CRC/LTT 的关系但未实现变体消融（交接未来工作）。本运行实现 **RCPS 风格风险控制门控**（Bentkus 上界，α=0.1、δ=0.05 预注册），在 **18 个冻结表面**（v1 七面 + v2 五面 + ESM 六行）上只读重跑，与 CTC v2 决策逐面对比，并给出可粘贴进附录的英文理论段落。
> **定位：回顾性消融，非盲测；无新模型计算、无新 test 评价**（test 数字全部来自冻结 CTC 锚点；v1 七面 test 效应与 ESM 六行 test 遗憾在等价门下只读重算，最大偏差 0.0）。不碰 CTC 原工件。

---

## 1. Headline

- **RCPS Bentkus 门控 trust 9/18，CTC v2 trust 15/18；决策一致 12/18**。RCPS 显著更保守，与预注册方向一致（P3 确认）。
- **保守性来自样本复杂度而非信号**：Bentkus 零损失可行需 **k≥45** 个 dev 精英（CTC 分位数证书只需 m≥19；Hoeffding 需 k≥185）。7 个 k<45 小 dev 面**双臂不可证→拒绝**（P1 确认），其中 5 面 CTC 信任（T-cell r1/r2、HepG2、RBM20 两终点）。
- **强信号面 6/7 一致信任**（GBA1、RAD51D、GCK 错义 A/B、GFP、AAV9）；**P2 在 ogden 被证伪并如实披露**：k=85 时 Bentkus 只允许 2/85=2.35% 经验误覆盖（比 CTC 的 95% 分位更严），两臂精英秩序统计量在第 82/83 位之间交叉，RCPS 落在 fallback 有利窗口→拒绝，而 test 上 primary 更优（§6 机制详查）。
- **机械选对 12/18（CTC 14/18）**；11 个可行面内 9/11（两个 miss：cao_pc3 与 CTC 相同的已知 miss、ogden 保守性翻转）。
- **MC 有效性确认（P4）**：18 个 (n,k) 配置、每面 2000 次无放回均匀秩零模型，violation rate 最大 **0.0075 ≤ δ_arm=0.025**（Bentkus 二项上界对无放回精英抽样保守）。
- **次级诊断**：Hoeffding 变体仅 trust 2/18（GB1、AAV9，P5 确认）；matched-α=0.05 变体 trust 7/18（恰为强信号面除 ogden——ogden k=85<92 不可行）。
- 三轮复核 **0 失败**：主运行等价门（18/18 CTC 锚点逐位）+ Round-2 独立实现 356 项 + Round-3 独立 MC/机制/确定性重建 69 项；远端重跑 summary **逐字节一致**。

## 2. 四问审计（写入冻结协议）

| 问 | 内容 |
|---|---|
| 失效点 | CTC 证书是**边际覆盖保证**（top-t 精英覆盖 ≥1−α，对 dev/test 联合抽取取期望）。部署者可能想要**有限样本风险控制**：『误覆盖风险 ≤α 以高概率 1−δ 成立』。CTC 不提供该陈述；本变体检验其代价。 |
| 问题独立性 | conformal 风险控制（RCPS, Bates et al. 2021/2023；CRC, Angelopoulos et al. 2022）是独立成熟框架，对单调有界损失做校准；作为门控证书引入是独立动机的消融，不是 CTC 改名。 |
| 机制 | 每臂定义 top-t 误覆盖损失 L_i(t)=1{score-rank(i)>t}（dev 精英上，[0,1] 有界、对 t 单调不增）。RCPS 用 **Bentkus 上界**选**最小**可行 trust 阈值 t 使 UCB(均值损失)≤α，得每臂 P(risk(t)>α)≤δ。这是 risk-first 语义，与 CTC 的覆盖分位数证书（每臂 α/2 的第 q 小精英秩）不同。 |
| 可预测性 | RCPS 预测**更保守**（trust 面更少）：零损失 Bentkus 认证在 α=0.1、δ_arm=0.025 下需 k≥45（CTC 只需 m≥19）；强信号可行面预测两者一致信任。 |

## 3. 协议冻结（先于任何计算）

- 协议：远端 `checks/v11_methods/rcps_gate_variant_frozen_protocol.json`，**SHA-256 `ca89a2d32de25cb168430301e6fe290addd6ddc810771611a2496e4f30fd8f83`**；冻结记录 `paper1_rcps_gate_variant_v1/protocol/protocol_sha256.txt` 在首跑前写入（同一命令链 tee 先于 nohup）；本地副本 `.pool_staging/rcps_staging/rcps_gate_variant_frozen_protocol.json`。
- 参数：α=0.1，δ_total=0.05，**每臂 δ_arm=δ/2=0.025（Bonferroni）**——与 CTC v2 的每臂 α/2 纪律同构：两个 dev 可测证书取 union bound，**任意 dev 可测选臂**使被选臂 P(risk>α)≤0.05。
- 损失/校准样本：dev 精英（top-k 标签，k=max(3,ceil(0.1·n_dev))，家族冻结 tie 约定逐字复用）；n_cal=k；R̂(t)=#{精英秩>t}/k。
- Bentkus UCB：u(j)=最小 α'∈[j/k,1] 使 e·P(Bin(k,α')≤j)≤δ_arm（scipy brentq，xtol=1e-14）；j_max=max{j: u(j)≤α}；**t_min=第 (k−j_max) 小精英秩**；无可行 j→t=∞（JSON null，可行性帽，臂自动不可信）。
- 门控：trust primary iff t_p≤t_f（∞ 排序，双 ∞→拒绝，逐字 CTC gate_trusts）。
- 可行性阈值（冻结前精确推导并写入协议，运行时重推断言）：**Bentkus k≥45、Hoeffding k≥185、matched-α=0.05 k≥92、CTC m≥19**。
- 输入哈希：7 个 v1 artifact npz + 2 个 CTC summary + 扩展协议 + 扩展全部冻结输入（复用 `ctc_v2_extended_frozen_protocol.json` 的哈希清单），运行前后复验。
- 等价门（双向执行，失败即 abort 不写 summary）：18 面 CTC v2 t/决策重算逐位等于冻结锚点；n_dev/n_test 精确；v1 七面 test 效应重算 ≤1e-6；ESM 六行 test 遗憾重算 ≤1e-9；v2 五面 test 分数未存 artifact，直接用冻结锚点（已披露）。**实测最大锚点偏差 0.0。**

## 4. 主对比表（18 面；∞=可行性帽/不可证；j_max=两臂共同允许的最大经验误覆盖精英数）

| # | 表面 | k | CTC t_p/t_f→决策 | RCPS t_p/t_f→决策 | j_max | Hoeffding | matched-α | 一致 | 机械选对 |
|---|---|---|---|---|---|---|---|---|---|
| 1 | defined_tcell_r1 | 26 | 239/240→trust | ∞/∞→reject | — | N | N | N | N |
| 2 | defined_tcell_r2 | 26 | 211/252→trust | ∞/∞→reject | — | N | N | N | N |
| 3 | n50_hek293t_r1 | 26 | 255/249→reject | ∞/∞→reject | — | N | N | Y | Y |
| 4 | defined_hepg2_r1 | 26 | 238/247→trust | ∞/∞→reject | — | N | N | N | N |
| 5 | cao_pc3 | 356 | 2988/3080→trust | 2917/2925→trust | 22 | N | N | Y | N |
| 6 | gse349290 | 41 | 390/385→reject | ∞/∞→reject | — | N | N | Y | N |
| 7 | ogden | 85 | 464/467→trust | 491/482→reject | 2 | N | N | N | N |
| 8 | gse304851_gck | 115 | 1050/1085→trust | 1050/1085→trust | 4 | N | N | Y | Y |
| 9 | scenario_gb1 | 371 | 3307/3447→trust | 3300/3391→trust | 23 | Y | Y | Y | Y |
| 10 | scenario_gfp | 141 | 1154/1331→trust | 1171/1347→trust | 5 | N | Y | Y | Y |
| 11 | scenario_aav9 | 1117 | 2692/4562→trust | 2435/3926→trust | 88 | Y | Y | Y | Y |
| 12 | cao_pc3_upgrade | 215 | 1966/1925→reject | 1959/1913→reject | 11 | N | N | Y | Y |
| 13 | gba1_esm | 147 | 1223/1342→trust | 1223/1342→trust | 6 | N | Y | Y | Y |
| 14 | rad51d_esm | 93 | 874/900→trust | 878/908→trust | 2 | N | Y | Y | Y |
| 15 | rbm20_splice | 24 | 219/226→trust | ∞/∞→reject | — | N | N | N | Y* |
| 16 | rbm20_loc | 27 | 261/265→trust | ∞/∞→reject | — | N | N | N | Y* |
| 17 | gck_missense_A | 109 | 939/985→trust | 944/990→trust | 3 | N | Y | Y | Y |
| 18 | gck_missense_B | 109 | 839/945→trust | 862/996→trust | 3 | N | Y | Y | Y |

\* RBM20 两行的"机械选对"是相对 id 伪影臂的比较（上游已证 one-hot 表观收益为并列伪影），**无收益主张**；RCPS 拒绝后回退到伪影臂与 CTC 信任 ESM 的 honest null 在该面都不构成收益。

**计数**：RCPS trust **9/18**（CTC 15/18）；一致 **12/18**；分歧 6 面 = 5 个小 k CTC-trust 面（#1/2/4/15/16）+ ogden；机械选对 **12/18**（CTC 14/18）；11 个可行面内 RCPS 选对 9/11。Hoeffding trust 2/18（GB1、AAV9）；matched-α trust 7/18（#9/10/11/13/14/17/18）。

## 5. 预注册预测核验

| 预测 | 内容 | 结果 |
|---|---|---|
| P1 | 7 个 k<45 面双臂 Bentkus 不可行→拒绝 | **确认**（7/7 双帽拒绝） |
| P2 | 7 个强信号可行面（ogden/GFP/AAV9/GBA1/RAD51D/GCK-A/B）RCPS 均信任 | **部分证伪**：6/7 确认，**ogden 翻转拒绝**（§6 详查，如实披露） |
| P3 | RCPS trust ≤11 且 <CTC 15 | **确认**（9） |
| P4 | MC 零模型 violation rate ≤0.025 全 18 配置 | **确认**（最大 0.0075，cao_pc3） |
| P5 | Hoeffding trust ≤ Bentkus trust | **确认**（2 ≤ 9） |

## 6. 分歧机制详查

### 6.1 小 k 可行性帽（5 面分歧，样本复杂度机制）

Bentkus 零经验损失可行的充要条件是 e·(1−α)^k ≤ δ_arm，即 **k ≥ ln(δ_arm/e)/ln(1−α) = 45**（α=0.1、δ_arm=0.025）。CTC v2 的帽条件 ceil((m+1)·0.95)≤m 只需 **m≥19**。因此 k∈{24,26,27,41} 的 7 个面上 RCPS **对任何臂、任何阈值都无法出具风险控制证书**——这是 dev 精英样本量陈述，**不是对 primary 臂的信号否定**。CTC 在其中 5 面信任（T-cell r1 22.76%、r2 6.82%、HepG2 20.53% 为显著收益面；RBM20 两行为 honest null），RCPS 一律拒绝。Hoeffding 更极端（k≥185），连 ogden(85)/RAD51D(93)/GCK-A/B(109)/GCK 全池(115)/GFP(141)/GBA1(147) 都不可行，只剩 GB1/AAV9 两个大 k 强信号面可证。

### 6.2 ogden 翻转（唯一可行面分歧，序统计量交叉机制）

k=85 时 Bentkus 允许 j_max=2（u(2)=0.0964≤0.1<u(3)），即要求 **97.6% 精英覆盖**；CTC v2 的 q=82 对应 j=3（96.5% 覆盖）。两臂精英秩序统计量剖面（t=第 (k−j) 小精英秩，越小越好）：

| j（允许漏掉的精英数） | 覆盖 | t_primary (CNN) | t_fallback (ridge) | 谁优 |
|---|---|---|---|---|
| 0 | 100% | 742 | 774 | primary |
| 1 | 98.8% | 535 | 506 | fallback |
| **2** | **97.6%（RCPS 可行上限）** | **491** | **482** | **fallback → RCPS 拒绝** |
| **3** | **96.5%（CTC q=82）** | **464** | **467** | **primary → CTC 信任** |
| 4 | 95.3% | 372 | 458 | primary |
| 5 | 94.1% | 304 | 399 | primary |

机制：fallback ridge 的最深精英 outlier 更差（774 vs 742）但 98.8%/97.6% 覆盖更好；primary CNN 在 96.5% 及以下覆盖全面占优。**两臂精英秩分布在第 82/83 位序统计量之间交叉**，证书语义（risk-first 的 j≤2 vs coverage-first 的 j=3）恰好落在交叉两侧。test 真值 favor primary（效应 −4.7237 vs −3.4413，primary 即 47.43% headline 臂）。这是**保守性代价的真实案例**：在中等 k 面，风险控制的高概率要求把经验误覆盖压到比 CTC 分位更严的水平，决策对证书水平 knife-edge 敏感。注意 j=0 处 primary 又占优——优势剖面非单调，任何单一阈值比较都只是剖面的一点。

### 6.3 有效严格度随 k 交叉（语义不对称的定量刻画）

RCPS 允许的经验误覆盖比例 j_max/k 与 CTC 的 ~5% 分位水平并非恒更严：k=85→2.35%、k=93→2.15%、k=109→2.75%、k=115→3.48%、k=141→3.55%、k=147→4.08%（以上均**严于** CTC 5%）；k=215→5.12%、k=356→6.18%、k=371→6.20%、k=1117→7.88%（**宽于** CTC 5%）。交叉在 k≈200–300。这解释了为什么大 k 面（GB1/AAV9）RCPS 的 t_min 反而**小于** CTC t（2435<2692、3300<3307），而中小 k 面 t_min 略大（GFP 1171>1154、RAD51D 878>874）。**α=0.1 风险目标与 CTC 每臂 0.05 覆盖分位是不同语义量**，不可直接比阈值；matched-α=0.05 诊断（D2）下 trust 7/18，ogden 因 k=85<92 直接不可行。

## 7. 保守性代价量化（部署视角）

- RCPS 拒绝的 5 个 CTC-trust 小 k 面中，3 个是显著实质收益面（T-cell r1 22.76%、HepG2 20.53%、T-cell r2 6.82%）——**可行性帽直接放弃这些收益**；RBM20 两面无收益可失（honest null）。
- ogden 翻转放弃 47.43% headline（primary 效应 −4.7237）换取 fallback 的较小收益（−3.4413）。
- 交换得到的是 CTC 没有的陈述：**被选臂误覆盖风险 ≤0.1 以概率 ≥0.95 成立**（对 dev 抽取，边际、top-t 前缀语义）。
- 结论：**两种证书是互补而非替代**。dev 精英充足（k≥45，最好 ≥92）且要部署级风险陈述时用 RCPS；dev 小或要覆盖分位数语义时用 CTC；退化感知（RGS v3.1）仍是两者之上的必要层——RCPS 与 CTC 一样**不做退化审计**，GCK 全池面两者都信任退化 primary（继承 CTC 已知局限，RGS v3.1 的 P7 保守代价机制不变）。

## 8. MC 有效性（预注册 D3）

零模型：每面 (n_dev,k)，精英秩 = {1..n} 的无放回均匀 k 子集（常数分数/随机并列零模型，匹配冻结精英语义）；t_min 由 Bentkus 规则给出；该零模型下总体风险 =(n−t_min)/n 精确成立。B=2000/面，种子 20261201+idx。

- 18 配置 violation rate 全部 ≤0.025，最大 **0.0075**（cao_pc3, k=356）；7 个小 k 面全帽（无风险陈述，violation=0，平凡有效）。
- Round-3 用**独立随机流**（rng.permutation 替代 rng.choice）+ 精确 Decimal Bentkus 复跑：violation rate 同样全 ≤0.025，t/n 均值与主运行差 <0.01（MC 噪声内）。
- 解读：Bentkus 二项上界对无放回（超几何）精英抽样**保守**——与 CTC 的交换性建模假设同源，已作为建模近似披露，不是无放回模型下的精确定理。

## 9. 英文理论段落（可粘贴进 CTC 附录 §11 之后）

> **RCPS-style risk control versus CTC coverage certificates.** CTC-Gate certifies a *coverage quantile*: the top-t prefix covers at least a 1−α fraction of the elite in expectation over joint dev/test draws (marginal, exchangeability-based). A deployer may instead require *finite-sample risk control*: the miscoverage risk itself should not exceed α, with high probability over the calibration draw. Conformal risk control (RCPS; Bates et al. 2021/2023) provides exactly this statement for monotone bounded losses. Instantiating it on our elite miscoverage loss L_i(t)=1{rank(i)>t} with a Bentkus upper confidence bound and per-arm δ/2 Bonferroni calibration (α=0.1, δ=0.05) yields a gate whose selected arm satisfies P(risk>α)≤δ — a statement CTC does not make. The two certificates differ in three ways. *(i) Semantics*: risk-first versus coverage-first; the risk target α=0.1 and CTC's per-arm 0.05 coverage level are different quantities, and the effective stringency crosses over with dev size (at k=85 elites RCPS permits only 2.35% empirical miscoverage, stricter than CTC's 5% quantile; at k=1117 it permits 7.9%, looser). *(ii) Sample complexity*: zero-loss Bentkus feasibility requires k≥⌈ln(δ/e)/ln(1−α)⌉=45 dev elites, versus m≥19 for CTC's finite-sample quantile (and k≥185 for a Hoeffding UCB); on seven small-dev surfaces the RCPS gate is therefore *infeasible for both arms* and rejects, forfeiting three significant mRNA benefits and the Ogden headline. *(iii) Decision sensitivity*: on Ogden (k=85) the two arms' elite-rank order statistics cross between the 82nd and 83rd order statistics, so the risk-first certificate (j≤2) and the coverage quantile (j=3) select different arms, and the risk-first choice is the test-worse one. Empirically, across 18 frozen surfaces the RCPS gate trusts 9/18 versus CTC's 15/18, agrees on 12/18, and agrees on 6/7 strong-signal feasible surfaces; a preregistered without-replacement null Monte Carlo confirms the Bentkus certificate is conservative (maximum violation rate 0.0075 ≤ 0.025). We read this as a complementarity, not a replacement: RCPS-style calibration is the right upgrade when dev elites are plentiful (k≥45, preferably ≥92) and a deployment-grade risk statement is required; CTC's quantile certificate remains preferable on small dev pools; and neither certificate performs degeneracy auditing, which stays the job of the RGS layer. The without-replacement dependence of elite ranks is a modeling approximation shared with CTC's exchangeability assumption, disclosed rather than claimed as an exact finite-sample theorem.

## 10. 诚实限定

1. **回顾性消融、非盲测**：18 面均已被上游评价；本运行无新 test 评价，test 数字为冻结锚点（v1/ESM 只读重算偏差 0.0）。
2. **语义不对称已披露**：α=0.1 风险 ≠ CTC 每臂 0.05 覆盖；matched-α 与 Hoeffding 为次级诊断，不作 headline。
3. **无放回依赖**：Bentkus 假设 i.i.d.，精英秩为无放回交换抽样；MC 佐证保守性，作建模近似披露。
4. **小 k 拒绝是样本复杂度陈述**，不得读作对 primary 臂的信号否定；RBM20 两行机械比较含 id 伪影，无收益主张。
5. **GCK 全池面**RCPS 与 CTC 同样信任退化 primary（证书不做退化审计）；该面收益主张仍由错义-only ESM 面承接，全池机制为参考/同义检测（继承上游限定）。
6. RCPS 本身不解决选臂；选臂有效性来自两证书 Bonferroni union bound（与 CTC v2 Theorem 7.1 同纪律）。
7. ogden 的 P2 证伪已如实披露；优势剖面非单调（j=0 处 primary 又占优），单阈值比较只是剖面一点。

## 11. 三轮复核

| 轮次 | 内容 | 结果 |
|---|---|---|
| R1（主运行内建） | 协议/输入哈希、可行性阈值重推、18/18 CTC v2 锚点逐位、v1 test 效应 ≤1e-6、ESM test 遗憾 ≤1e-9、MC 内建 | 全过，最大锚点偏差 **0.0**；失败即 abort 双向执行 |
| R2（独立实现，本地） | Python sorted 秩（非 argsort/lexsort）+ 精确整数 CTC ceil (19(m+1)+19)//20 + **math.comb 精确二项式系数 + 60 位 Decimal 二分 Bentkus**（绕开 scipy）+ Decimal Hoeffding；数据从**原始冻结源**加载（非本运行 artifact）；三源 CTC 交叉（协议锚点/本运行重算/冻结 summary） | **356 项 0 失败**（`round2_results.json`） |
| R3（MC+机制+重建） | 独立随机流 MC（permutation 替代 choice）+ 精确 Bentkus；18 面 per-surface JSON↔summary 逐字段；ogden 交叉剖面；冻结 summary 哈希↔协议；**远端确定性重跑 19 个结果 JSON 逐字节一致**（summary sha `528045b9…`） | **69 项 0 失败**（`round3_results.json`） |

## 12. 产物路径

- 远端结果：`/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_rcps_gate_variant_v1/`（`results/summary.json` + 18 面 JSON + `results/artifacts/dev_*.npz` + `protocol/` + `run.log`/`rerun.log`）。
- 远端脚本/协议（已 git add，未 commit 未 push）：`/home/proxy-function-gap/checks/v11_methods/run_rcps_gate_variant.py`、`rcps_gate_variant_frozen_protocol.json`。
- 本地 staging：`.pool_staging/rcps_staging/`（协议、脚本、`results/`、`v1_artifacts/`、`build_protocol.py`、`verify_rcps_round2.py`、`verify_rcps_round3.py`、`round2_results.json`、`round3_results.json`、`table.md`）。
- 本报告：`deliverables/reports/docs/RCPS_GATE_VARIANT_20261201.md`。
- CTC 原工件零改动（只读哈希复验）。