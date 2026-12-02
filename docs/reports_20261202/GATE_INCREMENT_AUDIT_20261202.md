# 门控增量强基线审计 · GATE INCREMENT AUDIT · 2026-12-02

> **审计者立场：质疑并检验，不辩护。** 本审计回答用户的核心质疑——『相对遗憾降低≥10% 就算显著？要求这么低？』以及『12/12 部署面显著只是相对弱基线 RandomN 的统计主张，门控相对强基线（always-proxy / always-fallback / oracle-gate / 不确定性阈值门）到底有没有增量？』
>
> **结论先行（含负面，不隐瞒）：**
> 1. **「12/12 显著胜 RandomN」绝不等于「门控决策质量强」。** 在 12 个部署面上，门控**显著优于 always-fallback 的只有 5 面**（T-cell r1、Ogden、GFP、AAV9、GBA1），**显著优于 always-proxy 的只有 1 面**（eTIS，且因 proxy 有害），**显著差于 always-proxy 的有 1 面**（GB1，真实负面）。
> 2. **结构性的关键事实：门控是两臂选择器，gated 恒等于 always-proxy 或 always-fallback 之一**，因此「同时显著胜两个盲策略」在结构上不可能（实测 0/12）。门控的价值是**选对臂（匹配 oracle）**，不是「压倒两个盲策略」。
> 3. **门控匹配 oracle（test 知识上界）10/12 部署面**；2 面选错臂——GB1（显著差距 +1.053 遗憾单位，p=0.0008，**真实**选错）与 Cao EDL（+0.123 ns，dev 边际信号选错）。
> 4. **预注册 P1 未达成**（强 proxy 部署面显著胜 fallback 仅 5/10 < 6）；**P6 证伪**（「门控只是比弱基线好」的担忧部分成立：没有任何部署面同时显著胜两个盲策略）。P2/P3/P4/P5 命中。
> 5. **tie-robust 揭示三个伪影/真实判别**：GB1 负面在 1e-10/1e-12 扰动下稳定（**真实**）；GCK 全池 always-proxy 的表面优势是 id 伪影（扰动翻转 oracle，门控退化保护**正当**）；RBM20 弃权→回退默认落在 id 伪影臂（onehot 4.18→5.13），**「弃权→回退」操作默认在该面不安全**。
>
> **性质披露：回顾性强基线审计，非盲测。零新 test 评价、零重训、零重打分、零新 bootstrap 随机性**——全部 cluster-bootstrap 数组与逐种子遗憾数组只读自冻结工件。oracle-gate 用 test 知识选更优臂，是**上界、不可部署**。
>
> 协议：`checks/v11_methods/gate_increment_frozen_protocol.json`，**SHA-256 `0393ae21893c942866807afa12d1f7ceb996717fb2e93c14cd21c04a075d4d57`**，先冻结后计算（52 个冻结输入哈希，运行前后复验）。
> 远端结果：`/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_gate_increment_v1/`。
> 复核：R1 主运行锚定冻结 contrast + **R2 独立纯 Python 695 项** + **R3 独立 sorted-key 选择 + pandas round_trip 224 项**，合计 **919 项独立复核 0 失败**。

---

## 1. 审计问题与设计

### 1.1 为什么要做强基线检验

当前 headline「v3.2 预注册弃权门控 12/12 部署面全显著」的显著性**全部来自 gated−RandomN 的冻结 contrast**。RandomN（随机 BoN）是**弱基线**：任何携带一点排序信号的臂都能显著胜它。用户质疑成立——**胜弱基线不蕴含胜强基线**。一个可部署的门控必须证明：

- 它比「无脑用 proxy」（always-proxy）和「无脑用回退」（always-fallback）更好，或至少不差；
- 它离「test 知识选更优臂」的 oracle 上界有多远；
- 它比「不确定性阈值门」这种朴素自适应基线更好。

本审计对 **16 个 v3.2 候选面（12 部署 + 4 弃权）** 逐面计算五策略遗憾与配对差，**负面结果如实报**。

### 1.2 策略口径（预注册，冻结后不得更改）

| 策略 | 定义 |
|---|---|
| **gated** | v3.2 部署决策：deploy→冻结选臂（v3.1 退化感知选择；eTIS=ridge）；**abstain→回退臂**（操作默认：不部署 proxy 时退回安全非 proxy 打分器）。 |
| **always-proxy** | 每面主臂（HEK=blind_proxy 旧 incumbent）。 |
| **always-fallback** | 每面回退臂（HEK=ensemble_fallback）。 |
| **oracle-gate** | 在 `oracle_arm_set` 上取 **full-test 平均遗憾最小**的臂（双臂面={primary,fallback}；HEK=5 个可部署臂）。**test 知识上界，不可部署**。 |
| **uncertainty-gate** | 项目冻结的 ensemble-disagreement 规则：dev 均值 std ≤ dev 中位数 std 才信任 proxy。**仅在存在冻结 ensemble 信号的面适用**（8 面），其余 8 面**无定义→N/A**（如实披露，不编造不确定性信号）。 |

**关键口径披露（不得隐瞒）：**
- **弃权→回退是操作默认**，与 v3.2 已发表的「弃权代价」数字**不同**：已发表代价是冻结**被选臂**的收益（RBM20=ESM 8.36%、HEK=cnn 8.65%），而本审计 gated 在弃权面取**回退臂**。因此 RBM20 gated=onehot（12.935%，**id 伪影**，见 §5）、HEK gated=ensemble_fallback（7.607%）。两者不可混读。
- 弃权→回退在 **gse349290 / gse304851_gck / hek_n50_v4** 三面与 always-fallback **重合**（gated−always-fallback≡0）；在 **rbm20_splice_esm** 从冻结 ESM 选择切换到 onehot 回退。
- **HEK 五臂族**：primary=blind_proxy、fallback=ensemble_fallback、oracle 在 5 个可部署臂上取最小（=onehot_ridge）。另报 **S4 敏感性**：若 HEK 在 α_arm=0.025 下部署，冻结选臂=cnn_trainonly（8.655%）。
- **不确定性门 N/A 的 8 面**：ogden、gse349290、gba1_esm、rad51d_esm、gck_missense_esm、rbm20_splice_esm、hek_n50_v4、etis_tie（无冻结 ensemble disagreement）。这是**该基线的覆盖局限**，不是门控的缺陷；gated−uncertainty 的分母为 8，如实披露。

### 1.3 估计量与推断（与冻结协议同口径）

- **遗憾** = BoN-16 测量遗憾 `oracle_value(label) − label[selected]`，对冻结算法种子平均；tie-robust round9+id+permutation 口径（冻结数组）。
- **配对差** `a_minus_b`：`delta = mean(reg_a) − mean(reg_b)`；`dist = boot_a − boot_b`；CI95=percentile(dist,[2.5,97.5])；`p = sign_p(dist, 5000) = min(1, 2·min((#{≥0}+1)/5001, (#{≤0}+1)/5001))`。**负 delta = a 更优**。
- **显著更优**：CI95[1]<0 ∧ p<0.05；**显著更差**：CI95[0]>0 ∧ p<0.05。
- **零新随机性**：14 个双臂面用 `paper1_rgs_v3/results/boot/{name}.npz`（NEW2 用 `v3_1/results/boot/`），eTIS 用 `boot/etis.npz`，HEK 用 `bootstrap_cluster.npz`（5000）+ `test_arm_regrets_k1000.npz`（1000 种子）。gated/oracle/always-* 的 boot 数组就是对应臂的冻结数组，配对差用**同一冻结重采样流**，配对有效。
- **锚定**：部署面 gated−random 逐位等于冻结 v3.2 行与 v3.1 `rgs_v31_minus_random`；弃权面 gated−random 等于冻结 `fallback_minus_random`；always-proxy/fallback−random 等于冻结对应 contrast（delta<1e-9、CI<1e-9、p 精确）。

---

## 2. 主结果：12 部署面（gated−盲策略 / oracle）

下表 delta 为**遗憾差（负=gated 更优）**，CI95 为 cluster-bootstrap 百分位，p 为 sign-p。IMP=显著更优，WORSE=显著更差，ns=不显著。

| 表面 | gated 臂 | oracle 臂 | Rel.%vs随机 | gated−always-proxy | gated−always-fallback | gated−oracle（上界差距） |
|---|---|---|---|---|---|---|
| T-cell r1 | primary | primary | 22.76 | 0（重合） | **−0.642** [−1.531,−0.486] p=0.0004 **IMP** | 0 |
| T-cell r2 | primary | primary | 6.82 | 0 | −0.642 [−1.702,+0.063] p=0.0752 **ns** | 0 |
| HepG2 | primary | primary | 20.53 | 0 | −1.007 [−2.536,+0.006] p=0.0532 **ns** | 0 |
| Ogden | primary | primary | 47.43 | 0 | **−1.282** [−1.849,−0.795] p=0.0004 **IMP** | 0 |
| **GB1** | fallback | **primary** | 3.42 | **+1.053** [+0.460,+1.457] p=0.0008 **WORSE** | 0（重合） | **+1.053** p=0.0008 **显著差距** |
| GFP | primary | primary | 58.87 | 0 | **−0.954** [−1.098,−0.747] p=0.0004 **IMP** | 0 |
| AAV9 | primary | primary | 0.81 | 0 | **−1.131** [−2.643,−0.727] p=0.0012 **IMP** | 0 |
| **Cao EDL** | primary | **fallback** | 2.20 | 0 | +0.123 [−1.126,+0.771] p=0.8738 ns | +0.123 ns |
| GBA1 | primary | primary | 29.78 | 0 | **−0.237** [−0.334,−0.101] p=0.0004 **IMP** | 0 |
| RAD51D | primary | primary | 24.67 | 0 | −0.135 [−0.284,+0.030] p=0.1084 **ns** | 0 |
| GCK 错义 | primary | primary | 9.79 | 0 | −0.133 [−0.351,+0.064] p=0.2915 **ns** | 0 |
| eTIS | fallback(ridge) | fallback | 73.75 | **−559.678** [−698.056,−296.946] p=0.0004 **IMP** | 0（重合） | 0 |

**计数（12 部署面）：**
- 显著优于 always-fallback：**5/12**（T-cell r1、Ogden、GFP、AAV9、GBA1）。
- 显著优于 always-proxy：**1/12**（eTIS，proxy 有害 −24.06%）。
- 显著差于 always-proxy：**1/12**（GB1）。
- 显著差于 always-fallback：**0/12**。
- gated==oracle（选对臂）：**10/12**；选错臂 2（GB1 显著、Cao EDL ns）。
- 与 oracle 差距显著：**1/12**（GB1，+1.053 遗憾单位）。
- **同时显著胜两个盲策略：0/12**（结构性不可能，见 §4）。

### 2.1 对用户质疑的直接回答

**「≥10% 相对遗憾降低就算显著？要求这么低？」——质疑部分成立，且本审计量化了它：**

- T-cell r2（6.82% vs 随机 p=0.0432）、HepG2（20.53% p=0.0080）、RAD51D（24.67% p=0.0088）、GCK 错义（9.79% p=0.0004）**都显著胜 RandomN**，但**胜 always-fallback 全部不显著**（p=0.0752 / 0.0532 / 0.1084 / 0.2915）。HepG2 的 p=0.0532 仅差 0.0032 过 0.05 门槛——**「显著胜弱基线」与「显著胜强基线」之间存在真实裂缝**。
- 这说明：**相对 RandomN 的显著性是必要但远非充分的门控质量证据**。一个臂即使显著胜随机，也可能与「无脑用回退」统计不可区分。论文若只主张「胜 RandomN」，确实门槛偏低；本审计提供了强基线口径下的诚实图景。
- 但也要公平指出：门控在 **5 面显著胜 always-fallback**、**10/12 匹配 oracle**、**eTIS 正确拒绝有害 proxy（−559.7 遗憾单位）**、**GCK 全池退化保护正当**（§5）——这些是真实的决策质量证据，只是**不能表述为「压倒所有强基线」**。

---

## 3. 弃权 4 面（gated=回退默认）与 HEK S4 敏感性

| 表面 | gated 臂 | oracle 臂 | gated Rel.% | gated−always-proxy | gated−oracle | 备注 |
|---|---|---|---|---|---|---|
| HEK v4 | ensemble_fallback | **onehot_ridge** | 7.607 | +0.104 [−0.134,+0.258] p=0.4331 ns | +0.244 [−0.198,+0.205] p=0.9338 ns | 仅 4 test 簇→CI 宽；oracle=onehot（test 更优） |
| GSE349290 | fallback | primary | −0.492 | +0.116 [−0.056,+0.355] p=0.1600 ns | +0.116 ns | 本征 null，双臂均无信号 |
| GCK 全池 | fallback | primary(退化) | 4.198 | +0.056 [−0.104,+0.156] p=0.6279 ns | +0.056 ns | always-proxy 优势是 id 伪影（§5） |
| RBM20 剪接 | fallback(onehot) | fallback | **12.935** | −0.220 [−0.375,+0.211] p=0.4363 ns | 0 | **12.935% 是 id 伪影**，扰动后崩塌（§5） |

**HEK S4 敏感性（若 α_arm=0.025 部署 cnn_trainonly）：**
- gated_deployed=cnn_trainonly，Rel.%=8.655；gated_deployed−oracle=+0.177 [−0.203,+0.245] p=0.7746 ns；gated_deployed−always-proxy=+0.037 [−0.095,+0.353] p=0.3547 ns。
- 即便部署，HEK 也**未显著胜 oracle/always-proxy**（4 簇功效不足）；oracle 仍选 onehot_ridge（test 5.715 < cnn 5.892）。**HEK 面门控选臂（cnn）并非 test 更优臂**——与 GB1/Cao 同属「dev 选臂≠test 更优」家族，如实披露。

**弃权面解读：** 弃权→回退默认在 GSE349290/GCK 全池/HEK 与 always-fallback 重合（增量为 0，平凡）；在 RBM20 落在 id 伪影臂（**不安全**，§5）。**「弃权是正结果」的主张在 dev 信号层面成立（正确拒绝本征 null），但「弃权后具体部署什么」的操作默认需要逐面审计**——RBM20 表明回退臂本身可能退化。

---

## 4. 结构性发现：门控是选择器，不是「压倒盲策略」的超级策略

**这是本审计最重要的方法学澄清：**

对双臂面，gated ∈ {primary, fallback}。因此：
- 当门控 trust（gated=primary）：gated−always-proxy ≡ 0，gated−always-fallback = primary−fallback；
- 当门控 reject（gated=fallback）：gated−always-fallback ≡ 0，gated−always-proxy = fallback−primary。

**故 gated 永远与某一个盲策略重合，「同时显著胜两个盲策略」在结构上不可能（实测 0/12）。** 这不是门控的失败，而是「两臂选择器」这类策略的**定义性质**。任何声称「门控显著优于 always-proxy 且优于 always-fallback」的叙事都是**口径错误**。

**门控决策质量的正确度量是：**
1. **oracle 匹配率**（选对 test 更优臂）：部署面 **10/12**；
2. **避免有害部署**：eTIS 拒绝负迁移 proxy（−559.7 遗憾单位，p=0.0004）；
3. **退化保护**：GCK 全池拒绝退化 primary（其表面优势是 id 伪影，§5）；
4. **相对强基线的净增量**：5/12 显著胜 always-fallback，1/12 显著胜 always-proxy，1/12 显著差于 always-proxy（GB1 真实代价）。

**对论文叙事的建议（审计意见）：** 把 headline 从「12/12 显著胜 RandomN」**升级/补充**为「门控 oracle 匹配 10/12 + 正确拒绝有害/退化臂 + 5 面显著胜强回退基线」，并**同时披露 GB1 选错代价与 4 面胜强基线不显著**。只主张「胜 RandomN」会被审稿人正确地批评为弱基线主张。

---

## 5. tie-robust 审计：真实负面 vs id 伪影（1e-10 / 1e-12 sha256-id  keyed 扰动）

对原始 test 分数施加 keyed 扰动后重算逐种子遗憾（sorted-key 选择，origin 种子），检验臂排序/oracle 是否翻转：

| 表面 | canonical oracle | 1e-10/1e-12 后 oracle | 翻转? | 判定 |
|---|---|---|---|---|
| **GB1** | primary(proxy 2.252) | primary(2.252) | **否** | **负面真实**：proxy 确实更优，门控因 dev 仅 5 位置代表性不足而错拒。fallback 3.305→3.302 微移，排序不变。 |
| **GCK 全池** | primary(退化 2.585) | **fallback**(2.636) | **是** | **always-proxy 优势是 id 伪影**：退化 primary（tie frac 0.950）2.585→2.650，扰动后劣于 fallback。**门控退化保护正当**。 |
| **RBM20 剪接** | fallback(onehot 4.177) | **primary**(ESM 4.396) | **是** | **onehot 回退/oracle 是 id 伪影**：onehot 4.177→**5.130**（+0.954），扰动后劣于 ESM。**弃权→回退默认在该面不安全**；gated「12.935%」崩塌（冻结源 disclosure：1e-12→−2.41%）。 |
| GFP | primary(0.844) | primary(0.844) | 否 | proxy 真实更优，稳定。 |
| HEK v4 | — | — | — | 冻结 tie_robust_guards：round9 与 1e-10 逐臂 maxdiff **全 0.0**（tie-robust）。 |

**审计判定：**
- **GB1 是本审计最硬的负面**：门控显著差于 always-proxy（+1.053，p=0.0008），且**扰动稳定=真实**，不是伪影。这是 dev 代表性不足导致的真实选错臂代价，论文必须携带。
- **GCK 全池**：always-proxy 看似更优（2.585<2.640）但**是退化 id 伪影**，扰动翻转。这**反向支持**门控的退化审计组件——「无脑用 proxy」在该面会被伪影误导。
- **RBM20**：弃权→回退默认落在退化 onehot 臂，扰动后遗憾从 4.177 暴涨到 5.130。**「弃权是正结果」需限定**：dev 层面正确拒绝本征 null 成立，但操作回退默认本身可能退化；RBM20 的 gated/oracle「12.935%」**不得作为收益引用**（继承冻结 RBM20 引用铁律：v1 正点估计是 split 组成依赖 + id 伪影）。

---

## 6. 不确定性阈值门（8 面有定义）

冻结 ensemble-disagreement 规则（dev 均值 std ≤ 中位数才信任 proxy）在**全部 8 个有定义面都判 trust=False**（均值>中位数，右偏 std 的常见性质）→ **不确定性门恒等于 always-fallback**（P4 命中）。

| 表面 | gated−uncertainty | 显著? |
|---|---|---|
| T-cell r1 | −0.642 p=0.0004 | **IMP** |
| GFP | −0.954 p=0.0004 | **IMP** |
| AAV9 | −1.131 p=0.0012 | **IMP** |
| T-cell r2 | −0.642 p=0.0752 | ns |
| HepG2 | −1.007 p=0.0532 | ns |
| Cao EDL | +0.123 p=0.8738 | ns |
| GB1 | 0（重合） | ns |
| GCK 全池 | 0（重合） | ns |

- gated 显著胜不确定性门：**3/8**（T-cell r1、GFP、AAV9）。
- **审计意见**：项目的不确定性阈值基线**坍缩为 always-fallback**，在强 proxy 面（GFP/T-cell/AAV9）严重错判。门控相对它有真实增量（3 面显著），但该基线本身偏弱（几乎从不信任 proxy）。**N/A 的 8 面**（ESM/eTIS/HEK/ogden/gse）无冻结 ensemble 信号，不确定性门无法定义——这是基线覆盖局限，如实披露，不编造。

---

## 7. 预注册预测核验（双向，含证伪）

| 预测 | 内容 | 结果 |
|---|---|---|
| **P1** | 强 proxy 部署面 gated 显著胜 always-fallback ≥6/10 | **未达成（5/10）** ⚠️ |
| **P2** | GB1 gated 显著差于 always-proxy（负面） | **命中**（+1.053 p=0.0008，扰动稳定真实） |
| **P3** | 选对臂面 gated==oracle（|delta|<1e-9） | **命中**（10/10 选对面 delta=0） |
| **P4** | 不确定性门在有定义面恒=fallback | **命中**（8/8 trust=False） |
| **P5** | RBM20 oracle 选 id 伪影 onehot，扰动暴露 | **命中**（oracle=fallback，1e-12 翻转，onehot 4.18→5.13） |
| **P6** | 「门控只是比弱基线好」证伪判据：同时显著胜两盲策略是否过半 | **证伪成立（0/12）** ⚠️ 结构性不可能 |

**P1 未达成与 P6 证伪是本审计对叙事的实质性质疑，如实记录，不调阈值凑结果。** 它们共同表明：**「12/12 胜 RandomN」不能升级为「门控决策质量全面强于强基线」**。门控的真实价值是 oracle 匹配（10/12）+ 有害/退化臂拒绝，而非压倒盲策略。

---

## 8. 三轮复核（0 失败）

| 轮 | 实现 | 检查数 | 结果 |
|---|---|---|---|
| R1 主运行 | 协议 SHA + 52 输入哈希前后复验；policy_audit 先于 test 数组写入；臂均值锚定冻结 json（<1e-9）；gated/always-*−random 逐位锚定冻结 v3.2/v3.1 contrast（delta<1e-9、CI<1e-9、p 精确）；one-shot 守卫 | 断言全过 | PASS |
| R2 远端独立 | **纯 Python math.fsum 均值 + 手工线性插值百分位（匹配 np.percentile）+ 手工 sign_p 计数**，从同一冻结数组重算全部 contrast；独立重推 oracle/聚合/预测 | **695** | **0 失败** |
| R3 本地第三路径 | **独立 Python sorted-key BoN 选择从原始冻结 frame 重推 primary/fallback 点均值**（非 numpy lexsort，锚定冻结 reg 与 R1）；**pandas round_trip TSV 序列化第三数值路径**重算关键 contrast；独立 sorted-key 扰动守卫确认 RBM20 翻转；披露/语义守卫（非盲测、oracle 上界、GB1 负面、RBM20/GCK 伪影、弃权语义、N/A 分母） | **224** | **0 失败** |

- 三套独立数值路径（R1 numpy lexsort+np.percentile；R2 fsum+手工百分位；R3 sorted-key+round_trip 序列化）全部 contrast delta/CI/p 一致（delta/CI<1e-9，p 精确）。
- 结果 JSON：远端 `results/{summary,per_surface,policy_audit,round2_results,round3_results}.json`；本地镜像 `.pool_staging/gate_increment_staging/results/`。

---

## 9. 产物路径

**远端仓库**（分支 paper23-gates-v1，5 个新文件**已 git add、未 commit、未 push**，HEAD 仍 `830d216`）：
- `checks/v11_methods/gate_increment_frozen_protocol.json`（SHA `0393ae21…4d57`）
- `checks/v11_methods/build_gate_increment_protocol.py`
- `checks/v11_methods/run_gate_increment.py`
- `checks/v11_methods/verify_gate_increment_round2.py` / `verify_gate_increment_round3.py`

**远端结果** `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_gate_increment_v1/`：
- `protocol/protocol_sha256.txt`
- `results/`（summary.json、per_surface.json、policy_audit.json、run.log、round2_results.json、round3_results.json、_r3_tmp/ 序列化中间件）

**本地**：
- 本报告：`deliverables/reports/docs/GATE_INCREMENT_AUDIT_20261202.md`
- staging：`.pool_staging/gate_increment_staging/`（协议、四脚本、results 副本）

---

## 10. 遗留问题与引用限定（审计意见）

1. **非盲测**：回顾性强基线审计；全部 test 数字此前已冻结发表。引用必须携带该声明。真正前瞻盲测仍是结构性缺口。
2. **headline 升级建议**：论文若主张门控决策质量，**应以 oracle 匹配率（10/12）+ 有害/退化臂拒绝 + 5 面显著胜强回退基线**为主张，**而非仅「12/12 胜 RandomN」**；并**同时披露**：GB1 显著选错代价（+1.053 p=0.0008，真实）、Cao EDL/HEK dev 选臂≠test 更优、4 面胜强基线不显著（T-cell r2/HepG2/RAD51D/GCK 错义）、P1 未达成（5/10）。
3. **「同时胜两盲策略」是口径错误**：两臂选择器 gated 恒等于一个盲策略，0/12 同时显著胜两者是结构性质，不得写成门控缺陷也不得写成门控优势。
4. **弃权→回退操作默认需逐面审计**：RBM20 回退臂退化（id 伪影），「弃权是正结果」限于 dev 信号层面（正确拒绝本征 null），操作回退默认本身可能不安全。RBM20 gated/oracle「12.935%」不得作收益引用（继承 RBM20 引用铁律）。
5. **不确定性门覆盖局限**：仅 8/16 面有冻结 ensemble 信号；该基线在全部 8 面坍缩为 always-fallback（偏弱）。N/A 的 8 面如实披露，不编造不确定性信号。若需全覆盖的不确定性基线，须新冻结协议定义通用不确定性度量（本审计拒绝事后任意定义）。
6. **HEK 功效**：仅 4 test 簇，cluster-bootstrap CI 宽，所有 HEK 对比 ns 是功效陈述非信号否定；oracle=onehot_ridge（test 更优）但冻结门控选 cnn——dev 选臂≠test 更优家族。
7. **GCK 全池 always-proxy 优势是 id 伪影**（退化 tie frac 0.950，扰动翻转 oracle）——反向支持门控退化保护；不得把「always-proxy 在 GCK 全池更优」写成门控失败。
8. **oracle-gate 是 test 知识上界、不可部署**；RBM20 oracle 选 id 伪影臂，不是真实可达上界。
9. **git 纪律**：只 add 本任务新文件，未 commit/未 push；commit 归属主会话统筹。
10. **环境事实**：SSH 间歇重置（≤5 重试纪律下全部成功）；本运行纯 CPU（冻结数组只读使强基线审计成本极低）；pandas round_trip；macOS 统计复核未用重型 BLAS。

---

## 11. 一句话审计结论

**用户的质疑成立且被量化：「12/12 显著胜 RandomN」是弱基线主张，不能等同于门控决策质量强。** 强基线口径下，门控显著胜 always-fallback 仅 5/12、显著胜 always-proxy 仅 1/12（eTIS 有害 proxy）、显著差于 always-proxy 1/12（GB1 真实代价）、同时胜两盲策略 0/12（结构性不可能）。门控的**真实**价值是 **oracle 匹配 10/12 + 正确拒绝有害（eTIS）与退化（GCK 全池）臂**，这些经得起 tie-robust 检验；但论文叙事必须从「胜弱基线显著」升级为「选对臂 + 避害 + 部分胜强基线」，并诚实携带 GB1 选错、4 面胜强基线不显著、P1 未达成等负面。**门控不是「压倒所有强基线的超级策略」，而是「多数面选对臂、少数面付出真实代价的选择器」——这才是可辩护的方法轨主张。**