# eTIS GSE324577 准前瞻新表面首次评价 · 2026-12-01

> 任务：在 2026 新公开外部数据 eTIS（GSE324577，RiboScan FACS-seq）上**首次评价**冻结 MRL proxy 的跨研究零样本迁移，配 RGS v3.1 退化感知门控 + CTC v2 证书 + train-only k-mer ridge 回退。
> **终点语义严格为翻译起始效率（TIE，RiboScan GFP 输出），不是 MRL、不是 polysome 载量、不是蛋白产量。**
> 定位结论（先说）：**冻结 MRL proxy 向 TIE 的零样本迁移失败（点估计有害，−24.06%，p=0.064 不显著）；RGS v3.1 正确拒绝并回退到 train-only ridge，取得 73.75%（p=0.0004）显著实质收益。这是"门控正确拒绝 + 冻结代理迁移 null"的边界面，不是第四个冻结代理外部收益面。**

---

## 1. 四问审计（写入冻结协议）

1. **失效点**：跨研究代理迁移是否有效未知。具体候选失效机制（冻结前审计已识别）：(a) 顶部 FACS 门删失——62.3% eligible 行堆积在 ~1037.5 荧光天花板，门内排序受重复噪声限制；(b) 冻结 CNN 只看设计 ATG 上游 50nt 窗口，而终点 eta² 集中在 3' 端 30–50nt（**含下游 17nt**，eta²(suffix30)=0.972），代理可能对部分信号结构性盲区。
2. **问题独立性**：TIE 是独立重要终点（治疗性 mRNA / 起始密码子选择）；廉价冻结代理能否迁移到新 assay 是独立于 RGS 命名的部署问题。
3. **机制**：序列编码的起始信号（uAUG、Kozak、二级结构、下游 entry-channel 残基）跨库共享，冻结 MRL proxy 可能零样本迁移上游分量；train-only k-mer ridge 可额外捕获 CNN 窗口外的下游 17-mer 信号。
4. **可预测性**（预注册预测）：P1 可得 BoN 收益主要来自天花板 vs 非天花板分离，门内排序噪声受限；P2 门控方向不保证，如实报告；P3 同库设计的 sub6 三细胞系零样本 Spearman 同号；P4 全序列 ridge 可能追平或超过仅 win50 的 CNN（部分信号在窗口外）。**P3 确认（三细胞系同为负号）；P4 确认（ridge 远胜 CNN）；P1 确认（天花板分离主导）；P2 门控拒绝 CNN。**

## 2. 数据审计（13 个 processed 表全下载，未下 RAW）

- **来源**：GSE324577（Verhagen & Tanenbaum，bioRxiv `10.64898/2026.05.12.723742`；GEO 公开 2026-05-13）。主口径 `RiboScan_HEK_library1`（9,685 unique 序列，最大库），列 `Sequence/GFP1/GFP2/mean`；其余库列为 `GFP intensity Rep#1/Rep#2/mean GFP intensity`。
- **结构**：变长上游（31–35 / 71–75 / 91–94nt）+ 设计 ATG（len-20 处，9,664/9,685；21 条 CTG 近同源）+ 17nt 下游。库由共享 3' 端核心 + 远端随机间隔区构成（suffix50 组内终点 std≈1 vs 组间 448；eta²(suffix50)=0.978）。
- **排除（预注册）**：541 行 NaN mean（GFP2 缺失）；21 行 CTG 近同源设计起始；1,806 行上游 <50nt 短类（冻结 CNN 需 50nt 输入）。**eligible = 7,319**。
- **终点分布**：eligible mean 693.63、median 1037.49、max 1177.77、min 5.68；4,561 行（62.3%）在顶部门 [1030,1040)；门内重复 |差| 中位 0.024、p90 0.24，门内 mean std 0.75（核心堆积 1037.49–1037.56 展宽 ~0.03 ≈ 重复噪声）；超亮 >1040 仅 70 行（65 双重复确认）。**门内排序噪声受限，天花板成员身份是可学习信号。**
- **长度类分层**：mid（上游 71–75）天花板占比 ≈100%，long（91–94）≈0.2%——终点被远端间隔区长度类强烈分层，而该类身份在 CNN 50nt 窗口之外。
- **簇键** = 全序列 3' 端 50nt 后缀（suffix50，3,774 簇）；共享 ≥50nt 后缀的家族不可能跨 train/test。
- **诚实标注**：eTIS 与 Optimus 5'UTR MRL **同属翻译起始终点家族**；"外部"指新库、新 assay（FACS-seq 起始识别 vs polysome）、新实验室、2026 公开，**不是新终点家族**。准前瞻（首次评价、协议先冻结、test 一次），**非盲测**（数据公开后才审计）。

## 3. 冻结协议（先于任何 test 统计）

- 协议：`etis_frozen_protocol.json`，**SHA-256 `212fb242cf10b377a6f1409d51693e2b3fa54098fa3f974192d65aab13fc5973`**，远端 `protocol/etis_protocol_sha256.txt` 先记录后计算。freeze_history 声明：冻结前仅做结构审计与终点边际分布审计（含 label-free 哈希 split 的每半区终点平衡检查），**未计算任何臂分数/dev 门控统计/test 遗憾**；split 规则（salt、比例、簇键）先于终点检查固定。
- **split**：簇键按 `sha256('etis20261201:'+key)` 排序，60/20/20（按簇数）→ train 4,372 行/2,264 簇、dev 1,555/754、test 1,392/756（锚点逐位通过）。
- **臂**：
  - primary = `fresh_proxy_cnn_v2` FreshSampleCNN 零样本集成均值（seeds 11/23/37 best.pt，**只读**，checkpoint SHA 已冻结核验）；输入 = 设计 ATG 上游恰 50nt one-hot (4,50)（trainer `encode_50nt` 布局，**不附加起始密码子**——fresh CNN v2 训练于 50 列，区别于 54 列官方 runtime 模型）；按各 checkpoint scaler 反归一化后平均。真实 CUDA、确定性算法、tf32 关。
  - fallback = train-only 4-mer ridge（259 维，全序列；alpha 网格 [0.1,1,10,100,1000] 由 train 内部簇 80/20 选，**选中 0.1**，全 train 重拟合；无 dev/test 标签接触）。
  - random_n = 冻结排列首元素；rgs = 门控选臂。
- **门控 RGS v3.1**：dev round9 退化审计（max_tie_frac9≥0.5 判退化）→ 双非退化走冻结双条件（尾部召回更高 ∧ 等预算遗憾更低）；恰一退化信非退化；双退化拒绝。
- **CTC v2**：每臂 α/2=0.05，k=max(3,ceil(0.1·n_dev))，m=min(k,n_dev)，q=ceil((m+1)·0.95)，t=第 q 小 elite 秩，q>m→t=∞；trust primary iff t_p≤t_f。
- **test 口径**：tie-robust round9 + (-score9,id,row) 破并列；BoN-16，200 种子 `range(20261201,20261401)`；5000 配对 suffix50 簇 bootstrap（seed 20261261）；百分位 CI95 + 双侧符号 p；显著=CI 上界<0 ∧ p<0.05；实质≥10%。向量化 lexsort 估计量先过 200 例随机并列自检。扰动守卫：选臂最小非零 raw 间隔 >2e-10 → 选择不变性证书；否则携带 1e-10 keyed jitter 全 bootstrap。

## 4. 结果（一次 test 评价）

### 4.1 dev 门控审计（先于 test 写入 `gate_audit.json`）

| 臂 | 退化? | dev 尾部召回 (k=156) | dev BoN-16 遗憾 |
|---|---|---|---|
| CNN（primary） | 否（max_tie_frac9=0.0186） | 0.0449 | 616.5026 |
| ridge（fallback） | 否（0.0013） | 0.1346 | 251.3814 |

双非退化 → 冻结双条件：召回 0.0449<0.1346 且遗憾 616.5>251.4 → **拒绝 CNN，选 ridge**。
CTC v2：t_CNN=1500、t_ridge=1348（q=150,m=156）→ **同向拒绝 primary**。

### 4.2 test 主表（n=1,392，756 簇；冻结 `summary.json`）

| 臂 | 平均遗憾 | 95% CI | Rel.% | 尾部召回 | Spearman |
|---|---|---|---|---|---|
| blind_frozen（CNN） | 709.8980 | [454.2192, 846.6089] | **−24.06** | 0.0643 | **−0.1715** |
| ridge / rgs（选臂） | 150.2198 | [101.6171, 206.5392] | **73.75** | 0.2143 | 0.4558 |
| random_n | 572.2101 | [373.0433, 570.4510] | 0 | – | – |

| 对比 | Δ | 95% CI | p | 显著 |
|---|---|---|---|---|
| blind_frozen − random | +137.6879 | [−11.8956, 373.6200] | 0.0640 | 否 |
| rgs − random | −421.9903 | [−413.1703, −223.3466] | 0.0004 | **是** |
| ridge − random | −421.9903 | [−413.1703, −223.3466] | 0.0004 | **是** |
| rgs − blind_frozen | −559.6782 | [−698.0557, −296.9464] | 0.0004 | **是** |
| blind_frozen − ridge | +559.6782 | [296.9464, 698.0557] | 0.0004 | 是（CNN 更差） |

- **S1 迁移收益 = FALSE**（CNN 不显著且点估计有害）→ **不计入第四个冻结代理外部收益面**。
- **门控正确**：选臂 ridge = 机械更优臂；RGS 在新表面避免了 −24.06% 的有害部署，拿到 73.75% 显著实质收益。
- **tie-robust**：选臂最小非零间隔 3.82e-4 > 2e-10 → 选择不变性证书；jitter 1e-10/1e-12 点估计：CNN −24.0633（两 eps 相同）、ridge 73.7474 逐位不变 → **负迁移是真信号，不是 id 伪影**。
- **CTC 证书**：选臂 t=1348，t/n_test=0.968 → 边际 top-t 覆盖 ≥0.9 但**接近平凡**（dev 尾部信号弱，前缀几乎全池），如实披露。

### 4.3 次要描述性口径：sub6 跨细胞系（预注册，仅描述，不作收益主张）

同库 library4-sublibrary6，三细胞系共享 154 条 eligible（上游≥50nt 过滤后；原始共享 448）：

| 细胞系 | n_shared | 零样本 Spearman | 尾部召回 |
|---|---|---|---|
| HEK | 154 | **−0.5519** | 0.0 |
| CHO | 154 | **−0.5692** | 0.0 |
| COS7 | 154 | **−0.5401** | 0.0 |

**P3 确认：三细胞系同号（一致负相关，|ρ|≈0.55）**——负迁移跨细胞系系统性成立，不是单库噪声。n 小（154），无显著性主张。

## 5. 边界诊断（test 后描述性，`boundary_diagnosis.json`，无协议/臂/阈值改动）

- **CNN 对天花板成员身份几乎无判别**：point-biserial(ceiling, CNN) test −0.0131 / dev −0.0596；天花板 vs 非天花板 CNN 均值 5.913 vs 5.942（test）。终点主导信号（天花板占比 62%）代理看不见。
- **结构性盲区**：终点被远端间隔区长度类分层（test mid 天花板 0.9976 vs long 0.0018）与下游 17nt 信号主导，二者均在 CNN 50nt 上游窗口之外；CNN 均值在 mid/long 间仅差 0.024 MRL（2026-12-01 修正，原误记 0.023；依据冻结 boundary_diagnosis.json test 均值 5.938454−5.914849=0.023605，三位小数四舍五入为 0.024）且方向反（long 略高 = 偏好低 TIE 类）。
- **负相关来源**：CNN 与 GC ρ=−0.468（test）/−0.544（dev）、与 uAUG 数 ρ=−0.367（test）；残差排序与 TIE 反相关（test ρ=−0.171）。
- **ridge 为何有效**：全序列 4-mer 可捕获下游/核心组成信号（test ρ=0.456；天花板 vs 非天花板 ridge 均值 771.3 vs 549.7）；诊断性权重顶部正 4-mer 含 `ATGG/GATG`（起始上下文），负 4-mer 含 `CGGT/CTAA` 等（scipy OpenBLAS 重拟合，仅描述）。
- **门内噪声**：天花板核心堆积展宽 ~0.03 ≈ 重复噪声中位 0.024 → 门内精细排序不可学习；可得收益主要是天花板分离（与 P1 一致）。

## 6. 三轮复核（关键步骤 ≥3 遍）

| 轮 | 实现 | 检查数 | 结果 |
|---|---|---|---|
| R1 | runner 自检：输入清单前后复验、eligibility/split 锚点、checkpoint/scaler/model-state 哈希、200 例并列选择器自检、gate/CTC 先于 test | 锚点全过 | PASS |
| R2 | 远端独立：pandas 重建 eligibility/split；GPU 重推理（batch 512）**maxdiff=0**；scipy cho_factor ridge 重拟合；纯 Python sorted-key dev 门控+test 点估计；Fraction 精确 ceil；手工线性插值分位数 CI/p | **66** | **0 失败** |
| R3 | 本地 macOS 第三实现：纯 Python eligibility/split；scipy OpenBLAS（dgemm+dgemv+cho_factor，避开 Accelerate）ridge 重拟合 maxdiff=3.0e-11；pandas 稳定排序选择；整数 ceil `(19(m+1)+19)//20`；searchsorted 分位数；keyed jitter 重算；冻结哈希链；披露语义守卫 | **59** | **0 失败** |

产物：远端 `verification/round2_results.json`、`verification/round3_results.json`；本地 `.pool_staging/etis_staging/round3/round3_results.json`。

## 7. 诚实限定（引用本表面必须携带）

1. **同翻译家族**：eTIS 与 Optimus MRL 同终点家族，本表面是家族内跨库/跨 assay 迁移检验，不是新终点家族外部效度。
2. **非盲测**：准前瞻（首次评价、协议先冻结、test 一次），数据 2026-05-13 已公开；冻结 proxy 训练从未接触 eTIS。
3. **CNN 负迁移 p=0.064**：在 0.05 下不显著，CI 含 0；"有害"是点估计陈述（−24.06%），不是已确立的显著损害；但 sub6 三细胞系一致负 ρ 支持系统性负迁移。
4. **天花板删失**：62.3% 行在顶部门，门内排序噪声受限；73.75% 收益主要是天花板分离，不应解读为门内精细判别。
5. **CTC 证书近平凡**：选臂 t/n_test=0.968，前缀几乎全池；边际覆盖 ≥0.9 成立但信息量低。
6. **random 臂百分位 CI 不含点估计**（572.21 vs 上界 570.45）：簇 bootstrap 百分位法小样本偏态性质，原样呈现未修正（同 GB1 先例）。
7. **短类排除**：1,806 行上游 <50nt 被排除（CNN 输入约束），本表面是 library1 长上下文子集，不是全库。
8. **sub6 描述性**：n=154 共享，欠功效，仅方向性证据，无显著性主张。

## 8. 产物路径

- **远端结果**：`/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_etis_quasiprospective_v1/{protocol,data,derived,results,verification,logs}`
  - `protocol/etis_frozen_protocol.json`（SHA 212fb242…c5973）+ `etis_protocol_sha256.txt`
  - `results/{summary,gate_audit,ctc_audit,ridge_audit,cuda_inference,input_manifest,input_manifest_after,secondary_sub6,boundary_diagnosis}.json`、`scores_all.npz`、`boot/etis.npz`
  - `verification/round{2,3}_results.json`
- **脚本（远端仓库，已 git add，未 push）**：`checks/v11_methods/{run_etis_quasiprospective,verify_etis_round2,verify_etis_round3}.py`、`checks/v11_methods/etis_frozen_protocol.json`
- **本地**：报告 `deliverables/reports/docs/ETIS_QUASIPROSPECTIVE_20261201.md`；staging `.pool_staging/etis_staging/{data,round3,etis_frozen_protocol.json,run_etis_quasiprospective.py,verify_etis_round2.py,verify_etis_round3.py}`

## 9. 遗留问题

- 本表面**不增加冻结代理外部收益面计数**（仍为 3：GBA1/RAD51D/GCK 错义）；可作为**门控正确拒绝的新边界面**与"门控在新表面避免有害部署"的证据纳入论文边界节（与 GSE349290 同类，但负迁移机制更明确：窗口外设计分层 + 门删失）。
- 若要把 eTIS 变成收益面，需新冻结协议训练**窗口含下游 17nt 的代理**或全长模型（当前 CNN 结构性盲区），属新方法而非本任务范围。
- 远端仓库 staging 区含并行任务文件（`esm_scale_ablation*`），非本任务所 add，未触碰。
- 主会话待办不变：push `ca08d17`（本任务仅 add，未 commit/push）。