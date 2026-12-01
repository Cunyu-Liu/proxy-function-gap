# ESM2 模型规模消融（t12_35M vs t6_8M）· 2026-12-01

> 任务：三个外部收益面（GBA1 / RAD51D / GCK 错义）均用 esm2_t6_8M 冻结嵌入 + ridge。本消融在**同一只读位置簇 split**上换用 esm2_t12_35M（12 层 / 480 维 / 960 维 concat 特征），检验"更大预训练代理 → 更强跨位置泛化 → 更高部署收益"的机制假设。
> **诚实定位：非盲测。** 三个 split 已被 ridge v1、8M ESM 冻结运行与 RGS v3.1 评价过；本运行是新模型规模、新估计器，全部设计选择先验冻结于协议，test 每面一次性评价，见 test 后不调参。

---

## 1. Headline

- **预注册主成功规则 S1 达成**：≥2 面 35M 收益 ≥ 8M 且显著性保持 —— **2/3 面达成**（GBA1、RAD51D），三面显著性 **3/3 保持**。
- **GBA1**：29.78% → **31.50%**（p=0.0004）；test R² 0.239 → **0.352**，Spearman 0.503 → **0.630**。
- **RAD51D**：24.67% → **32.72%**（p=0.0004）；test R² 0.256 → **0.308**，Spearman 0.394 → **0.497**。
- **GCK 错义**：9.79% → **5.82%**（仍显著 p=0.0076）——**如实记录下降**，严格"收益随规模单调不降"在该面被证伪；配对退化不显著（p=0.076）。诊断见 §6。
- 方向性预测 **P1–P4 全部确认**（R²、dev 尾部召回、配对方向各 ≥2 面支持；35M 三面分数全非退化）。
- 8M 参考臂从冻结缓存嵌入独立重算，**逐位锚定冻结 summary（最大偏差 0.0）**；8M 原工件零改动。
- 配对改善（35M−8M）两面方向为负但**均不显著**（GBA1 p=0.335、RAD51D p=0.386）：可主张"35M 收益不低于 8M 且显著性保持"，**不得主张"35M 显著优于 8M"**。

## 2. 四问审计（写入冻结协议）

| 问 | 内容 |
|---|---|
| 失效点 | 8M（6 层/320 维）小模型表征可能欠拟合复杂适应度景观，限制线性头跨位置泛化；8M 已建立非退化转接（R² 0.239/0.256/0.117），问题是表征容量是否为收益的约束 |
| 问题独立性 | 预训练蛋白 LM 代理的规模选择是真实部署决策（算力预算 vs 变异效应精度），独立于 RGS 方法；GBA1/RAD51D/GCK VUS 解读本身重要 |
| 机制 | 35M 同源 UR50D 进化语料、~4.4× 参数，更深层编码更丰富结构/进化约束 → 残基嵌入跨位置转接更多信息 → 同 ridge 头收益更高 |
| 可预测性 | 预注册 P1 test R²(35M)≥R²(8M) ≥2 面；P2 dev tie-robust 尾部召回 ≥2 面；P3 配对逐 seed 遗憾差 ≤0 ≥2 面；P4 三面 35M 分数全非退化；次级诊断：逐位置收益降低 vs 35M WT masked-marginal 覆盖正相关 |

## 3. 协议冻结与模型

- 协议：`checks/v11_methods/esm_scale_ablation_frozen_protocol.json`（远端仓库），**SHA-256 `36c6859b6a702d772a9b7ee964064eec90b41d3d8ae308ba69757532348528f1`**，冻结记录 `paper1_esm_scale_ablation_v1/protocol/protocol_sha256.txt`，**先于任何 35M 提取/评价**；freeze_history 初始冻结条目在案。
- 模型：`facebook/esm2_t12_35M_UR50D`，revision `6fbf070e65b0b7291e7bbcd451118c216cff79d8`（HF facebook 组织已更名 biohub，hf-mirror API 重定向；按 facebook repo_id +  pinned revision 下载缓存）。6 个权重文件 SHA-256 写入协议（config `ae07364e…`、safetensors `e3564781…`、bin `4e62e632…`、tokenizer 三件与 8M 完全相同）。
- 提取：EsmModel + EsmForMaskedLM fp32 **真实 CUDA**，eval/no_grad，`torch.manual_seed(0)`，**batch 8**（GPU 显存动机，提取前固定），残基 token 索引=pos（BOS 在 0），逐行断言 pos 处 token=alt 氨基酸；`CUBLAS_WORKSPACE_CONFIG=:4096:8`、`PYTHONPATH=checks`、`HF_HUB_OFFLINE=1`。
- 特征：`X_esm35 = concat[h_mut(pos), h_mut(pos) − h_wt(pos)]`（960 维），与 8M 协议完全同构；float32 存储、float64 ridge。
- 8M 参考：**只读复用**三面冻结 `embeddings.npz`（哈希入协议：GBA1 `21001904…`、RAD51D `c633ded1…`、GCK `3617f81d…`），本运行独立重 fit ridge 并锚定冻结 summary；**不写任何 8M 原工件**。

## 4. 方法（与 8M 冻结口径逐项一致）

- **Split**：位置簇，sha256(salt:pos) 排序，70/15/15；salt 与期望计数逐面断言（GBA1 375/80/81 位置、6908/1469/1509 变体；RAD51D 230/49/49、4350/927/928；GCK 错义 A_primary 312/67/66、5102/1088/1061，salt 20261280，X 位点与同义行剔除断言同 missense 协议）。GCK 仅 A_primary 口径（B 未重跑，已披露）。
- **头**：ridge 闭式 `w=solve(XᵀX+αI, Xᵀy)`，无截距；α∈{0.1,1,10,100,1000}，**train 内部子分裂**（sha256(salt_sub:pos) 稳定排序，80/20，subval MSE 选 α，全 train 重 fit）；dev/test 绝不参与拟合。
- **门控（RGS v3.1，先于 test 写审计）**：primary=esm35，fallback=one-hot ridge；dev round9 最大并列组占比 ≥0.5 判退化；恰一臂退化→信任非退化臂，双退化→拒绝，双非退化→冻结双条件（dev 尾部召回更高 ∧ dev BoN-16 遗憾更低）。三面 one-hot dev 均退化（占比 1.0）→ 规则 `fallback_degenerate_trust_primary`，与 8M 参考门控一致（8M 门控决策/规则逐位锚定冻结 v3.1）。
- **评价（tie-robust 主口径）**：分数 round-1e-9（GCK 沿用 missense 冻结约定：半区全距 <1e-7 先稳定化到均值）；BoN-16，并列破键 (−score, hgvs, row)；oracle 同键；RandomN=置换首行；200 PCG64 seeds `range(20261130,20261330)`；**5000 次位置簇 bootstrap**（种子 GBA1 20261131 / RAD51D 20261132 / GCK 20261283），**全臂共享重采样与置换（配对）**；percentile CI95 + 双侧 sign p。
- **扰动守卫**（过程记录，headline 保持 tie-robust）：raw 分数 + keyed jitter `sha256('esmscale-perturb:'+hgvs)` 派生 u∈[−0.5,0.5)，幅度 {1e-10, 1e-12}；三面被选臂最小非零 raw 间隔 3.70e-8 / 5.52e-7 / 1.33e-6 ≫ 2e-10 → **选择不变性证书成立**，扰动下 rel% 逐位不变。
- **一次性 test**：每面 `test_evaluations=1`，结果 JSON 存在即拒绝重评（one-shot 守卫）。

## 5. 主表（test，tie-robust 主口径；Δ=臂−random，负=收益）

| 面 | 模型 | test R² | Spearman | Rel.% | 95% CI (Δ) | p | 门控 | dev 尾部召回 | α | test 退化 |
|---|---|---|---|---|---|---|---|---|---|---|
| GBA1 | 8M（冻结锚点） | 0.2389 | 0.5032 | 29.78 | [-0.2458, -0.1210] | 0.0004 | trust（回退退化） | 0.3197 | 1000 | 否（1509/1509 唯一） |
| GBA1 | **35M** | **0.3520** | **0.6301** | **31.50** | [-0.2588, -0.1500] | 0.0004 | trust（回退退化） | 0.3061 | 1000 | 否（1509/1509） |
| RAD51D | 8M（冻结锚点） | 0.2557 | 0.3941 | 24.67 | [-0.2486, -0.0381] | 0.0088 | trust（回退退化） | 0.1505 | 100 | 否（928/928） |
| RAD51D | **35M** | **0.3076** | **0.4971** | **32.72** | [-0.2747, -0.1192] | 0.0004 | trust（回退退化） | 0.1935 | 1000 | 否（928/928） |
| GCK 错义 | 8M（冻结锚点） | 0.1172 | 0.4264 | 9.79 | [-0.3308, -0.1278] | 0.0004 | trust（回退退化） | 0.2294 | 1000 | 否（1061/1061） |
| GCK 错义 | **35M** | 0.1115 | 0.3390 | **5.82** | [-0.2527, -0.0344] | 0.0076 | trust（回退退化） | 0.2385 | 1000 | 否（1061/1061） |

- 35M 三面 dev 最大并列组占比 0.00068 / 0.00108 / 0.00092（全非退化）；one-hot dev 占比均 1.0（可证常数，GCK 机制断言 alt 权重恰 0 / ref 权重 spread<1e-8 / test 全距<1e-7 通过）。
- 8M 锚点复核：rel%/Δ/CI/p/均值遗憾/random 均值/R²/Spearman/dev 召回/α/subval MSE **最大偏差 0.0（逐位）**，p 精确相等。

**配对对比（共享 bootstrap，Δ=35M−8M 遗憾，负=35M 更好）**：

| 面 | 配对 Δ | 95% CI | p | 解读 |
|---|---|---|---|---|
| GBA1 | -0.0130 | [-0.0652, +0.0133] | 0.3347 | 方向改善，不显著 |
| RAD51D | -0.0510 | [-0.1570, +0.0344] | 0.3859 | 方向改善，不显著 |
| GCK 错义 | +0.1101 | [-0.0078, +0.1810] | 0.0756 | 方向退化，不显著 |

**显著性保持**：8M 三面均显著 → 35M 三面均显著（3/3）。**S1=2/3≥2 达成**；P1（R² ≥2 面：GBA1/RAD51D）、P2（dev 召回 ≥2 面：RAD51D/GCK）、P3（配对 Δ≤0 ≥2 面：GBA1/RAD51D）、P4（三面 round9 唯一分数=n_test）**全部确认**。

## 6. GCK 下降诊断（按协议预注册规则，无 test 后调参）

| 指标 | 8M | 35M | 变化 |
|---|---|---|---|
| 选中 α | 1000 | 1000 | 无漂移 |
| subval MSE | 0.10262 | 0.10677 | +0.0041（略差） |
| train R² | 0.2779 | 0.3044 | +0.0265 |
| test R² | 0.1172 | 0.1115 | -0.0057 |
| train−test R² 间隙 | 0.1607 | 0.1929 | **+0.0322（过拟合信号增强）** |
| test Spearman | 0.4264 | 0.3390 | **-0.0874（整体排序变差）** |
| dev 尾部召回 | 0.2294 | 0.2385 | +0.0091（dev 尾部反而略好） |
| BoN-16 收益 | 9.79% | 5.82% | -3.97pp |

诊断：α 未漂移、两面同选 1000，排除"正则选择失配"；35M 在 GCK 上 train 拟合更好但 subval/test 略差、train−test 间隙扩大，属**轻度过拟合倾向**；收益下降的直接机制是 **test 整体排序（Spearman）与极端尾部判别变差**，而 dev 尾部召回略升——dev/test 尾部结构不一致，门控（dev 校准）无法预见。配对退化 p=0.076 不显著，按协议记为**方向性下降边界**而非显著损害。**结论：规模收益非逐面单调；"≥2 面不降且显著性保持"的预注册规则成立，严格单调性被 GCK 证伪并如实披露。**

## 7. 覆盖可预测性（q4 次级诊断，35M WT masked-marginal）

| 面 | Spearman ρ（逐位置收益降低 vs 覆盖） | 置换 p（10000） | 预注册正向 |
|---|---|---|---|
| GBA1 | +0.3800 | 0.0008 | 确认 |
| RAD51D | +0.3135 | 0.0281 | 确认 |
| GCK 错义 | -0.0271 | 0.8240 | 未确认（8M 同面亦未确认：-0.076, p=0.549） |

GBA1/RAD51D 支持"进化覆盖越好 → 规模收益越大"的机制图像；GCK 覆盖代理无预测力，与其收益下降一致（边界面）。

## 8. 三轮复核

- **Round 1（本运行内建锚点）**：8M 臂逐位锚定冻结 summary（三面全部 0.0 偏差）；输入清单运行前后哈希一致；门控审计先于 test；one-shot 守卫。
- **Round 2（远端独立验证器，不 import runner/esm_common）**：GPU **batch 4 重提取** 35M 嵌入逐位对比 batch 8 缓存：X_esm maxdiff GBA1 **0.0** / RAD51D 1.43e-6 / GCK **0.0**，h_wt 三面 **0.0**，wt_masked_logprob ≤3.34e-6（均 <1e-4）；scipy Cholesky ridge 独立求解（α 三面三臂与 runner 完全一致）+ 独立 split/特征/向量化选择 + 全量 5000 bootstrap 重算：三面五臂逐 seed 遗憾与 bootstrap 数组**逐位一致（maxdiff=0）**，对比统计量/锚点/门控全过。**106 项检查 0 失败**。结果：远端 `verification/round2_results.json`，本地副本 `.pool_staging/esm_scale_staging/results/round2_results.json`。
- **Round 3（本地 macOS 第三实现）**：scipy OpenBLAS（blas.dgemm/dgemv，one-hot 用精确 sparse Gram，避开 Apple Accelerate）+ cho_factor ridge；np.lexsort 逐 seed 独立选择实现；np.quantile(method='linear') 独立分位数 API；**全量 bootstrap 从头重算**（三面×五臂）；锚点/门控/扰动守卫/覆盖/S1/P1–P4 全量复核。**148 项检查 0 失败**：三面五臂逐 seed 遗憾与 5000 bootstrap 数组**逐位一致（maxdiff=0）**；scipy OpenBLAS vs 远端 numpy raw 分数：ESM 双臂最大偏差 ≤1.6e-14、round9 逐位一致，one-hot ≤1.1e-10（退化臂求解器噪声，GCK 稳定化后选择不变）；锚点/门控/扰动/覆盖 ρ 与置换 p/S1/P1–P4 全过。结果：本地 `.pool_staging/esm_scale_staging/round3_data/round3_results.json`，远端副本 `verification/round3_results.json`。

## 9. 产物路径

**远端** `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_esm_scale_ablation_v1/`：
- `protocol/`（冻结协议副本 + protocol_sha256.txt）
- `results/`：`embeddings_35m_{gba1,rad51d,gck_missense}.npz`、`scores_*.npz`、`test_scores_*.npz`、`boot/*.npz`（逐 replicate 数组）、`{gba1,rad51d,gck_missense}.json`、`predictability_*.json`、`summary.json`、`summary_table.tsv`、`input_manifest{,_after}.json`
- `audit/gate_audit.json`（先于 test）
- `logs/`：`download_35m.log`、`extract.log`（含 attempt1/2 失败留痕）、`eval.log`、`round2.log`
- `verification/`：`reembed35_*_batch4.npz`、`round2_results.json`

**远端仓库** `/home/proxy-function-gap`（分支 paper23-gates-v1，仅 add 不 push）：
- `checks/v11_methods/esm_scale_ablation_frozen_protocol.json`
- `checks/v11_methods/run_esm_scale_ablation.py`
- `checks/v11_methods/verify_esm_scale_round2.py`

**本地**：
- 报告：`deliverables/reports/docs/ESM_SCALE_ABLATION_20261201.md`
- staging：`.pool_staging/esm_scale_staging/`（协议/脚本副本、`results/` 冻结结果副本、`round3_data/` 复核输入与 `round3_results.json`、`round3_local.log`）

## 10. 局限与诚实定位

1. **非盲测**：split 已见（ridge v1 / 8M ESM / v3.1）；本运行是 seen-split 上的新模型规模比较，设计先验冻结、test 一次，但不得称盲测。
2. **配对改善不显著**：GBA1/RAD51D 的 35M−8M 配对 p=0.335/0.386；主张限于"收益不低于 8M 且显著性保持（2/3 面）"，不主张统计显著优越。
3. **GCK 下降**：严格单调性证伪；下降方向配对 p=0.076 不显著，记为边界。
4. **回顾性**：与 16 面主表同为回顾性评价，前瞻盲测仍是结构性缺口。
5. GCK 仅 A_primary 口径；B_secondary 未重跑（8M B 口径 8.43% 仅作历史参照）。
6. 35M 提取 batch 8 与 8M 历史 batch 16 不同（填充路径浮点差异）；round-2 batch 4 重提取 maxdiff ~1e-6 量级证明批次间稳定，且 8M 参考臂直接复用冻结缓存不受影响。

## 11. 过程记录（缺陷与修复留痕）

- **extract attempt 1/2 失败**（`logs/extract.log`）：按 revision 下载的 HF 缓存缺 `refs/main`，`try_to_load_from_cache` 离线解析 None → 权重哈希断言中止（**先于任何嵌入计算**）。修复：按 8M 同款标准缓存布局补写 `refs/main`（指向冻结 revision `6fbf070e…`），6 权重哈希全 MATCH；纯缓存元数据修复，权重/协议/科学配置未动。attempt 3 成功。
- EsmModel 加载警告 `pooler.dense 新初始化`：checkpoint 不含 pooler，本运行只用 last_hidden_state，与 8M 运行同款无害警告。
- GPU 共享（27.4/32.6 GB 被并行任务占用）：35M batch 8 推理峰值约 2 GB，提取全程无 OOM；未改任何科学配置。