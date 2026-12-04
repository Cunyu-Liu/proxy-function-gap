# 仓库只读审计证据 Ledger · REPO_AUDIT_EVIDENCE_20261204

> **审计立场**：独立研究尽调（ICML 资深审稿人 + ML 实验审计员），只读取证、不辩护、不编造。
> **审计日期**：2026-12-04（Asia/Shanghai）。**审计员**：子代理（仓库只读审计专属任务）。
> **范围**：远端仓库 `/home/proxy-function-gap`（sshpass ssh -p 29874 root@px2-jcy.matpool.com，重试≤5 纪律）+ 远端大文件存储 `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/` + 本地工作目录 deliverables/.pool_staging/scripts。
> **约束遵守**：全程只读（远端写动作仅两处：本次审计自身的 pytest 日志写入远端 `/tmp/audit_pytest_20261204.log`；pytest 运行器自动刷新的 `.pytest_cache/`——实测该目录被 git ignore、`git status` 运行前后均干净，非跟踪内容）；不触碰仓库跟踪文件/数据/checkpoint/冻结件；未跑任何高成本训练/推理实验；未改任何代码、数据、checkpoint。
> **前置阅读**：`HANDOVER_20261201.md`（注意：本地与远端该文件实际已含 **R10/R11 增补，晚于任务描述的 R9 口径**，两者 SHA-256 一致 `cead2bd1af8acd9d38a4c5e347f1619ab62616729f7b7ec5f41ea8bd04c0ea10`）、`deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`（V2.8，SHA `3e98b484…82509c` 本地/远端实测一致）、`PRIOR_ART_NOVELTY_AUDIT_20261203.md`、`GATE_INCREMENT_AUDIT_20261202.md`、`NARRATIVE_EVIDENCE_AUDIT_20261202.md`。

## 0. 证据分级与方法

**证据类型**：`代码`（文件+行号，远端实测读取）/ `命令`（本次审计实际执行的只读命令及输出）/ `冻结件`（SHA-256 钉死的协议/结果 JSON）/ `日志`（历史运行日志，注明时间戳）/ `文档`（交接/论文/审计报告声明）/ `哈希`（sha256sum/shasum 实测）。

**结论分级**：
- **已验证事实**：本次审计以命令/代码/哈希直接复核成立；
- **推断**：由已验证事实合理推出，但未直接实验复核；
- **未验证假设**：项目文档声明、本次未能独立复核（注明原因）；
- **未知**：无法从现有证据判定。

**置信度**：高（多路径一致或直接实测）/ 中（单路径实测或历史日志）/ 低（仅文档声明）。

**主要命令**（均经 ≤5 重试包装器执行；除注明外全部只读）：
```bash
sshpass -p '***' ssh -p 29874 -o StrictHostKeyChecking=no root@px2-jcy.matpool.com '<cmd>'
# git log/branch/rev-parse/status/worktree；ls/find/wc/sed/grep/cat/sha256sum；
# /root/miniconda3/envs/lucaone_cu128/bin/python -c "import torch,…"（版本查询）；
# nvidia-smi --query-gpu/--query-compute-apps；
# python -m pytest --collect-only -q（2.55s）；
# python -m pytest -q（全量测试，225s，日志写远端 /tmp；运行器另刷新 git-ignored .pytest_cache）。
```
SSH 期间发生 1 次连接重置（find 复合命令），按 ≤5 重试纪律拆分重试成功；与交接「SSH 间歇重置」记载一致。

---

## 1. 关键发现摘要（审计员独立结论，含负面）

| # | 发现 | 分级 | 置信度 |
|---|---|---|---|
| F1 | 远端 HEAD=`47af2c7`（2026-12-04 01:30 +0800），比交接 R9 记载的 `b07924a` 新 **15 个 commit**（R10 GFP 校准 + R11 跨任务门控批次），与 `origin/paper23-gates-v1` 跟踪引用一致，工作树干净；交接中「待推送」事项在 R10 段已确认完成 | 已验证事实 | 高 |
| F2 | **发布 harness 与冻结运行口径不一致**：`src/proxy_function_gap/rgs.py` 的 tail_recall/BoN 选择用原始分数（stable argsort / id 并列），**未实现论文 §2.6 的 round-1e-9 tie-robust 主口径**；round9 口径只在 `checks/v11_methods/esm_common.py:184` 等冻结脚本中。第三方按发布 harness 复现退化臂（RBM20/GBA1 类）可能得到与论文不同的数字 | 已验证事实（代码比对）；后果为推断 | 高（代码）/中（后果） |
| F3 | **发布 benchmark 清单滞后**：`benchmarks/functional_regret_benchmark_v1.json` 仅 **11 面**（含 `tem1_amp`，无 ESM 外部面/eTIS/前瞻面），论文主表 17 面 + 第 18 面 + CTC 19 行。README 自称「11 surfaces」与论文口径不同步 | 已验证事实 | 高 |
| F4 | **CTC fallback 与 one-hot 基线的 ridge α 确在 dev 上选择**（`run_ctc_gate_v2.py:146-152`、`run_onehot_ridge_baseline.py:63-71` 代码实测）——与论文已披露的「假设(i)违反、train-only 重跑列 future work」一致，**属披露过的偏差而非隐瞒**；但它意味着 0.9 覆盖证书在这些面的严格前提不成立（论文已自认） | 已验证事实 | 高 |
| F5 | **GFP CNN 架构/早停用 dev 选择**有直接工件：`scenario_gfp_v1/training/dev_selection.json`（4 架构按 mean_dev_mae 排名，`outer_test_used=false`）+ 每 seed `history.jsonl` 按 `best_dev_loss` 早停；R10 进一步披露同一 dev 随后又用于 CTC 校准（选模/校准复用） | 已验证事实 | 高 |
| F6 | **当前 HEAD 全量 pytest 未复现「332 全绿」**：本次实测 `2 failed, 330 passed, 106 subtests passed in 225.00s`；两个失败均为 `tests/trainer/test_cuda.py` 的 **CUDA OOM**，实测当时 GPU 被 3 个他人进程占用 30,436/32,607 MiB、利用率 100%——与交接「共享 GPU OOM 时等待重试」纪律一致；历史 332+106 全绿日志存在（2026-11-30/12-01）。**GPU 空闲时当前 HEAD 能否 332 全绿：未验证**（审计期间 GPU 持续满载，未等待重试） | 已验证事实（本次运行+占用）；全绿可恢复性为未验证假设 | 高 |
| F7 | **R11 拟合环境未被 env pin 包覆盖**：`scripts/gate_cross_task/README.md` 明记新增评分器在**第二台 RTX 5090**、env `llr_env`（Python 3.10、**PyTorch 2.11.0+cu128**、XGBoost 3.2.0、CuPy 13.6.0）运行；可复现 A+ pin 包（`deliverables/reports/docs/reproducibility/`）只钉 `lucaone_cu128`（torch 2.7.1+cu128）。README 已披露，但 pin 包未含第二环境 | 已验证事实（文档+本地 pin 实测）；第二机器未亲测 | 高（文档）/中（环境实况） |
| F8 | **split 比例实际三套口径**：多表面 50/25/25（簇）、ESM 外部面 **70/15/15**（位置簇）、eTIS/前瞻/RBM20-v2 60/20/20（suffix50/位置簇）。论文 §2.2 只写默认 50/25/25 + eTIS 60/20/20，**70/15/15 未在 §2.2 默认句中列出**（各面协议/交接有载）——属论文概括口径与逐面实际的差异，非数据错误 | 已验证事实（代码）；论文表述缺口为推断 | 高 |
| F9 | **12 份冻结协议 SHA-256 远端实测全部与论文/交接声明逐字一致**（见 §2 分项 (10) 表）；本地/远端 HANDOVER 与论文 V2.8 md 哈希一致；release v12.11 verification `all_pass=True`、1212 项（2026-12-03T10:21:34Z） | 已验证事实 | 高 |
| F10 | **未发现未记录的实验目录**：teams 存储 100 个结果目录全部可映射到交接 R3 清单（95）+ R6/R7（3）+ R10/R11（2：`paper1_gfp_calibration_order_v1`、`paper1_gate_cross_task_v1`）；5 个 git worktree 属其他论文轨（leppek-audit/paper2/paper2-eval/paper3-v4），非隐藏实验 | 已验证事实（目录逐一比对） | 高 |
| F11 | 泄漏负对照纪律有协议原文支撑：`rgs_multisurface_frozen_protocol.json` amendment 明记 v1.0 fallback 在 dev 上训练（3/7 负对照保留）→ 修复 train-only + train 内部子划分选 α（5/7）；Ogden 插入 v1 的 padded-α dev 泄漏在 v2 修复（`run_ogden_insertion_v2.py:263-285` 全部 train-internal） | 已验证事实 | 高 |
| F12 | one-shot 守卫、gate-audit-先于-test、输入哈希前后复验、缺陷日志保留均有代码/工件实证（`run_prospective_firsteval.py:470-474`、`run_gb1_repeated_split.py:326`、`paper1_gba1_esm_v1/results/run_attempt1_bug.log`） | 已验证事实 | 高 |
| F13 | 训练 checkpoint 可溯源到训练时 commit：`formal_run1_retry1/seed_11/summary.json` 记 `code_commit=fd5e673…`，该 commit 实测存在于 `paper23-gates-v1` 历史 | 已验证事实 | 高 |
| F14 | 远端 PATH 无 `python`/`python3` 别名（`which` 空输出实测）；确定性训练由代码强制（`trainer/cuda.py:18-28`：CUBLAS_WORKSPACE_CONFIG 缺失即 raise、`use_deterministic_algorithms(True)`、`cudnn.deterministic=True`） | 已验证事实 | 高 |

---

## 2. 分项主张—证据表

### (1) 代码结构与实际运行入口

| 主张 | 分级 | 证据类型 | 证据位置 | 置信度 |
|---|---|---|---|---|
| 仓库顶层结构：`src/proxy_function_gap/`（48 个 .py + trainer/ 11 模块）、`checks/`（v11_methods 161 项）、`benchmarks/`、`tests/`（22 个 test_*.py + trainer/pool 子目录）、`configs/`（14 json）、`scripts/`（data_download、gate_cross_task、gfp_calibration_order）、`gate0/`、`runtime/`、`docs/`、`paper/`、`ppt/`、根级 7 个 make_*_deck.py | 已验证事实 | 命令 | `ls`/`find src -maxdepth 3 -type d`/`ls checks/v11_methods | wc -l`=161；计数复核 `ls src/proxy_function_gap/*.py | wc -l`=48、trainer=11、tests/test_*.py=22、configs=14（2026-12-04 实测） | 高 |
| 核心可复用 harness = `src/proxy_function_gap/rgs.py`（95 行）：tail_recall(L20-28)、oracle_index(L31-34)、bon_random_regrets(L37-58)、cluster_bootstrap_ci(L61-75)、rgs_gate(L78-95)；纯 numpy CPU、模型无关 | 已验证事实 | 代码 | 远端 `cat -n src/proxy_function_gap/rgs.py` 全文读取 | 高 |
| **发布 harness 的 rgs_gate 是 v1 双条件门**（L91 `r_primary > r_fallback and regret_p < regret_f`），**不含 v3.1 退化感知/v3.2 弃权**；后者只在 checks 脚本（见下） | 已验证事实 | 代码 | rgs.py:78-95 vs run_rgs_v3_1.py:106-118 | 高 |
| v3.1 退化感知门入口 `checks/v11_methods/run_rgs_v3_1.py`（475 行）：`THRESHOLD=0.5`(L42)、`REPLICATES=5000`(L41)、`ESM_SEEDS=range(20261130,20261330)`(L39，200 种子)、16 面=OLD14+NEW2(L36-38)；分支规则 L106-118（双退化→reject；单退化→信非退化臂；双非退化→冻结 v1 门）；命令 `frames/gates/test --name/summarize/all` | 已验证事实 | 代码 | `grep -n`+`sed -n 1,80p` 实测 | 高 |
| 退化检测器实现 `run_rgs_v3.py:260-267`：round-9 后 `np.unique` 计数，`max_tie_frac9 >= DEGEN_THRESHOLD(0.5, L45)` | 已验证事实 | 代码 | grep -n -A12 "def degeneracy" | 高 |
| v3.2 弃权门控入口 `run_rgs_v3_2_abstain.py`（356 行）；强基线审计 `run_gate_increment.py`（307 行）；其余 run_* 共 **39 个 .py**（含 eTIS/前瞻/GB1 重复 split/ESM 规模/RCPS/学习门控/交换性/MBO/Ogden 插入/HEK v2-v4/RBM20 v2/35M/GSE349290 v2 等），每个主要实验配 round2/round3 独立 verifier（verify_* 共 **54 个 .py**） | 已验证事实 | 命令 | `ls checks/v11_methods/`（161 项全清单已读取）；`ls run_*.py | wc -l`=39、`ls verify_*.py | wc -l`=54（复核实测） | 高 |
| 实际运行方式 = launch shell 脚本：`launch_rgs_v3_1.sh` 实测内容 `cd /home/proxy-function-gap; export CUBLAS_WORKSPACE_CONFIG=:4096:8 PYTHONPATH=checks; P=/root/miniconda3/envs/lucaone_cu128/bin/python; $P checks/v11_methods/run_rgs_v3_1.py all`，3 次重试循环，日志写 teams `paper1_rgs_v3/v3_1/logs/run_all.log` | 已验证事实 | 代码 | `cat checks/v11_methods/launch_rgs_v3_1.sh` | 高 |
| benchmarks/ = `benchmark_README.md` + `functional_regret_benchmark_v1.json`（11 面清单、6 基线族、200 种子 20261129-20261328、cap=16、验收规则）；**与论文 17/18 面口径不同步（F3）** | 已验证事实 | 代码+命令 | python json 解析实测 n_surfaces=11；README head -40 | 高 |
| tests/：`test_rgs.py` 7 个测试（harness 行为：tie 规则/BoN 胜随机/门信任 informative proxy 等）；全仓库 testpaths=tests+gate0/tests+runtime/tests（pytest.ini） | 已验证事实 | 代码+命令 | `grep -c "def test_" tests/test_rgs.py`=7；`cat pytest.ini` | 高 |
| R10/R11 新入口：`scripts/gfp_calibration_order/`（score/evaluate/orthologs/target_pilot/verify_counts/data_quality + README 含完整 replay 命令与冻结 commit 链 1e6e658→7079f0a→c32a2c1→d6ec7ce）；`scripts/gate_cross_task/`（models/run/verify/complement/feature_support/make_tables + README） | 已验证事实 | 代码 | ls + head README 实测 | 高 |

### (2) 数据下载 / 预处理 / split（簇单元、哈希序、比例）

| 主张 | 分级 | 证据类型 | 证据位置 | 置信度 |
|---|---|---|---|---|
| 下载脚本 `scripts/data_download/`：6 面脚本（gba1/rad51d/rbm20/etis/gse349290/gse304851）+ common.py + run_all.py + README；stdlib-only、三模式 dry-run（默认，不下载文件体）/download（冻结 SHA 断言）/audit-local（零网络）；README 自述为冻结协议的只读提取、pin HEAD `54420bb`（历史口径） | 已验证事实 | 代码 | 本地 `ls scripts/data_download/` + README head -30 | 高 |
| `--mode download` 是否曾实际执行：**交接声明未执行**（dry-run 6/6 面 92 项）；本次未跑下载 | 未验证假设（项目声明） | 文档 | HANDOVER §4/§6 R2「download 已实现但未执行」 | 中 |
| 许可如实记录：GBA1 CC0、RAD51D 文章 CC BY-NC-ND 4.0、RBM20 CC BY 4.0、三个 GEO 面无显式数据许可 | 已验证事实（文档层面） | 文档 | scripts/data_download/README.md 表面许可表；DATA_AVAILABILITY.md（根目录存在） | 高 |
| **多表面 split**：`run_rgs_multisurface.py:201-210` —— 簇单元=pool_id/gene_symbol/tile/component_id（L107-132 按面定义）；簇按 `sha256(f"{seed_split}:{cluster}")` 十六进制序排序；`n_train=round(0.5n)`、`n_dev=round(0.25n)`、其余 test（**50/25/25**）；train 内部选 α 子划分用 `sha256(f"{seed_split+1}:{c}")`（L229） | 已验证事实 | 代码 | grep -n 实测行号 | 高 |
| **ESM 外部面 split**：`esm_common.py:90-106` make_split —— **位置簇**（pos），`sha256(f"{salt}:{pos}")` 序，`n_train=round(0.7n)`、`n_dev=round(0.15n)`（**70/15/15**）；salt=20261130gba1 / 20261130rad51d；split 计数对冻结 expected_split 硬断言（GBA1 375/80/81 位置、6908/1469/1509 变体；RAD51D 230/49/49、4350/927/928） | 已验证事实 | 代码 | sed -n 90,200p 实测 | 高 |
| **eTIS/前瞻 split**：`run_etis_quasiprospective.py:219-235` —— **suffix50 簇**，`sha256(salt+cluster)` 序，`tr=int(0.6n)`、`dv=int(0.2n)`（**60/20/20**），got==expected 硬断言；前瞻面同口径（协议 cec621f9…，2,544/860/822 行、789 test 簇，冻结件） | 已验证事实 | 代码+冻结件 | grep -n 实测；本地 .pool_staging/prospective_firsteval_staging | 高 |
| 正则 α 选择 = train 内部 80/20 哈希子划分：`esm_common.py:171-181` select_alpha（`sha256(f"{salt}_sub:{p}")` 序，cut=0.8，ALPHAS=[0.1,1,10,100,1000] L23，MSE 最小）；Ogden v2 同口径（run_ogden_insertion_v2.py:263-285） | 已验证事实 | 代码 | sed/grep 实测 | 高 |
| 预处理/合格级联在 run 脚本内：eTIS 排除（非 ATG/上游<50nt/重复/NaN）+ win50 特征（L61 间隔区长度特征）；GSE349290 行 ID 正则重建 `reconstruct_gse349290.py`；RBM20 派生表 `build_rbm20_derived.py`（derived_sha256 钉死，esm_common.py:33-34/46-47）；原始表 SHA 断言（run_etis:204） | 已验证事实 | 代码 | grep/ls 实测 | 高 |
| 数据坑（Cao 版本转录本 ID、GSE304851 Kozak +5 偏移、merge NaN 键、pandas round_trip）在交接 §6 有载；代码中 `float_precision="round_trip"` 实际使用（run_rgs_v3_1.py:74-75 等） | 已验证事实（代码抽查） | 代码+文档 | sed -n 1,80p 实测 | 高 |
| 簇单元生物学合理性（pool/gene/position/tile/suffix50 防泄漏）：suffix50/位置簇确实阻止共享上下文跨 train/test；但**变元级交换性在簇依赖下是建模近似**（论文/交换性注记自认，C1 簇级 cap 平凡 11/17、C3 支撑缺失 8/17） | 已验证事实（代码）+ 项目自认边界 | 代码+文档 | 上述 split 代码；EXCHANGEABILITY_NOTE（本地 staging summary 存在） | 高 |

### (3) 配置 / 默认超参

| 主张 | 分级 | 证据类型 | 证据位置 | 置信度 |
|---|---|---|---|---|
| TrainerConfig 默认值：seeds=(11,23,37)、memory_fractions=(0.20×3)、batch_size=64、lr=1e-3、min_delta=1e-4、patience=5、dtype=float32；≥3 唯一 seed 强制、resume 需 SHA256（`trainer/config.py:9-47`，class@9、seeds@12、batch@16） | 已验证事实 | 代码 | sed -n 1,120p + grep -n 实测 | 高 |
| MRL CNN 正式训练冻结配置 `configs/fresh_cnn_formal_run1_retry1.json`：seeds [11,23,37]、memory_fractions [0.08×3]、**batch 1024**、lr 0.001、min_delta 0.0001、patience 5、float32；data_manifest/output_root 指向 teams | 已验证事实 | 冻结件 | cat 实测 | 高 |
| 评价默认超参：BoN cap=16（rgs.py:37 默认；benchmark default_cap=16）；算法种子 200 个（多表面 20261129-20261328；ESM 20261130-20261329）；cluster bootstrap 5000 次（run_rgs_v3_1.py:41、audit_tie_robustness.py:32）；**发布 harness cluster_bootstrap_ci 默认 replicates=10000**（rgs.py:61）——调用方显式传 5000，默认值与冻结口径不同（非矛盾，属发布默认差异） | 已验证事实 | 代码 | grep -n 实测 | 高 |
| 退化阈值 0.5 先验固定（run_rgs_v3.py:45）；tail 分位 0.1、min_k=3（rgs.py:20-25、esm_common.py:188-194）；v3.2 地板 R²/ρ²≥0.05、族 δ=0.05 Bonferroni（论文 §2.3b + 协议 258ce315…） | 已验证事实（代码）/未验证假设（v3.2 细节本次未逐行读） | 代码+冻结件 | grep 实测；协议 SHA 已核 | 高/中 |
| CTC：alpha_total=0.1、per-arm 0.05、q=ceil((m+1)(1-α))、q>m→t=+∞（run_ctc_gate_v2.py:40-53）；RCPS：α=0.1、δ/2=0.025、Bentkus（run_rcps_gate_variant.py docstring + 协议 ca89a2d3…） | 已验证事实 | 代码 | grep -n 实测 | 高 |
| ESM2：t6_8M 主 headline / t12_35M 消融，float32、CUDA 强制（esm_common.py:112 `assert torch.cuda.is_available()`，CPU 静默降级禁止）；嵌入=突变位 hidden + (h_mut−h_wt) 拼接（L151） | 已验证事实 | 代码 | sed -n 90,200p + grep -n 实测 | 高 |

### (4) 训练日志 / checkpoint 位置

| 主张 | 分级 | 证据类型 | 证据位置 | 置信度 |
|---|---|---|---|---|
| teams 存储共 **100 个结果目录**（105 条目−5 个散置 log/flag 文件），其中 **56 个 paper1_***；交接 R3 快照 95 + R6/R7 3 + R10/R11 2 = 100，逐一比对无未记录目录（F10） | 已验证事实 | 命令 | `ls | wc -l`=105、`find -maxdepth 1 -type d | wc -l`=101（含根）、`grep -c paper1_`=56 | 高 |
| MRL CNN checkpoint：`teams/…/fresh_proxy_cnn_v2/training/formal_run1_retry1/seed_{11,23,37}/`，每 seed 含 **best.pt / latest.pt / history.jsonl / summary.json**（实测 ls）；eTIS/前瞻评价钉死该路径（run_etis_quasiprospective.py:24 WEIGHTS）并逐 checkpoint SHA 断言（L243-254） | 已验证事实 | 命令+代码 | find -name best.pt 实测 3 个 | 高 |
| 训练日志可溯源：history.jsonl 逐 epoch 记 best_dev_loss/config_sha256/model_state_sha256/row_order_sha256；summary.json 记 **best_epoch=62（seed_11）、code_commit=fd5e673…**（该 commit 实测在 paper23-gates-v1 历史中）、converged_dev_plateau=true、GPU 元数据 | 已验证事实 | 日志+命令 | head history.jsonl + python json 解析 + git cat-file/branch --contains | 高 |
| GFP CNN checkpoint：`scenario_gfp_v1/training/cnn_c32_k9_lr0.001_wd0.001_do0.1/seed_{11,23,37,51,73}/`（5 seeds，R10 replay 必需）；另有 3 个落选架构目录 + dev_selection.json/additive_dev_selection.json | 已验证事实 | 命令 | ls 实测 | 高 |
| COM 保守基线 checkpoint：`paper2_baselines_v1/com_training/seed_{11,23,37}/` + frozen_config.json | 已验证事实 | 命令 | ls 实测 | 高 |
| ESM 嵌入缓存（冻结复用，35M 消融同 split 只读）：`paper1_gba1_esm_v1/results/embeddings.npz`（+test_scores.npz、run.log、**run_attempt1_bug.log 缺陷保留**） | 已验证事实 | 命令 | ls 实测 | 高 |
| bootstrap 冻结数组：`paper1_rgs_v3/results/boot/*.npz`（14 面）+ `paper1_rgs_v3/v3_1/results/boot/{gck_missense_esm,rbm20_splice_esm}.npz`；gate_increment/GB1 重复 split 只读这些数组（零新随机性） | 已验证事实 | 命令+代码 | ls 实测；run_gate_increment.py docstring L7 | 高 |
| R10/R11 大文件：`paper1_gfp_calibration_order_v1/`（calibration.json、cnn.npz、ridge.npz、orthologs/、delivery/）；`paper1_gate_cross_task_v1/`（raw/models/logs/results/runtime/runtime_wheels/delivery） | 已验证事实 | 命令 | ls 实测 | 高 |

### (5) 评测脚本与指标实现（BoN-B regret / cluster bootstrap / tie-robust）

| 主张 | 分级 | 证据类型 | 证据位置 | 置信度 |
|---|---|---|---|---|
| BoN-B regret 定义实现：oracle_value−label[selected]；oracle 并列按 (−label, id, row)（rgs.py:31-34）；每 seed `default_rng(seed).permutation(n)`，BoN 取前 16 argmax、并列按 (id,row)，RandomN=order[0]（rgs.py:47-57）——**嵌套前缀保证 BoN/RandomN 配对同提案流** | 已验证事实 | 代码 | cat -n 全文 | 高 |
| cluster bootstrap：按生物学簇重采样簇均值，percentile [2.5,97.5]，双侧 sign-p=min(1,2·min((#≥0+1)/(B+1),(#≤0+1)/(B+1)))（rgs.py:61-75；冻结运行同式 run_gate_increment.py:51-64、run_rgs_multisurface.py:262-268） | 已验证事实 | 代码 | cat -n + grep 实测 | 高 |
| tie-robust 三件套实现：round-9（esm_common.py:184-185）、(−score,id,row) 确定性键（esm_common.py:188-200）、sha256(id) keyed jitter 1e-10/1e-12（run_etis:456/463、run_rgs_v3_1.py:155）；近常数臂 span<1e-7 稳定化（论文 §2.6 声明，本次未逐行定位该分支——**未验证假设**） | 已验证事实（前三项）/未验证（稳定化分支） | 代码 | grep -n 实测 | 高/中 |
| 独立 tie 审计入口 `audit_tie_robustness.py`（746 行）：只读重建冻结 frame/split/scores、5000 bootstrap 在 1e-10/1e-12 两口径重算、输入哈希前后复验、输出只写 paper1_tie_robust_audit_v1/ | 已验证事实 | 代码 | sed -n 1,45p 实测 | 高 |
| **发布 harness 无 round9 口径（F2）**：rgs.py tail_recall 用 `np.argsort(-scores, kind="stable")`（L26-27，无 id 键、无舍入）；BoN 并列有 id 键但分数未舍入。冻结脚本 esm_common.tail_recall 用 `sorted(key=(-score,id,row))`+round9。**两处实现语义不同**，退化臂上可产生不同选择 | 已验证事实 | 代码 | rgs.py:20-28 vs esm_common.py:184-194 比对 | 高 |
| 冻结数字抽查锚定：GB1 gated−always-proxy 本地冻结件实测 delta=1.0527121482、CI [0.4597354,1.4574636]、p=0.00079984（=声明 +1.053/+0.460,+1.457/0.0008）；v3.2 summary n_deployed=12/n_abstained=4/goal_met=True/all_deployed_significant=True；CTC v2.1 n_rows=19/decision_agreement=19/trusts=15/mc17=17/C0 违反面恰为 GB1/GFP/AAV9/RBM20-splice | 已验证事实 | 冻结件+命令 | 本地 .pool_staging/{gate_increment,rgs_v3_2_abstain,ctc_gate_v2_1}_staging/results/*.json python 解析 | 高 |
| 百分位 CI 不含点估计（eTIS/GB1）为小簇偏态、原样呈现未修正——项目已披露；BCa/簇级置换未做 | 已验证事实（披露存在）/未验证（修正方案） | 文档+冻结件 | NARRATIVE_EVIDENCE_AUDIT §11-5；HANDOVER §6 | 高 |

### (6) baseline 实现

| 主张 | 分级 | 证据类型 | 证据位置 | 置信度 |
|---|---|---|---|---|
| always-proxy / always-fallback / oracle / 不确定性门：`run_gate_policy_baselines.py:65-81`（oracle=min(blind,ridge) 点均值；不确定性门=dev 均值 std≤中位数 std 才信任，L69-74）；v1 七面历史口径 | 已验证事实 | 代码 | grep -n 实测 | 高 |
| 16 面五策略强基线审计：`run_gate_increment.py`（307 行）——gated/always-proxy/always-fallback/oracle-gate（oracle_arm_set 上 full-test 均值最小，L186）/uncertainty（协议冻结决策，L46）；contrast 用同一冻结 bootstrap 流（L60-64）；弃权→回退操作默认、HEK 五臂族、N/A 8 面如实披露（协议 0393ae21… + GATE_INCREMENT_AUDIT §1.2） | 已验证事实 | 代码+冻结件 | grep -n 实测；协议 SHA 已核 | 高 |
| COM 保守基线：`run_com_comparison.py`（四冻结上下文、COM checkpoint vs plain-MSE CNN 同协议；COM−CNN 全 p≥0.23 为冻结结论） | 已验证事实（实现）/冻结结论引自文档 | 代码 | sed -n 1,30p 实测 | 高 |
| one-hot ridge 基线：`run_onehot_ridge_baseline.py`（四 mRNA 上下文、同 train 数据、**α 在 dev 选**L63-71，F4）；ESM 面 one-hot 对照在 esm_common（位置簇下 held-out 位置权重恰零→可证常数，论文 §3.5 声明） | 已验证事实 | 代码 | grep -n -B2 -A8 实测 | 高 |
| learned gate：`run_learned_gate.py`（17 面 LOO、L2 logistic、5 dev 特征、嵌套 LOO 选 C；只读冻结 dev 审计+冻结 test 更优臂标签；docstring 自认跨面元学习非前瞻） | 已验证事实 | 代码 | sed -n 1,30p 实测 | 高 |
| RCPS 变体：`run_rcps_gate_variant.py`（Bentkus UCB、scipy brentq/binom、CPU-only、18 冻结面、协议 SHA 硬编码 ca89a2d3… 与实测一致） | 已验证事实 | 代码+哈希 | sed -n 1,30p + sha256sum | 高 |
| transformer-MSE/EDL 架构基线：benchmark baselines 列表含 transformer_mse/transformer_edl；实现于 checks/run_cross_arch.py + src（EDL NIG-NLL 符号坑在交接 §6 有载）；本次未逐行审计 EDL 损失 | 已验证事实（入口存在）/未验证（损失实现细节） | 命令+文档 | ls checks/；benchmark json | 中 |
| RandomN 弱基线批判已被项目自身审计量化（胜 RandomN≠胜强基线；同时胜两盲 0/12 结构性）——本审计确认该披露链完整 | 已验证事实 | 文档+冻结件 | GATE_INCREMENT_AUDIT §2/§4；本地 per_surface.json | 高 |

### (7) git log / 分支 / 当前 commit

| 主张 | 分级 | 证据类型 | 证据位置 | 置信度 |
|---|---|---|---|---|
| 当前分支 `paper23-gates-v1`，**HEAD=`47af2c736caac5ba71f77372094c22f677a0db79`**（"Publish reproducible tables for gate and scorer experiments"，2026-12-04 01:30:59 +0800）；`git status --short` 空（工作树干净） | 已验证事实 | 命令 | git log/rev-parse/status 实测 | 高 |
| `origin/paper23-gates-v1` 跟踪引用 = HEAD（已推送口径）；remote=git@github.com:Cunyu-Liu/proxy-function-gap.git。**GitHub 服务器端实况本次未独立查询**（未知；R10 交接称已核实推送） | 已验证事实（本地跟踪引用）/未知（服务器端） | 命令+文档 | git rev-parse origin/…；HANDOVER R10 | 高/— |
| b07924a（R9/V2.8/release v12.11）→HEAD 共 **15 commit**（R10：1e6e658→7079f0a→c32a2c1→d6ec7ce→80120ee；R11：f3a8f2d→1ce53b3→c016675→fd52c94→c65dbd4→7b85189→0e86cc4→4f3dfe8→a7157cb→47af2c7）；仓库总 174 commit，首 commit 2026-11-23 20:49 +0800 | 已验证事实 | 命令 | git rev-list --count / git log --format 实测 | 高 |
| 交接 R9 记载 HEAD `62ed9a0` 为 2026-12-02 口径，其后 ff18ac0（V2.6/decks v3）→86ac679（v14/V2.7）→b07924a（V2.8）→R10/R11 15 个；**任务描述以 R9 为基准已过时**（本地 HANDOVER 文件本身已含 R10/R11） | 已验证事实 | 命令+哈希 | git log --oneline -25；本地/远端 HANDOVER SHA 一致 | 高 |
| 其他分支：master、paper3-analytic-regret-v4、schlusser-te-confirmatory-v1 + origin/main/data-staging；**5 个 worktree**：主仓 + leppek-audit(master 9da07f6) + paper2(5c9f254 detached) + paper2-eval(c22e373 detached) + paper3-v4(539cc7e)——其他论文轨工作区，非隐藏实验 | 已验证事实 | 命令 | git branch -a / git worktree list 实测 | 高 |
| 训练时 commit fd5e673 存在于当前分支历史（checkpoint summary.json 溯源闭环） | 已验证事实 | 命令 | git cat-file -t / branch --contains | 高 |

### (8) Python / torch / CUDA / 硬件 / 运行命令

| 主张 | 分级 | 证据类型 | 证据位置 | 置信度 |
|---|---|---|---|---|
| 主环境实测（2026-12-04）：Python **3.10.22**、torch **2.7.1+cu128**（cuda_avail=True、torch.version.cuda=12.8、cuDNN **90701**）、numpy 2.2.6、pandas 2.3.3、scipy 1.15.3、transformers 4.49.0；conda env `lucaone_cu128` 全路径 `/root/miniconda3/envs/lucaone_cu128/bin/python` | 已验证事实 | 命令 | python -c import 实测 | 高 |
| 硬件实测：本节点 **1× RTX 5090 32,607 MiB（sm_120）、driver 595.84**；审计期间被 3 个他人进程占用 30,436 MiB/100% util | 已验证事实 | 命令 | nvidia-smi --query-gpu/--query-compute-apps | 高 |
| env pin 包（本地）：conda_env_lucaone_cu128.yml **156 行**、requirements_freeze.txt **120 包**、torch_cuda_info.txt/gpu_info.csv/nvidia_smi.txt/os_release/uname + verification/——与交接声明行数一致；torch_cuda_info 实测内容与本次远端实测逐项一致（capability (12,0)、Linux 5.15.0-161） | 已验证事实 | 命令+文件 | wc -l / cat 实测 | 高 |
| 运行命令纪律：`CUBLAS_WORKSPACE_CONFIG=:4096:8` + `PYTHONPATH=checks` + 全路径 python（launch_rgs_v3_1.sh 实测）；**代码级强制**：trainer/cuda.py:18-19 CUBLAS 缺失即 RuntimeError、L27-28 deterministic algorithms+cudnn；远端 PATH 无 python/python3 别名（which 空） | 已验证事实 | 代码+命令 | cat/grep/which 实测 | 高 |
| **R11 第二环境**：llr_env（PyTorch **2.11.0+cu128**、XGBoost 3.2.0、CuPy 13.6.0、第二台 RTX 5090），README 明记；CuPy 装于 teams runtime/；**该环境不在 pin 包内（F7）**；第二机器本次未登录实测 | 已验证事实（文档）/未验证（实况） | 文档 | scripts/gate_cross_task/README.md「Running on the team GPU server」节 | 高（文档）/中 |
| R10 replay 命令链完整（README 含 curl 钉死上游 revision 4bb2791…、双 GPU 作业并行、GFP_CALIBRATION_OUTPUT 新目录保护冻结件）；R11 replay 同构（GATE_CROSS_TASK_OUTPUT + PYTHONPATH 指 runtime） | 已验证事实（文档存在）/未验证（本次未执行 replay） | 文档 | 两 README head 实测 | 高 |
| 本地 macOS 复核环境：/usr/bin/python3 3.9.6（交接声明）；numpy Accelerate 大 matmul 不可靠→scipy OpenBLAS（交接 §4）；本次本地仅用 json/shasum 轻量操作，未触发该坑 | 已验证事实（声明+本次用法） | 文档+命令 | HANDOVER §4；本次命令 | 中 |

### (9) 未记录实验 / 死代码 / 训练-评测-预处理不一致 / 泄漏

| 主张 | 分级 | 证据类型 | 证据位置 | 置信度 |
|---|---|---|---|---|
| **未记录实验目录：未发现**（F10）。teams 100 目录全部映射交接清单；散置 5 个 log/flag（esm_launch.log 等）为运行痕迹非新实验；R10/R11 两新目录已在 HANDOVER R10/R11 与 git commit 链记录 | 已验证事实 | 命令+文档 | ls 全清单逐一比对 | 高 |
| **泄漏史与修复**：v1.0 fallback 在 dev 训练→门控系统性偏反 proxy（3/7），amendment 原文保留负对照、修复 train-only（5/7）；修复先于 test、estimand/成功规则不变 | 已验证事实 | 冻结件 | rgs_multisurface_frozen_protocol.json amendment（远端 python json 实测全文） | 高 |
| **CTC fallback dev 选 α = 显式假设(i)违反**（F4）：代码实测 run_ctc_gate_v2.py:146-152 以 dev MSE 选 α；论文 Limitations 已自认、train-only 重跑列 future work。**审计意见：0.9 证书在这些面的严格前提不成立，引用必须携带该披露**（项目已携带） | 已验证事实 | 代码+文档 | grep 实测；NARRATIVE_EVIDENCE_AUDIT §11-7 | 高 |
| **GFP 选模/校准 dev 复用**（F5）：dev_selection.json 4 架构排名（outer_test_used=false）+ history.jsonl best_dev_loss 早停 + R10 明记「同一开发集又用于校准 CTC」；R10 以固定模型+新校准层检验该问题，avGFP 主判据通过、外部 0/3 达标如实记录 | 已验证事实 | 日志+文档 | head dev_selection.json / history.jsonl；HANDOVER R10 | 高 |
| Ogden 插入 v1 padded-α dev 泄漏→v2 修复：run_ogden_insertion_v2.py:263-285 两臂 α 均 train-internal 子划分选择（代码实测）；v1 72.14%（test n=27）无推断价值已披露 | 已验证事实 | 代码+文档 | grep -n 实测；HANDOVER §3.5 | 高 |
| **tie 审计既有结论**（只读复核）：PERSIST_TIE_AUDIT_V1_1（本地）——tie 规则 (−pred, SequenceID, row) 预注册无文档缺口；9/200 种子精确并列、5 种子 stable-first 与字典序不同；v1.1 sha256-id alternate 规则下主效应/CI/p **逐位不变**（+0.10472…、p=0.24517…）；80000/80000 bootstrap 单元远端原环境逐位一致；验证器曾三次失败留痕后修复（不以统一容差静默放行） | 已验证事实（文档+冻结件链） | 文档+冻结件 | PERSIST_TIE_AUDIT_V1_1.md 全文；persist_mrl_external_v1/tie_audit_v1_1/ | 高 |
| tie-robust 审计结论：GBA1 18.45%→−1.62%（1e-10）、RBM20 12.94%（三实现逐位可复现）→−2.41%（1e-12）= id 伪影；GB1 负面扰动稳定=真实；GCK 全池 always-proxy 优势扰动翻转=伪影（退化保护正当）；RBM20 弃权→回退默认落在伪影臂（操作默认不安全） | 已验证事实（冻结件抽查）+文档 | 冻结件+文档 | 本地 per_surface.json jitter_guard；GATE_INCREMENT_AUDIT §5；NARRATIVE §5 | 高 |
| **训练-评测-预处理不一致排查**：①发布 harness vs 冻结脚本 tie 口径差（F2，已验证）；②benchmark 11 面 vs 论文 17/18（F3，已验证）；③split 三套比例 vs 论文默认句（F8，已验证）；④harness bootstrap 默认 10000 vs 冻结 5000（调用方传参，无实际影响，已验证）；⑤R11 估计量与历史 seeded 评价器不同（README 明记「Its estimator differs from the historical seeded evaluator」，tie 组概率均分 vs 种子排列——**口径差异已披露**） | 已验证事实 | 代码+文档 | 上述各行号；gate_cross_task README | 高 |
| **死代码排查**：src 中 paper2_*/paper3_*（约 20 模块）有对应 tests（test_paper2_com/test_paper3_headroom_v4 等）与 checks 引用——**非死代码，属其他论文轨**；根级 make_*_deck.py 7 个为历史 deck 生成器（当前展示口径在本地 deliverables/ppt v4）；checks/v11_methods 内 diagnose*/diag* 为诊断脚本（有报告对应）。未发现无引用且无文档的隐藏执行路径 | 已验证事实（引用抽查）；「完全无死代码」为推断 | 命令 | grep -rln 引用实测；ls | 中-高 |
| 缺陷运行保留纪律实证：paper1_gba1_esm_v1/results/run_attempt1_bug.log、HEK v3→v4 精度修订 no-escalation、GB1 K=20 未调、R11 OOM 失败日志保留（HANDOVER R11「失败日志和 GPU 调度队列均保留，没有降级为 CPU 拟合」） | 已验证事实（工件存在）/文档（R11 部分） | 命令+文档 | ls 实测；HANDOVER R11 | 高 |
| 回顾性/非盲测披露链：16/17 面回顾性、eTIS 准前瞻非盲、第 18 面 analysis-prospective≠publication-prospective（先下载后冻结、冻结先于标签访问）；**publication-prospective 仍是结构性缺口**——本审计确认代码/协议/论文三侧披露一致，未发现把回顾性写成盲测的表述 | 已验证事实 | 代码+文档 | run_learned_gate/run_rcps docstring；论文 §3.5e/§5；HANDOVER R7 | 高 |

### (10) 复现状态（pytest 332+106、release v12.11）

| 主张 | 分级 | 证据类型 | 证据位置 | 置信度 |
|---|---|---|---|---|
| **pytest 收集数实测 = 332**（`python -m pytest --collect-only -q` → "332 tests collected in 2.55s"，2026-12-04，当前 HEAD） | 已验证事实 | 命令 | 本次实测 | 高 |
| **本次全量运行 = 2 failed, 330 passed, 106 subtests passed in 225.00s**（F6）；失败用例 `tests/trainer/test_cuda.py::test_three_process_single_gpu_self_checks` 与 `::test_three_seed_synthetic_training_and_resume_full_pipeline`，错误均为 `RuntimeError: CUDA error: out of memory`（torch.cuda.set_per_process_memory_fraction 处）；当时 GPU 30,436/32,607 MiB 被他人占用 | 已验证事实 | 命令+日志 | /tmp/audit_pytest_20261204.log（远端）tail -60；nvidia-smi | 高 |
| 历史「332 passed, 106 subtests passed」日志存在：`paper1_ctc_gate_v2/verification/pytest.log`（2026-11-30 18:58，241.98s）与 `paper1_ctc_v2_extended/verification/pytest_retry.log`（2026-12-01 00:52，229.86s，PYTEST_RETRY_EXIT=0）——**均早于 R10/R11 的 15 个 commit** | 已验证事实 | 日志 | tail + stat -c %y 实测 | 高 |
| **当前 HEAD 在 GPU 空闲时能否 332 全绿：未验证**（审计期间 GPU 持续满载；按纪律应等待重试，本次未等待）。106 subtests 来源 gate0/tests/test_leppek2022.py 的 unittest subTest（grep 实测存在）；pytest 9.1.1（pip list 实测，无独立 pytest-subtests 插件条目） | 未验证假设 | 命令 | pip list / grep | — |
| **release v12.11**：本地 `release_index_v12_11_verification.json` 实测 n_artifacts=**1212**、all_pass=**True**、verified_utc=2026-12-03T10:21:34Z、含 rounds/cross_round_agreement 字段（三路径哈希口径见交接 R9：3636 项 0 diverge——该 3636 计数本次未重跑，引自文档） | 已验证事实（JSON 字段）/未验证（3636 重跑） | 冻结件+命令 | python json 解析实测 | 高/中 |
| **12 份冻结协议 SHA-256 远端实测全一致**：gate_increment `0393ae21…4d57`、gb1_repeated_split `87aad291…b04`、prospective `cec621f9…83c0`、rgs_v3_2_abstain `258ce315…81c2`、rcps `ca89a2d3…8f83`、ctc_v2_1 `80e9900a…4abf`、learned_gate `49847a7f…c2a`、esm_scale `36c6859b…28f1`、ogden_insertion_v2 `b5bfa751…d25ec`、mbo `29b3f5ef…62a4`、etis `212fb242…c5973`、rgs_v3_1 `9cfe243c…be5dd` | 已验证事实 | 哈希 | sha256sum 12 文件实测（全 64 位比对声明前缀+交接全文） | 高 |
| 论文 V2.8 md 本地/远端哈希一致 `3e98b484…82509c`（远端路径 paper/v13_methods_20261201/）；HANDOVER 本地/远端一致 `cead2bd1…0ea10` | 已验证事实 | 哈希 | shasum/sha256sum 双端实测 | 高 |
| 冻结 summary 抽查（本地 staging）：v3.2 12 部署/4 弃权/goal_met=True；CTC v2.1 19 行/19 一致/15 trust/C0 违反四面；GB1 contrast 逐位=声明值（见 (5)） | 已验证事实 | 冻结件+命令 | python json 解析实测 | 高 |
| 各实验 round2/round3 核验计数（919/2869/241/1200/5033 等）：本次未重跑 verifier，引自交接+审计报告（其结果 JSON 在本地 staging 存在） | 未验证假设（计数声明）/已验证（JSON 存在） | 文档+命令 | HANDOVER §3.6；.pool_staging ls | 中 |
| 数据可得性 dry-run 6/6 面 92 项、audit-local 83 项：本次未重跑（需网络探测），引自 REPRODUCIBILITY_APLUS 报告 | 未验证假设 | 文档 | HANDOVER §1/§4 | 中 |

---

## 3. 未知 / 未验证清单（诚实边界）

1. **GitHub 服务器端 HEAD**：未独立查询 github.com（本地 origin 跟踪引用=47af2c7；R10 交接称已核实）。→ 未知（服务器端）。
2. **当前 HEAD GPU 空闲时 pytest 332 全绿**：2 个 OOM 失败归因共享 GPU 占用有直接证据，但「等待重试后全绿」未在本文审计中复现。→ 未验证。
3. **第二台 RTX 5090 / llr_env（torch 2.11.0+cu128）实况**：仅 README 记载，未登录该节点。→ 未验证。
4. **近常数臂 span<1e-7 稳定化分支**：论文 §2.6 声明，本次未逐行定位实现。→ 未验证（不影响已核口径）。
5. **--mode download 实际执行、dry-run 92 项、round2/3 全部 verifier 重跑、3636 项三路径哈希重跑**：均未在本次重跑（成本/网络约束），引自项目冻结记录。→ 未验证假设（有 JSON/日志工件支撑）。
6. **EDL NIG-NLL 损失实现逐行正确性**：入口存在、交接有符号坑记载，未逐行审计。→ 未验证。
7. **R11 九库/六家族主判据数字（88.67%/0.01481 SD 等）**：本地 RESULTS.md 存在，本次未独立重算（属其他审计任务范围）。→ 未验证（本任务只确认目录/脚本/commit 链存在）。
8. **10% 实质门槛、0.5 退化阈值的有限样本理论**：项目自认启发式/内部锚（NARRATIVE §5/§10），无理论保证。→ 已知边界，非本审计可补。

## 4. 审计员总体裁决（只读取证立场）

- **证据纪律真实且可验证**：协议先冻结（12/12 SHA 实测一致）、one-shot 守卫/输入哈希复验/缺陷保留在代码与工件中实证存在；泄漏史（v1.0 dev 训练、Ogden v1、CTC dev-α、GFP dev 选模）**全部有披露链**，未发现隐瞒。
- **主张强度与证据匹配**：headline 双数字（12/12 vs RandomN + 7/12 实质）与强基线负面（GB1 30.77pp、P1 未达成、0/12 结构性）在论文/交接/冻结件三侧一致；本审计抽查的冻结数字逐位吻合。
- **需要主会话/投稿前注意的发布口径缺口**（非科学错误，但审稿人可追问）：F2（发布 harness 缺 round9 口径）、F3（benchmark 11 面滞后）、F7（R11 环境未入 pin 包）、F8（70/15/15 未在论文默认 split 句列出）、F6（当前 HEAD 全绿未复验）。
- **结构性缺口继承确认**：publication-prospective 真正前瞻盲测仍缺（第 18 面是 analysis-prospective，先下载后冻结已披露）；C1/C2/C3 交换性边界未修复；CTC fallback train-only 重跑未做。

## 5. 复核记录（≥3 遍）

- **第 1 遍（撰写期逐条对证）**：每条主张的行号/哈希/计数均回对本次会话实际命令输出（rgs.py 全文 cat -n、esm_common sed 90-200、split grep 行号、12 协议 sha256sum、pytest collect/full 输出、nvidia-smi、冻结 JSON 解析），无凭记忆填写项。
- **第 2 遍（远端抽样重验 + 计数校准）**：对报告引用的关键行号做第二次独立 grep 复核（REPLICATES=5000@41、THRESHOLD=0.5@42、DEGEN_THRESHOLD=0.5@run_rgs_v3.py:45、make_split@90、select_alpha@171、tie_robust@184、REPS=5000@audit_tie:32、one-shot@prospective:470/gb1:326、CUDA assert@esm_common:112、concat@151、TrainerConfig@config.py:9），全部一致；**计数类声明全部重测校准**：run_*.py=39、verify_*.py=54、src *.py=48、trainer=11、tests/test_*.py=22、configs=14（初稿凭清单目测的 40/57/46/12/24 已更正为实测值）；teams 目录计数二次复核（105 条目/101 目录含根/56 paper1_*）；pytest 运行后 `git status` 复验干净、`.pytest_cache` 确认 git-ignored。
- **第 3 遍（全文一致性通读）**：检查分级标签与证据类型匹配、F1-F14 与分项表无矛盾、未知清单覆盖所有未重跑项、12 协议 SHA 前后缀与 sha256sum 全 64 位输出逐字比对、命令可复述；确认报告未触碰其他任务文件、未改任何仓库跟踪文件/数据/checkpoint（远端写入=/tmp 审计日志 + git-ignored 测试缓存）。

**产物**：本文件 `deliverables/reports/docs/REPO_AUDIT_EVIDENCE_20261204.md`。远端审计日志留存 `/tmp/audit_pytest_20261204.log`（易失，关键输出已转录本文）。