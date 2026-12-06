# LoRA 续跑 watchdog 部署与集群核查（2026-12-05）

**范围：** 仅运行编排、验证与结果入库；不改科学口径。权威仓库 `proxy-function-gap/`。
**证据目录：** `E1_强基线/results/lora_continuation_orchestration_20261205/`（集群状态快照与历次复核、seed1/seed2 预存任务合同核验、watchdog 部署记录）。

## 1. 核查结论（23:42 实测）

- 续跑 driver（PID 2234605，12-04 08:30 启动）健康运行：fold0/seed1 训练 165/292 任务完成，GPU 100%，`DEVICE_PROBE` 与逐任务 metadata 确认 cuda:0，无 CPU 降级；当前训练日志 0 次 CUDA OOM/Killed/Traceback。
- 12-04 的 exit 137 已由内存感知入场闸 + LoRA 逐 epoch 断点续训修复；`pre_exit137` 状态与日志保留在集群 logs。
- `/teams/HoulabData_1788502323` 是独立 fuse.fx 挂载，剩 ~166 GiB；LoRA（22.6 GB）与 full probe（31.6 GB）存储闸均可通过。注意 `df -h /teams` 会误显示根 overlay（挂载点在子目录），须对 run 根目录执行 `df -B1`。
- 60 GiB 容器：cgroup 用量 59.9 GiB，但 inactive_file 7.2 GiB 可回收，有效头部空间 ~7.3 GiB；/dev/shm 29/30 GiB（多项目共享）。LoRA 暖缓存入场线 4 GiB 可通过。
- **full probe 入场当前被阻**：需 GPU 空闲 ≥16000 MiB（实测 6899，其他租户 rna-sc-p2 占 16.9 GiB）且主机头部空间 ≥12 GiB（实测 ~7.3 GiB）。原 driver 顺序为 probe 先于 folds1–4，资源闸 24h 超时即 `PROBE_TRAIN_FAILED` 退出，**folds1–4（+5 分项）将永不执行**。
- seed2 预存 4 任务（SSB/TROVE2 各 2 轨，12-04 产生）：逐个加载 checkpoint 核验 mode=lora、base_seed=2、rank16、lr 3e-4/1e-3、stable_seed 与 metadata 一致，全部 `contract_ok=true`，seed2 正式训练可安全跳过（`train_task` 依据 `.complete`+metadata 跳过）。
- 已验收产物未被触碰：f0_lora_r16_s0 三标记齐全（292 任务、6 个代表 checkpoint、292 test 任务）；关键脚本集群/本地 SHA256 与 `critical_script_sync_2026-12-05.json` 全部一致。

## 2. 修复（新增文件，未改运行中脚本）

| 文件 | 作用 |
|---|---|
| `code_rareseq/run_e1_finetune_recovery.sh` | 幂等恢复 driver：fold0 seeds0–2 续跑 → **folds1–4×seed0 优先** → 七 run LoRA 矩阵独立验收（`--require-eval --expected-rank 16`）→ 自动打包 `lora_matrix_compact_release.zip` → full probe 3 seeds → 原合同总验收+汇总 → ALL_DONE → CAFA3 v2。六个门控/训练/验收函数与原 driver 逐字一致；recovery 日志用 `e1_recovery_*` 前缀，不截断原日志。 |
| `code_rareseq/run_e1_finetune_watchdog.sh` | 每 300s 检查 driver PID；非 ALL_DONE 退出时清理死主 CUDA/recovery 锁并重启 recovery；验证/汇总/选择缺失类硬失败停止待人工；30 次重启预算，2027-01-06 停止。 |

部署验证：本地与集群 `bash -n` 通过；两端 SHA256 一致（recovery `d3b3052d…`，watchdog `820cccd9…`）；集群干跑 7 组用例全过（进程识别、stale 锁清理、活主锁保护、状态路由）；watchdog PID 2561816 已 nohup 启动并在 SSH 断开后存活；运行中 driver 与其状态文件未受影响。

## 3. 可复现入口

```bash
# 状态（单连接批量，复用 ControlMaster，避免网关限流）
ssh -o ControlPath="$HOME/.ssh/controlmasters/matpool-root@px2-jcy.matpool.com-29375" \
  -p 29375 root@px2-jcy.matpool.com \
  'cat /home/ProxyFunctionGap/logs/e1_finetune_continuation.status; \
   tail -5 /home/ProxyFunctionGap/logs/e1_finetune_watchdog.log; \
   ps -p 2234605,2561816 -o pid,cmd --no-headers'

# watchdog 若随容器 OOM 一并死亡，手动重launch（先确认旧 driver/watchdog 均已死）
ssh ... 'cd /home/ProxyFunctionGap/code_rareseq && \
  nohup bash run_e1_finetune_watchdog.sh $(cat /home/ProxyFunctionGap/logs/e1_finetune_watchdog.pid 2>/dev/null || echo 2234605) \
  >/home/ProxyFunctionGap/logs/e1_finetune_watchdog.nohup.log 2>&1 </dev/null &'

# 矩阵完成后的最终发布：优先使用独立 finalizer（不改运行中 driver）
python3 code_rareseq/e1_continuation_finalizer.py --interval 1800 --max-wait-hours 0
# 单次检查/干跑：
python3 code_rareseq/e1_continuation_finalizer.py --once --dry-run
# finalizer 会等待 ALL_DONE + continuation_verification.json passed，生成并核验
# continuation_compact_release.zip，然后镜像 zip/verification/receipt 到本地结果目录。
# 打包器已在集群部署脱敏版（SHA256 a748aae7…），公开资产不含集群租户/用户名/主机。

# 本地镜像完成后，公开发布为 GitHub Release（默认 dry-run；--publish 才发布）：
python3 code_rareseq/e1_publish_final_release.py --publish --target main
# 发布器校验十 run 合同、zip SHA、远端 main=本地 HEAD，并上传 zip/verification/receipt/SHA256SUMS。

# 手动兜底（仅在 finalizer 不可用时）：在集群 /home/ProxyFunctionGap/code_rareseq 下执行
/root/miniconda3/envs/llr_env/bin/python e1_finetune_compact_release.py \
  --verification "$ROOT/continuation_verification.json" \
  --out "$ROOT/continuation_compact_release.zip"
# ROOT=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/e1_rnafm_finetune_strict3train_p20
```

## 4. 时间线与剩余项

### 4.1 进度复核（2026-12-06 01:12 实测，证据 `results/lora_continuation_orchestration_20261205/cluster_status_recheck_20261206.json`）

- driver 2234605 与 watchdog 2561816 均存活；recovery 从未接管（无 recovery 锁/日志，watchdog 日志仅 WATCHDOG_START 一行）。
- seed1 **170/292** 完成（22:55→163、23:42→165、00:25→167、01:12→170），当前任务 PTBP1_HepG2 neg1c 第 14 轮，损失下降、val_auprc 0.9745；训练进程 2237190 在 nvidia-smi 计算进程列表中占 3250 MiB，GPU 利用率 100%。
- 当前 s1 训练日志 OOM/Killed/Traceback/Non-finite 命中 0；cgroup 有效头部空间 ~7.3 GiB，与部署时一致。
- 近 90 分钟实测 ~18 分钟/任务，seed1 剩 122 任务，按此速率 ETA ~12-07 14:00。
- full probe 入场仍被共租阻塞（GPU 空闲 6899 MiB < 16000；头部空间 7.3 GiB < 12 GiB），watchdog+recovery 缓解方案在位，无需即时动作。

### 4.2 进度复核（2026-12-06 02:24–02:28 实测，证据 `results/lora_continuation_orchestration_20261205/cluster_status_recheck_20261206_0224.json` 及同名 `_raw.txt` 原始转录）

- driver 2234605、watchdog 2561816、训练进程 2237190 均存活；状态仍 `CONTINUATION_START`（fold0/seed1 阶段），**recovery 从未接管**（无 recovery 锁/日志/令牌，watchdog 日志仍仅 WATCHDOG_START 一行）。seed1 未完成，按合同仅记录进度，**未触发** `e1_finetune_verify --require-eval`。
- seed1 **175/292** 完成（01:12→170，+5/72min），剩 117 任务；当前 QKI_HepG2 neg2 第 27 轮（02:28），loss 0.173 下降、best epoch 14，逐 epoch 断点文件持续更新；`DEVICE_PROBE` cuda:0（torch 2.11.0+cu128），训练进程在 nvidia-smi 占 3250 MiB，GPU 100%。近 7 个完成时间戳实测 ~14 分钟/任务，**ETA 提前至 ~12-07 05:30–06:30**（01:12 估计为 12-07 14:00；历史 11–24 分钟/任务带宽对应 12-06 深夜至 12-08 凌晨）。
- 计数口径已查清（非异常）：175 = 当前进程已处理 171（TRAIN 1–171，含 4 个 137 前 AGGF1 旧任务按 `.complete`+metadata 跳过）+ 4 个排序在后的预存任务（SSB_HepG2/K562 neg2、TROVE2_HepG2/K562 neg1c，12-04 09:43–10:02 产生）。本轮对该 4 任务在集群以 CPU 内存加载 checkpoint 逐个核验（不写任何临时文件进 run 目录）：base_seed=1、mode=lora、rank16、lr 3e-4/1e-3、stable_seed 与本地独立重算及 metadata 三方一致，**4/4 contract_ok=true**（`f0_lora_s1_preexisting_contract_check_20261206.json`），循环到达时可安全跳过。
- 当前 s1 训练日志 OOM/CUDA error/Killed/Traceback/non-finite/exit137 命中全 0；**无新 OOM/137 标记**（logs 目录仅 12-04 pre_exit137 一对与 11-26/27 pilot 历史文件）。
- seed2 未开始（仅 4 预存任务，合同已于 12-05 核验）；folds1–4×seed0 与 full probe 3 seeds 均未开始；s0 已验收产物未触碰（292 任务/292 test/三标记齐全）。
- 资源：GPU 空闲 6899 MiB、cgroup 有效头部空间 ~6.7 GiB（略低于 01:12 的 ~7.3 GiB，仍高于 LoRA 4 GiB 暖缓存入场线；训练 RSS 稳定 ~2.2 GiB），full probe 入场仍被共租阻塞（6899<16000 MiB、6.7<12 GiB），watchdog+recovery 缓解在位，无需即时动作；/teams 剩余 ~175 GiB（较 23:42 回升），两存储闸均可过；continuation/watchdog/recovery/verify 四脚本集群 SHA256 与部署/同步记录全部一致，未被改动。

### 4.3 进度与最终发布复核（2026-12-06 12:33 实测）

- driver 2234605、watchdog 2561816、训练进程 2237190 均存活；recovery 未接管，状态仍 `CONTINUATION_START`。
- seed1 **213/292** 完成，当前 SND1_K562 neg2 正常收敛；近 3 小时约 15 分钟/任务，剩约 75 个实训任务，ETA **12-07 07:00–09:00**。seed2、folds1–4 与 full probe 尚未开始。
- GPU 100%、cuda:0，无新 OOM/137；`/teams` 剩约 125 GiB，LoRA 与 full-probe 存储闸当前均可通过。
- 已确认两个 driver 在 ALL_DONE 后均不自动生成最终 `continuation_compact_release.zip`；新增独立 `e1_continuation_finalizer.py` 关闭该缺口。7 项测试通过，集群只读 dry-run 正确返回 wait；常驻 finalizer 已启动，等待十 run 合同验收后自动打包、核验并镜像。

### 4.4 进度复核（2026-12-06 18:36 实测，证据 `results/lora_continuation_orchestration_20261205/cluster_status_recheck_20261206_1836.json` 及同名 `_raw.txt`）

- seed1 **243/292** 完成，剩约 47 个实训任务，ETA **12-07 04:45**（11–24 分钟带宽为 03:15–13:30）。
- driver/watchdog/训练进程均存活，recovery 未接管；seed1 尚未触发 `--require-eval`，seed2 未开始。
- GPU 100%、cuda:0，无新 OOM/137；有效头部空间约 6.8 GiB，`/teams` 余量约 187 GiB。

### 4.5 部署时估计（2026-12-05，保留作历史）

- seed1 剩 127 任务（实测 11–24 分钟/任务，随共租波动），预计 12-07 完成；seed2 288 任务约 2.5–4 天；folds1–4 共 1168 任务约 10–16 天；full probe 72 任务约 24–40 GPU 时。按 01-05 前完成 folds1–4 的周计划门槛，当前吞吐可行，但容错低。
- 未完成：seed1/seed2 与 folds1–4 的训练+验收、full probe、最终逐窗预测发布（打包管线已验证，矩阵 zip 将由 recovery 自动生成或按上面命令手动生成）。
- 未做（明确不在本轮范围）：不改 readiness 评分文档、不改手稿、不动其他代理正在修改的本地镜像文件（根目录 `E1_强基线/`、`实验日志/experiments.jsonl` 等）；未 git commit/push。
- 残余风险：整容器 OOM 会同时杀死 watchdog（需手动重启，命令见上）；full probe 可能长期被共租资源阻塞，但矩阵验收与发布已与其解耦。