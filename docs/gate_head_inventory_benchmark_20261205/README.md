# 门头库存依赖基准 · 全量 replay 数据发布

**设计**：4 个冻结库存（Parkin、GBA1、GCK missense、RAD51D）× 5 个先导规模（50/100/200/400/600）× 300 replay × 7 策略 = **42,000 条 replay 记录**。回顾性基准、非盲测；先导从池中抽取后从余池移除；损失为余池标签 SD 归一化的 BoN-16 错选损失。

## 文件

| 文件 | 内容 | SHA-256 |
|---|---|---|
| `gate_head_inventory_benchmark_full_replays_20261205.csv` | **全量 42,000 行、7 策略**逐 replay 记录（首列 `inventory`，其余 12 列与冻结 draws 一致） | `c6c8e78c2307bfbbd20619961308f51666930d057dafd00bfae68edd69041544` |
| `gate_head_inventory_benchmark_20261205.csv` | **明确标注的 5 策略/100 行子集汇总表**（4 库存×5 先导×5 策略，每行 300 replay，合计 30,000 replay） | `cf77c1f4464dbaae41b5223828f8c793b1476b06636d459cdc1ed3eea266ea29` |

**子集口径（去重与排除规则）**：

- 排除 `cv_oracle_gate`：它在**余池（test）真实标签**上选损失更小的臂，是 test 知识 oracle，只作 upper-bound 参考，**不可部署**，不进入部署策略汇总。
- 合并 `guarded_dual`：在全部 6,000 个成对 replay（4 库存×5 先导×300）上与 `dual` 逐 replay 完全一致（0 差异），子集只保留 `dual`。
- 因此子集为 5 策略（always_primary、always_fallback、utility、dual、stable_gate）×20 组 = 100 行；全量声明的 42,000 replay 以全量 CSV 为准。

## 策略定义（实现见 `scripts/gate_cross_task/stability_gate.py`）

- `always_primary` / `always_fallback`：固定强臂。
- `utility`：效用门头（先导上 `decide_stable` 的 utility 判据）。
- `dual`：效用∧尾部召回双条件门头。
- `guarded_dual`：dual 的守卫变体；本四库存设定下与 dual 逐 replay 一致。
- `stable_gate`：先导内 60/40 重复交叉验证在 utility/dual 间选择。
- `cv_oracle_gate`：余池（test）损失 oracle 选臂；**不可部署**。

## 来源（冻结 draws，逐字节发布）

| 库存 | 归档路径（服务器结果根） | draws.csv.gz SHA-256 |
|---|---|---|
| Parkin | `composition_drift_factor_20261205/draws.csv.gz` | `cde398694dd46a288c8448d2a85debfdf5e9ce4964fc87f4ad3fd063eede3a64` |
| GBA1 | `r12b_independent_validation_20261205/gba1/draws.csv.gz` | `15423894fa722be94f94a9f998fb5d22576a84c6a76f6ecc147f5d1f083c4e0c` |
| GCK missense | `r12b_independent_validation_20261205/gck_missense/draws.csv.gz` | `6c839c1a3a90e4207947978cfe037458875651f7c9972a707c61e965a327703f` |
| RAD51D | `r12b_independent_validation_20261205/rad51d/draws.csv.gz` | `a9f5e25ce40a27607d664aae52d6d9ac4e6543c80b35d2c1bc8a73d70134409d` |

服务器结果根：`/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/`。全量 CSV 由这四个冻结 draws 直接拼接（仅增 `inventory` 列、按库存/先导/策略/seed 排序），无任何数值改写。

## 验证（2026-12-06）

- 42,000 行；140 个（库存×先导×策略）分组，每组恰 300 replay。
- 由全量 draws 重算子集汇总表：500 项指标比较，最大绝对差 `1.67e-16`。
- 对四份冻结 `summary.json` 重算：700 项指标比较，最大绝对差 `1.67e-16`。
- `guarded_dual` vs `dual`：6,000 成对 replay，0 差异。

## 复现

```bash
PYTHONPATH=src:checks:gate0 python scripts/gate_cross_task/stability_gate.py \
  --input <parkin_scores.npz> --output <parkin_out>
PYTHONPATH=src:checks:gate0 python scripts/gate_cross_task/stability_gate_validate.py \
  --input-dir <esm_scores_dir> --output <r12b_out>
```

## 结论边界

stable_gate 在 4/4 库存均非最佳门头；固定强臂主导下门控净增量结构不可达。详见报告 `GATE_HEAD_INVENTORY_DEPENDENCE_BENCHMARK_20261205.md` 与协议 `R12B_INDEPENDENT_VALIDATION_PROTOCOL_20261205.md`。不得声称门控 SOTA 或跨实验室普遍性。