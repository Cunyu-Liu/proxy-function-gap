# SUV3（SUPV3L1）Multi-resBind 可选对照臂：G6 判定与评分结果（2026-12-06）

日期：2026-12-06（Asia/Shanghai）。Scope：预注册 `预注册/SUV3_GSE301408_第三蛋白面板预注册_2026-12-06.md` §7.3 可选次臂（G6）。**本臂不门控 +4、不门控主终点；以下读数全部为描述性。** 未 commit / 未 push；主终点与既有 SSB/TROVE2 主结果零改动（sha 证据见 §6）。

## 1. 代码改动（4 文件，均在 `code_rareseq/`）

| 文件 | 改动 | sha256 |
|---|---|---|
| `e5_multiresbind_external_data.py` | ASSAYS 增 `SUPV3L1 → (suv3_gse301408/multiresbind_ngn2, SUV3_Ngn2_ecCLIP)`；新增 `--rbps`（nargs+，choices=ASSAYS）；子集运行写带后缀 receipt | `83242e50fbb6d5eff9d187249749919e166414477be4598eecc863d2ece1c635` |
| `e5_multiresbind_external.py` | 新增 `--rbps`；输入门控读对应 receipt 并校验 assay 集合匹配；矩阵门控 `8*…` → `4*len(rbps)*len(folds)*len(seeds)`；`assays=2` → `len(rbps)`；`compare_source_orderings` 增 suffix 参数；`source_models==30` 门控不变 | `4dcf5d4b5bf0f2cf55d986dfc4f5a7a9a4c572e215bd2c0ce3da5a326f3f764f` |
| `suv3_multiresbind_atlas.py`（新） | 从 leakage retained neg1c 449 对构造 M 臂 atlas + 独立复核 + 嵌入子集化 + verification.json | `2f294e2b2c6cf1581f7499785e7eef51743c2dd55fb2423054b2e83d0e1e81d1` |
| `run_suv3_multiresbind.sh`（新） | atlas→data→G6→score 运行器；RunLogger 全程留痕；G6 两分支容错；PYTHONPATH 含 `$W/code`（冻结 `suv3_ecclip_background.py` 所在） | `765467c5228c6ffb686c0a69064916ec2f5f294fe94e2f0f96319e6809060004` |

**向后兼容设计**：`--rbps` 缺省 = `DEFAULT_RBPS = ("SSB","TROVE2")`，旧命令行行为与文件名逐字节不变；SUPV3L1 仅在显式 `--rbps SUPV3L1` 时运行。非缺省选择的顶层 receipt 写独立后缀文件（`inputs_supv3l1.json`、`fold_coverage_supv3l1.tsv`、`{phase}_tasks_supv3l1.tsv`、`{phase}_summary_supv3l1.tsv`、`{phase}_supv3l1.json`、`{phase}_internal_external_*_supv3l1.tsv`），**绝不重写 legacy receipt**。分配规则（150 nt tile 同折、<150/<101 双重过滤、空折 raise）一行未改。

与 agent733 审查 C 项"加 SUV3 后为 12/3"的口径差异：常量已随选择派生（`4*len(rbps)`、`assays=len(rbps)`），但缺省仍跑 2 assay（8/2），以保"不改主结果"；3-assay 全量（12/3）可通过 `--rbps SSB TROVE2 SUPV3L1` 显式触发（本轮未运行，避免重写 legacy receipt）。

## 2. agent733 三个阻塞点落实对照

- **A（verification.json schema）**：M 臂 atlas 为**新目录** `$R/e5/suv3_gse301408/multiresbind_ngn2/`，其 `verification.json` 由 `suv3_multiresbind_atlas.py` 真实复核后写顶层 `status:"passed"`（不复用 per-experiment 面板验证文件、不伪造 status）。复核内容：898 成员 hg38 序列重取逐字比对、449 负例 offset∈{±500,±750,±1000} 且与存储 offset 一致、449 负例 ±300 作者窗排除区（Ngn2∪NK、链特异）重查、正例中心=作者窗中点、同基因/同链/同外显子状态、负例中心唯一、与 leakage.json 计数守恒（449/294）、1:1 配对与共享字段一致。输入/输出 sha256 全记录（15 输入 + 10 输出）。
- **B（嵌入覆盖与行序）**：atlas 内 `emb_rnafm/`、`emb_rinalmo/` 生成 `SUV3_Ngn2_ecCLIP.{pos,neg}.{rnafm,rinalmo-giga}.npy/.ids`，按 window_id 从冻结全量嵌入子集化，行序与 atlas TSV 完全一致（`external_vectors` 的 ids 顺序断言通过），覆盖 449×2 成员×2 编码器，有限性检查通过。嵌入为冻结产物的确定性子集（同序列同嵌入），未新算任何嵌入、未训练。
- **C（G6 容错 + 常量派生）**：runner 捕获空折 raise 分支（builder 在写 receipt 前 raise）与 retained<200 分支，均写 `g6_supv3l1.json` 记"不可行/未运行"+原因并 exit 0，不中断任何其他臂；矩阵/assay 常量随选择派生；`source_models==30` 不变。本轮 G6 通过，两容错分支未触发（逻辑经本地 mock 冒烟覆盖）。

## 3. Atlas 与数据 builder 结果（仅 SUPV3L1）

Atlas：`SUV3_Ngn2_ecCLIP` leakage retained neg1c 主门控 **449 对 / 294 基因**（chrM 1 对，pair_id 448，保留）。verification.json `status=passed`。

Data builder（`--rbps SUPV3L1`，规则未改）：449 → **447 保留 / 293 基因**。损失：`outside_complete_grid` 1（pair 131）、`ambiguous_or_boundary` 1（pair 223）。chrM 对 448 正常映射保留。

五折覆盖（assigned=retained，四个过滤计数全 0，same_tile 全 0）：

| fold | assigned | retained | genes | multitask_overlap150 | multitask_exact150 | single_overlap101 | single_exact101 |
|---|---|---|---|---|---|---|---|
| 0 | 42 | 42 | 26 | 0 | 0 | 0 | 0 |
| 1 | 51 | 51 | 44 | 0 | 0 | 0 | 0 |
| 2 | 74 | 74 | 51 | 0 | 0 | 0 | 0 |
| 3 | 230 | 230 | 135 | 0 | 0 | 0 | 0 |
| 4 | 50 | 50 | 37 | 0 | 0 | 0 | 0 |

过滤计数全 0 的解释：§6 主泄漏门控已先行整对剔除与源 SUPV3L1 train/val 窗 exact101/重叠者（22 对），剩余神经元外部窗距源占据 tile 较远，per-fold train+val 双重过滤无额外命中。注意该过滤是 **per-fold train+val**（非 §6 全折并集）且**链特异**（冻结约定）；same_tile=0 已留痕。

## 4. G6 判定：**passed**

无空折（五折 assigned/retained 均 >0）且合格 447 ≥ 200 → 臂运行。receipt：`g6_supv3l1.json`（集群 `$O` 与本地 mirror 各一份）。

## 5. 评分结果（pilot 4 比较 + full 60 比较，全部 passed）

full：5 折 × 3 种子 × {RNA-FM, RiNALMo} × {K562, HepG2}，447 对/293 基因，基因级配对 bootstrap 1000 draws、seed 20261204（脚本冻结口径）。观测阳性率 50%（1:1 配对），AP 为匹配口径。

| 组合 | multi_ap | head_ap | ΔAP (multi−head) | ΔAP 95% CI | ΔAUROC | ΔAUROC 95% CI |
|---|---|---|---|---|---|---|
| SUPV3L1_HepG2 × rnafm | 0.53771 | 0.56417 | **−0.02645** | [−0.05180, 0.01284] | −0.02256 | [−0.05564, 0.01677] |
| SUPV3L1_K562 × rnafm | 0.64122 | 0.57644 | **+0.06477** | [+0.00673, 0.11199] | +0.04963 | [+0.00228, 0.09645] |
| SUPV3L1_HepG2 × rinalmo | 0.53771 | 0.55342 | **−0.01571** | [−0.04518, 0.03726] | −0.00822 | [−0.04743, 0.03508] |
| SUPV3L1_K562 × rinalmo | 0.64122 | 0.66785 | **−0.02663** | [−0.07085, 0.04083] | −0.02218 | [−0.05665, 0.02860] |

4 组合均值 ΔAP = **−0.0010**（ΔAUROC 均值 −0.0008）。仅 K562×rnafm 区间排除 0（正）；其余三组合区间跨 0。

内部/外部同来源排序（`full_internal_external_by_source_supv3l1.tsv`）：内部 multi−head AP50 四组合均为正（+0.019～+0.045），外部 3/4 组合均值翻转为负（individual order changes 8/9/10/4）；仅 K562×rnafm 方向一致。**与 SSB/TROVE2 外部 8/8 head（冻结头）领先形成对照：在第三 assay（神经元、Skipper 协议）上 Multi-resBind 相对冻结头无一致优势。**

**解读限定（事前）**：本臂 head 用 **neg2** strict 检查点（脚本冻结 `track="neg2"`），主终点用 neg1c；G4 已触发（neg2 源 track 2/4 翻转）→ 本臂 multi−head 差值**仅作描述性读数**，不得升级为新的跨 track 主张；本臂成败不影响 +4 与主终点（§7.3 父代理裁决）。chrM 1 对含于 447 中，仅描述、不作推断性主张（与 §7.2/G5 口径一致）。

## 6. 主结果零触碰证据

- 运行前后对 `$O` 12 个 legacy 顶层 receipt（inputs.json、fold_coverage.tsv、pilot/full.json、pilot/full_tasks.tsv、pilot/full_summary.tsv、full_internal_external_*、full_matching_pair_weighted.tsv 等存在者）逐一 sha256：**完全一致**（`suv3_multiresbind_legacy_sha_before/after.txt`，diff 为空）。
- SSB/TROVE2 per-assay 目录、`pair_choices/` 未写入；主 SUV3 评分产物（`$W/scores_*`、bootstrap、panel/leakage 冻结 sha）未触碰；atlas 构造对 panel/leakage/downloads/emb 只读。
- `source_models==30` 门控、内部 tasks 表只读。

## 7. 日志与产物

- RunLogger 12 条（stage=E5，kind=suv3_multiresbind_*）：atlas×2（含 1 条诚实 failed：首次运行 PYTHONPATH 缺 `$W/code` 致 ModuleNotFoundError，修复后 completed）、external_inputs、g6、external_pilot、external_full 各 start+finish。集群 `$C/logs/suv3_experiments.jsonl`；mirror `artifacts/suv3/multiresbind/suv3_multiresbind_records.jsonl`；已追加本地 `实验日志/experiments.jsonl`（12 行，追加前确认无重复）。
- 本地 mirror：`artifacts/suv3/multiresbind/`（48 成员：atlas verification+TSV、g6/inputs/fold_coverage、pilot/full 全套 receipt、SUPV3L1/ 含 pairs.tsv.gz、tiles.tsv.gz、inputs.npy、24 个逐折预测 npz、评分日志、legacy sha 前后快照）。嵌入子集（~7 MB）留集群 atlas 目录，sha 已记录于 verification.json，可由 builder 确定性重建。
- 集群代码备份：`$W/code/multiresbind_arm/`（4 文件副本）；执行代码 `$C/code_rareseq/`（sha 与本地一致）。

## 8. 复现命令（集群单连接）

```bash
C=/home/ProxyFunctionGap; R=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq
bash $C/code_rareseq/run_suv3_multiresbind.sh all     # atlas → data → G6 → (passed 才) pilot+full
# 或分阶段：atlas | data | score；G6 不可行时 score 阶段拒绝运行并 exit 0
```

## 9. 未做 / 后续

- 未运行 3-assay 全量（`--rbps SSB TROVE2 SUPV3L1`）——会重写 legacy receipt，超出"不改主结果"边界；如需要须另行裁决。
- 未 commit / 未 push；父级 `生物长尾数据/实验日志/experiments.jsonl` 的同步由父代理决定（本轮只写项目根内日志）。
- agent733 实现复核清单（§3 其余必核项）已随本 handoff 对照；如需正式复核请以其清单触发。
- NK 面板天然不可行（153 对 < 200，agent733 §2 预判），本臂按父指令仅 Ngn2。
