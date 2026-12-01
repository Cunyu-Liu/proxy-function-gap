# CTC 附录 §12b 并入交换性注记 · 集成报告 · 2026-12-01

> 任务：把 `deliverables/paper/EXCHANGEABILITY_NOTE_20261201.md`（C0 发现与分数秩修正）并入 `deliverables/paper/CTC_THEOREM_APPENDIX_20261130.md` 作 **§12b**（原地更新附录），原 §§1–13 与 §11b 证明正文逐字未动（字节守卫核验），并重跑原有两套核验脚本 + 新增 §12b 数字对照冻结 exchangeability summary 三轮核验。
> 纪律执行：**集成协议先冻结（SHA-256）再编辑/计算**；四问写进协议；只读冻结工件，无新 test 评价、无远端写入、不碰论文正文/图/PPT；本地目录非 git 仓库，无 git 操作。

---

## 1. 做了什么

1. **协议先冻结**：`.pool_staging/ctc_theorem_appendix/appendix_12b_integration_protocol.json`（SHA-256 `e11d42e656541828ade99d22491e7a346bc87baa6e752fe00cdaed3957af8ec5`，sha 另存 `appendix_12b_integration_protocol_sha256.txt`），含四问（failure_point / problem_independence / mechanism / predictability）、字节守卫块哈希、全部冻结输入 SHA-256 清单、计划检查项与双向成功/失败规则。编辑前把原附录固化快照 `appendix_pre_12b_snapshot.md`（SHA `614b17b860c6a6ed0408f2eb7c3038ed7d7ef747c563231414d543a451f0c601`）。
2. **新增 §12b**（插在 §12 与 §13 之间，标题 "Exchangeability and cluster-split conditions: C0–C3, frozen audit, and null-model MC"），内容完整并入注记：
   - **C0–C3 精确条件**：C0 规模口径（原始秩需 n_dev=n_test 或显式重标度；分数秩修正 V=rank/n 单调不改门控）、C1 部署单元=簇（m_cl≥19 才有有限证书）、C2 行交换性（簇随机效应模型三分支）、C3 加权 conformal（Tibshirani 2019，修大小偏移不修 C0，需支撑包含）。
   - **证明草图**：Proposition 12b.1–12b.4 + Remark 12b.5（编号从注记 Prop 3.1–3.4 改编，避免与附录 Prop 5.3/7.2 冲突；不主张条件覆盖，Barber 2021 / Remark 5.5）。
   - **17 面簇规模审计表**（簇数/行数/规模比/最大簇/最大行份额/TV/支撑缺失/簇级证书/加权支撑失败频率）+ 四条 audit headlines。
   - **MC 表**（17 面 × nominal + R1/R2/R3 六 regime + N1/N2 分数秩两 regime）+ 预注册双向结论 Q1–Q4b、NP1–NP3。
   - **对论文的影响五条**（限定性披露非撤回）。
   - 记号与交叉引用适配附录：α_arm=α/2=0.05 钉死到 Theorem 7.1 纪律；(A2/E)、Lemma 4.1 两条证明路线、cap regime（§4/§8.1）、§8.4、§11b 小 k 平行、Remark 5.5 全部挂接；注记引用文献均已在附录 References，无需新增条目。
3. **头部四处更新**（唯一允许的前置改动）：
   - Update 行：追加第二条 "Update 2026-12-01 (second): Section 12b added …"；原 §11b Update 行逐字保留（旧核验脚本精确子串守卫兼容）。
   - 中文导读：新增 "2026-12-01 第二次更新（§12b 并入）" 段（C0 发现、0.240/0.092/0.165、分数秩 0.944–0.973、11/17 cap、8/17 支撑失败、决策表不变）；原 §11b 导读段逐字保留，其"唯一内容变更"措辞在新段中注明指 §11b 并入时点（保留原句是为兼容 `verify_ctc_appendix_11b.py` 的精确子串检查）。
   - Section index：在 §12 与 §13 之间插入 §12b 条目。
   - Artifact index：追加 14 行（注记/协议/附录协议/summary/audit/MC/addendum/round2/round3/中文报告/集成协议/快照/§12b 核验脚本与结果/本报告），Reproduce 行追加 §12b 命令。
4. **字节守卫**：原正文三大块 A（§§1–12 含 §11b，SHA `e817fd49…2cef509`）、B（§13，`480b6c46…5e08141`）、C（References，`72953ab3…3617252`）与快照逐字节相等；另做**全文件重构守卫**——从新附录移除 §12b 并逆向撤销上述四处预定编辑后，与快照**逐字节相等**（证明除预定编辑外无任何其他改动）。

## 2. 关键数字（全部对照冻结 JSON，见 §3 核验）

- **C0 规模失配 4 面**：GB1 n_dev/n_test=0.263、GFP 0.088、AAV9 0.175、RBM20 0.786；eTIS 1.117 保守侧。i.i.d. 零模型原始秩覆盖 GB1 **0.240**、GFP **0.092**、AAV9 **0.165**、RBM20 **0.737**（与命题 12b.1 预测 (1−α_arm)·n_dev/n_test 吻合）；冻结佐证 selected_t/n_test=0.2349/0.0721/0.0421。
- **分数秩修正 N1**：17 面全部 **0.944–0.973**≈名义（NP1 确认，全部在 3 倍 MC 误差内）；N2 平均 |偏差| **0.0063** vs 原始秩 R3 的 0.1328（NP3 确认）。门控决策 t_p≤t_f 单调不变，17 面决策表与 headline 计数不变。
- **C1 簇级证书 cap 平凡 11/17**（dev 簇数 4–157 ⇒ m_cl≤16<19）；有限 6 面 ogden/cao_pc3/gfp/aav9/upgrade/etis。
- **C3 加权 conformal 支撑失败 8/17**（MC 中 support-fail 频率 1.0）；Q3 平均 |偏差| 0.1328→0.0965 确认但主要来自平凡化。
- Q1 **证伪**（证伪点即 C0 发现）；Q2 确认（最小偏差 −0.788，GFP）；Q4 确认（有限面匹配大小全部近名义）；Q4b ρ=0.268 p=0.298 不显著。
- 冻结 exchangeability summary SHA-256 `2dfaa27918d6fbaab01c529d1115aac1d4a101ef32ff81665395be6834f1fca0`；协议 `ff3ad5a0…67e7f51e`、分数秩附录协议 `41408bbc…c0c10e6f5`（全文 sha 已写入 §12b 正文）。

## 3. 三轮核验（复核 ≥3 遍）

| 核验 | 轮次 | 检查数 | 结果 | 输出 |
|---|---|---|---|---|
| **§12b 数字+字节守卫**（新脚本 `verify_ctc_appendix_12b.py`） | ×3 | **554** | **0 失败**，三轮输出 JSON 逐字节一致（SHA `f3ccfe2a0eda68a7cf61f2d4ac0f779cd768afb41f9c868c1972b1a0140e5ea3`） | `deliverables/reports/docs/CTC_APPENDIX_12B_VERIFICATION_20261201.json` |
| **原证明核验** `verify_ctc_theorem.py` 重跑 | ×3 | C1–C6 全过 | 结果 JSON 三遍均逐字节等于冻结 `ef92d3c4f21c5f043e560b7cadec1094d9d09961cb53ff95cebdaffa89227095` | `.pool_staging/ctc_theorem_appendix/verification_results.json` |
| **§11b 核验** `verify_ctc_appendix_11b.py` 重跑 | ×3 | **111** | **0 失败**，三轮输出逐字节一致（SHA `6aa5fcb4f427036860b2396820d37761025697476cddb0eb004230db5ac76f5f`） | `deliverables/reports/docs/CTC_APPENDIX_11B_VERIFICATION_20261201.json`（已重生成，`appendix_sha256` 字段更新为并入后文件哈希，检查项本身全过） |

554 项检查覆盖：集成协议/快照/全部冻结输入哈希链；§12b 位于 §12 与 §13 之间；三大块字节守卫 + 全文件重构守卫；审计表 17 行逐字段（整数精确、小数按显示精度半单位容差）；簇级证书列与支撑失败列**从冻结审计独立重推**（m_cl=ceil(0.1·C_dev)≥19、absent 非空），cap 11/finite 6/support 8 计数重算；MC 表 17×9 列 + nominal 对照 `mc_results.json`/`normrank_addendum.json`；命题 12b.1 预测公式重算（近似公式容差 0.001，见 §5）；Q1–Q4b/NP1–NP3 结论与数字对照 summary/addendum；N1 全 17 面 3 倍 MC 误差内、R2 全 17 面恢复等派生断言；§12b 两张表与独立注记**逐单元格一致**（防转录漂移）；导读数字、披露守卫（非盲测/无新 test/仅簇规模/披露非撤回/样本复杂度语义/加权非现成修复/不主张条件覆盖/零模型限定）与交叉引用（Theorem 7.1/§8.4/Lemma 4.1/(A2)/§11b/Remark 5.5）；Artifact index 缩写 sha 与全哈希前后缀一致。

**脚本调试留痕**：新核验脚本首跑 2 项 FAIL 均为脚本自身块提取边界缺陷（块 A 在新文件中应止于 §12b 起点；重构时 §12b 移除串多算一个换行；原文件末尾无换行被多加一个），修正后全过；**附录文本与冻结工件自始至终未因调试改动**。

## 4. 产物路径

- 更新后附录：`deliverables/paper/CTC_THEOREM_APPENDIX_20261130.md`（427 行 / 76,148 字节；SHA `299af134576f6711abaa6eaf4a5b88e2fe3578e3d44cab25d0cf20b5b4a7a6bf`）
- 本报告：`deliverables/reports/docs/APPENDIX_12B_INTEGRATION_20261201.md`
- §12b 核验脚本：`.pool_staging/ctc_theorem_appendix/verify_ctc_appendix_12b.py`（SHA `c5ad8e794abeec7fa1d1ff320e52057158cfbea6655608e6f1c9a79a43a0485b`）
- §12b 核验结果：`deliverables/reports/docs/CTC_APPENDIX_12B_VERIFICATION_20261201.json`
- 集成协议（先冻结）：`.pool_staging/ctc_theorem_appendix/appendix_12b_integration_protocol.json` + `appendix_12b_integration_protocol_sha256.txt`
- 并入前快照（字节守卫基准）：`.pool_staging/ctc_theorem_appendix/appendix_pre_12b_snapshot.md`
- 重生成：`deliverables/reports/docs/CTC_APPENDIX_11B_VERIFICATION_20261201.json`（111 项全过，appendix_sha 字段更新）、`.pool_staging/ctc_theorem_appendix/verification_results.json`（逐字节不变）
- 未动：独立注记 `EXCHANGEABILITY_NOTE_20261201.md`（SHA `95279e27…` 守卫通过）、执行报告 `EXCHANGEABILITY_NOTE_REPORT_20261201.md`、论文正文/图/PPT、全部冻结 exchangeability JSON、远端文件。

## 5. 遗留与说明

1. **release index v12 进一步过期**：附录哈希本次再次变更（原已因 §11b 并入过期），索引刷新仍待主会话统筹（交接 §5 既有事项，本任务不碰索引）。
2. **远端交换性 round-3 的附录字节守卫是历史口径**：`paper1_exchangeability_note_v1/input_manifest.json` 钉住的是并入前附录哈希；若在远端重跑 `verify_exchangeability_round3.py`，其附录守卫项会按设计报差异（本次并入是其后的授权变更）。本地快照 `appendix_pre_12b_snapshot.md` 保留该守卫基准；远端清单未动。
3. **§11b 导读"唯一内容变更"措辞**：为兼容旧核验脚本的精确子串检查而逐字保留，新导读段已注明其指 §11b 并入时点；若主会话日后重写导读，需同步更新 `verify_ctc_appendix_11b.py` 的对应守卫。
4. **命题 12b.1 的 RBM20 预测显示值 0.747**：公式值 (1−α_arm)·231/294=0.74643，注记原样显示 0.747（近似公式的舍入展示，差 0.00057）；核验对该组预测比较用 0.001 容差并在脚本中注明，MC 值 0.737 与公式差在 4 倍 MC 误差内。其余三面显示值与公式半单位内吻合。
5. **论文正文指针**：V2.2 正文现有附录指针不受影响（§11b 指针检查全过）；若要求正文明确引用 §12b 的覆盖语义限定（GB1/GFP/AAV9 分数秩解读），属论文正文修订，超出本任务边界，留主会话决定。
6. **分数秩/大小分层证书的真实数据重评**仍需新冻结协议（注记 §6.5 既有遗留，本次只做并入，不重评冻结 test）。