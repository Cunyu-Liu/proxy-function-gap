# NeurIPS 包 V2.5 重建 + checklist 刷新 + release v12.7 · 2026-12-02

> 任务（窄任务）：论文修订为 V2.5 后，(1) 重建 NeurIPS 投稿排版包；(2) checklist/声明 5 件 + 核验脚本 SHA pin 更新到 V2.5、无限定 headline 措辞改双数字+vs RandomN；(3) 新建 release index v12.7 修复 diverge；(4) 本报告。
> 纪律：数字与 V2.5 逐字一致；复核 ≥3 遍；作者占位不编造；**不碰图/PPT/远端**（图件仅同步包内副本，源目录只读）。

---

## 1. 权威源

| 工件 | SHA-256 |
|---|---|
| `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`（V2.5 批次定稿） | `66f2846a2ecd27f12540d10e337a370cbff782280dc1f6296889f929210dced7` |
| `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.pdf`（10 页压缩 preprint） | `6f0d6e6350ee3ff40a66c05d412b039a7dd4245a82b7d2a4599724177483c9b8` |

V2.5 要点（继承 `PAPER_V2_5_20261202.md`）：双数字 headline **12/12 显著（vs equal-budget RandomN，弱基线）+ 7/12 实质（≥10%）**；门控价值 = oracle 匹配 10/12 + 拒有害臂（eTIS −24.06%→+73.75%）+ 退化保护，**非盲策略压倒**（结构性 0/12）；新 §3.1c 强基线增量表（GB1 代价 +1.053 p=0.0008、30.77pp）；tail 关联-only；10% 内部锚（Cao 17.7%）；选对臂计数降级描述性；Limitations 五项新增（FWER 7/17、CI 偏态、假设(i)显式偏离、oracle 伪影污染、13/19 前缀>80%）；eTIS jitter 措辞修正。

## 2. NeurIPS 包重建（任务 1）

`deliverables/paper/neurips_submission_20261201/`，官方 `neurips_2025.sty` 投稿模式（匿名占位+行号），tectonic 0.17.0 本地编译。

### 2.1 V2.5 适配（convert.py）

- 新 **§3.1c** 全文（强基线表 12 行 + 计数段 + 结构性 0/12 + tie-robust 判定段）逐字移入附录 A；主文新增指针段携带双数字与 GB1 代价（10/12、5/12、1/12、0/12、+1.053、p=0.0008、30.77pp，均逐字取自 V2.5）。
- §3.1 计数段 V2.5 增补（描述性降级 + always-trust 基率 12/17）随主文逐字保留；Abstract/Intro/§2.1/§4/§5/§6 的 V2.5 新增随各自分流位置逐字保留。
- 新增 Unicode ≡ 映射；[15] 许可对齐 CC BY-NC-ND 4.0（references.tex/bib）。
- 版式压缩（V2.5 新增内容约 +0.6 页）：§2.5 主文改非形式定理陈述（数字逐字），全文形式陈述+量词纪律入附录 A；§3.5 收益段精简（数字逐字）；Keywords 移附录；指针缩短；Fig3 0.56\textwidth。**主文回到 9 页**。
- **Figure1 包内副本同步 v13.3**（源目录 12:47 合法更新，面板 d 双数字；只读拷贝，未触碰源）；Figure2/3/4 仍 v13.2 字节一致。Figure5（v13.3 新建）未被 V2.5 图注引用，不嵌入。

### 2.2 编译与核验结果

| 项 | 值 |
|---|---|
| 主文页数 | **9**（References 第 10 页起） |
| main.pdf | 29 页（主文 1–9 / References 10–11 / 附录 A 12–29） |
| supplementary.pdf | 23 页（§11b p.10 / §12b p.12 / Data Availability p.19） |
| 溢出 | **0**（两份 PDF，含 §3.1c 宽表 tabularx 适配） |
| 引用 | [1]–[32] 齐全，无未解析引用 |
| 包三轮核验 | `verify.py` PAPER_SHA→`66f2846a…`；**16 项×3 轮 = 48 项 0 失败**；R1 数值 token（V2.5 md/CTC 附录/DATA_AVAILABILITY）逐字命中 + V2.5 headline 字符串（7/12、30.77、1.053、0.0008、5/12、34.19、0.00294、13/19、0.179/0.102/0.142、17.7、24.0633 等）；R3 图件/sty 字节守卫 + V2.5 md sha 守卫；复跑逐字节一致 |

产物：`main.pdf`/`supplementary.pdf`/`main.tex`/`supplementary.tex`/`references.tex`/`references.bib`/生成体 4 件/`figures/`/`verification/verification_round{1,2,3}.json`/`README.md`（V2.5 更新）/`_work/{convert.py,verify.py,build.sh,build_*.log}`。

## 3. checklist/声明 5 件 + 核验脚本刷新（任务 2）

5 件（`NEURIPS_PAPER_CHECKLIST.md`、`BROADER_IMPACT_STATEMENT.md`、`REPRODUCIBILITY_STATEMENT.md`、`ETHICS_STATEMENT.md`、`SUBMISSION_METADATA.md`）：

- **SHA pin**：md `071f05d7…`→`66f2846a…`、pdf `c128b870…`→`6f0d6e63…`；批次 V2.4→V2.5；日期 2026-12-02。
- **措辞**：所有无限定 "12/12 deployed significant / 100%" 表述改为 **12/12 显著 vs equal-budget RandomN（弱基线）+ 7/12 实质（≥10%）**；checklist item 1 与 broader impact 补强基线事实（oracle 匹配 10/12、GB1 +1.053 p=0.0008 / 30.77pp 代价、结构性 0/12、4 面胜 RandomN 但胜 always-fallback ns）；item 2 补 V2.5 五项新限定（FWER 0.05/17=0.00294→7/17、13/19 前缀>80%、假设(i)显式未修复偏离、oracle 上界被 RBM20 伪影污染、GB1/eTIS CI 偏态）；item 6/7 同步内部锚 17.7% 与 FWER 敏感性；ethics 补强基线 P1 未达成（5/10）披露。
- **版式口径**：7.0pt→**6.2pt**（V2.5 压缩 preprint）；metadata 注明包内官方 NeurIPS PDF 已就绪（主文 9 页）。
- **release 引用**：v12.3/v12.5→**v12.7**（907 产物）；v12.3 的 751/2253/63,499,086 作 lineage 保留（核验 token 守卫需要）。
- 图件口径：v13.2→v13.3（Figure1 双数字 + Figure5 新建），540/722 核验计数 lineage 保留。
- **作者/单位/COI 占位不变，未编造。**

核验脚本 `.pool_staging/neurips_checklist_staging/verify_neurips_checklist.py`：PAPER_SHA/PDF_SHA→V2.5；R1 curated sha token 与 7.0→6.2 同步；R1/R3 auth 源补 `PAPER_V2_5_20261202.md`、gate_increment staging JSON、v12.7 索引/核验；R2/R3 release 引用 v12.5→v12.7（907）；**检查数 529 不变（282+65+182）**。

三轮重跑：**529 项×3 遍，0 失败**，复跑逐字节一致 → `deliverables/reports/docs/NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND{1,2,3}.json`（刷新）。

## 4. release index v12.7（任务 3）

- 新建 `deliverables/paper/release_index_v12_7.json`：**907 产物**（v12.6 的 900 + v12.6 lineage 4 + 本批次报告/构建/核验脚本 3），`build_release_index_v12_7.py` 继承 v12.6 manifest 全量重哈希。
- diverge 修复（相对 v12.6）：NeurIPS 包 V2.5 重建件（main/supplementary tex+pdf、生成体、references、README、figures/Figure1 v13.3、verification JSON×3、_work convert/verify/日志）、checklist/声明 5 件、verify_neurips_checklist.py、NEURIPS_CHECKLIST_VERIFICATION JSON×3。
- 三路径独立哈希核验 `verify_release_index_v12_7.py`（hashlib / shasum / openssl）：**907×3 = 2721 项 + 跨轮一致 907 项 = 3628 项，0 diverge，all_pass=true** → `release_index_v12_7_verification.json`。
- 索引不含自身（自哈希逐轮记录于核验 JSON）；v12–v12.6 历史保留。

## 5. 产物路径

| 产物 | 路径 |
|---|---|
| NeurIPS 包（V2.5） | `deliverables/paper/neurips_submission_20261201/`（main.pdf 29 页 / supplementary.pdf 23 页） |
| 包三轮核验 | `deliverables/paper/neurips_submission_20261201/verification/verification_round{1,2,3}.json` |
| checklist/声明 5 件 | 同包目录 |
| checklist 核验脚本 | `.pool_staging/neurips_checklist_staging/verify_neurips_checklist.py` |
| checklist 三轮核验 | `deliverables/reports/docs/NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND{1,2,3}.json` |
| release v12.7 | `deliverables/paper/release_index_v12_7.json` + `release_index_v12_7_verification.json` |
| 构建/核验脚本 | `deliverables/paper/build_release_index_v12_7.py` + `verify_release_index_v12_7.py` |
| 本报告 | `deliverables/reports/docs/NEURIPS_V2_5_RELEASE_V12_7_20261202.md` |

## 6. 遗留问题

1. **T3PO-mRNA [31] 作者/年份**仍待人工补核（OpenReview 反爬）；GABO/mRNAutilus 已核实。
2. 作者/单位/COI/venue/DOI 人工项不变；camera-ready 需 `[final]` 选项。
3. NeurIPS 2026 官方样式发布后替换 sty 重编译；摘要长度若 venue 限长需人工决策。
4. 图/PPT/远端未触碰（任务边界）：Figure1 源 v13.3 由并行图件任务产出，本任务仅同步包内副本；组会 PPT 披露恢复属另一任务。
5. 真正前瞻盲测仍是结构性缺口；BCa/簇级置换 CI、CTC fallback train-only 重跑等需新冻结协议（继承 V2.5 报告 §7）。
6. git 收录由主会话统筹（本地非 git）；HANDOVER 的 NeurIPS 包 SHA pin 口径以本批次为准。