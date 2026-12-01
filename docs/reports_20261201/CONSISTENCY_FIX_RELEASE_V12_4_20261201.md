# RAD51D 许可一致性修正 + 版式口径统一 + Release v12.4 · 2026-12-01

> 任务：以权威许可记录为准，统一 RAD51D（GSE312720，Nat Commun 2026）文章许可为 **CC BY-NC-ND 4.0**；更正交接文档正文版式旧口径（7.6pt→实测 7.0pt）；重建 NeurIPS PDF 与论文 PDF；重跑全部论文核验；建 release index v12.4 并三轮独立哈希核验。
> 纪律执行：**科学数字零改动**（唯一内容改动=RAD51D 许可事实 + 版式口径更正）；GBA1 CC0、RBM20 CC BY 4.0、三个 GEO 面"无显式数据许可"口径全部保持；作者占位未编造；图件/PPT/远端实验文件未触碰；本地非 git，无提交；未连远端（权威依据取本地两份记录，见 §1）。

---

## 1. 权威依据

- `DATA_AVAILABILITY.md`（根目录，可复现 A+ 包）RAD51D 行：**CC BY-NC-ND 4.0 (article); GEO supplementary under NCBI policy; non-commercial research use**。
- `deliverables/reports/docs/GBA1_RAD51D_EXTERNAL_20261130.md` 第 38 行："论文实际许可 **CC BY-NC-ND 4.0**（非商业研究使用；审计报告原写 CC-BY，此处更正）"；第 169 行同口径。
- 两份权威记录一致，无需远端查原文；本工作为非商业研究，与更严格许可相容。

## 2. 修改清单（只改许可事实与版式口径）

| 文件 | 位置 | 修改 |
|---|---|---|
| `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md` | §6 Reproducibility 末句 | `RAD51D CC-BY` → `RAD51D article CC BY-NC-ND 4.0`，并加对齐脚注句（aligned 2026-12-01，注明旧稿曾写 CC-BY、非商业研究使用） |
| 同上 | References [15] | `(CC-BY)` → `(CC BY-NC-ND 4.0)` |
| `deliverables/paper/neurips_submission_20261201/references.bib` | `rad51d2026` note | `{CC-BY}` → `{CC BY-NC-ND 4.0}` + 对齐注释 |
| `deliverables/paper/neurips_submission_20261201/references.tex` | [15] `\newblock` | `(CC-BY)` → `(CC BY-NC-ND 4.0)` + 对齐注释 |
| `deliverables/paper/neurips_submission_20261201/{body_main,appendix_main,body_supp,data_availability}.tex` | 再生成 | `_work/convert.py` 自 md/DATA_AVAILABILITY 再生（appendix §6 随之对齐；data_availability.tex 本就正确） |
| `deliverables/paper/neurips_submission_20261201/README.md` | sha pin | 更新为新 md SHA 并注明唯一内容改动=许可对齐 |
| `HANDOVER_20261201.md` | §4 复现节、§5 人工项 | 正文 **7.6pt → 7.0pt（渲染器实测 `BODY_SIZE = 7.0`，2026-12-01；7.6pt 仅用于 References 区非条目段落）** |
| 同上 | 引言区新增 R4 增补 | 记录许可对齐、新 md SHA、版式口径更正与本报告指针（§1 状态行旧 SHA 保留为对齐前历史口径，由 R4 增补显式取代） |

**新 SHA-256（权威值以 `release_index_v12_4.json` 为准）**：

- 论文 md：`071f05d73fe0f2b2c2012fef0b3e1528311b6ed319e7382285b27f41d1fedb3e`（旧 `c3abff73…` 作废）
- 论文 PDF：`c128b870df1ca6742514482885a2e320b2a502b504138a489c03f8b72036aa90`（旧 `f58912e0…` 作废）
- HANDOVER：`47f5993d93ed17c6329802bbb791e16771b0a9c04a9e8816f9c47f857769e5cf`
- NeurIPS main.pdf：`5bdd72a3163210bc8d51100aa1574b4824ecb192a9cc0bd76a08309d04be78f1`；supplementary.pdf：`60d81bff5ec3a655ea894af665066ded0dff0dd945d24777ce9f397bbc2cdb42`

## 3. 守卫适配（留痕，检查数不变）

许可字符串不在数字守卫内，但两处守卫涉及许可行/论文哈希，按任务授权适配并留注释：

1. **"References 与 V2.1 逐字一致"守卫**（`.pool_staging/paper_v22_staging/verify_paper_v22.py`、`verify_paper_v23_supplement.py`、`verify_paper_v24_supplement.py` 的 `r3_references_unchanged`）：改为"V2.1 References 经**唯一替换** `s41467-026-77941-y (CC-BY). → …(CC BY-NC-ND 4.0).` 后与 V2.2 逐字一致，且替换必须真实发生"。任何其他差异仍判 FAIL；检查项数不变（1578/469/902 口径保持）。
2. **`_work/verify.py` 的 `PAPER_SHA` 钉住值**：`c3abff73…` → `071f05d7…`，注释注明 2026-12-01 许可对齐。
3. README sha pin 同步（§2）。

## 4. 重建与核验结果（全部 0 失败）

- **论文 PDF 重渲染**（`render_v22_pdf.py`，BODY_SIZE=7.0）：**10 页、0 溢出、References 第 9 页（主文≤9）**；PDF 内 `CC BY-NC-ND 4.0` 出现 3 次（§6 两处+[15]），唯一 "CC-BY" 残留为对齐脚注的历史说明（刻意保留）。
- **NeurIPS 包重建**（`bash _work/build.sh`，tectonic）：main.pdf **26 页**（主文 **9 页** + References 10–11 + 附录 A 12–26）、supplementary.pdf **23 页**（§11b/§12b/Data Availability 齐全）；**0 overfull hbox、0 未解析引用、4 图嵌入、引用 [1]–[32] 完整**；supplementary 许可表为 CC BY-NC-ND 4.0（排版换行不影响 token 核验）。
- **`_work/verify.py` 三轮**：16×3=**48 项 0 失败**；round1 复跑第二遍**逐字节一致**。
- **论文核验重跑**（许可修改不破坏数字核验）：
  - `verify_paper_v22.py`：434+584+560=**1578 项 0 失败**
  - `verify_paper_v23_supplement.py`：97+254+118=**469 项 0 失败**（一并重跑保持全量一致）
  - `verify_paper_v22_mbo_supplement.py`：53+37+41=**131 项 0 失败**（同上）
  - `verify_paper_v24_supplement.py`：254+512+136=**902 项 0 失败**
  - 合计 **3080 项 0 失败**，与 V2.4 定稿口径一致；12 个 ROUND JSON 已刷新（记录新 paper/pdf SHA）。

## 5. Release index v12.4

- 索引：`deliverables/paper/release_index_v12_4.json`（**796 件产物**；v12/v12.1/v12.2/v12.3 保留作历史 lineage）。
- 构成：v12.3 全部 751 件按当前内容重哈希（修复许可对齐/版式更正引发的 diverge：论文 md/pdf、HANDOVER、NeurIPS 包相关件、核验脚本与 12 个核验 JSON 等）+ 新增 45 件：
  - `neurips_submission` 28 件：main/supplementary tex+pdf、neurips_2025.sty、references.tex/.bib、四个再生成 body tex、README、figures 4 件、verification 3 件、_work 脚本/日志 5 件、官方 Styles 解压件 3 件+Styles.zip；
  - `neurips_checklist` 11 件：checklist+四声明+元数据 5 件、NEURIPS_SUBMISSION/CHECKLIST 报告 2 件、三轮核验 JSON 3 件、staging 核验脚本；
  - `consistency_fix_v12_4` 1 件：本报告；
  - `release_lineage` 5 件：v12.3 索引/核验/构建/核验脚本/报告。
- 构建脚本 `deliverables/paper/build_release_index_v12_4.py`（hashlib 建索引）。
- **三轮独立哈希核验** `deliverables/paper/verify_release_index_v12_4.py`：R1 hashlib / R2 `shasum -a 256` / R3 `openssl dgst -sha256`，各 796 项 + 跨轮一致性 796 项 = **3184 项，0 diverge**；结果 `deliverables/paper/release_index_v12_4_verification.json`（含每轮索引自哈希）。

## 6. 遗留问题（交主会话/用户）

1. **checklist 包为对齐前口径（本任务范围外，未动）**：`NEURIPS_PAPER_CHECKLIST.md`/`REPRODUCIBILITY_STATEMENT.md`/`SUBMISSION_METADATA.md`/`ETHICS_STATEMENT.md` 仍写"许可对齐待办"并 pin 旧 md/pdf SHA（`c3abff73…`/`f58912e0…`）；`.pool_staging/neurips_checklist_staging/verify_neurips_checklist.py` 亦 pin 旧 SHA（现在重跑会 FAIL）。其三轮核验 JSON（529 项）是对齐前冻结态的**历史记录**，已按当前字节入索引。下次刷新需：更新 4 处措辞与 sha pin → 适配核验脚本 pin → 重跑 529 项。许可实质内容（CC BY-NC-ND 4.0）这些文件本就写对，无需改。
2. **HANDOVER §1 状态行旧 SHA**：保留为对齐前历史口径，由引言区 R4 增补显式取代；§3.6/§8 的核验计数（3080 等）本次重跑后仍成立。
3. **版式口径其余参数**：HANDOVER §4 "行宽 118、行距 1.16" 与渲染器实测（正文 wrap 宽 128 字符、行高因子 1.06）亦不一致；本任务仅授权更正字号，其余留待主会话下次更新统一。
4. **人工项不变**：作者/单位/COI/venue/DOI 占位；T3PO [31] 作者待人工核实；双盲匿名仓库链接待建；真正前瞻盲测仍是结构性缺口。
5. **远端仓库同步**：本地非 git；论文 md/pdf、NeurIPS 包、HANDOVER、核验脚本的本次改动需主会话在远端仓库 add+commit（只 add 本批改动文件）。

## 7. 产物路径汇总

| 产物 | 路径 |
|---|---|
| 论文 md/pdf（许可对齐后） | `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md/.pdf` |
| NeurIPS 包（重建） | `deliverables/paper/neurips_submission_20261201/`（main/supplementary tex+pdf、references.tex/.bib、README、verification/、_work/） |
| 交接（R4 增补） | `HANDOVER_20261201.md` |
| 论文核验 JSON ×12 | `deliverables/reports/docs/PAPER_V2_2_VERIFICATION_20261201_ROUND{1,2,3}.json`、`PAPER_V2_2_MBO_SUPPLEMENT_…`、`PAPER_V2_3_SUPPLEMENT_…`、`PAPER_V2_4_SUPPLEMENT_…` |
| release v12.4 | `deliverables/paper/release_index_v12_4.json` + `release_index_v12_4_verification.json` + `build_release_index_v12_4.py` + `verify_release_index_v12_4.py` |
| 本报告 | `deliverables/reports/docs/CONSISTENCY_FIX_RELEASE_V12_4_20261201.md` |
