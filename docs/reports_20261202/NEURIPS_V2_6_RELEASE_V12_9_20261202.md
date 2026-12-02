# NeurIPS 包 V2.6 重建 + checklist 刷新 + release v12.9 · 2026-12-02

> 任务（窄任务）：论文 V2.6 后，(1) 重建 NeurIPS 投稿排版包（新 §3.5e/§3.2f 全文入附录、主文留指针）；(2) checklist/声明 5 件 + 核验脚本 SHA pin→V2.6，三轮 529 项；(3) 新建 release index v12.9 修复 diverge，三轮哈希 0 diverge；(4) 本报告。
> 纪律：数字与 V2.6 逐字一致；复核 ≥3 遍；作者占位不编造；**不碰图/PPT/远端**；渲染后台+轮询控制单步时长。

---

## 1. 权威源

| 工件 | SHA-256 |
|---|---|
| `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md`（V2.6 批次定稿） | `90b622bc88441048ebcc55baebda0b8067eee9e43b9ca8db5ca77dd5cbf72508` |
| `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.pdf`（10 页压缩 preprint，5.7pt） | `d878cc43daf10119cc3e9ef966587ef1e7b7d28bf0fc7fd2cfbe0c718fe6d920` |

V2.6 要点（继承 `PAPER_V2_6_HANDOVER_R7_RELEASE_V12_8_20261202.md`）：新 **§3.5e** analysis-prospective 第 18 评价面（RiboScan_HEK_library4-sublibrary1，零序列重叠；协议 `cec621f9…` 先于标签访问冻结；gated ridge **16.88%** p=0.0004 显著且实质；CNN −5.18% p=0.119 ns 正确拒绝；gated−CNN −337.960 p=0.0004，refusal-plus-fallback 第二独立复现；**不计第四外部收益面、headline 计数不变**）；新 **§3.2f** GB1 重复校准负结果（K=20，协议 `87aad291…`；trust 票 **0/20**，P1 证伪；根因 dev→test 位置组成漂移 4/5 dev 位置本征偏回退；破坏 T-cell r2 7/20 / Cao upgrade 0/20、HEK 假信任 20/20；非免费稳健化）。headline 双数字 12/12 vs RandomN + 7/12 实质不变。

## 2. NeurIPS 包重建（任务 1）

`deliverables/paper/neurips_submission_20261201/`，官方 `neurips_2025.sty` 投稿模式（匿名占位+行号），tectonic 0.17.0。

### 2.1 V2.6 适配（convert.py）

- 新 **§3.5e**（含 2 行政策表）与 **§3.2f** 全文逐字移入附录 A；主文新增指针段携带逐字数字（16.88%、p=0.0004、−5.18%、p=0.119、−337.960、0/20、4/5、7/20、20/20、第 18 面、analysis-prospective≠publication-prospective、非盲、外部收益面仍 3）。
- Abstract/Intro/Contributions(7)/§3.1 补句/Discussion/Limitations 新段/Reproducibility 的 V2.6 增补随各自分流位置逐字保留。
- 版式压缩（V2.6 新增约 +0.6 页）：**Fig3 移附录 A**（主文表格-only，四图均附录，逐字图注保留）；全部指针精简并合并连续指针段；宽表 resizebox 阈值降至 6 列（§3.5e 表适配）。**主文回到 9 页**。
- 图件源目录只读（v13.3 Figure1 副本沿用，未触碰）；Figure5 仍未被图注引用，不嵌入。

### 2.2 编译与核验结果

| 项 | 值 |
|---|---|
| 主文页数 | **9**（References 第 10 页起） |
| main.pdf | 32 页（主文 1–9 / References 10–11 / 附录 A 12–32） |
| supplementary.pdf | 23 页（§11b p.10 / §12b p.12 / Data Availability p.19） |
| 溢出 | **0**（两份 PDF） |
| 引用 | [1]–[32] 齐全，无未解析引用 |
| 包三轮核验 | `verify.py` PAPER_SHA→`90b622bc…`；**16 项×3 轮 = 48 项 0 失败**；R1 数值 token（V2.6 md/CTC 附录/DATA_AVAILABILITY）逐字命中 + V2.6 headline 字符串（16.88、5.18、0.119、258.580、337.960、0.729、0/20、7/20、20/20、4,226、cec621f9、87aad291、0.663）；R3 图件/sty 字节守卫 + V2.6 md sha 守卫；复跑逐字节一致 |

## 3. checklist/声明 5 件 + 核验脚本刷新（任务 2）

- **SHA pin**：md `66f2846a…`→`90b622bc…`、pdf `6f0d6e63…`→`d878cc43…`；批次 V2.5→V2.6。
- **措辞**：checklist item 1/2 补第 18 面 analysis-prospective 全披露（先下载/同家族/非盲/不计第四收益面/publication-prospective 缺口不关闭）与 GB1 重复校准证伪（0/20、组成漂移、非免费稳健化、修复需新 dev 位置）；broader impact 补 refusal-plus-fallback 第二复现与 GB1 修复证伪；ethics 补 analysis-prospective≠publication-prospective；reproducibility/metadata 版式口径 6.2pt→**5.7pt**、核验计数 3901→**4325**（3080+821+424）、prospective 132+109 / GB1 2740+129。双数字 headline（12/12 vs RandomN + 7/12）限定保留。
- **release 引用**：v12.7→**v12.9**（1021 产物）；v12.3 的 751/2253/63,499,086 作 lineage 保留。
- 作者/单位/COI 占位不变，未编造。

核验脚本 `.pool_staging/neurips_checklist_staging/verify_neurips_checklist.py`：PAPER_SHA/PDF_SHA→V2.6；curated sha token 与 6.2→5.7 同步；R1/R3 auth 源补 V2.6 报告、prospective/GB1 staging JSON、v12.9 索引/核验；R2/R3 release 引用 v12.7→v12.9（1021）；**检查数 529 不变（282+65+182）**。

三轮重跑：**529 项×3 遍，0 失败**，复跑逐字节一致 → `deliverables/reports/docs/NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND{1,2,3}.json`（刷新）。

## 4. release index v12.9（任务 3）

- 新建 `deliverables/paper/release_index_v12_9.json`：**1021 产物**（v12.8 的 1016 + v12.8 lineage 索引/核验 2 + 本批次报告/构建/核验脚本 3；v12.8 构建/核验脚本已在 v12.8 manifest 内），`build_release_index_v12_9.py` 继承 v12.8 manifest 全量重哈希。
- diverge 修复（相对 v12.8）：NeurIPS 包 V2.6 重建件（main/supplementary tex+pdf、生成体、README、verification JSON×3、_work convert/verify/日志）、checklist/声明 5 件、verify_neurips_checklist.py、NEURIPS_CHECKLIST_VERIFICATION JSON×3。
- 三路径独立哈希核验 `verify_release_index_v12_9.py`（hashlib / shasum / openssl）：**1021×3 = 3063 项 + 跨轮一致 1021 项 = 4084 项，0 diverge，all_pass=true** → `release_index_v12_9_verification.json`。
- 索引不含自身（自哈希逐轮记录于核验 JSON）；v12–v12.8 历史保留。

## 5. 产物路径

| 产物 | 路径 |
|---|---|
| NeurIPS 包（V2.6） | `deliverables/paper/neurips_submission_20261201/`（main.pdf 32 页 / supplementary.pdf 23 页） |
| 包三轮核验 | `deliverables/paper/neurips_submission_20261201/verification/verification_round{1,2,3}.json` |
| checklist/声明 5 件 | 同包目录 |
| checklist 核验脚本 | `.pool_staging/neurips_checklist_staging/verify_neurips_checklist.py` |
| checklist 三轮核验 | `deliverables/reports/docs/NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND{1,2,3}.json` |
| release v12.9 | `deliverables/paper/release_index_v12_9.json` + `release_index_v12_9_verification.json` |
| 构建/核验脚本 | `deliverables/paper/build_release_index_v12_9.py` + `verify_release_index_v12_9.py` |
| 本报告 | `deliverables/reports/docs/NEURIPS_V2_6_RELEASE_V12_9_20261202.md` |

## 6. 遗留问题

1. **T3PO-mRNA [31] 作者/年份**仍待人工补核（OpenReview 反爬）；GABO/mRNAutilus 已核实。
2. 作者/单位/COI/venue/DOI 人工项不变；camera-ready 需 `[final]` 选项；NeurIPS 2026 官方样式发布后替换 sty 重编译。
3. **publication-prospective 仍是结构性缺口**：第 18 面为 analysis-prospective（冻结先于标签访问、先下载偏差已披露），不能替代出版意义前瞻盲测/湿实验。
4. **GB1 修复需新标注 dev 位置/前瞻协议**（重复校准已证伪）；Cao/HEK 口径编辑决策、C1/C2 修复等遗留不变。
5. 图/PPT/远端未触碰（任务边界）；git commit+push 由主会话统筹（远端 prospective 4 + GB1 6 文件已 add 未 commit，HANDOVER R7 口径 HEAD `62ed9a0`）。
6. 主文四图均入附录 A（V2.6 容量所致）；若 venue 要求主文图，需人工删减非钉死 prose 后恢复 Fig3（转换器保留 FIGURE3 定义）。