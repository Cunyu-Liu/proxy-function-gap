# NeurIPS Checklist/声明包刷新 + 版式口径实测更正 + Release v12.5 · 2026-12-01

> 任务（窄任务收尾，不重跑实验）：把 checklist/声明包中"许可对齐待办"措辞改为**已对齐（2026-12-01，RAD51D CC BY-NC-ND 4.0）**、旧论文 SHA pin 更新为当前值；适配 `verify_neurips_checklist.py` 并三轮重跑；HANDOVER §4 行宽/行距更正为渲染器实测；建 release index v12.5 并三轮独立哈希核验。
> 纪律执行：**科学数字零改动**；图件/PPT/远端实验文件未触碰；本地非 git；作者占位未编造。前序许可对齐见 `CONSISTENCY_FIX_RELEASE_V12_4_20261201.md`。

---

## 1. 做了什么

**checklist/声明包刷新（`deliverables/paper/neurips_submission_20261201/`）**：

| 文件 | 修改 |
|---|---|
| `NEURIPS_PAPER_CHECKLIST.md` | 头部 md/pdf SHA pin → `071f05d7…`/`c128b870…`（并注明许可对齐为唯一内容改动）；第 12 项许可理由"Pre-submission alignment item"→"**License alignment (done 2026-12-01)**"；证据指针行"alignment pending"→"aligned 2026-12-01 to CC BY-NC-ND 4.0" |
| `ETHICS_STATEMENT.md` | 许可段"Pre-submission alignment item"→"License alignment (done 2026-12-01)"（RAD51D 文章 CC BY-NC-ND 4.0，非商业相容） |
| `REPRODUCIBILITY_STATEMENT.md` | 头部 md SHA pin → `071f05d7…` |
| `SUBMISSION_METADATA.md` | 头部 md/pdf SHA pin 更新；人工项第 4 条"License wording alignment"→"(done 2026-12-01)" |
| `BROADER_IMPACT_STATEMENT.md` | **无需改动**（本就无待办措辞/旧 SHA pin，逐字保留） |

所有反引号证据指针集合保持不变（核验检查数不因指针增删漂移）；v12.3 release 引用（751/2253）作为历史事实保留未动。

**核验脚本适配（`.pool_staging/neurips_checklist_staging/verify_neurips_checklist.py`，留注释）**：
- `PAPER_SHA`/`PDF_SHA` → 新值；R1 curated SHA token 同步（SUBMISSION_METADATA 两条）；
- release 引用 v12.3 → **v12.5**（R2 计数守卫 751→801、R3 逐文件哈希基准、token 溯源并集补 v12.5 核验 JSON）——必须切换，否则论文 md/HANDOVER 等已合法改写件对 v12.3 索引哈希必 FAIL；
- R3 哈希抽查**对象集保持 v12.3 已收录的被引用件**（基准值取 v12.5 当前哈希）：v12.4/v12.5 新收录件（含本核验 JSON 自身）若纳入会使 R3 由 182→190 项漂移；新收录件由 release 索引自身的三轮哈希核验覆盖，无验证缺口；
- 检查项数不变：**282+65+182=529**。

**HANDOVER §4 版式口径（实测更正）**：旧"行宽 118、行距 1.16"→**正文 wrap 宽 128 字符、行高因子 1.06**（渲染器 `render_v22_pdf.py` 实测：`paragraph(width=128)`、`line_height = size/72/PAGE_HEIGHT*1.06`；References 区非条目段落 wrap 121、编号条目 112）；引言区 R4 增补补全 PDF 新 SHA，并新增 R5 增补记录本批次。

## 2. 核验计数（全部 0 失败）

- **checklist 三轮重跑**：R1 **282** + R2 **65** + R3 **182** = **529 项 0 失败**；`NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND{1,2,3}.json` 已刷新；确定性复跑第二遍**逐字节一致**（输出无时间戳）。
- **release index v12.5**：**801 件产物**（v12.4 796 件重哈希修复 diverge + 新增 5 件：本报告 1 + v12.4 lineage 4）；hashlib/shasum/openssl 三轮各 801 + 跨轮一致 801 = **3204 项 0 diverge**，ALL_PASS=True。
- 两遍构建说明：第一遍建索引→跑 release 核验→跑 checklist 三轮（刷新 JSON）→第二遍重哈希刷新件→重跑 release 核验与 checklist 三轮（逐字节一致），保证索引与全部产物终态逐位吻合。

## 3. 产物路径

| 产物 | 路径 |
|---|---|
| 刷新后的 checklist/声明 4 件 | `deliverables/paper/neurips_submission_20261201/{NEURIPS_PAPER_CHECKLIST,ETHICS_STATEMENT,REPRODUCIBILITY_STATEMENT,SUBMISSION_METADATA}.md` |
| checklist 三轮核验 JSON（刷新） | `deliverables/reports/docs/NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND{1,2,3}.json` |
| 核验脚本（适配） | `.pool_staging/neurips_checklist_staging/verify_neurips_checklist.py` |
| HANDOVER（§4 实测口径 + R4 补全/R5 增补） | `HANDOVER_20261201.md` |
| release v12.5 | `deliverables/paper/release_index_v12_5.json` + `release_index_v12_5_verification.json` + `build_release_index_v12_5.py` + `verify_release_index_v12_5.py` |
| 本报告 | `deliverables/reports/docs/CHECKLIST_REFRESH_V12_5_20261201.md` |

## 4. 遗留问题（不变项）

1. `NEURIPS_CHECKLIST_20261201.md`（旧中文执行报告）§5 的"待对齐"表述为**对齐前历史记录**，由本报告与 CONSISTENCY_FIX 报告取代，未回改。
2. 人工项不变：作者/单位/COI/venue/DOI 占位、T3PO [31] 作者待核、双盲匿名仓库链接待建、前瞻盲测结构性缺口。
3. 本地非 git；本批改动（4 件声明、核验脚本、HANDOVER、3 个核验 JSON、v12.5 索引系、本报告）需主会话在远端仓库 add+commit。
