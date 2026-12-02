# 论文 V2.6 · HANDOVER R7 · Release v12.8 交付报告（2026-12-02）

> 任务：把两项新冻结事实整合进投稿口径——**analysis-prospective 首次评价新面**（eTIS GSE324577 RiboScan_HEK_library4-sublibrary1，第 18 评价面）与 **GB1 重复 split 校准负结果**；同步 HANDOVER R7；新建 release index v12.8（含两版 PPT v3 全套与四份新报告）。
> 纪律：数字全部溯源冻结件；复核 ≥3 遍；图/PPT 正文只读引用零改动；不连远端；本地非 git 跳过 git 操作。
> **结论先行：论文 V2.6 定稿（md `90b622bc…`/pdf `d878cc43…`，恰 10 页/主文≤9/0 溢出）；原 3901 项核验保留重跑 + V2.6 补充 424 项 = 4325 项 0 失败，18 个核验 JSON 连跑逐字节一致；HANDOVER R7 原地更新（160 项复核 0 失败）；release v12.8 收录 1016 项产物，hashlib/shasum/openssl 三路径 0 diverge。headline 计数全部不变（12/12、7/12）。**

---

## 1. 论文 V2.6（原地更新 V2_2 文件，版本号保持 2.2）

### 1.1 新增内容（全部纯插入，数字零损失）

| 位置 | 内容 |
|---|---|
| **新 §3.5e** | analysis-prospective 首次评价面：零序列重叠/新库设计（ATG@len−35+32nt 下游）；协议 `cec621f9…` **先于任何标签访问冻结**、test 恰一次；合格 4,226、split 2,544/860/822（789 test 簇）；v3.2 deploy ridge（dev 双 tie 召回 30/86 p=1.36e-11、R²=0.291、ρ²=0.509；CNN 3/86 p=0.995 无信号）；**gated=ridge 16.88%（Δ=−258.580 [−385.933,−201.309] p=0.0004）显著且实质**；**CNN −5.18% p=0.119 ns 正确拒绝**（拒有害增量 gated−CNN −337.960 [−429.434,−241.913] p=0.0004）；test ρ=0.729；CTC t 828/545、前缀 0.663、重标度 521/822 非近平凡；tie-robust（5.78e-4 选择不变性+两臂 jitter 逐位不变+点估计均在自身 CI 内）；P1–P4 命中/P5 未触发/P6 不适用；CHO 次口径非独立仅描述；边界诊断（无天花板删失、η²(suffix50)=0.9976、CNN 结构性盲区复现）；**四披露：analysis-prospective≠publication-prospective（数据 2026-05-13 公开、标签 2026-12-01 下载但冻结前未查看）、同翻译起始家族、非盲测、不计第四冻结代理外部收益面** |
| **新 §3.2f** | GB1 重复校准负结果消融：K=20 预注册（协议 `87aad291…`，68 输入哈希；回顾性非盲测、零新 test/零新 bootstrap）；**trust 票 0/20（40 折全 reject），P1 证伪**；根因=**dev→test 位置组成漂移**（4/5 dev 位置本征偏回退、LOO 0/25）非子采样噪声；**破坏 tcell_r2（7/20）/cao_upgrade（0/20）两弱显著面 + HEK null 面假信任（20/20）**；强面 20/20 稳健、6 退化面锁定、GCK 全池票 19/20 但锁定 reject（退化审计必要再证）；折平均双条件是不同估计量 → **非决策保持的免费稳健化**；**修复需新标注 dev 位置/前瞻数据**；K/规则未调 |
| Draft status / Abstract / Intro / Contributions | V2.6 批次说明 + 第 18 面与 GB1 负结果概述 + 贡献 (7)；headline 双数字表述不变、外部/前瞻证据增强（refusal-plus-fallback 第二独立复现、首次冻结先于标签访问） |
| §3.1 主表段 | 补一句：第 18 面同样排除于主表与全部 headline 计数 |
| Discussion | 外部证据增强（不改变任何计数）+ dev 代表性边界锐化（组成漂移非噪声） |
| Limitations | 新段：第 18 面 analysis-prospective 全披露（先下载/同家族/非盲/排除级联/簇近行级/CHO 非独立/publication-prospective 缺口不关闭）；GB1 段补重复校准证伪+新数据修复+非免费稳健化 |
| Reproducibility | V2.6 adds：prospective 132+109=241 项、GB1 2740+129=2869 项复核 + V2.6 补充核验 JSON 指针 |

**字节不动**：17 面主表、v3.2 分区表、CTC 19 行表、规模消融表、§3.3d 剖面表、§3.5d 插入表、图注、References（核验脚本字节守卫全过）。**headline 计数不变**：12/12、7/12、13/17、11/17、10/17、11/13、外部收益面仍 3。

### 1.2 版式（进一步压缩 preprint 口径，旧 6.2pt 作废）

新增两节+披露后为保持**恰 10 页/主文≤9** 约束，渲染器 `render_v22_pdf.py` 原地更新：

| 参数 | V2.5 | V2.6 |
|---|---|---|
| 正文 BODY_SIZE | 6.2pt | **5.7pt** |
| 行高因子 | 1.02 | **0.98** |
| 段距 gap | 0.0015 | **0.0008** |
| 正文 wrap 宽 | 128 字符 | **138 字符** |
| 表格字号/行高 | 6.6pt / 0.0108 | **6.2pt / 0.0092** |

实测：**10 页、References 标题第 9 页、Figure4 图注第 9 页、右缘溢出 0**。非 venue 模板，投稿按 venue 模板重排时本压缩口径作废。**坑**：wrap 宽度与字号耦合影响断行——5.7pt 下 wrap 133–137 会把 PDF 中「13/17 significant」拆行、触发 v23 核验 `r3_pdf_retains` 失败；改任何版式参数必须全套重跑核验。

### 1.3 最终哈希

- md SHA-256：`90b622bc88441048ebcc55baebda0b8067eee9e43b9ca8db5ca77dd5cbf72508`
- PDF SHA-256：`d878cc43daf10119cc3e9ef966587ef1e7b7d28bf0fc7fd2cfbe0c718fe6d920`
- 渲染器 SHA-256：`887b702013734cfc2f1b0bd70047980f1987308149905e6815c8a03371187446`
- 编辑前快照（V2.5 冻结口径）：`.pool_staging/paper_v22_staging/paper_pre_v2_6_snapshot.md`（SHA `66f2846a…`，V2.6 核验 R3 纯插入重构守卫基准）

## 2. 三轮核验（4325 项 0 失败 + 确定性）

| 套 | 轮次计数 | 结果 |
|---|---|---|
| V2.2 主核验（保留） | 434+584+560=1578 | 0 失败 |
| MBO 补充（保留） | 53+37+41=131 | 0 失败 |
| V2.3 补充（保留） | 97+254+118=469 | 0 失败 |
| V2.4 补充（保留） | 254+512+136=902 | 0 失败 |
| V2.5 补充（保留） | 170+544+107=821 | 0 失败 |
| **V2.6 补充（新）** | **174+171+79=424** | **0 失败** |
| **合计** | **4325** | **0 失败** |

- **原 3901 项保留重跑全过**（15 个旧 JSON 的 paper/pdf SHA pin 刷新为 V2.6 新值，检查项与计数不变）。
- **V2.6 补充核验**（`.pool_staging/paper_v22_staging/verify_paper_v26_supplement.py`）：R1 新段数字逐格对照 prospective/gb1 冻结 summary/gate_audit/manifest/boundary/cho/protocol；R2 独立重算（rel% 由臂均值、contrast 由均值差、双侧显著旗标、整数 comb 精确超几何 sf、Fraction CTC 分位数/前缀、jitter 恒等、CI 包含、GB1 逐 split 票数/配对/破坏集/锁定/代价）；R3 协议 SHA 链、round2/3 JSON 计数、**保护节字节守卫 vs V2.1**、**纯插入重构守卫**（difflib 证明全部编辑为 insert、删除插入块逐字节还原 V2.5 快照）、披露守卫、PDF 版式。
- **确定性**：全套连跑两遍，**18 个核验 JSON 逐字节一致（18/18）**。
- 结果：`deliverables/reports/docs/PAPER_V2_6_SUPPLEMENT_VERIFICATION_20261202_ROUND{1,2,3}.json` + 15 个刷新的旧核验 JSON。
- 过程中修复的核验脚本自身口径 bug（留痕）：V2.6 脚本 4 处（拒有害 CI 上下界映射、CHO 正则、`significant` 双侧口径、GB1 逐 split 配对 vs 范围分离）；论文侧零科学改动。

## 3. HANDOVER R7（原地更新）

- 标题/主 blockquote/R7 增补段：第 18 面 + GB1 负结果 + PPT v3 + V2.6 + release v12.8 + HEAD `62ed9a0`。
- §1 状态表：论文 V2.6 行、prospective/GB1 两新实验行、PPT v3 两行（v2.4/v2.3 降为细节历史版）、release v12.8 行（v12.6/v12.7 历史）。
- Headline：新增第 18 面与 GB1 负结果两条 bullet（引用限定全携带）；12/12、7/12 不变。
- 新 §1c（R7 增补记录）、§3.4b（第 18 面全数字+限定）、§3.4c（GB1 负结果全数字+限定）；§3.6 核验资产表更新。
- §4：渲染器 5.7pt 新口径+断行坑、新 staging 目录、新远端脚本、PPT v3 fonts.conf。
- §5 剩余工作：NeurIPS 包 SHA pin 刷新遗留升级为 **V2.6**（当前包仍 V2.5 pin）；git 待推送（prospective 4 文件+GB1 6 文件远端已 add 未 commit）；GB1 修复需新 dev 位置；publication-prospective 仍结构性缺口；venue/作者人工项不变。
- §6 R7 新增引用铁律 6 条；§7 下一步建议更新；§8 R7 核验记录。
- **R7 数字复核**：`verify_handover_r7.py` 三轮 **R1 82 + R2 45 + R3 33 = 160 项 0 失败**（R3 含 12 件关键产物三路径哈希与 release v12.8 一致性）；结果 `HANDOVER_R7_VERIFICATION_20261202_ROUND{1,2,3}.json`。R6 核验（377 项）作历史口径保留。

## 4. Release index v12.8（新建）

- **1016 项产物** = v12.7 全部 907 项重哈希 + 本轮新增 109 件。
- **合法 diverge 修复**（按当前内容重哈希）：论文 V2.6 md/pdf、渲染器、15 个刷新核验 JSON、HANDOVER R7。
- **新增收录**：
  - `prospective_firsteval_staging`（协议+SHA 记录+4 脚本+11 结果 JSON）+ `PROSPECTIVE_FIRSTEVAL_20261202.md`；
  - `gb1_repeated_split_staging`（协议+审计+5 脚本+6 结果 JSON）+ `GB1_REPEATED_SPLIT_20261202.md`；
  - 组会 PPT v3 全套（pptx/构建/3 校验脚本/3 校验 JSON/11 张新画图+manifest/渲染 PDF+fonts.conf）+ `GROUP_DECK_V3_20261202.md`；
  - 导师 PPT v3 全套（pptx/构建/4 校验脚本/4 校验 JSON/渲染 PDF+13 PNG+fonts.conf）+ `FULL_DECK_V3_20261202.md`；
  - `deliverables/figures/slide_v3_20261202/`（13 张新画图+数字 dump）；
  - 论文 V2.6 补充核验脚本+3 JSON+编辑前快照；HANDOVER R7 复核脚本+3 JSON+本报告；v12.7 lineage；v12.8 构建/核验脚本。
- **三路径独立核验**：hashlib / shasum / openssl 逐文件重算 + 跨轮一致，**0 diverge**（`release_index_v12_8_verification.json`，all_pass=True）。
- 不收录：staging 重型 npz/原始数据/派生帧/_r3_tmp 中间 TSV（summary 级为准，沿 v12.6 惯例）；`deliverables/ppt/v3/` 为 2026-11 历史目录与本轮无关。
- v12–v12.7 索引保留作历史 lineage。

## 5. 产物路径清单

| 产物 | 路径 |
|---|---|
| 论文 V2.6 md/pdf | `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md/.pdf` |
| 渲染器 | `.pool_staging/paper_v22_staging/render_v22_pdf.py` |
| V2.6 补充核验脚本/结果 | `.pool_staging/paper_v22_staging/verify_paper_v26_supplement.py`；`deliverables/reports/docs/PAPER_V2_6_SUPPLEMENT_VERIFICATION_20261202_ROUND{1,2,3}.json` |
| 编辑前快照 | `.pool_staging/paper_v22_staging/paper_pre_v2_6_snapshot.md` |
| HANDOVER R7 | `HANDOVER_20261201.md` |
| R7 复核脚本/结果 | `.pool_staging/handover_staging/verify_handover_r7.py`；`deliverables/reports/docs/HANDOVER_R7_VERIFICATION_20261202_ROUND{1,2,3}.json` |
| Release v12.8 | `deliverables/paper/release_index_v12_8.json` + `release_index_v12_8_verification.json` + `build_release_index_v12_8.py` + `verify_release_index_v12_8.py` |
| 本报告 | `deliverables/reports/docs/PAPER_V2_6_HANDOVER_R7_RELEASE_V12_8_20261202.md` |
| 新实验冻结件（只读引用） | `.pool_staging/prospective_firsteval_staging/`、`.pool_staging/gb1_repeated_split_staging/` |
| 四份新报告（只读引用） | `deliverables/reports/docs/{PROSPECTIVE_FIRSTEVAL,GB1_REPEATED_SPLIT,GROUP_DECK_V3,FULL_DECK_V3}_20261202.md` |
| 两版 PPT v3（只读引用） | `deliverables/ppt/proxy_function_gap_group_meeting_v3_20261202.pptx`（11 页，SHA `ca23f36c…`）、`proxy_function_gap_full_v3_20261202.pptx`（13 页，SHA `9f3635c0…`） |

## 6. 遗留（归主会话/用户）

1. **NeurIPS 包/checklist SHA pin 刷新**：`neurips_submission_20261201/` 仍为 V2.5 pin（`66f2846a…`/`6f0d6e63…`），需按 V2.6（`90b622bc…`/`d878cc43…`）重建重排（新 §3.5e/§3.2f 分流）并重跑包核验与 checklist 529 项；本轮任务边界未触碰。
2. **git commit+push**：远端 prospective 4 文件 + GB1 6 文件已 add 未 commit（add 时 HEAD=`ea0b976`）；本地本轮全部新产物待主会话统筹；推送后更新交接 HEAD（当前口径 `62ed9a0`）。本地非 git 仓库，本轮未做任何 git 操作。
3. **publication-prospective 仍是结构性缺口**：第 18 面是 analysis-prospective（冻结先于标签访问、先下载偏差已披露），不能替代出版意义前瞻盲测/湿实验验证。
4. **GB1 修复需新标注 dev 位置/前瞻协议**（重复校准已证伪）；Cao/HEK 口径编辑决策、C1/C2 修复等 R6 遗留不变。
5. **venue/作者/许可人工项**不变；5.7pt 压缩版式投稿按 venue 模板重排时作废。
6. 人工目视抽查建议：PPT v3 导师页 7（GB1 代价面板）/页 11（弃权+架构梯）、组会 S6/S7/S10；论文新 §3.5e/§3.2f 的投影可读性（5.7pt 为压缩 preprint 口径）。

---

*执行记录：论文编辑全部纯插入（字节守卫证明）；数字零损失、headline 计数零改动；图/PPT 正文零触碰（只读引用+哈希守卫）；不连远端；原 3901 项保留+V2.6 补充 424 项=4325 项 0 失败、18 JSON 逐字节确定；HANDOVER R7 160 项 0 失败；release v12.8 1016 项三路径 0 diverge。*