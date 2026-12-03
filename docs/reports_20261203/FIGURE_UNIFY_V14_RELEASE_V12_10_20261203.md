# 图统一 v14 · 论文 V2.7 · NeurIPS V2.7 重建 · Release v12.10 交付报告（2026-12-03）

## 1. 任务与纪律

本轮把论文/NeurIPS 包的主图引用从 `deliverables/figures/v13/` 统一切换到 `deliverables/figures/v14/`（顶刊 house style，取代旧 Okabe-Ito 配色），并把已交付的 v14 全套图、slide_group_v4/slide_full_v4 幻灯片图、两版 PPT v4 全套补入 release index（v12.9 未收录它们，是本轮 diverge 根因）。

**硬纪律（全部执行）**：
- **科学数字零改动**：论文 md 除 §7 图注块重写外全部为纯插入；caption 数字全部⊆V2.6 冻结稿数字集合；headline 计数（12/12、7/12、13/17、10/17、11/17、11/13、10/12、13/19）正文逐字不变。
- **v13/v14 图文件与 PPT 正文只读**：v13 十五个图件哈希对 release v12.9 逐位一致（V2.7 补充核验 R2 守卫）；v14 二十个图件哈希对 `figure_manifest_v14.json` 逐位一致；两版 PPT v4 pptx 未触碰（仅收录）。
- 不连远端、不做 git 操作（本地非 git 仓库）。

## 2. 论文 V2.7（V2_2 文件原地更新）

`deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md/.pdf`（文件名/版本号保持 2.2）：

- **§7 Figure captions**：五图 Source 路径切 `deliverables/figures/v14/`（v14 house-style update, same-name delivery）；caption 文字同步 v14 面板结构——**Figure 1 五面板 a–e**（a 门控示意/b 17 面森林/c 版本计数/**d 新 alluvial 部署流向 16=12+4=7+5+2+2**/e 排序分区双数字标题）；**Figure 2 面板重排**（a 校准卫生 3/7→5/7、b 退化四案例、c 覆盖分解、d 信号消融）；**Figure 3 a–f**（**f 新 analysis-prospective 面 16.88% p=0.0004 vs CNN −5.18% ns，携带 analysis-prospective≠publication-prospective/非盲披露**）；**Figure 4 a–d**（**a 散点扩 20 点：19 证书行含 eTIS 1500/1348 + 新面 828/545**、b 13 共享面计数+P5 证伪、c 研究级关联 n=10 ρ=0.927 p=0.00013、d 证书语义示意）；**Figure 5 caption 新增**（12 部署面双系列森林、5/12 胜总回退、10/12 oracle 匹配、GB1 +1.053 [+0.460,+1.457] p=0.0008/30.77pp/34.19% vs 3.42% + 重复 split 0/20、4/5、0/25 诊断、eTIS −559.678 拒有害、0/12 结构性、oracle 上界不可部署、回顾性非盲）。
- **§6 Reproducibility**：纯插入 v14 图目录 + `figure_manifest_v14.json` 指针 + V2.7 补充核验 JSON 指针。
- **头部 Draft status**：纯插入 V2.7 批次句（2026-12-03，version label unchanged，zero numeric changes）。
- **新 SHA-256**：md `2c8d75aed786a3a5fc674290e15c51c0f729c11323dbef4b42366b76e9a68300`；PDF `4b2371cc8fea069d3df6188f3d84f7a3479fba51b60e3de23b89340dc094c2d4`（旧 V2.6 `90b622bc…`/`d878cc43…` 作历史）。
- **PDF 版式**：渲染器参数未动（5.7pt/wrap138/行高 0.98）；重渲染后**总 10 页、References 标题与五图 caption 均在第 9 页（主文≤9）、右缘溢出 0**。

### 2.1 三轮核验（原 4325 保留 + V2.7 补充 253 = 4578，0 失败）

- **原 4325 项保留重跑**（6 脚本×3 轮，18 个 JSON 刷新）：V2.2 1578（434+584+560）、MBO 131（53+37+41）、V2.3 469（97+254+118）、V2.4 902（254+512+136）、V2.5 821（170+544+107）、V2.6 424（174+171+79），**全部 0 失败**。
- **受控适配（检查数不变，先例=R5 checklist SHA pin 适配）**：v22/v23/v24/v26 四套脚本原钉死「captions 与 V2.1 逐字一致/纯插入守卫/v13 路径」，与本轮图注切换冲突。适配方式：新增 `.pool_staging/paper_v22_staging/v27_legacy.py`，把 §7 图注块回退到冻结 pre-V2.7 快照（`paper_pre_v2_7_snapshot.md`，SHA=90b622bc…）后供旧守卫比对——**除图注块外一切守卫语义与检查数不变**；v22 图路径检查改钉 v14（8 项）、fig3 eTIS 面板字母 (d)→(e)（1 项，面板结构真实变化）。
- **V2.7 补充三轮**（`verify_paper_v27_supplement.py`，`PAPER_V2_7_SUPPLEMENT_VERIFICATION_20261203_ROUND{1,2,3}.json`）：**R1 128 项**（五图×4 格式存在/SHA/bytes↔figure_manifest_v14、Source 路径、面板字母↔v14_plot_data（fig1 b–e、fig3 a–f、fig4a 20 点、828/545 与 1500/1348↔冻结 ctc_audit）、alluvial 计数↔abstain summary 独立重推、Fig5 计数↔gate_increment aggregates、caption 数字⊆V2.6 冻结稿）+ **R2 69 项**（GB1/eTIS/prospective/GB1 重复 split/scale/study/P5 全部 caption 数字从冻结 staging JSON 独立重算；纯编辑字节守卫：非插入编辑仅限 §7 图注块、回退后对 V2.5 快照纯插入、受保护节字节一致、headline 计数非减；v13 15 图件↔release v12.9 哈希）+ **R3 56 项**（PDF 10 页/主文≤9/Fig4 caption≤9/Fig5 caption 渲染/溢出 0；md+pdf+manifest+plot_data+5 图 PDF 三路径哈希；18 个保留 JSON 求和 4325；披露守卫）= **253 项 0 失败**。

## 3. NeurIPS 包 V2.7 重建

`deliverables/paper/neurips_submission_20261201/`：

- `figures/` 换 **v14 五图**（Figure1–4 同名替换 + **Figure5_gate_increment.pdf 首次入包**），与 v14 源字节一致。
- `_work/convert.py`：五图 LaTeX caption 同步 v14 面板描述（数字逐字来自 md）、附录标题改 "7. Figure captions (Figures 1-5)"、主文指针句改 "Figures 1--5 (Appendix A)"、附录导语改 Figures 1--5。
- tectonic 0.17.0 重编译：**主文 9 页**（References 第 10 页起）/References 10–11/附录 A 12–34，**main.pdf 共 34 页**、supplementary.pdf 23 页、**0 overfull hbox**、5 图嵌入、0 未解析引用。
- `_work/verify.py`：PAPER_SHA pin 2c8d75ae…、FIGSRC v14、五图检查；**三轮 16×3 项 0 失败**（verification_round{1,2,3}.json 刷新）。
- checklist/声明 5 件 + README：V2.7 批次措辞 + 新 md/pdf SHA pin + v14 图指针 + release v12.10 引用（1189 产物/3567 哈希检查）+ 核验计数 4578=4325+253。
- `.pool_staging/neurips_checklist_staging/verify_neurips_checklist.py`：SHA pin/release 引用 v12.9→v12.10、auth 源补 FIGURES_V14/GROUP_DECK_V4/FULL_DECK_V4/FIGURE_UNIFY 报告与 v12.10 索引；**检查数 529 不变，三轮重跑 282+65+182=529 项 0 失败**（NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND{1,2,3}.json 刷新，复跑逐字节一致）。指针集口径：checklist 图证据指针用 v14 全套 glob（`Figure{1..5}_*.{pdf,png,svg}`），SUBMISSION_METADATA 保留 **v13 历史 glob 只读指针**（`deliverables/figures/v13/Figure{1..4}_*.{pdf,png,svg}`，12 文件仍在 v12.3 哈希复核population内）——v13→v14 切换不减少历史哈希守卫，529 计数与 V2.6 时点逐位一致。

## 4. HANDOVER R8（原地更新）

`HANDOVER_20261201.md`：标题/用途段改 R8；新增 R8 增补段与 §1d 记录；§1 状态表新增 **v14 主图（最新）/NeurIPS 包 V2.7/PPT 导师 v4（14 页）/组会 v4（12 页）/release v12.10** 行，v13.3、PPT v3、release v12.8/v12.9 降为历史；§3.6 核验表更新（4578、v14 837+488、PPT v4 856/830、NeurIPS 16×3+529、v12.10）；§4 本地工具补 v14 构建/核验（round2 会原位重建、日常只读跑 round1/3）、NeurIPS 重建、v27_legacy 适配说明；§5 勾销 NeurIPS SHA pin 遗留、release 刷新至 v12.10；§6 新增 R8 坑（v14 唯一主图口径/caption 守卫适配纪律/V2.7 编辑边界/Figure5 入包/PPT v4 示意页标注/release 收录权威）；§7 建议更新；§8 新增 R8 核验段。**PPT v4（组会 12/导师 14）为当前展示口径**，v3 降历史；科学数字与披露纪律全部继承。

R8 数字复核：`.pool_staging/handover_staging/verify_handover_r8.py` 三轮（R1 76 项声明值↔冻结件、R2 38 项独立重算+字节守卫、R3 25 项三路径哈希+披露守卫+索引/checklist 一致性）= **139 项 0 失败**，结果 `HANDOVER_R8_VERIFICATION_20261203_ROUND{1,2,3}.json`（确定性输出，对最终索引复跑逐字节一致）。

## 5. Release index v12.10

`deliverables/paper/release_index_v12_10.json` + `release_index_v12_10_verification.json`（构建/核验脚本 `build_release_index_v12_10.py`/`verify_release_index_v12_10.py`）：

- **1189 项产物** = v12.9 全部 1021 项重哈希（合法 diverge 修复：论文 V2.7 md/pdf、18 个保留核验 JSON、4 个受控适配核验脚本、NeurIPS 包 V2.7 重建全套（含新 Figure5 副本）、checklist/声明 5 件+README、verify_neurips_checklist.py、NEURIPS_CHECKLIST_VERIFICATION 三轮 JSON、HANDOVER R8）+ **新增 168 件**：
  - v14 全套 **29**（5 图×4 格式 20 + style/build/verify×3 脚本 + plot_data + source/figure manifest + FIGURES_V14 报告）；
  - slide_group_v4 图 **38**（12 图×3 格式 + manifest + 样板册）；
  - slide_full_v4 图 **49**（14 图×3 格式 + manifest + plot_data + 样板册 + 4 样例对照）；
  - 两版 PPT v4 全套 **36**（pptx×2、build×2、verify×6、核验 JSON×6、渲染证据 18（fonts.conf×2+PDF×2+逐页 PNG×14）、报告×2）；
  - V2.7 补充核验 **6**（pre-V2.7 快照 + v27_legacy.py + 脚本 + 3 JSON）；
  - HANDOVER R8 核验 **4**（脚本 + 3 JSON）；
  - v12.9 lineage **2** + v12.10 构建/核验脚本 + 本报告 **3**。
- **hashlib/shasum/openssl 三路径独立核验 1189×3=3567 项 + 跨轮一致 1189 项，0 diverge、0 失败**；v12–v12.9 保留作历史 lineage。
- 科学数字零改动（论文数字以 V2.7 md 2c8d75ae… 为权威，与 V2.6 90b622bc… 仅图注/指针差异）；staging 重型 npz/原始数据/派生帧不收录（继承口径）。

## 6. 产物清单（本轮新增/刷新）

```
deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md/.pdf          （V2.7）
deliverables/paper/neurips_submission_20261201/                      （V2.7 重建全套）
deliverables/paper/release_index_v12_10.json + _verification.json
deliverables/paper/build_release_index_v12_10.py + verify_release_index_v12_10.py
deliverables/reports/docs/PAPER_V2_7_SUPPLEMENT_VERIFICATION_20261203_ROUND{1,2,3}.json
deliverables/reports/docs/HANDOVER_R8_VERIFICATION_20261203_ROUND{1,2,3}.json
deliverables/reports/docs/NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND{1,2,3}.json （刷新）
deliverables/reports/docs/PAPER_V2_{2,2_MBO,3,4,5,6}_*_ROUND{1,2,3}.json            （18 个刷新）
deliverables/reports/docs/FIGURE_UNIFY_V14_RELEASE_V12_10_20261203.md（本报告）
.pool_staging/paper_v22_staging/{paper_pre_v2_7_snapshot.md, v27_legacy.py, verify_paper_v27_supplement.py}
.pool_staging/paper_v22_staging/verify_paper_v2{2,3,4,6}*.py          （受控适配）
.pool_staging/neurips_checklist_staging/verify_neurips_checklist.py   （V2.7 pin）
.pool_staging/handover_staging/verify_handover_r8.py
HANDOVER_20261201.md                                                  （R8 原地）
```

只读收录（未改动）：`deliverables/figures/v14/` 全套、`deliverables/figures/slide_{group,full}_v4_20261203/`、两版 PPT v4 pptx/构建/校验/渲染证据、FIGURES_V14/GROUP_DECK_V4/FULL_DECK_V4 报告。

## 7. 遗留与说明

1. **git 收录与推送**（主会话统筹）：R7/R8 全部本地产物待 commit+push；远端 prospective 4 文件 + GB1 6 文件仍 add 未 commit；HEAD 口径仍 `62ed9a0`。
2. **人工目视抽查**：v14 Fig1d alluvial、Fig3f 金色新面框、Fig5 GB1 红注记；PPT v4 样板册（程序化审计已过，审美确认留用户）。
3. **publication-prospective 结构性缺口**不变（analysis-prospective 首评不能替代）；作者/许可/venue 人工项不变。
4. v14 `verify_v14_round2.py` 为确定性重建校验（会原位重写 23 交付文件），本轮只读核验未运行它；v14 三轮计数（837/重建/488）引自 FIGURES_V14 报告口径。
5. R7 时点核验（HANDOVER_R7/PAPER_V2_6 对 V2.6 稿的 SHA pin）作历史保留；本轮对 V2.7 稿的权威核验为 4325 保留重跑 + 253 补充。
6. 导师 PPT v4 的 S02 问题散点/S09 秩线为图内标注「示意」（manifest schematic:true），引用不得当作实测数据图（继承 deck 报告披露）。