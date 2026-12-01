# 大组会汇报 PPT v2 交付报告（GROUP_MEETING_DECK_V2）· 2026-12-01

> 任务：在 v1 基础上升级故事，面向完全外行的大组会听众。新增核心叙事：退化代理「可复现地显著」其实是伪影（RBM20 12.94%→−2.41%）；方法升级为 RGS v3.1（dev 校准 + 退化检测）；主结果升级为 v13 的 16 表面（12 显著、9 显著且选对、最高 58.9%）；外部验证升级为 3 个 2026 新数据真实收益（29.8%/24.7%/9.8%）。
> 约束执行：全部新建文件，未修改 v1 任何产物（`build_group_meeting_deck_20261130.py`、v1 pptx 与校验件均未动），未触碰其他任务文件。

---

## 1. 产物清单

| 文件 | 说明 |
|---|---|
| `deliverables/ppt/build_group_meeting_deck_v2_20261201.py` | v2 构建脚本（python-pptx 1.0.2） |
| `deliverables/ppt/proxy_function_gap_group_meeting_v2_20261201.pptx` | 13 页成品（SHA-256 见 verification JSON） |
| `deliverables/ppt/verify_group_meeting_deck_v2_20261201.py` | 三轮静态校验脚本（46 项检查） |
| `deliverables/ppt/proxy_function_gap_group_meeting_v2_20261201_verification.json` | 三轮校验结果，all_pass=true |
| `deliverables/ppt/verify_group_meeting_deck_v2_render_20261201.py` | 渲染级校验脚本 |
| `deliverables/ppt/proxy_function_gap_group_meeting_v2_20261201_render_verification.json` | 渲染校验结果，all_pass=true |

## 2. 页面结构与逻辑链（13 页）

1. **封面**：RGS v3.1 一句话故事「先验证代理的高分区是否可信——包括它是否在『装样子』——再决定用它还是回退」+ 三个数字块（16 表面 / 9 面显著且选对 / 3 个新数据真实收益）。
2. **背景**：AI 设计生物序列（mRNA 疫苗、蛋白突变体、AAV 衣壳）+ 代理打分流程图。
3. **问题一**：平均预测准 ≠ 选得好；真实反例 mRNA 稳定性 −36.9%、HEK N50 −2.1%（研究级汇总）。
4. **问题二（新增专页）**：「可复现地显著」可能是伪影。退化代理分数近乎常数，挑中谁由平分排序规则决定；RBM20 剪接任务表面收益 12.94%（p≈0.05）、三个独立实现逐位一致，加 1e-12 扰动立刻塌缩到 −2.41%。落点：可复现 ≠ 真实。
5. **我们的问题**：什么时候该信任代理？trust/fallback 两分支 + 「还要识破装样子的代理」。
6. **方法 RGS v3.1 一页图**：① dev 校准 + 退化检测（最大平分组 ≥ 一半 → 退化）→ ② 门控（一方退化信任另一方；双方退化拒绝；都非退化走双条件：头部召回更高且遗憾更低）→ ③ 冻结测试一次评价。
7. **数据任务表**：16 表面按 6 个任务组呈现，2026 新数据行（GBA1 / RAD51D / GCK 错义 / RBM20，ESM2 表征）；注明 3 收益面 + 1 边界。
8. **主结果**：v13 `Figure1_rgs_v3_multisurface.png` + 12 显著、9 显著且选对；最高 GFP 58.9%、Ogden 47.4%、GBA1 29.8%、T-cell 22.8%。
9. **为什么有效**：v13 `Figure2_ablations_degeneracy.png` + 两个活性成分：校准纪律（偷看校准集 5/7→3/7）与退化鲁棒（RBM20 伪影→诚实零结果、RAD51D 修复 24.7%、GFP 恢复信任 58.9%）。
10. **理论证书**：v13 `Figure4_ctc_certificates.png` + CTC-Gate v2：每臂 α/2=0.05 校准、选中臂覆盖保证 0.9、机会损失 ≤0.1×全距；共享 12 面选对 10、ESM 6 面全信任非退化臂；证书针对 top-t 前缀而非 BoN 遗憾本身。
11. **外部验证**：v13 `Figure3_external.png` + 3 个 2026 新数据真实收益：GBA1 酶活 29.8%、RAD51D 抗药健身 24.7%、GCK 错义互作 9.8%（p 均 ≤0.0088，微小扰动逐位一致）。
12. **诚实边界**：三卡——GSE349290 正确拒绝（0.060 vs 0.217）；Cao 架构极限（最好 2.20% < 10% 实质门槛）；HEK 噪声地板（测试扩 64 倍至 16,384 条仍 5.84% 不显著，瓶颈是提案种子噪声 SE=0.308，不随样本量缩小）。
13. **总结**：五段证据链（平均准≠选得好 → 可复现≠真实 → RGS v3.1 → 9/16 显著且选对 → 新数据收益+诚实边界）+ 下一步（投稿顶会方法轨、扩大外部收益面与方差缩减、代码工具随论文发布）。

## 3. 关键数字与出处（全部独立重算核对）

| 数字 | 值 | 来源 |
|---|---|---|
| 表面数 / 显著 / 选对 / 显著且选对 | 16 / 12 / 10 / 9 | `v13/source_data/rgs_v3_1_summary.json` 逐行重算（与 S3_met=true 一致） |
| GFP / Ogden / GBA1 / T-cell r1 | 58.87→58.9 / 47.43→47.4 / 29.78→29.8 / 22.76→22.8% | 同上 rows |
| RBM20 伪影 | one-hot 12.9353→12.94%，p=0.04999；1e-12 扰动 −2.4102→−2.41% | `rbm20_splice_summary.json`（arms.onehot + contrasts + diagnostics.perturbation_table_raw_caliber） |
| RAD51D 修复 | 24.6738→24.7%，p=0.008798→0.0088，回退臂退化 | `rgs_v3_1_summary.json` rows[rad51d_esm] |
| GCK 错义 | 9.7859→9.8%，p=0.0004 | rows[gck_missense_esm] |
| 校准负对照 | 3/7（修复后 5/7） | `rgs_v1_flawed_summary.json`（3）+ `rgs_v1_1_summary.json`（5） |
| CTC v2 证书水平 | α/2=0.05、总 α=0.1 → 0.9 | `ctc_gate_v2_summary.json` |
| CTC 共享 12 面选对 10 | v1 七面 5（ctc_gate_v2_summary）+ v2 五面 5（ctc_v2_extended_summary family=v2_multisurface 逐行重算） | 两 JSON 合并重算 |
| CTC ESM 6/6 | esm_tie_robust + gck_missense_stabilized 共 6 行全部 trust 且 primary=esm（逐行重算） | `ctc_v2_extended_summary.json` |
| GSE349290 拒绝 | dev 召回 0.0602→0.060 vs 0.2169→0.217，gate_trusts=false | `gse349290_quasiprospective_summary.json` |
| Cao 架构极限 | EDL 2.2006→2.20% < 10% 门槛 | `p1c_architecture_cao_summary.json` |
| HEK v3 噪声地板 | 门控臂 5.8351→5.84% 不显著；测试 16,384 条（v1 256 条的 64 倍） | `hek_n50_v3_summary.json` |
| HEK 种子噪声 SE | 0.3081041→0.308 | `reports/docs/PAPER_V2_VERIFICATION_20261201_ROUND2.json` 检查项 r2_hek_se（论文团队从远端 npz 独立重算的记录） |
| mRNA 稳定性 / HEK 研究级反例 | −36.852→−36.9% / −2.130→−2.1% | `v13/source_data/study_level_summary.json`（n_studies=10） |

舍入规则与 v1 一致：按显示位数四舍五入后与 JSON 原值对照。

## 4. 硬要求落实

- 字体微软雅黑（latin + `a:ea` 双通道）；1.5 倍行距逐段校验；标题 28–54pt、正文/表格≥18pt 逐 run 校验。
- 配色仅 Okabe-Ito 六色 + 灰 #4D4D4D + 白（文字色与填充色双白名单）。
- 无重叠三层校验：静态 bbox 两两（容差 0.005in）+ 文本容量估算 + 渲染级真实字形行 bbox。
- 四张 v13 图（Figure1/2/4/3 分别在第 8/9/10/11 页）blob 哈希与源 PNG 一致、宽高比一致；图页文字主题关键词校验。
- 去防御性/审计性/AI 味：禁用词表（赋能/闭环/抓手/审计/防御/预注册/负对照/泄漏/颗粒度/组合拳/护城河/生态位/DRAFT/NOT_SUBMITTED）0 命中。RBM20 的「诚实零结果」、边界页的「克制就是正确决策」作为科学结论保留（任务明确要求诚实边界页）。

## 5. 复核记录（≥3 遍，换实现/换路径）

1. **静态三轮校验 × 3 遍复跑**（46 项：风格 8 + 几何 4 + 数字内容 34）：3 遍均 0 失败。首轮抓出 1 处真实缺陷并修复：第 8 页右栏 12 行超出文本框高度（合并首行）。数字检查含三处逐行重算：16 表面计数、CTC 10/12（两个 JSON 合并）、CTC ESM 6/6。
2. **渲染级校验（换路径：LibreOffice→PDF→PyMuPDF 真实字形）**：沿用 v1 定位的 fontconfig 修复（`FONTCONFIG_FILE=/tmp/fonts.conf` 索引 `~/Library/Fonts` 的 msyh.ttc + 微软雅黑别名），渲染使用 MicrosoftYaHei/Bold；13 页真实字形行 bbox 互叠 0、越界 0、四个图页文字压图 0；pptx 每行文字在 PDF 中完整出现（丢字 0）。
3. **数字对照（换实现）**：不读论文 md 现成数字，直接从 v13 source_data JSON 重算；HEK SE 无本地原始 JSON，采用论文 V2 核验记录中从远端 npz 独立重算的值（0.3081041630630721），出处已在报告与校验脚本中注明。

## 6. 遗留问题与注意事项

- **本机 LibreOffice 预览**仍需 `FONTCONFIG_FILE=/tmp/fonts.conf`（v1 报告第 5 节同一根因）；PowerPoint/WPS 打开正常。渲染预览件在 `/tmp/gm_v2_render/`（临时目录，未放入 deliverables）。
- **HEK SE=0.308 的本地证据链**：本地无逐种子 Δ 的原始 JSON，数值依赖论文 V2 团队的远端 npz 重算记录（PAPER_V2_VERIFICATION_20261201_ROUND2.json, r2_hek_se=PASS）。若需完全本地闭环，可 scp 该 npz 后重算（约 200 个配对 Δ，sd=4.357、SE=sd/√200）。
- **口径提示**：第 3 页 HEK −2.1% 为研究级汇总（裸代理），第 12 页 HEK 5.84% 为 v3 扩数据门控臂，两者口径不同、页面文案已区分；GCK 收益主张由错义-only ESM2 面（9.8%）承载，全池 4.20% 是门控保守代价，未作收益宣传。
- 13 页中第 4 页（RBM20 伪影）为 v2 新增叙事核心；若后续论文数字更新，重跑构建 + 三轮校验 + 渲染校验即可同步。
- 本任务纯本地产物，本地目录非 git 仓库，未做 git 操作；未 push、未提交密码/数据/权重。