# 组会 PPT v4 交付报告（顶刊配图重做）· 2026-12-03

## 1. 做了什么

用户反馈旧版"图太丑/不够多/不够好看/老旧/配色丑"。本版按 `plot-is-all-you-need`（图库参考 + Rendition 阶段）与 `scientific-figure-making`（house style）两个 skill **全部新画 12 张图**，重做 12 页组会 PPT：

- **PPT**：`deliverables/ppt/proxy_function_gap_group_meeting_v4_20261203.pptx`（12 页，每页恰 1 张大图，占版面 66.0% ≥ 65%）
- **构建脚本**：`deliverables/ppt/build_group_meeting_deck_v4_20261203.py`（图 + PPT 一体，可独立重跑；数据路径在文件开头）
- **图目录**：`deliverables/figures/slide_group_v4_20261203/`（每图 PNG + PDF + SVG 三件套，共 36 个图文件）
- **图 manifest**：`deliverables/figures/slide_group_v4_20261203/manifest.json`（每图 dpi、最小字号、全部图内文字、参考图 id、部件清单、渲染审计结论、冻结数字汇总）
- **样板册**：`deliverables/figures/slide_group_v4_20261203/contact_sheet_v4_20261203.png`（用 skill 的 `contact_sheet.py` 拼成，已 `open` 展示）
- **渲染 PDF**：`deliverables/ppt/group_deck_v4_render_20261203/proxy_function_gap_group_meeting_v4_20261203.pdf`
- **未修改任何旧版文件**（v3 脚本/PPT/图目录原样保留）。

每页契约：标题 ≤20 字（28pt 微软雅黑加粗）、介绍 ≤3 句且 ≤80 字（18pt、1.5 行距）、页码 18pt；形状 bbox 无重叠；图内文字 ≥16pt（1:1 物理尺寸嵌入，图内 pt 即投影 pt）。

## 2. House style 执行（取代旧 Okabe-Ito）

- 字体栈 `Arial / Helvetica / Microsoft YaHei / DejaVu Sans`（matplotlib 3.9 字体回退：西文 Arial、中文雅黑）；PPT 文字微软雅黑（含 `a:ea`）。
- 语义色：主方法蓝 `#0F4D92 / #3775BA`；增益绿带 `#DDF3DE / #AADCA9 / #8BCF8B`；对照/负面红粉 `#F6CFCB / #E9A6A1 / #B64342`；中性 `#CFCECE / #767676 / #4D4D4D`；金 `#FFD700` 仅封面标题细线与蛋白工程图标两点（sparingly）。
- 去顶/右边框、无框图例、显式轴限、柱黑边 1.5–2.5、数值直接标在柱尾/区间旁、`svg.fonttype=none`、`pdf.fonttype=42`；dpi 300，密集图（数据全景、主结果森林）600。
- 多面板统一字号/线宽/语义色；森林图用集中图例行；弃权芯片用 hatch `//` 保证灰度打印可分。
- 布局为手工 `add_axes` 精确控制（等效 tight_layout 的留白目标），由渲染审计兜底验证无拥挤。

## 3. 参考图选择与部件清单（Rendition）

| 页 | 图 | 参考（gallery id） | 借来的部件 |
|---|---|---|---|
| S02 问题 | 双面板 pred-vs-obs 散点 | `pred-vs-obs-model-grid` | 每面板圆角指标框、主角面板红框、红框突出选错点；配色换 house |
| S04 数据 | 16 面家族芯片 | `stacked-bars-two-part-rank` | 分类色块 + 黑边 + hatch print-safe |
| S06 主结果 | 16 行点区间森林 | `oa-tech-pone-0258309-f05` | 横向点区间阵列、显著深浅/空心编码、底部集中图例、细基准线 |
| S07 强基线 | 点阵 + 红/绿卡 | `oa-geo-hess-30-629-2026-f07` | 逐行对象点阵 + 状态色 |
| S08 外部 | 降序横条（绿带） | `ranked-bars-rose-ring` | 降序横条、柱尾标数、浅灰虚线引导、粗体轴标题；玫瑰环略去（仅 4 项） |
| S09 弃权 | 三阶段冲积图 | `alluvial-stages-outlined` | 黑描边竖条节点、半透明 S 形飘带、横向虚线刻度；节点直接标计数 |
| S10 机制 | 三面板相关散点 | `oa-bio-plos-pbio-3000391-f05` | 分面散点 + 拟合线 + 零线 + 统计框；确认绿/证伪红 |
| S01/03/05/11/12 | 封面/意义/方法/边界/逻辑链 | house style 自绘 | 三分支流程（蓝主/绿回退/灰弃权）、披露卡、蛇形流程 |

## 4. 数据口径（全部只读冻结源，零新 test 评价）

| 页 | 数据源 | 关键数字 |
|---|---|---|
| S02 问题 | `.pool_staging/prospective_firsteval_staging/results/scores_all.npz`（test  split，n=822）+ `summary.json`；mRNA 数字来自 `.pool_staging/v11_methods/study_level_summary.json` | CNN ρ=−0.128、前10%命中 6.0%、vs随机 −5.18%（p=0.119 不显著）；ridge ρ=+0.729、命中 34.9%；全体均值 173.6 / CNN 前10%均值 153.9 / ridge 前10%均值 435.2（冻结原始 label 的描述性均值）；mRNA −36.9%、ρ=−0.766 |
| S06 森林 | `deliverables/figures/v13/source_data/rgs_v3_2_abstain_summary.json`（rel%、CI、p）+ `v13_3_plot_data.json` fig1.b（random_regret 换算 CI 到 % 尺度，逐点断言一致） | 12/12 部署显著、7/12 ≥10%；16 行 rel% 与 CI 全部逐点核对 |
| S07 强基线 | `.pool_staging/gate_increment_staging/results/{summary,per_surface}.json` | 10/12 匹配 oracle；GB1 34.19 vs 3.42、代价 30.77pp（p=0.0008）；eTIS −24.06→+73.75；胜总回退 5/12、胜总代理 1/12 |
| S08 外部 | abstain summary + prospective summary | GBA1 29.78 / RAD51D 24.67 / TIE 新面 16.88 / GCK 错义 9.79，4/4 显著 |
| S09 弃权 | abstain summary 计数 | 16→12 部署+4 弃权→7 实质+5 显著<10%+2 正确拒绝+2 保守代价（4.20% / 8.65%） |
| S10 机制 | `.pool_staging/esm_scale_staging/results/predictability_{gba1,rad51d,gck_missense}.json` per_position | GBA1 ρ=0.380 p=0.0008 n=81；RAD51D ρ=0.313 p=0.028 n=49；GCK ρ=−0.027 p=0.824 n=66 |

**口径说明（如实披露）**：
1. **CI 不对称**：GB1（点 3.42%，CI 5.57–27.91%）与 eTIS（点 73.75%，CI 39.03–72.21%）的冻结 bootstrap 百分位 95% CI 不含点估计。这是冻结数据固有属性（`rgs_v3_1_scenario_gb1.json` 的 `fallback_minus_random` 原文如此），v13 官方图同口径；森林图脚注已注明"CI 为冻结 bootstrap 百分位区间（可不对称）；显著 = 区间排除 0 且 p<0.05"。未改动任何冻结数字。
2. **HEK v4 森林 CI**：v13 面板用旧面名 n50_hek293t_r1，v4 扩数据面的随机遗憾由冻结 `test_delta/test_rel_pct` 反推（R=6.4502），CI 换算同其余面。
3. **TIE 新面**为"分析前瞻"（协议 SHA-256 在任何 label 查看前冻结、首评、只评一次），**不是湿实验盲测**；图内与页面文字均标注"预注册后首评（分析前瞻）"。
4. **问题页散点为真实冻结逐候选数据**（prospective 测试集 CNN/ridge 分数 vs 实测 TIE），高亮集合 = 冻结 k_decile=83 的前 10%（边界无并列，已断言）；mRNA 稳定性无冻结逐候选数据，故以数字卡呈现，未用模拟数据冒充。S03 图标为几何示意（页面性质为应用场景说明，非数据图）。

## 5. 三轮校验（全过）

| 轮 | 脚本 | 检查数 | 结果 |
|---|---|---|---|
| R1 数字+契约 | `verify_group_meeting_deck_v4_round1_20261203.py` | 228 | 0 失败 |
| R2 版式+图规格+数字可溯源 | `verify_group_meeting_deck_v4_round2_20261203.py` | 398 | 0 失败 |
| R3 LibreOffice 渲染级 | `verify_group_meeting_deck_v4_round3_render_20261203.py` | 230 | 0 失败 |

- R1：独立重读冻结源重推全部 headline；森林 16 行 rel%/CI、强基线、外部、问题页、机制、逻辑链的每个关键数字字符串逐一在图内文字中命中；标题 ≤20 字、介绍 ≤80 字 ≤3 句、禁词。
- R2：每页恰 1 图、面积 66.0%、bbox 无重叠、标题 28pt/正文 18pt/雅黑（含 a:ea）/1.5 行距；PNG 尺寸与 dpi 达标、PDF/SVG 齐备；图 manifest 渲染审计（≥16pt、无互叠、不出界）；图内每个数字 token 可溯源到冻结数值集合（基因/数据集编号、日期、纯刻度除外）。
- R3：`FONTCONFIG_FILE` 指向雅黑别名配置渲染 PDF；12 页、雅黑真实渲染、每页 1 图 ≥65%、行 bbox 不互叠不越界、文字不压图、pptx 每行文字在 PDF 无丢字、标题/正文机器断言。
- 构建时另含逐图渲染审计（文字两两 bbox 交集 ≤2px、出界 ≤1px、最小字号 ≥16pt），12 图全过。
- 验证 JSON：`deliverables/ppt/group_deck_v4_20261203_round{1,2,3_render}_verification.json`。

## 6. 产物清单

```
deliverables/ppt/build_group_meeting_deck_v4_20261203.py
deliverables/ppt/proxy_function_gap_group_meeting_v4_20261203.pptx
deliverables/ppt/verify_group_meeting_deck_v4_round1_20261203.py
deliverables/ppt/verify_group_meeting_deck_v4_round2_20261203.py
deliverables/ppt/verify_group_meeting_deck_v4_round3_render_20261203.py
deliverables/ppt/group_deck_v4_20261203_round1_verification.json
deliverables/ppt/group_deck_v4_20261203_round2_verification.json
deliverables/ppt/group_deck_v4_20261203_round3_render_verification.json
deliverables/ppt/group_deck_v4_render_20261203/{fonts.conf, *.pdf}
deliverables/figures/slide_group_v4_20261203/slide{01..12}_*.{png,pdf,svg}
deliverables/figures/slide_group_v4_20261203/manifest.json
deliverables/figures/slide_group_v4_20261203/contact_sheet_v4_20261203.png
deliverables/reports/docs/GROUP_DECK_V4_20261203.md（本报告）
```

## 7. 遗留与说明

- 本环境模型不支持直接看图，审美核对以"参考卡片+源码部件清单 + 程序化渲染审计"完成；建议用户打开样板册/PPT 目检一轮，如需微调（如某页配色浓淡、卡片措辞）可回到 Rendition 再走一圈。
- 画图脚本集中在构建脚本内（12 个 `figXX_*` 函数），未拆成每图独立 .py；重跑 `python3 deliverables/ppt/build_group_meeting_deck_v4_20261203.py` 即可全套复现。
- PDF 导出时 matplotlib 对雅黑报 "MERG NOT subset" 警告（PDF 字体子集化提示），不影响渲染与文字完整性（R3 已验证无丢字）。
- 森林图 GB1/eTIS 的 CI 不含点估计为冻结数据口径（见 §4.1），如项目组日后统一 CI 口径，需先改冻结源再重跑本脚本。
- 临时参考图副本 `.v4_tmp_refs/` 与 `/tmp/v4ref_test.png` 已清理。