# 大组会汇报 PPT v2.1 交付报告（GROUP_MEETING_DECK_V2_1）· 2026-12-01

> 任务：在 v2 基础上升级至 v13.1 证据。主结果换 v13.1 Figure1（17 面、10 显著且选对、最高 eTIS fallback 73.75% / GFP 58.9%）；外部页换 v13.1 Figure3（三收益面 + 35M 配对点 + eTIS 拒绝面板）；CTC 页换 v13.1 Figure4（11/13、0.9 证书）；**新增高潮页「收益可预测」**（q4 覆盖预测 GBA1 ρ=0.380 p=0.0008——机制解释推出新预测并被验证）；边界页加 eTIS 负迁移（50nt 窗口盲区，门控正确拒绝）；方法页保持 RGS v3.1。
> 约束执行：全部新建文件，未修改 v1/v2 任何产物，未触碰其他任务文件。
> 图件说明：v13.1 按上游决策**覆盖同名交付文件**（`deliverables/figures/v13/Figure{1,3,4}_*`），Figure2 字节不变；本 deck 直接引用该目录当前文件，哈希校验以当前冻结件为准。

---

## 1. 产物清单

| 文件 | 说明 |
|---|---|
| `deliverables/ppt/build_group_meeting_deck_v2_1_20261201.py` | v2.1 构建脚本 |
| `deliverables/ppt/proxy_function_gap_group_meeting_v2_1_20261201.pptx` | 14 页成品（SHA-256 见 verification JSON） |
| `deliverables/ppt/verify_group_meeting_deck_v2_1_20261201.py` | 三轮静态校验脚本（58 项检查） |
| `deliverables/ppt/proxy_function_gap_group_meeting_v2_1_20261201_verification.json` | 三轮校验结果，all_pass=true |
| `deliverables/ppt/verify_group_meeting_deck_v2_1_render_20261201.py` | 渲染级校验脚本 |
| `deliverables/ppt/proxy_function_gap_group_meeting_v2_1_20261201_render_verification.json` | 渲染校验结果，all_pass=true |

## 2. 页面结构与逻辑链（14 页）

1. **封面**：RGS v3.1 一句话故事 + 数字块（17 表面 / 10 面显著且选对 / 收益与失效可预测）。
2. **背景**：AI 设计生物序列 + 代理打分流程图。
3. **问题一**：平均准 ≠ 选得好（mRNA 稳定性 −36.9%、HEK −2.1%）。
4. **问题二**：「可复现地显著」可能是伪影（RBM20 12.94%→−2.41%，1e-12 扰动）。
5. **我们的问题**：何时信任代理（trust/fallback）。
6. **方法 RGS v3.1**（保持 v2 一页图）：dev 校准 + 退化检测 → 门控 → 冻结 test 一次评价。
7. **数据任务表**：17 面（新增「2026 准前瞻 eTIS（GSE324577）/ 翻译起始效率 TIE」行）；注明 2026 新数据 5 个 = 3 收益面 + RBM20 边界 + eTIS 负迁移边界。
8. **主结果（v13.1 Figure1）**：13 显著、10 显著且选对；最高 eTIS 回退臂 73.75%、GFP 58.9%、Ogden 47.4%、GBA1 29.8%；点明 eTIS 是回退臂的胜利（门控拒绝负迁移代理）。
9. **为什么有效（Figure2 不变）**：校准纪律（5/7→3/7）+ 退化鲁棒（RBM20 诚实零结果、RAD51D 24.7%、GFP 58.9%）。
10. **CTC 证书（v13.1 Figure4）**：α/2=0.05、0.9 覆盖保证、机会损失 ≤0.1×全距；共享 13 面选对 11、ESM 6/6、eTIS 证书同样正确拒绝；证书针对 top-t 前缀。
11. **外部验证（v13.1 Figure3）**：三收益面 29.8/24.7/9.8%；35M 配对消融 2/3 面提升（31.5/32.7%）、GCK 下降但仍显著、配对差异不显著→不主张更大必然更好；面板 e eTIS 负迁移门控拒绝。
12. **收益可预测（新增高潮页）**：机制（进化覆盖）→ 推出预测（覆盖好的位置放大收益更大）→ 先写预测再检验：GBA1 ρ=0.380 p=0.0008（81 位置、万次置换）、RAD51D ρ=0.313 p=0.028 同获确认；GCK 覆盖无预测力、放大确实没帮上忙——预测的边界同样清楚。落点：「能解释 → 能预测 → 被验证：这是机制，不只是方法。」
13. **诚实边界（四卡）**：GSE349290 正确拒绝（0.060 vs 0.217）；Cao 架构极限（2.20%<10%）；HEK 噪声地板（扩 64 倍仍 5.84%，SE=0.308）；**eTIS 负迁移**（CNN 只看上游 50nt、信号在下游 17nt、代理 −24.06%、门控正确拒绝、回退 73.75%）。
14. **总结**：证据链 chips（平均准≠选得好 → 可复现≠真实 → RGS v3.1 → 10/17 显著且选对 → 收益·失效皆可预测）+ 下一步（投稿顶会方法轨等）。

## 3. 关键数字与出处（全部独立重算核对）

| 数字 | 值 | 来源 |
|---|---|---|
| 17 面计数 | 13 显著 / 11 选对 / 10 显著且选对 | `v13/source_data/rgs_v3_1_summary.json` 16 行（12/10/9）+ `etis_summary.json`（显著且选对）逐行重算 |
| eTIS 回退收益 / p | 73.7474→73.75% / 0.0004 | `etis_summary.json` arms.rgs + contrasts.rgs_minus_random |
| eTIS 代理负迁移 | −24.0625→−24.06%，p=0.064 n.s. | 同上 blind_frozen_bon |
| eTIS dev 召回 | 0.0449→0.045 vs 0.1346→0.135，拒绝先于 test 记录 | `etis_summary.json` gate |
| eTIS 机制 | CNN 仅上游 50nt 窗口；信号含下游 17nt；η²(suffix30)=0.972 | `etis_frozen_protocol.json`（q3 机制陈述，冻结于计算前） |
| eTIS CTC | t_p=1500 > t_f=1348 → 拒绝 | `etis_ctc_audit.json` |
| GFP / Ogden / GBA1 | 58.87→58.9 / 47.43→47.4 / 29.78→29.8% | `rgs_v3_1_summary.json` rows |
| CTC 11/13 | v1 七面 5（ctc_gate_v2_summary）+ v2 五面 5（ctc_v2_extended_summary 逐行）+ eTIS 1（拒绝且回退更优） | 三 JSON 合并重算 |
| CTC ESM 6/6、0.9 证书 | α/2=0.05、α=0.1 | `ctc_v2_extended_summary.json` + `ctc_gate_v2_summary.json` |
| 35M 消融 | GBA1 31.5020→31.5、RAD51D 32.7245→32.7、GCK 5.8154（下降仍显著）；配对 p=0.335/0.386/0.076 均 n.s. | `esm_scale_summary.json` rows |
| **q4 覆盖预测（高潮页）** | GBA1 ρ=0.380011→0.380，置换 p=0.00079992→0.0008，81 位置、10000 次置换、预注册正向确认 | `.pool_staging/esm_scale_staging/results/predictability_gba1.json` |
| q4 RAD51D / GCK | ρ=0.31347→0.313 p=0.028 确认；GCK ρ=−0.027 p=0.824 无预测力 | 同目录 predictability_rad51d/gck_missense.json |
| RBM20 伪影 | 12.9353→12.94%（p=0.04999）→ 1e-12 扰动 −2.4102→−2.41% | `rbm20_splice_summary.json` |
| 校准负对照 | 3/7（修复 5/7） | `rgs_v1_flawed_summary.json` + `rgs_v1_1_summary.json` |
| GSE349290 / Cao / HEK | 0.060 vs 0.217 拒绝；EDL 2.20%<10%；5.84% n.s.、64 倍、SE=0.308 | 对应冻结 JSON；SE 取 `PAPER_V2_VERIFICATION_20261201_ROUND2.json` r2_hek_se（0.3081041，远端 npz 独立重算记录） |
| 旧反例 | −36.9% / −2.1% | `study_level_summary.json` |

## 4. 硬要求落实（继承 v1/v2）

- 微软雅黑（latin + `a:ea` 双通道）；1.5 倍行距逐段；标题 28–54pt、正文/表格≥18pt 逐 run。
- Okabe-Ito 六色 + 灰 #4D4D4D + 白（文字/填充双白名单）。
- 无重叠三层：静态 bbox（容差 0.005in）+ 文本容量估算 + 渲染级真实字形行 bbox。
- 四图（第 8/9/10/11 页 = Figure1/2/4/3）blob 哈希与当前冻结 PNG 一致、宽高比一致（v13.1 新宽高比已重量测：Fig1 0.8405、Fig3 0.8883，版面相应重排）。
- 禁用词表 0 命中；首轮曾混入「预注册」（高潮页），已改为外行表述「先写预测，再检验」。

## 5. 复核记录（≥3 遍，换实现/换路径）

1. **静态三轮校验 × 3 遍复跑**（58 项：风格 8 + 几何 4 + 数字内容 46）：3 遍均 0 失败。首轮抓出 4 处真实缺陷并修复：禁用词「预注册」1 处；第 10/11/12 页文本超框 3 处（删空行/删冗余行）。数字检查含四处逐行重算：17 面计数（16+eTIS）、CTC 11/13（三 JSON 合并）、ESM 6/6、35M 配对 p 全 n.s.。
2. **渲染级校验（LibreOffice→PDF→PyMuPDF 真实字形）**：沿用 FONTCONFIG_FILE 修复（索引 ~/Library/Fonts 的 msyh.ttc），渲染使用 MicrosoftYaHei/Bold；14 页行 bbox 互叠 0、越界 0、四个图页文字压图 0；pptx 每行文字在 PDF 完整出现（丢字 0）。
3. **数字对照（换实现）**：不读论文 md 现成数字，直接从冻结 JSON 重算；q4 高潮页数字取自 `.pool_staging/esm_scale_staging/results/` 只读副本（上游 v13.1 报告指明该 staging 已入 source_data 体系，本地齐全无需 scp）；eTIS 50nt/17nt/η² 机制数字直接对冻结协议文本核验。

## 6. 遗留问题与注意事项

- **eTIS CI 披露**：上游 v13.1 报告披露 eTIS 冻结百分位簇 bootstrap CI 不含点估计（73.75 > 上界 72.21，小簇偏态，与 GB1 先例同性质），图上原样绘制。本 deck 只引用点估计 73.75% 与 p=0.0004（显著性由 CI(Δ) 全负判定，不受 rel 轴 rescale 偏态影响），未展示该 CI；若听众追问区间，按上游报告口径回答。
- **eTIS 证书近平凡**：选臂证书 t/n_test=0.968（前缀几乎全池），deck 未主张其信息量，只主张「正确拒绝」；限定沿用上游口径。
- **35M 主张边界**：deck 明确「配对差异不显著→不主张更大必然更好」，GCK 下降如实呈现；8M 为 headline、35M 为配对消融（非盲测）的口径由图内披露承载。
- **HEK SE=0.308** 仍依赖论文 V2 核验记录的远端 npz 重算值（本地无逐种子原始 JSON）。
- 本机 LibreOffice 预览需 `FONTCONFIG_FILE=/tmp/fonts.conf`；渲染预览件在 `/tmp/gm_v21_render/`（临时目录）。
- 本任务纯本地产物，本地目录非 git 仓库，未做 git 操作；未 push、未提交密码/数据/权重。