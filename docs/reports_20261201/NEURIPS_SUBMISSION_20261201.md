# NeurIPS 投稿排版包 · 2026-12-01

> 任务：为方法轨论文 V2.4 定稿构建 NeurIPS 投稿排版包 `deliverables/paper/neurips_submission_20261201/`。
> 纪律执行：**全部数字与 V2.4 逐字一致，未改动任何数值**；V2.4 原文 md SHA-256 `c3abff73…d0a46` 三轮核验前后不变；作者/单位用官方匿名占位，未编造；未触碰其他任务文件；本地非 git，跳过 git；远端未使用（本地 tectonic 已满足，无需远端 LaTeX）。

---

## 1. 做了什么

### 1.1 LaTeX 路线判定（任务步骤 1）

- 本地 `which`：**tectonic 0.17.0**（`/opt/homebrew/bin/tectonic`）可用；无 pdflatex/xelatex/latexmk。实测最小编译通过（网络可拉取宏包），**走官方 LaTeX 路线**，无需 conda/pip 另装，也无需 matplotlib 模拟版式。
- 官方模板：从 `https://media.neurips.cc/Conferences/NeurIPS2025/Styles.zip` 下载并解压，取得 **`neurips_2025.sty`（2025-05-01 官方版）**，字节级核验与 zip 内原件一致。尝试 NeurIPS2026 同路径 Styles.zip 返回非 zip 文本（**2026 官方样式冻结时未发布**），故用 2025 官方样式，披露见 §5。
- 编译模式：`\usepackage{neurips_2025}` 默认**投稿模式**——匿名作者块（Anonymous Author(s)/Affiliation/Address/email 官方占位）+ 行号 + 页脚 "Submitted to 39th Conference on Neural Information Processing Systems (NeurIPS 2025). Do not distribute."。**作者占位即官方匿名块**，正式作者/单位/COI 为人工项，未编造。

### 1.2 正文转 LaTeX（任务步骤 2）

- 自写转换器 `_work/convert.py`：md→LaTeX，处理标题/粗斜体/行内数学/代码 span/表格/列表/引用编号/Unicode 数学符号/长 SHA 与路径断行。**数字逐字保留**（核验 R1 逐 token 对照）。
- 章节号（2.3b、3.1b、3.5c…）以字面形式保留在标题中，正文所有 "Section X" 交叉引用原样成立。
- 引用编号 **[1]–[29] 与 V2.4 完全一致**（手工 `thebibliography` 按原顺序 + natbib numbers 模式），新增三篇为 [30]–[32]。
- **主文 ≤9 页**：V2.4 全文约 12,966 词，官方 10pt Times 版式 9 页约容 5–6k 词，按顶会惯例将详细章节**全文逐字**移入附录 A，主文留精简指针段（指针段所用数字均逐字取自 V2.4）。分流清单见 §3。
- 图：主文嵌 **Figure 3**（v13.2 pdf，0.62\textwidth）；**Figure 1/2/4** 嵌附录 A；四件图文件与 `deliverables/figures/v13/` 源**字节一致**（R3 哈希核验）。图注逐字保留 V2.4 文本（含 Source 行）。
- 数学/表格：Table 1（17 面）与部署/弃权分区表（16 行）留主文；**Table 2（CTC 19 行证书）移附录 A**，主文 §3.3 首句相应改为 "Table 2 (Appendix A) reports…"（唯一一处措辞适配，披露见 §5）。宽表用 resizebox/longtable/tabularx 适配版心。

### 1.3 bib 与三篇新增正式引用

`references.tex`（编译用）+ `references.bib`（BibTeX 镜像），32 条：

| 编号 | 条目 | 核实状态 |
|---|---|---|
| [1]–[29] | V2.4 References 原序提取 | 卷期页码仅在确证处补充（Sample 2019 37:803–809、Ogden 2019 366:1139–1143、Lei 2018 113(523):1094–1111、Lin 2023 379:1123–1130、Olson 2014 24:2643–2651、Sarkisyan 2016 5:e16038、RAD51D Nat Commun 17:11324 取自 DATA_AVAILABILITY）；其余保持原文 "et al." 口径，**未编造作者/卷期** |
| [30] GABO | Yao, Zeng, Bastani, Gardner, Gee, Bastani. *Generative Adversarial Model-Based Optimization via Source Critic Regularization*. NeurIPS 2024 主轨, DOI 10.52202/079017-1397 | **已核实**：papers.nips.cc 官方 proceedings 页（题名/作者/DOI 逐字） |
| [31] T3PO-mRNA | *Full-length mRNA Design with Reward-Guided Masked Diffusion Model Fine-Tuning*. OpenReview KTCInSlPpL | 题名/出处经本地审计 + VGSC 文档确认；**作者/年份待人工补核**（OpenReview API 与网页均有浏览器反爬挑战，Semantic Scholar 限流/无命中，Crossref 无命中）——bib 中如实标注 pending，未编造 |
| [32] mRNAutilus | Patel, Tang, Kim, Zhang, Srijay, Lin, Shubham, Pi, Wu, Yao, Chatterjee. arXiv:2605.31296 (2026) | **已核实**：arXiv API 全作者列表 |

Related work 中 "(GABO, T3PO, mRNAutilus)" 处补 `\citep{yao2024gabo,t3po,patel2026mrnautilus}`（任务要求的正式引用补全）。[9][10][11][25][26][27] 在正文无引用点，但 `thebibliography` 全量列出，保持 V2.4 参考文献表完整。

### 1.4 supplementary（任务步骤 2 附录）

`supplementary.pdf`（23 页）= CTC 定理附录英文 §§1–13（**含 §11b RCPS 变体，p.10；§12b 交换性 C0–C3，p.12**）+ References + Artifact index + **Data Availability**（p.19，源自根目录 `DATA_AVAILABILITY.md` 全文）。中文导读块在英文 supplementary 中省略（披露见 §5）；全部英文证明、反例、表格、三遍验证记录、工件索引保留。关键内容抽查：Lemma 4.1 / Theorem 7.1 / Proposition 7.2 / 0.899207 / Bonferroni / C0 均在 PDF 文本中命中。

### 1.5 编译验证（任务步骤 2 末）

- `tectonic main.tex` / `tectonic supplementary.tex` 均成功；**两份日志零 Overfull hbox、零 Missing character、零 undefined citation**。
- 页数：**主文 9 页**（References 标题第 10 页起）；main.pdf 共 26 页（主文 1–9 / References 10–11 / 附录 A 12–26）；supplementary.pdf 23 页。
- 引用：PDF 中 [1]–[32] 编号齐全，无 `[?]`。
- 图：4 件以 Form XObject 嵌入 main.pdf（p.9 Fig3；p.24–26 Fig1/2/4），文件哈希与 v13.2 源一致。

## 2. 关键数字（三轮核验，0 失败）

| 项 | 值 |
|---|---|
| 主文页数 | **9**（≤9 达标；References/附录不计） |
| main.pdf 总页数 | 26（主文 9 + References 2 + 附录 A 15） |
| supplementary.pdf 页数 | 23（§11b p.10 / §12b p.12 / Data Availability p.19） |
| 参考文献 | 32 条（[1]–[29] 原序 + GABO/T3PO/mRNAutilus） |
| 图 | 4 件 v13.2 PDF，字节一致 |
| 溢出 | 0（两份 PDF） |
| 核验 | 三轮 × 16 项 = 48 项检查，**0 失败**；round1 复跑逐字节一致 |
| V2.4 原文 sha | `c3abff730fdcad200ea3b41a86a66f792e9dc61c5a1593b123008adf953d0a46`（未动） |
| main.pdf sha256 前 16 位 | `3bb456b319ced350` |
| supplementary.pdf sha256 前 16 位 | `a497b4f6c2e79dba` |

**三轮核验内容**（`_work/verify.py`，结果 `verification/verification_round{1,2,3}.json`）：

- **R1 数字保真**：V2.4 md（583 个数值 token）、CTC 附录 md（463）、DATA_AVAILABILITY（377）逐 token 在两份 PDF 提取文本中命中（归一化数学逗号空格/SHA 断行）；31 个 headline 字符串（12/12、13/17、10/17、11/13、10/12、6/6、0.9、29.78、24.67、9.79、73.75、58.87、47.43、22.76、20.53、8.65、4.20、31.50、32.72、5.82、11.92、14.83、0.9495、0.9700、19/19、9/18、15/18、0.8992、24.06、0.171 等）在主文 PDF 命中。
- **R2 结构**：主文 ≤9 页；无未解析引用；溢出 ≤2pt（实际 0）；4 图嵌入；图文件存在；[1]/[32] 编号存在；supp 含 11b/12b/Data Availability。
- **R3 反向溯源 + 来源守卫**：PDF 数值 token（剔除行号边栏 x1<105pt 与页脚）全部可溯源至三份 md/bib/tex/图内文本（NeurIPS 页脚年份 2025 白名单）；四图与 v13.2 源字节一致；sty 与官方 zip 原件字节一致；V2.4 md sha 未变。

## 3. 主文/附录分流清单（全文逐字移动，数字零改动）

**主文保留（逐字）**：Abstract（含 Keywords）、§1 Introduction（除四问审计段）、§1.1 Related work、§2.1–2.4、§2.5 定理陈述、§3.1 引言+Table 1+计数段+五条诚实限定+分区表+图例（footnotesize）、§3.3 引言+精简计数/P5 证伪/v2.1 段、§3.5 精简收益段、§5 限定指针、§6 复现指针、Figure 3。

**主文精简指针段（新 prose，数字均逐字取自 V2.4）**：§2.6/2.7 指针、§3.1b 指针（P1–P7 全中）、§3.2 指针、§3.3 精简段（10/12、11/13、6/6、0.8、0.250→0.552、Δt=1/3、P5 证伪 P=0.20/0.2655/0.49、≤0.0005、19/19、15/19、0.9495–0.9700、0.237/0.0795/0.167/0.768）、§3.3d/e 指针、§3.4 指针（5/7、4/7）、§3.5 边界指针、§3.5b 指针（3/3、2/3、31.50%、32.72%、9.79%→5.82%）、§3.5c 指针（−24.06%、−0.171、73.75%、0.0004）、§3.5d 指针（11.92%、0.0044、14.83%）、§3.6 指针、Figure 1 指针、§5 指针（16/17）、§6 指针。

**附录 A（逐字全文，原章节号保留）**：draft-status 版本注记、§1 四问审计段、§2.5 量词纪律段、§2.6、§2.7、§3.1b、§3.2、§3.3 计数/结构优势/分数秩全文 + **Table 2**、§3.3d（含 Ogden 交叉剖面表）、§3.3e、§3.4、§3.5 收益面全文 + 边界面全文、§3.5b（含规模消融表）、§3.5c、§3.5d（含插入表）、§3.6、§4 Discussion 全文、§5 Limitations 全文、§6 Reproducibility 全文、Figure 1/2/4 + 逐字图注。

## 4. 产物路径

| 产物 | 路径 |
|---|---|
| 排版包根目录 | `deliverables/paper/neurips_submission_20261201/` |
| 主文 PDF / tex | `deliverables/paper/neurips_submission_20261201/main.pdf` / `main.tex` |
| Supplementary PDF / tex | `deliverables/paper/neurips_submission_20261201/supplementary.pdf` / `supplementary.tex` |
| 官方样式 | `deliverables/paper/neurips_submission_20261201/neurips_2025.sty`（zip 原件 `_work/neurips_styles/`） |
| 参考文献 | `deliverables/paper/neurips_submission_20261201/references.tex` / `references.bib` |
| 生成体 | `body_main.tex` / `appendix_main.tex` / `body_supp.tex` / `data_availability.tex` |
| 图（字节一致副本） | `deliverables/paper/neurips_submission_20261201/figures/Figure{1..4}_*.pdf` |
| 转换器/构建/核验脚本 | `_work/convert.py` / `_work/build.sh` / `_work/verify.py` |
| 编译日志 | `_work/build_main.log` / `_work/build_supp.log` |
| 三轮核验 JSON | `deliverables/paper/neurips_submission_20261201/verification/verification_round{1,2,3}.json` |
| 包说明 | `deliverables/paper/neurips_submission_20261201/README.md` |
| 本报告 | `deliverables/reports/docs/NEURIPS_SUBMISSION_20261201.md` |

复现：`cd deliverables/paper/neurips_submission_20261201 && bash _work/build.sh && python3 _work/verify.py 1`（tectonic 0.17.0；首轮需网络拉取宏包，其后缓存）。

## 5. 编辑决策披露（非数字改动）

1. **章节分流**：为满足主文 ≤9 页，§3 详细子节与 §4/§5/§6 全文移入附录 A（逐字），主文留指针；这是版式决策，不是内容删改。五条诚实限定、分区表、Table 1、P5 证伪、v2.1 分数秩语义、弃权代价数字均保留在主文。
2. **唯一措辞适配**：§3.3 首句 "Table 2 reports" → "Table 2 (Appendix A) reports"（Table 2 移附录所致）。
3. **图注逐字**：V2.4 图注未描述 v13.2 新增的 Fig1 面板 d / Fig3 面板 e 小注；本包按纪律保留 V2.4 图注原文，未补写面板描述（图件本身为 v13.2 含新面板）。
4. **中文导读省略**：CTC 附录的中文导读块未进入英文 supplementary；其内容在 §11b/§12b 状态段与正文中均有英文对应。
5. **摘要长度**：V2.4 摘要 683 词，逐字保留（约占 1 页）；若 venue 限制摘要长度需人工决策缩写（数字不得改）。
6. **样式年份**：NeurIPS 2026 官方样式冻结时未发布，用 2025 官方样式（版式结构一致）；发布后替换 sty 重编译即可。
7. **Discussion 全文在附录**：主文无独立 Discussion 节（叙事由 Abstract/Intro/指针承载）；如需主文结论段可人工恢复精简版（转换器内已备 CONDENSED_DISCUSSION 文本）。
8. **未含 NeurIPS paper checklist**：投稿必需，属人工项（见 §6）。

## 6. 遗留问题（交主会话/人工）

1. **T3PO-mRNA [31] 作者/年份补核**：OpenReview KTCInSlPpL 反爬挑战未破；题名/出处已核实，bib 已如实标注 pending。与既有审计（P4_BASELINE_OOD_AUDIT、V10/V11 交付清单）的人工项一致。
2. **作者/单位/COI/许可/venue 确认**：当前为官方匿名投稿块；camera-ready 需 `[final]` 选项 + 真实作者信息（不得编造）。
3. **NeurIPS paper checklist**：投稿系统必需，本包未生成（需作者逐项声明）。
4. **NeurIPS 2026 样式**：发布后替换 `neurips_2025.sty` 并重跑 `build.sh` + 三轮核验。
5. **摘要长度**：683 词逐字保留；venue 若限长需人工缩写决策。
6. **git 收录 / release index 刷新**：本地非 git；本包新文件由主会话在远端仓库 `paper23-gates-v1` 统筹 add+commit，并在 release index v12.3 刷新时收录。
7. **真正前瞻盲测**仍是结构性缺口（继承 HANDOVER_20261201 R3），排版包不改变该科学状态。

## 7. 本报告的核验

本报告数字（页数/检查数/sha 前缀）取自 `verification/verification_round{1,2,3}.json` 与编译日志原文；三轮核验脚本复跑 round1 输出逐字节一致（确定性）。V2.4 原文、CTC 附录、DATA_AVAILABILITY、v13.2 图件、官方 sty 均只读引用，未修改。

**并行任务文件说明**：排版包目录内另有 `BROADER_IMPACT_STATEMENT.md`、`ETHICS_STATEMENT.md`、`NEURIPS_PAPER_CHECKLIST.md`、`REPRODUCIBILITY_STATEMENT.md`、`SUBMISSION_METADATA.md`（2026-12-01 15:36–15:42 由并行任务写入，**非本任务产物**）。本任务未读取、未修改、未删除这些文件；§6 第 3 项"checklist 未含"指本任务的 tex/PDF 交付件，目录中的 checklist md 由该并行任务负责。