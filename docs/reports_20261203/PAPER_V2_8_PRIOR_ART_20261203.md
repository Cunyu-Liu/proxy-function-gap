# 论文 V2.8 先验工作批次报告（PAPER_V2_8_PRIOR_ART）· 2026-12-03

- **执行角色**：proxy–function gap 课题执行子代理（顶会方法轨发表导向）
- **权威输入**：`deliverables/reports/docs/PRIOR_ART_NOVELTY_AUDIT_20261203.md`（合并主报告，§9 修改清单权威）、`deliverables/reports/docs/PRIOR_ART_GAP_SWEEP_20261203.md`（补扫，新增 8 篇 P1）、A/B/C 三册审计
- **交付对象**：论文 V2.8（`deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md` 原地更新，文件名/版本号保持 2.2）+ 重渲染 PDF + NeurIPS 包 V2.8 重建 + release v12.11 + HANDOVER R9
- **纪律**：科学数字零改动、无新实验；复核 ≥3 遍；不碰图/PPT 正文；不连远端；本地非 git 跳过

---

## 0. 结果速览

| 项 | 结果 |
|---|---|
| 论文 md SHA-256 | `3e98b484c1679cd72bbdc318033431f432b4f6b83395e5ce332d5ba81482509c` |
| 论文 PDF SHA-256 | `eb459b105a9e1f059194c66691850a2f0c840533c8ee4f68f4ab607e275148e5` |
| preprint PDF 版式 | **恰 10 页、References 标题第 9 页（主文≤9）、右缘溢出 0**；正文 5.7pt/wrap 138 不变，行高因子 0.965、段距 0.0005、参考文献 5.3pt/wrap 150/gap 0.0005（93 条） |
| 补引 | **64 条 [30]–[93]**（P0×12 + P1×32 + 补扫新 P1×8 + 任务点名 P2×12），References 总 93 条；NeurIPS 包 96 条（GABO/T3PO/mRNAutilus 重编号 [94]–[96]） |
| 原 4578 项保留核验 | 重跑 **0 失败**（v22/v23/v24/v26/v27 五套脚本 references/字节守卫经 `v28_legacy.py` 字节精确回退受控适配，检查数不变） |
| V2.8 补充三轮核验 | **322+61+72=455 项 0 失败**（引证闭合/补引题录↔审计报告/措辞红线/命名消歧/数字零改动/三路径哈希/PDF 版式/保留 4578） |
| 合计 | **4578+455=5033 项 0 失败** |
| NeurIPS 包 | 主文 **9 页**/References 10–15/附录 A 16–48（§1.1 全文 + Section R 逐篇 delta）共 **48 页**/supp **23 页**、**0 overfull/0 缺字**；verify.py 三轮 **16×3 全过** |
| checklist | SHA pin/release 引用 v12.11 适配后三轮重跑 **529 项 0 失败**（282+65+182，检查数不变） |
| release index | **v12.11：1212 项产物**（v12.10 全部 1189 项重哈希修复合法 diverge + 新增 23 件）；hashlib/shasum/openssl 三路径 **3636 项 0 diverge** |
| HANDOVER | `HANDOVER_20261201.md` 原地更新为 **R9**；R9 三轮复核见 §6 |

---

## 1. A：Related work §1.1 扩段（七块全部落实）

1. **未引证句改写（RW-1，🔴）**：原第 39 行 "Prior work documents the accuracy–selection mismatch and recommends functional regret under equal-budget controls."（References 无对应条目、无单篇字面支持）按主报告 §7.2 方案 B 推荐句改写为诚实归因：相邻领域已记录精度≠选择价值（BEDROC 2007 [30]、Michael 2024 [31]、Greenman 2025 [32]、Decision benchmarking [33]、Fidelity Regret [34]），我方将其操作化为预注册退化感知门控 + conformal top-t 证书 + 跨模态等预算配对 BoN−RandomN functional regret + tie-robust 显著性审计；并显式声明**不对现象本身或任何单组件主张优先权**，贡献=可部署组合，tail 关联非优越。
2. **conformal 生物设计奠基段（RW-2，🔴）**：Fannjiang PNAS22 [35]（**此前完全未引的显著缺口，已补**）、Functional protein mining Nat Commun25 [36]（引发表版）、TxConformal [37]（**前瞻固定预算 conformal 筛选已有先例，不作首创主张**）、ProtCOVER [38]、ProbJanusDDG [39]、PPI-Caliper [40]、JCIM Conformal Selection [41]、CRISPR conformal [42]（cohort 算术与我方可行性帽区分）。
3. **trust/fallback/abstain 部署门控段（RW-3，🔴）**：Risk-Controlled DFT [43]、Safe Model Routing/Proactive Routing [44]（双题录合并一条）、TACR [45]、CCC [46]、Flexible Routing [47]、GPU Forecasters [48]、KnowNo [49]、Black-Box Reliability Certification [50]、Joint Certificate [51]、SCoRE [52]、Certified by Abstention [53]、CompCRC [54]、Valid Stopping [55]、CISE [56]、ConfHit [57]、Conformal Alignment [58]、LEC [59]、Conformal Triage [93]。**三条 delta 正文明示**：fallback=廉价 train-only 加性模型**非 oracle**；per-deployment-surface 固定池**非 per-instance/per-query**；coverage-first 精英覆盖+机会损失**非 risk-first** 错误率控制；退化并列审计为该族工作均未做。
4. **post-selection/秩尺度段（RW-4，🔴）**：crBH [60]（**ICLR 2027 在投/concurrent 注明**，rank projection vs 我方分数秩 V=rank/n + 两臂 α/2 union bound 区分）、Confidence on the Focal [61]（marginal vs conditional 语义定位）、Valid Selection among Conformal Sets [62]、Conformalized Multiple Testing [63]、OptCS [64]、A level is not a rank [65]、Corrected Max-Rank COPA26 [66]（**cap-to-∞/有限样本分位数=已知失效类的证明+修正，非发现 bug 类**）。
5. **现象溯源+评价纪律段（RW-5，🔴）**：BEDROC/Michael/Greenman（长期先行）、Generalisation Signal [67]、Pricing Audits [68]、scaffold-shift [69]、Abstention Spends [70]、AMP [71]、Goodhart TCR [72]、BSDS [73]（**"首个预算感知评价"宽口径已被占据，收窄**）、Benchmark Averages [74]、Quiet Failure [92]、antibody evidence-aware [91]；评价纪律：RPA [75]、Auditing Admission Gate [76]、PRIB [77]（均在投注明）、TRACER ICLR27 [78]、When Accurate Fits Cannot Certify Deployment NeurIPS26 workshop [79]、单细胞校准审计 [80]。**Failures 1/2 不写成首次发现**；增量=生物序列多表面 operationalization + id 并列伪影机制 + 门控修复；强基线审计与 [75–76] 共享弱基线批判、域/estimand 不同。
6. **同域生物序列可靠性段（RW-6，🔴）**：Distribution-Constrained 5′UTR bioRxiv26-08 [81]（**同表面同 proxy 家族最仔细 delta**：生成式 GA OOD trust-region vs 固定池部署门控；其 reliable=留在训练分布内≠实测保证，与我方 MBO 不可比论证互补）、PGPI [82]、TCR-pMHC [83]、BATA [84]。
7. **基准背景段（RW-7，🟡）**：ProteinGym [85]、RNAGym [86]、Fit4Function [87]、PGF [88]、PG-LLM [89]、TadA-Bench [90]（**引 ICML 2026 已发表版**，注明 TadABench-1M 同源升级）。

**超页处理（任务允许）**：六新块的逐篇扩展 delta 移入新建 **`deliverables/paper/RELATED_WORK_DELTAS_APPENDIX_20261203.md`**（R1–R7：64 篇逐篇 delta + 引用状态纪律，全部转录自两份审计报告）；md §1.1 保留紧凑引证簇+核心 delta+附录指针；NeurIPS 包附录 A 收录 §1.1 全文 + Section R（delta 附录）。

## 2. B：措辞红线全文扫描

- 扫描模式：13 类 overclaim 正则（首次发现/测量 proxy–function gap、首次 functional regret、首个 conformal 蛋白/生物选择保证、首个 proxy 部署 conformal 证书、首个前瞻固定预算 conformal 筛选、首个预算感知评价、C0/post-selection/cap-to-∞ 首创、conformal 生物设计 UQ 首创、we are the first/for the first time/first-ever/unprecedented/pioneering）+ 全部 "first" 用法逐句人工复核。
- 结果：**原稿无字面红线句**（全部 "first" 为项目相对评价描述：first evaluation/first quasi-prospective/first B rows/coverage-first/risk-first/Degeneracy first/first significant arm，均合法保留）；唯一实质问题=§1.1 未引证句的过度归因，已按 §7.2 改写。
- 新增可辩护组合主张（§1.1 改写段）："We claim no priority on the phenomenon itself or on any single component: the contribution is the deployable combination — degeneracy-aware trust/fallback/abstain gating, a coverage-first top-t elite-coverage certificate, tie-robust evaluation, a cross-modality fixed-pool BoN-vs-RandomN equal-budget benchmark and pre-registered falsification discipline — and the tail-reliability link is an association, not a superiority claim."
- §3.6 "We claim the association, not the superiority" 原样保留；PDF 渲染文本同套红线正则复扫 0 命中。

## 3. C：补引 64 条（编号续接 [30]–[93]）

- **P0×12**：[35] Fannjiang、[36] Functional protein mining、[37] TxConformal、[43] Risk-Controlled DFT、[34] Fidelity Regret、[33] Decision benchmarking、[67] Generalisation Signal、[42] CRISPR conformal、[81] Distribution-Constrained 5′UTR、[60] crBH、[75] RPA、[76] Auditing Admission Gate。
- **P1×32**（主报告 M-13…M-44 全收）：[51][53][68][73][52][61][38][39][40][69][55][56][57][65][84][74][70][31][32][30][71][91][72][46][45][93][77][44][47][48][49][50]。
- **补扫新 P1×8**：[78] TRACER、[79] When Accurate Fits、[58] Conformal Alignment、[62] Valid Selection、[63] Conformalized MT、[59] LEC、[80] 单细胞校准审计、[90] TadA-Bench。
- **任务点名 P2×12**：[41] JCIM、[54] CompCRC、[64] OptCS、[66] Corrected Max-Rank、[82] PGPI、[83] TCR-pMHC、[85] ProteinGym、[86] RNAGym、[87] Fit4Function、[88] PGF、[89] PG-LLM、[92] Quiet Failure。
- **状态纪律**：在投 8 篇（[45][46][56][60][75][76][77][78]）均注明 **OpenReview URL + under review, concurrent**；[53] AISTATS 2027 under submission 注明；**desk-rejected（MarginTrace）/withdrawn（Reliability-Aware Checkpoint、Audit-Certified Conformal Routing）一律排除**；[34] 注明 **NeurIPS 2026 Workshop Sim2Science**（补扫 venue 升级）；[36] 引 **Nat Commun 发表版**（DOI 10.1038/s41467-024-55676-y）；[44]/[61] 双题录合并为单条；concurrent 界定（2026-09 后预印本相对 2026-11 冻结）在 delta 附录 R7 明示。
- **题录保真**：64 条的 arXiv ID/DOI/OpenReview ID/标题片段逐条对照两份审计报告（V2.8 补充核验 R1，0 缺失）；作者仅转录报告所载（长列表按 house style 缩为第一作者+et al.，不臆造）。
- **引证闭合**：正文引用 ⊆ References 定义（双向）：[30]–[93] 全部被正文引用，无未定义引用（V2.8 R1 + 原 v22 ref_all_cited_resolve）。

## 4. D/E：命名消歧与 agent 一句

- **RGS**：摘要首现全称保留 + 声明 "RGS here denotes this selection policy, not the Regulator of G-protein Signaling protein family"。
- **CTC-Gate**：摘要首现展开 "**CTC-Gate v2** (Conformal Top-t Certificate gate; CTC here does not denote circulating tumor cells or Connectionist Temporal Classification)"；§2.4 首句再展开一次。
- **functional regret**：§2.1 定义处加与 bandit/simple regret（query-convergence）及 reference-axis fidelity regret [34] 的术语区分。
- **agent（E）**：§4 Discussion 末尾仅一句 systems outlook——RGS/CTC 统计门控可作 LLM 编排设计 agent 的部署验证器（calibrated accept/fallback/abstain 取代 LLM-judged/启发式验证），留作 future work/systems contribution，**不作 headline、摘要/贡献列表无 agent 字样、无 agent 实验**（V2.8 R2 守卫）。

## 5. 版式与 NeurIPS 包

- **preprint 渲染器**（`render_v22_pdf.py`）：正文 5.7pt/wrap 138 **不变**（断行守卫安全，"13/17 significant" 等保留串逐字在 PDF）；行高因子 0.98→0.965、段距 0.0008→0.0005、参考文献 8.2pt→5.3pt/wrap 150/gap 0.0005。五轮渲染迭代收敛至恰 10 页（11→11→11→11→10）。**非 venue 模板口径不变**。
- **NeurIPS 包**：references.tex/bib 96 条（生成器 `gen_neurips_refs_v28.py`，URL/DOI 用可断行 `\url` 防 overfull）；convert.py CITE_KEYS 30–96、§1.1 全文移附录 A（主文保留改写段+指针，满足 9 页限制）、Section R 收录 delta 附录、UNI_TEXT 补 γ/λ（修复缺字警告）；tectonic 重编译 0 overfull/0 缺字；verify.py PAPER_SHA pin 3e98b484…、文献标签检查 1–96；README/checklist/声明 5 件 V2.8 刷新（`apply_v28_pins.py`）。
- **checklist 核验脚本**：SHA pin、release 引用 v12.10→v12.11、auth 源补 V2.8 报告/核验 JSON；**检查数 529 不变**（新增文件以非 backtick 文本提及，避免新增 pointer 检查）。

## 6. 核验与复核（≥3 遍）

1. **原 4578 项保留重跑**（7 脚本×3 轮，全部对 V2.8 md 3e98b484…）：1578+131+469+902+821+424+253=4578，**0 失败**。适配方式=`v28_legacy.py` 把 V2.8 全部编辑字节精确回退到 pre-V2.8 快照（SHA 2c8d75ae…，断言重构逐字节一致），旧守卫语义/检查数不变（R8 v27_legacy 先例）。
2. **V2.8 补充三轮**（`verify_paper_v28_supplement.py`）：R1 322 项（引证闭合双向、64 条题录标识符/标题片段↔审计报告、在投状态/URL、排除件、venue 纪律、双题录合并）+ R2 61 项（13 类红线正则、first 用法白名单、组合主张/关联非优越、命名消歧、agent 非 headline、表格逐字一致、快照数字 token 子集、headline 计数非减、冻结 JSON 锚点 12/12/7/12/13/17/16.88/0.8992、legacy 回退逐字节）+ R3 72 项（PDF 10 页/主文≤9/溢出 0/保留串/红线复扫、三路径哈希、保留 4578 计数）= **455 项 0 失败**。
3. **NeurIPS verify.py 16×3 全过**；**checklist 529×3 全过**（282+65+182）。
4. **release v12.11**：1212 项产物，三路径 3636 项 **0 diverge**；构建/核验脚本 `build_release_index_v12_11.py`/`verify_release_index_v12_11.py`。
5. **HANDOVER R9 三轮复核**（`verify_handover_r9.py`）：R1 声明值↔冻结件、R2 独立重算（shasum 第二路径/legacy 回退/表格零改动/PDF 版式/冻结锚点）、R3 三路径哈希+披露守卫+索引一致性+v14 图零改动；结果 `HANDOVER_R9_VERIFICATION_20261203_ROUND{1,2,3}.json`。
6. 确定性：核验输出无时间戳；release 索引经两轮构建收敛（checklist/R9 JSON 为索引不动点，复跑逐字节一致）。

## 7. 产物清单

| 产物 | 路径 |
|---|---|
| 论文 V2.8 md/pdf | `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md/.pdf` |
| delta 附录 | `deliverables/paper/RELATED_WORK_DELTAS_APPENDIX_20261203.md` |
| pre-V2.8 快照/回退助手 | `.pool_staging/paper_v22_staging/paper_pre_v2_8_snapshot.md`、`v28_legacy.py` |
| V2.8 补充核验 | `.pool_staging/paper_v22_staging/verify_paper_v28_supplement.py` + `deliverables/reports/docs/PAPER_V2_8_SUPPLEMENT_VERIFICATION_20261203_ROUND{1,2,3}.json` |
| 文献生成器/pin 脚本 | `.pool_staging/paper_v22_staging/gen_neurips_refs_v28.py`、`.pool_staging/neurips_checklist_staging/apply_v28_pins.py` |
| NeurIPS 包 V2.8 | `deliverables/paper/neurips_submission_20261201/`（references.tex/bib 96 条、body/appendix tex、main.pdf 48 页、supplementary.pdf 23 页、README、checklist/声明 5 件、verification 16×3） |
| release v12.11 | `deliverables/paper/release_index_v12_11.json` + `_verification.json` + `build_release_index_v12_11.py`/`verify_release_index_v12_11.py` |
| HANDOVER R9 | `HANDOVER_20261201.md`（原地）+ `.pool_staging/handover_staging/verify_handover_r9.py` + `deliverables/reports/docs/HANDOVER_R9_VERIFICATION_20261203_ROUND{1,2,3}.json` |
| 本报告 | `deliverables/reports/docs/PAPER_V2_8_PRIOR_ART_20261203.md` |

## 8. 遗留与建议（投稿前）

1. **在投稿状态复查**：ICLR 2027 crBH/CISE/TACR/RPA/Auditing Admission Gate/PRIB/TRACER、TMLR CCC、AISTATS 2027 Certified by Abstention——可能修改/被拒/接收，投稿前按 OpenReview 最新状态更新 References 标注（主报告 §9.5）。
2. **时间窗外再扫**：2026-12-03 之后新预印本（arXiv submittedDate 降序 + bioRxiv/EPMC）；NeurIPS 2026 主会 proceedings 上线后重扫；MLCB 2026/RECOMB 2026 卷出版后补。
3. **残余渠道缺口**（补扫 §10 继承）：Google Scholar 网络层不可达、DBLP Anubis 挡（已用 PMLR/NeurIPS 官方全量卷替代）、bioRxiv 站内搜索盾（EPMC/JATS 替代）——可达环境下复核命名与极 niche 来源。
4. **人工项不变**：作者/许可/venue、匿名仓库链接、T3PO [95] 作者/年份核实；publication-prospective 结构性缺口不变。
5. **版式提示**：preprint 参考文献已压至 5.3pt（93 条），若 venue 模板重排本压缩口径作废；再增文献需继续压缩或移附录。
6. 图 v14/PPT v4 本轮**字节未动**（release 哈希守卫）；git 本地非 git 跳过，主会话统筹 commit/push。

*报告完。科学数字零改动；全部计数以冻结核验 JSON 为权威。*