# ICML 2027 投稿前尽调与 readiness 审查报告

**审查角色**：研究负责人 + ICML 资深审稿人 + ML 实验审计员 + 路线规划者
**审查日期**：2026-12-04（系统日期）
**项目根目录**：`/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap`
**远端仓库**：`/home/proxy-function-gap`，分支 `paper23-gates-v1`，HEAD `47af2c7`（R11；origin 同步）
**证据底稿**：`deliverables/reports/docs/ICML2027_CFP_FACTCHECK_20261204.md`、`REPO_AUDIT_EVIDENCE_20261204.md`、`SOTA_ROOTCAUSE_EVIDENCE_20261204.md`、`PRIOR_ART_NOVELTY_AUDIT_20261203.md`、`GATE_INCREMENT_AUDIT_20261202.md`、`NARRATIVE_EVIDENCE_AUDIT_20261202.md`、`gate_cross_task_20261204/RESULTS.md`、`HANDOVER_20261201.md`（R10/R11）
**置信度口径**：F=冻结件直接重算（高）；D=转录链（中）；I=推断/描述性重算（显式标注）；U=未验证/未知（不编造）

---

## 0. 缺失信息与阻塞项

| 缺失项 | 现状 | 如何获取 |
|---|---|---|
| 作者/单位/COI/许可/venue 确认 | 占位（用户人工项） | 用户填写 |
| ICML 2027 rebuttal 具体日期 | 官方未公布=**未知** | 2026-12-15 流程更新后复查 icml.cc |
| NeurIPS 2026 主会 proceedings / MLCB26 / RECOMB26 | 未上线 | 出版后补扫查重 |
| Google Scholar / DBLP / bioRxiv 站内 | 反爬不可达 | 已用 PMLR/NeurIPS/RECOMB 官方全量卷+EPMC+JATS 替代；投稿前用可登录浏览器复核 |
| 新"双信息臂"未评价库存（前瞻先导/评估分离） | **无**（R11 C 指明的下一项判别性验证的前提） | 外部数据通道/湿实验；这是 Go 的关键阻塞 |
| GB1 新 dev 位置 | 无（重复 split 0/20 证伪子采样假设） | 新标注数据 |
| 当前 HEAD GPU 空闲时 pytest 全绿 | 审计时 GPU 被占 2 例 OOM（环境性） | GPU 空闲重跑 |
| R11 第二环境 llr_env (torch 2.11) | 未入 env pin 包 | 补 pin |
| T3PO [95] 作者/年份 | OpenReview 反爬未核 | 人工核 |

项目基本信息（推断自仓库，非用户提供）：研究目标=生物序列设计 proxy 的**部署可靠性门控**（非预测器改进）；核心假设="proxy 的高分尾部是否可信决定选择收益，且可用留出数据校准+conformal 证书做 trust/fallback/abstain 决策"；目标指标=等预算 BoN-16 functional regret vs RandomN（cluster bootstrap CI）+ 选臂正确率/错选损失(SD)；当前最好结果=12/12 部署面显著(vs 随机)、7/12 实质≥10%、oracle 匹配 10/12、R11 D 卡 utility-only 门 88.33% 正确率/0.0150 SD；baseline=always-proxy/always-fallback/oracle/不确定性门/learned-gate/RCPS/COM/one-hot/CNN/ESM2-8M/35M/加性核/二阶核/XGBoost；资源=2×RTX 5090 32GB（共享）、conda lucaone_cu128 + llr_env；每周投入=未知（用户未给）；约束=回顾性公共数据、无新湿实验预算确认。

---

## 1. Executive Verdict

- **最终判断：Conditional-Go**（ICML 2027 主轨，条件见 §9 P0）。
- **ICML 2027 适配评分：60 / 100**。
- **顶会级贡献置信度：中**。
- **当前最可能的核心贡献**：一个**带保证的部署决策规则**（trust/fallback/abstain 三门 + 退化/并列审计 + conformal top-t 证书 + 等预算 tie-robust 评价 + 预注册证伪纪律），以及一组**关于"可靠性门控何时失效"的机制性负结果**（tail-recall 条件在双信息臂下反而有害；先导校准在组成漂移下反转赢家；精度≠选择效用；退化预测器伪造显著性）。
- **当前最大致命问题**：**中心主张的增量证据建立在弱基线（随机）上**。强基线对照下门控仅胜 always-fallback 5/12、胜 always-proxy 1/12、且在 GB1 显著更差（+1.053, p=0.0008, 30.77pp）；"oracle 匹配 10/12"**不能区分门控与 always-proxy**（后者也 10/12，SOTA_ROOTCAUSE §1.5/I）。若没有一个**新双信息臂库存上门控显著优于两个固定强臂**的前瞻证据，ICML 审稿人会判定"部署门控相对简单策略无净增量"，这是致命伤而非措辞问题。
- **决策依据**：科学问题真实且重要（部署可靠性≠预测精度）；实现/泄漏已被多重正对照排除（非实现问题）；新颖性为"组合新颖+单点不新颖"（查重 109 篇）；时间 7 周够补 1 个前瞻面+重排，但**前提是拿到新数据通道**；否则应降级投 TMLR/NeurIPS D&B/ML4H 而非硬冲 ICML。
- **若只能做一件事**：**取得一个此前未评价、两臂均有判别力的新库存，做先导/评估分离的预注册前瞻验证**（R11 C 已指明）。这一件事决定 Go/No-Go；其余都是次要修补。

致命性说明：即使可复现性/严谨性满分，"门控无净增量"这一科学性质疑单独足以把 ICML 主轨判断拉到 No-Go；故评分不给高分，判断给 Conditional-Go 而非 Go。

---

## 2. 项目资产盘点

| 资产 | 状态 | 位置/证据 |
|---|---|---|
| 核心 harness | 有，但**发布版缺 tie-robust round9 口径**（冻结脚本才有） | `src/proxy_function_gap/rgs.py`(95行)；REPO_AUDIT F |
| 门控 run/verify | 39 run_* + 54 verify_* | `checks/v11_methods/` |
| 数据/split 脚本 | 三套口径定位到行号（50/25/25 簇哈希；ESM 70/15/15 位置簇；eTIS 60/20/20 suffix50 簇） | run_rgs_multisurface.py:201-210；esm_common.py:90-106；run_etis:219-235 |
| 训练日志/checkpoint | 100 个结果目录全有交接对应，**未发现未记录实验** | /teams/.../paper1_* |
| 评测/指标 | BoN-16 regret、cluster bootstrap、tie-robust、sign-p | checks/v11_methods |
| baseline | always-proxy/fallback/oracle/不确定性/learned/RCPS/COM/one-hot/CNN/ESM/核/树 | SOTA_ROOTCAUSE §1 |
| 论文草稿 | V2.8（NeurIPS 9页格式）+ R10 预印本 + GFP 预印本（三条线） | deliverables/paper/ |
| 图 | v14 house style 5 主图 + slide v4 | deliverables/figures/v14 |
| PPT | 组会 v4(12页)/导师 v4(14页) + GFP 组会 | deliverables/ppt/ |
| 复现 | pytest 332 收集（审计时 2 OOM 环境性）；release v12.11=1212 产物 all_pass | REPO_AUDIT F |
| benchmark manifest | **仅 11 面，滞后于 17/18 面** | benchmarks/functional_regret_benchmark_v1.json |
| 环境 pin | lucaone_cu128 已 pin；**llr_env(torch2.11) 未 pin** | reproducibility/ |
| 缺失关键资产 | 新双信息臂前瞻库存；GB1 新 dev 位置；ICML ≤8 页重排；AI 披露 statement | §0 |

---

## 3. Evidence Ledger（主张—证据表，节选关键行）

| 结论/主张 | 证据 | 文件/实验/来源 | 事实/推断 | 置信度 | 影响 |
|---|---|---|---|---|---|
| 12/12 部署面显著 vs RandomN | 冻结 contrast sign-p 地板 0.0004 | rgs_v3_2_abstain summary；SOTA_ROOTCAUSE §1.5 | F | 高 | headline 但弱基线 |
| 7/12 实质≥10% | 同上 rel% | 同上 | F | 高 | 实质收益有限 |
| 胜 always-fallback 5/12、胜 proxy 1/12、GB1 负 +1.053 p=0.0008 | gate_increment 冻结配对差 | GATE_INCREMENT_AUDIT；SOTA_ROOTCAUSE §1.1 | F | 高 | **致命：净增量弱** |
| always-proxy 也 oracle 匹配 10/12 | 描述性重算 | SOTA_ROOTCAUSE §1.5 | I | 中 | oracle 计数不区分门控 |
| 无预注册聚合 gated-vs-always-proxy 检验 | 缺 | SOTA_ROOTCAUSE U | U | — | 需补 |
| 实现 bug/泄漏对 headline 已排除 | 正对照锚点 Δ=0.0 + 三轮独立路径 + GPU maxdiff=0 | REPO_AUDIT F；tie/泄漏审计 | F | 高 | 非实现问题 |
| CTC fallback α 在 dev 选（假设(i)违反） | 代码实证 | esm_common/run_ctc；REPO_AUDIT | F | 高 | 真实但影响小，已披露 |
| tail 优越被证伪（关联 only） | n=18 反转 Williams p=0.88；信号消融 0 分歧 | NARRATIVE_AUDIT；V2.8 | F | 高 | 收窄主张 |
| R11 D：删 tail-recall 条件 +22.67pp/−0.0311 SD | 冻结 D 卡 7b85189 | gate_cross_task RESULTS/STRONG_ARM | F | 高 | **机制负结果=贡献** |
| R11 A 通用升级否决（混凝土 +0.04294 SD>0.02） | 冻结 f3a8f2d | RESULTS.md | F | 高 | 门控非普适 |
| 先导/余池赢家反转（混凝土 −0.923、105/200） | 冻结 4f3dfe8 | RESULTS.md | F | 高 | **组成漂移机制=贡献** |
| R10 GFP 外部 0/3 联合判据 | 冻结 | HANDOVER R10 结案 | F | 高 | 跨研究复现预测被否定 |
| R10 门控 vs 固定 ridge 不可区分（同筛查数 193/184/200） | 冻结 | HANDOVER R10 | F | 高 | 自适应选臂收益未证实 |
| 架构无更高上界（二阶核 −0.0841、树 −0.1233 SD） | 冻结 B 卡 | RESULTS.md | F | 高 | 停止架构搜索 |
| headline 未被整体抢先 | 109 篇比对+官方卷全扫 | PRIOR_ART_NOVELTY_AUDIT | F/D | 中-高 | 组合新颖 |
| 组件级重叠（crBH/TxConformal/Fannjiang/Risk-Controlled DFT/Auditing Admission Gate/TRACER） | 逐篇 delta | 同上 | D | 中 | 单点不新颖 |
| ICML 2027 摘要 01-14/全文 01-22 AoE、≤8页、双盲、AI 披露强制 | 官网 CFP/Dates/AuthorInstructions | ICML2027_CFP_FACTCHECK | F | 高 | 7 周窗口 |

---

## 4. 多维评分表

| 维度 | 分(0–5) | 证据 | 主要缺口 | 致命性 | 置信度 |
|---|---:|---|---|---|---|
| 科学问题 | 4 | 部署可靠性≠精度，真实且普适；R11 负结果有机制价值 | 问题偏"评估/部署"而非新学习机制 | 非致命 | 高 |
| 核心创新 | 3 | 三门+退化审计+证书组合；D 卡/组成漂移为新机制发现 | 单点组件均被占；证书与 crBH/TxConformal 相邻 | **高**（incremental 质疑） | 中 |
| 模型-问题匹配 | 3 | 门控针对"选择而非预测"结构；但 tail-recall 条件被证次优 | 归纳偏置（召回条件）与效用目标错配 | 中 | 高 |
| 数据质量 | 3 | 公共 DMS/MPRA，簇 split+泄漏审计；多表面 | 回顾性、无前瞻；GB1 dev 仅 5 位置；外部 GFP 0/3 | **高**（前瞻缺口） | 高 |
| 实验严谨性 | 4 | 预注册+冻结+三轮复核+tie-robust+负对照+证伪披露 | 弱基线 framing；无聚合 gated-vs-proxy 检验；harness 缺 tie 口径 | 中 | 高 |
| SOTA 竞争力 | 2 | 胜强回退仅 5/12；GB1 负；架构无上界提升 | **无净增量证据** | **致命** | 高 |
| 理论/机制解释 | 3 | conformal 证书+修正定理+交换性审计；D 卡/漂移机制 | 证书组件相邻；机制负结果>正定理 | 中 | 中 |
| 可复现性 | 4 | release 1212 产物、env pin、100 目录对应、无未记录实验 | manifest 滞后、llr_env 未 pin、harness tie 口径 | 低 | 高 |
| ICML 适配性 | 3 | 方法/分析贡献可投主轨；但增量弱+组合新颖 | ≤8 页重排、AI 披露、两阶段评审放大弱基线风险 | 高 | 中 |
| 时间可行性 | 3 | 7 周到全文截止 | 新数据通道未落实=关键路径 | 高 | 中 |

---

## 5. 根因树（为什么"性能没有明显提升"，按可能性×影响排序）

| # | 根因 | 可能性×影响 | 当前证据 | 缺证据 | 最小诊断实验 | 成功/失败判据 | 成本 | 下一步 |
|---|---|---|---|---|---|---|---|---|
| RC1 | endpoint 本征尾部信号弱 | 高×高 | Cao 四架构<10%；RBM20 三代 null；GSE349290 R²≈0.024；GFP 外部 0/3 | 边界面"本征 null vs 管线盲点"未正面区分 | **spike-in 信号回收**：在边界面测试池注入已知强信号变体，看管线能否回收 | 回收≥预设阈值=管线 OK/本征 null；回收失败=管线盲点 | CPU 分钟级 | 若本征 null→接受边界、换面；若盲点→修管线 |
| RC2 | dev/先导代表性不足+组成漂移 | 高×高 | GB1 0/20、4/5 位置偏回退、LOO 0/25；混凝土 −0.923/105/200 反转 | 抽样比例 vs 臂间距的独立因果未分离 | 因子实验：固定臂间距变抽样比例 / 固定比例变间距 | 反转随比例↑且间距↓而↑=组成漂移机制成立 | CPU | 门控加"先导占比/臂间距"_guard_；或放弃小 dev 面 |
| RC3 | 评价精度（种子噪声） | 中×中 | HEK SE 0.308→0.143（200→1000 种子）后 8.65% 显著 | 其余面种子方差未全扫 | 种子数敏感性扫描 | CI 随 1/√K 缩=精度问题 | CPU | 预注册 K≥600 于低 SNR 面 |
| RC4 | 弱基线 framing（随机） | 高×高 | 12/12 vs 随机但胜强回退 5/12 | 聚合 gated-vs-proxy 检验 | 预注册聚合符号检验 | 显著优于 proxy=净增量；否则=仅避害 | CPU | 收窄 claim 为"避害+弃权" |
| RC8 | 假设次优（tail-recall 条件） | 高×高 | R11 D +22.67pp；tail 优越多重证伪 | 双信息臂新库存前瞻验证 | 新库存 utility-only+退化保护 vs 双条件 vs 固定强臂 | 优于两固定臂=门控有价值 | 需新数据 | **Go 的关键实验** |
| RC5 | 标签噪声/测量误差 | 中×中 | GFP 天花板删失、eTIS 删失；DMS 重复结构 | 噪声上限估计 | 重复测量方差分解 | 噪声≥效应=本征 limit | CPU | 接受边界 |
| RC6 | split/泄漏 | 低×高 | 泄漏负对照+簇隔离+三轮审计排除 | — | 已做 | — | — | 维持 |
| RC7 | 实现 bug | 低×高 | 正对照 Δ=0.0+GPU maxdiff=0+独立路径 | spike-in（同 RC1） | 同 RC1 | 同 RC1 | CPU | 同 RC1 |
| RC9 | 叙事≠贡献 | 中×高 | 早期 overclaim 已收窄；oracle 计数不区分 | — | 重写 headline 为避害+机制负结果 | — | 写作 | 已部分做 |

**结论**：不是实现问题（RC6/7 已排除），主要是**科学/数据边界（RC1）+ 设计假设次优（RC8/RC2）+ 评价 framing（RC4）**。"没有明显提升"在很大程度上是**真实科学边界**，而非工程失败。

**最能区分实现 vs 假设的实验**：已执行的 R11 A/D 门头消融（固定模型+标签删召回条件→+22.67pp）证明是假设/设计问题；尚缺最便宜的 **spike-in 回收**正面区分 RC1 vs RC7（现有证据链唯一缺口）。

---

## 6. 最强 baseline / SOTA 对照（节选；全表见 SOTA_ROOTCAUSE §1）

| 方法 | 来源 | 数据集 | 指标 | 结果 | 预算 | 公平 | 已复现 | 备注 |
|---|---|---|---|---|---|---|---|---|
| gated RGS v3.2 | 本项目 | 12 部署面 | regret vs 随机 | 12/12 显著、7/12≥10% | BoN-16×200/1000种子 | 同协议 | 是 | 弱基线 |
| always-fallback | 本项目 | 同 | 配对差 | gated 胜 5/12 | 同 | 是 | 是 | 强基线 |
| always-proxy | 本项目 | 同 | 配对差 | gated 胜 1/12、负 1/12(GB1) | 同 | 是 | 是 | **oracle 也 10/12** |
| oracle-gate | 本项目 | 同 | 上界 | 匹配 10/12 | test 知识 | 不可部署 | 是 | 不区分门控 |
| learned-gate LOO | 本项目 | 17 面 | 正确率 | 13/17（坍缩基率） | 同 | 是 | 是 | 不如 CTC |
| CTC v2.1 | 本项目 | 19 行 | 正确率/证书 | 14/17、0.9 证书 | 同 | 是 | 是 | 证书组件相邻 crBH |
| RCPS | 本项目 | 18 面 | trust | 9/18（保守） | 同 | 是 | 是 | 语义不同 |
| ESM2-35M vs 8M | 本项目 | GBA1/RAD51D/GCK | utility | 35M 胜 2/3 | 同 | 是 | 是 | D 卡门控有价值 |
| 加性核/二阶核/XGBoost | 本项目 R11 B | avGFP 16k | BoN-16 utility | −0.0089/−0.0930/−0.1233 SD vs CNN | 同训练 | 部分（历史调参资源不同） | 是 | 无更高上界 |
| Fannjiang PNAS22 / TxConformal / Functional protein mining / Decision benchmarking / Fidelity Regret | 论文原文 | 各异 | 各异 | 转录 | 各异 | **不可直接比** | **否** | 仅定位新颖性 |

**领先/持平/落后**：对弱基线（随机）领先且显著；对强基线（always-fallback/proxy）**多数持平、个别落后**；对架构上界**持平（无提升）**。统计意义：vs 随机 sign-p≤0.0004（但 FWER 敏感性 7/17）；vs 强基线仅 5/12 显著。**不声称 SOTA**。

---

## 7. 审稿人模拟（5 位）

**R1（novelty）**："这是 conformal selective prediction + trust/fallback 路由的组合，crBH/TxConformal/Risk-Controlled DFT/Auditing Admission Gate 已占各组件。" 回应：强调**组合+退化/并列伪影发现+utility-only 门头负结果+组成漂移反转**为单一清晰机制贡献；补逐篇 delta。**无法完全解决**：证书单点新颖性弱→缩小 claim 到"部署决策+审计纪律"，证书作支撑不作 headline。

**R2（baseline 公平/净增量）**："12/12 只比随机；比 always-proxy 你 1 胜 1 负，oracle 计数不区分。门控净增量在哪？" 回应：补预注册聚合 gated-vs-proxy 符号检验 + 新双信息臂前瞻面（D 卡已示 8M/35M 间有价值）。**无法完全解决**：若新面仍无净增量→承认门控价值=避害+弃权，改投分析/基准轨。

**R3（数据/泄漏/过窄）**："全回顾性、GB1 dev 5 位置、GFP 外部 0/3、工程面反例。" 回应：泄漏已审计排除；披露 GB1/混凝土反例；补 spike-in 证明边界面本征 null。**无法完全解决**：无 publication-prospective→ICML 主轨扣分，考虑 TMLR/D&B。

**R4（结果不稳定）**："HEK 靠加种子才显著；FWER 7/17；CI 不含点估计。" 回应：预注册 K≥600、报告 FWER 敏感性、BCa/簇级置换复核。**部分可解决**。

**R5（机制/单 benchmark）**："tail 优越被你自己证伪；加性核 Spearman 最高但 utility 最低——你的诊断指标到底测什么？" 回应：这正是贡献——**精度/召回≠选择效用**，门控应直接对效用校准（D 卡）。把负结果组织成"可靠性门控的失效模式"分析。**可转化为贡献**。

---

## 8. 最小可发表贡献（MPC）

- **最少科学问题**：冻结 proxy 后，"何时该信它做选择"能否用留出数据校准+证书做成可部署决策，且该校准的失效模式是什么。
- **最少核心方法**：utility-only + 退化/并列保护的三门（trust/fallback/abstain）+ conformal top-t 证书（支撑）+ tie-robust 等预算评价。
- **最少实验**：18 面回顾性主表 + 强基线增量表 + D 卡门头消融 + 组成漂移反例 + **1 个新双信息臂前瞻面**（Go 条件）+ spike-in 边界诊断。
- **最少相对增益**：在新前瞻面上 utility-only 门控**显著优于两个固定强臂**（正确率+损失双门槛，R11 D 口径）；回顾性面不要求 SOTA。
- **可暂不做**：更大 ESM/新架构搜索（R11 B 已证无上限提升）、RCPS/学习门控扩展、GB1 修复（无新数据）。
- **避免声称**：SOTA、首次发现 gap、首个 conformal 生物保证、tail 优越、门控普适最优、publication-prospective（若无）。
- **无 SOTA 仍可发表**：可以——作为"部署可靠性门控的机制与失效模式"分析+基准贡献（TMLR/NeurIPS D&B/ML4H 更匹配）。

---

## 9. 路线图

### P0（不做不投）
1. **新双信息臂前瞻面**（假设：utility-only+退化保护门控在未见库存优于两固定强臂；信息增益：决定门控净增量是否存在；依赖：新数据通道；成本：CPU/GPU 低+数据获取；成功：双门槛过；失败：降级 claim 转分析/基准轨；停止：week4 仍无数据→转 TMLR/D&B）。
2. **预注册聚合 gated-vs-always-proxy 符号检验**（12 部署面；CPU 分钟；成功=显著避害净增量；失败=claim 收窄为避害+弃权）。
3. **spike-in 信号回收**（4 边界面；CPU 分钟；区分 RC1 vs RC7；成功=回收→本征 null 接受；失败=修管线）。
4. **工程合规**：harness 补 tie-robust、manifest 扩 18 面、llr_env pin、GPU 空闲 pytest 全绿、ICML ≤8 页重排 + AI Disclosure Statement。
### P1（高价值）
5. 组成漂移因子实验（分离抽样比例 vs 臂间距）→ 门控加 guard。
6. BCa/簇级置换 CI 复核 + FWER 主口径预注册。
7. CTC fallback train-only 重跑（消假设(i)违反）。
### P2（可选）
8. 更大 ESM/表示改进（仅当新替换处复用跨位置信息且整组未见替换验证）；RCPS/学习门控扩展；GB1 新 dev 位置（若获数据）。

---

## 10. 按周计划（自 2026-12-04；ICML 全文截止 2027-01-22=7.0 周，官方已确认）

| 阶段 | 目标/交付 | 继续门槛 | 未达标处置 |
|---|---|---|---|
| W1 (12-04–12-11) | P0-2/3/4 完成；锁定新库存候选 | spike-in 回收成功+聚合检验出结果 | 若聚合检验无净增量→立即启动 claim 收窄/转轨评估 |
| W2 (12-12–12-18) | 新库存数据获取+协议冻结（先导/评估分离） | 数据到手且双信息臂确认 | 无数据→转 TMLR/D&B 准备 |
| W3–4 (12-19–01-01) | 前瞻面运行+双门槛判定；P1-5/6 | 门控优于两固定强臂 | 失败→MPC 分析/基准版，投 TMLR/D&B |
| W5–6 (01-02–01-15) | ≤8 页重排+AI 披露+摘要提交(01-14) | 摘要过格式/匿名/AI 披露 | 摘要赶不上→放弃 ICML 转 TMLR |
| 最后两周 (01-08–01-22) | 全文+补充+复现包冻结 | 三轮核验 0 失败 | 核验不过→撤稿改投 |
| 最后 72h | 格式/匿名/引用/哈希终检+提交 | 全绿 | 任何红→不提交 |

---

## 11. 未来 48 小时行动清单

1. **spike-in 信号回收**（目的：区分 RC1 本征 null vs RC7 管线盲点；文件：新建 checks/v11_methods/run_spike_in_recovery.py + 冻结协议；命令：预注册后 CPU 运行；预期：边界面回收已知强信号；结果分支：回收成功→接受本征边界、停止修管线；回收失败→修管线并重评边界面；**触发 Conditional-Go 维持**）。
2. **预注册聚合 gated-vs-always-proxy 符号检验**（目的：补净增量证据缺口 U；文件：run_gate_aggregate_test.py；命令：只读冻结 contrast CPU；预期：12 面聚合符号检验；分支：显著→headline 可含"避害净增量"；不显著→claim 收窄为避害+弃权、ICML 风险↑；**不显著+无新面=No-Go 信号**）。
3. **工程合规四件**（harness tie-robust、manifest 18 面、llr_env pin、GPU 空闲 pytest；文件：src/proxy_function_gap/rgs.py、benchmarks/*.json、reproducibility/；命令：pytest+build_manifest；预期：全绿+manifest 对齐；分支：全绿→P0-4 完成；OOM→等待重试）。
4. **ICML ≤8 页重排草稿 + AI Disclosure**（目的：格式合规；文件：neurips_submission→icml2027 模板；命令：tectonic/icml2027.sty；预期：主文≤8 页；分支：超页→删非钉死 prose/移附录）。
5. **新双信息臂库存候选检索+联系数据通道**（目的：Go 的关键前提；文件：检索报告；命令：FetchURL/GEO/MaveDB/联系作者；预期：≥1 个未评价双信息臂库存；分支：有→W2 冻结协议；无→**week4 转 TMLR/NeurIPS D&B/ML4H**）。

---

## 12. 最终十问回答

1. **值得冲 ICML 2027 吗？** Conditional-Go：仅当 7 周内拿到新双信息臂前瞻面且门控优于两固定强臂；否则不硬冲。
2. **最有价值的科学问题？** "冻结 proxy 后何时该信它做选择"——部署可靠性≠预测精度，及其校准的失效模式（召回条件错配、组成漂移、退化伪影）。
3. **是否偏离该问题？** 部分：早期堆消融/审计/包装分散了焦点；R11 已把焦点拉回"门控何时有净增量"。应砍掉架构搜索与包装。
4. **性能瓶颈最可能在哪？** 科学/数据边界（本征弱尾部信号）+ 设计假设次优（tail-recall 条件）+ 弱基线 framing；**非实现 bug**。
5. **哪个实验最能区分实现 vs 假设？** R11 A/D 门头消融（已做，证明假设问题）；补 spike-in 回收区分本征 null vs 管线盲点。
6. **当前最应做什么？** 修复评价 framing + 补净增量证据 + 拿新前瞻面；**不是**换模型/堆模块/换数据盲目扩面。
7. **4/8/12 周目标？** 4 周：MPC 分析/基准版（可投 TMLR/D&B）；8 周：+1 前瞻面若成功=ICML 条件版；12 周：+组成漂移 guard+BCa+CTC train-only=更稳的 ICML/TMLR 稿。
8. **何时立即停止堆模块？** R11 B 已触发（无架构上限提升）→停止架构搜索；若新前瞻面 utility-only 门控≤固定强臂→停止门头 tinkering，转分析/基准。
9. **ICML 不现实的替代？** TMLR（重严谨/复现/分析，匹配负结果+审计纪律）> NeurIPS Datasets&Benchmarks（18 面 tie-robust 基准+harness）> ML4H（生物部署可靠性）。理由：贡献本质是"评估/部署机制+失效模式"，而非新学习算法。
10. **是否建议继续投入？** 建议**有条件继续**：继续科学问题与审计纪律（已具顶会级严谨性），但把目标从"ICML 方法轨 SOTA"调整为"部署可靠性机制+基准"，并以新前瞻面净增量作为 ICML 的开关；若 4 周内无数据通道，果断转 TMLR/D&B，不停止项目、不堆模块。

---

*本报告所有数字溯源冻结工件；外部事实溯源见 ICML2027_CFP_FACTCHECK；未验证项一律标 U/未知。审查立场为批判性尽调，不为已投入时间背书。*