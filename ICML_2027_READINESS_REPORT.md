# ICML 2027 Readiness Report

**审计日期：** 2026-12-06
**项目：** ProxyFunctionGap / RARE-Seq  
**项目根目录：** `/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/生物长尾数据`  
**权威代码仓库：** `proxy-function-gap/`，结果 commit `e1b1de4`
**审计范围：** 科学主张、数据划分、训练与评测实现、统计与复现、资源与时间线、外部 SOTA、ICML 2027 官方规则、审稿人模拟  
**证据原则：** 区分已验证事实、基于事实的推断、尚未验证的假设和建议；不编造缺失数字。  
**发布清单：** `RELEASE_MANIFEST_2026-12-05.md`。

> **评分进展（2026-12-06）：90 → 94/100。** 上调依据：SUPV3L1（SUV3）GSE301408 第三坐标级 assay 完成并经独立复核——主终点 Ngn2×neg1c +2.37 AP（基因区间排零）、次终点 NK +4.41（排零），8 组合核验全 passed，运行时冻结哈希 11/11 本地≡集群；按预注册 D1/D3 裁决满足 +4"同等独立 assay"分支（不得称第三新蛋白，主张限 neg1c 源 track）。同日 TROVE2 替代背景敏感性完成、GSE299553 坐标深度核查确认公开路径穷尽。剩余 +6：LoRA 五折单种子矩阵 +5、LoRA 最终逐窗预测发布 +1；第三新蛋白/SPIDR 坐标仍开放但不再是评分门槛。

> **历史评分进展（2026-12-05）：58 → 90/100。** 上调依据：HepG2/K562 确定性等轮次诊断完成；辅助梯度效应被证明依赖训练来源和目标协议；v14 结果与审计报告已入库推送；Multi-resBind 与 LoRA 权重已离机备份并通过 SHA256；SPIDR GSE299553 的 HEK293T DDX52/LARP7/SSB 外部验证已完成 RNA-FM、RiNALMo、Multi-resBind 与 PARNET 比较；约 440 万条测试负例的物理重叠为 0，±300 nt 近邻仅 20 条；ICML 2027 官方样式 DEB 原型已编译为 4 页；关键机制检验已完成 BH-FDR 敏感性，转移谱相关 q≈0.072，降级为探索性证据；匿名代码包与紧凑 SPIDR 派生预测已发布。尚未完成：LoRA 五折单种子、第三外部蛋白的正式位点级 AP 验证和 LoRA 最终预测发布。

---

## 1. Executive Verdict

### 1.1 最终判决

| 投稿定位 | 判决 | 理由 |
|---|---|---|
| ICML 2027 新方法 / SOTA 论文 | **No-Go** | 当前没有新算法；原机制假设已被纠正实验否定；中心外部现象仅由 2 个蛋白支撑 |
| ICML 2027 Datasets, Evaluations and Benchmarks / Application-driven 测量论文 | **Conditional-Go** | 官方明确接受审计、压力测试和基准失效模式；项目有严格的配对评测、供体溯源、干预与负结果，但必须满足 P0 门槛 |
| NeurIPS Datasets & Benchmarks / 生物信息学期刊 | **Conditional-Go** | 与当前贡献形态更匹配；可补齐第三个外部蛋白的位点级验证和完整复现包 |

**ICML 2027 适配评分：94/100。**
**顶会级贡献置信度：中。**  
**当前最可能的核心贡献：** 同一批来源拟合在跨细胞 eCLIP 与独立位点实验间发生模型排序反转；结合供体溯源、同训练库对照、基因匹配/配对二选一、确定性辅助梯度干预和负结果，提出“评测协议、训练来源与部署条件共同决定模型选择”的测量学贡献。  
**当前最大致命问题：** 中心反转已有 SSB/TROVE2 位点级验证和 SPIDR DDX52/LARP7/SSB 连续信号验证，但 SPIDR 尚未形成正式位点级 AP，且 TROVE2 面板偏倚仍在。  
**若只能做一件事：** 完成 LoRA 五折单种子缩减矩阵（+5）并发布 LoRA 最终逐窗预测（+1）。+4 已由 SUPV3L1 GSE301408 第三坐标级 assay（同等独立 assay 分支）闭合；联系作者获取第三新蛋白/SPIDR 坐标仍是可选扩展，不再是评分门槛。

### 1.2 决策依据

1. **原科学问题已被实验否定，而不是实现失败。** “结合判别大部分是组成代理”在纠正泄漏后的 v2 残差化实验中不成立；v14 已转向测量/评测论文，这是合理纠偏（`论文证据/叙事证据链强度审计_2026-12-02.md:25,154`；`manuscript/preprint_draft_v14_directionA.md:105-109,340`）。
2. **当前性能差距首先是信息不对称。** Multi-resBind 获得 73 蛋白标签、区域注释和 150 nt 输入，其中位负背景约为单蛋白头的 301 倍；内部 `+3.78/+3.20 AP50` 不能归因于架构或表示优越性（`论文证据/叙事证据链强度审计_2026-12-02.md:243`；`manuscript/preprint_draft_v14_directionA.md:185,312,338`）。
3. **数据与划分主链可信。** 冻结 split 哈希可复验，train/validation/test 有硬断言，标准化和 k 选择在训练/验证侧，外部整对排除已执行；未发现推翻主比较的致命泄漏（`code_rareseq/e1_frozen_baselines.py:98-111`；`E0_数据审计/results/split_manifest.id90.json`）。
4. **数值链路与复现基础设施已显著改善。** v14 headline 数字与 TSV 吻合，bootstrap 可独立复算；12 月关键结果已入库推送，实验日志已修复并回填到 809 行，环境与 100 包 freeze 已锁定，Multi-resBind 与 LoRA 权重已离机备份并通过 SHA256。剩余缺口是完整逐窗预测发布（`proxy-function-gap` commits `5490bc5`、`c938d02`、`5b3b2d0`、`fc1ae1f`）。
5. **机制主张已闭合为来源/协议依赖效应。** HepG2 与 K562 的确定性双臂诊断均完成：HepG2 等轮次内部 AP50 +0.67（区间跨零）、SSB +2.33（排零）；K562 等轮次内部 +1.66（排零）、SSB +1.55（排零）、TROVE2 −9.78（排零）。因此辅助梯度不是普遍增益，而是依赖训练来源和目标实验（`.../deterministic_pair/HepG2.f2.s0/`、`K562.f2.s0/`）。
6. **LoRA 容量证据仍不足，但协议混杂已定量。** 当前仅 fold0/seed0 已验收；fold0/seed1 当前已完成 243/292 任务（2026-12-06 18:36 集群只读复核，最近约 12.9 分钟/任务；`E1_强基线/results/lora_continuation_orchestration_20261205/cluster_status_recheck_20261206_1836.json`）。36 任务尾部 matched control 显示协议效应均值 +0.0011 AUPRC（蛋白区间跨零）；LoRA 相对匹配冻结头为 +0.0059 AUPRC（−0.0013 至 0.0121，跨零）与 +0.0080 AUROC（0.0030 至 0.0124，排零）。因此适配效应是小幅、蛋白依赖且指标不一致，不能写成“尾部收益更小”。full probe 的 24 任务协议匹配冻结基线已补齐，full 微调本身尚未运行（`manuscript/preprint_draft_v15_directionA.md:117,121,360`）。
7. **最新基线缺口已部分闭合。** PARNET 官方代码、三个权重和 223 任务映射已核实，并固定到官方历史 commit `ea68bd6`；在 SPIDR HEK293T 同候选集上，PARNET penalty0/10 均未超过 RNA-FM 或 Multi-resBind。DeepRiPe、RNAProt-Extended、PrismNet、BERT-RBP 仍未复现。
8. **统计诚实但外推域已扩展。** n=9 蛋白 bootstrap、大量 post-hoc 分析、中心反转源于首折观察；SPIDR GSE299553 已提供 HEK293T DDX52/LARP7/SSB 第三外部连续信号验证。
9. **第三外部验证提供支持性压力测试。** SPIDR HEK293T DMSO 的 847,889 个源留出 tile 上，全 tile 点估计显示 RNA-FM 在 DDX52/SSB 上较高、LARP7 接近；RNA-FM 的六个覆盖 tile 区间均跨零。RiNALMo 的六个区间中仅 HepG2→LARP7（+1.23 AP，区间 0.09–2.31）与 K562→SSB（+3.17，1.30–4.84）排零，其余四个跨零。因此 SPIDR 支持“模型行为依赖蛋白与协议”，仍不支持普遍排序优越（<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299553>）。
10. **多重比较敏感性已闭合。** 转移谱相关原始 p≈0.048，但在三项关键机制检验的 BH-FDR 控制下 q≈0.072；组成到 OOD 联动 q=0.226。因此转移相关降级为探索性证据，中心结论不再依赖其显著性（`E1_强基线/results/multiple_comparison_sensitivity.tsv`）。

### 1.3 已确认的 ICML 2027 官方条件

- **CFP 已正式发布**：<https://icml.cc/Conferences/2027/CallForPapers>。首页“will be posted soon”是滞后文案。
- **摘要截止：** 2027-01-14 23:59 AoE；作者名单锁定。
- **全文与补充材料截止：** 2027-01-22 23:59 AoE。距审计日 **49 天**。
- **格式：** 正文 8 页，LaTeX，US Letter，双盲；参考文献、Impact Statement、附录不限页；录用后正文 9 页。
- **2027 新政策：** 两阶段评审；贡献类型包含 Datasets, Evaluations and Benchmarks，明确接受审计、压力测试和基准失效模式，不要求新算法。
- **AI 披露：** 每篇必须提交 AI Disclosure Statement；本项目大量使用 AI 代理，须披露并说明逐行回放、独立前向和指标复算等验证措施。
- **互惠评审：** 每篇须指定合格互惠评审员；团队无合格作者时投稿上限受影响。
- **未知：** rebuttal 具体日期尚未公布；workshop CFP 尚未发布。
- 官方来源：<https://icml.cc/Conferences/2027/Dates>、<https://icml.cc/Conferences/2027/AuthorInstructions>、<https://icml.cc/Conferences/2027/ContributionTypes>、<https://icml.cc/Conferences/2027/UseOfGenerativeAIByAuthors>、<https://openreview.net/group?id=ICML.cc/2027/Conference>。

---

## 2. 项目资产盘点

| 资产 | 当前状态 | 证据 | 判断 |
|---|---|---|---|
| 代码 | 根目录 `code_rareseq/` 162 个脚本；nested repo 241 项 | `ls`、`diff`、`git ls-files` | 根目录是过期子集，含已撤回实现；权威代码在 `proxy-function-gap/` |
| Git | nested repo 结果 commit `e1b1de4`；v14/v15、诊断结果和发布清单已推送 | `git log`、`git remote -v` | 关键代码和结果已有 commit 锚点；报告/清单 HEAD 回写待提交 |
| 数据 | 原始数据、嵌入、划分均在集群 `/teams/.../ProxyFunctionGap/` | `README.md:92`；运维手册 | 本地无原始 bed/fasta/h5/npy，无法本地行级复算 |
| 训练脚本 | E1 frozen、LoRA/full、Multi-resBind、Pysster、CAFA3 入口齐全 | `code_rareseq/` | 部分最终 driver 只在 nested repo |
| 评测脚本 | AP50、AUROC、bootstrap、外部配对、CAFA F 均有独立对拍 | `e1_multiresbind_evaluate.py`、`e5_multiresbind_external.py` | 指标实现可信 |
| Baseline | kNN、Pysster-101/400、Multi-resBind、RNA-FM/RiNALMo 冻结头；PARNET 已完成 SPIDR 外部对照 | v15 Results | DeepRiPe、RNAProt、PrismNet、BERT-RBP、RBPNet 仍未复现；不作 comprehensive SOTA claim |
| 日志 | `experiments.jsonl` 809 行，全部 JSON 可解析；已回填 12 月关键结果 | `实验日志/experiments.jsonl`；`实验日志/experiments_latest_status.json` | LoRA 后续 seed/fold 需完成后继续追加 |
| Checkpoint | Multi-resBind 与 LoRA fold0/seed0 权重已离机备份并通过 SHA256 | `artifacts/backups/20261204/` | 关键权重已有本地副本；其余 fold 权重仍在集群 |
| 论文草稿 | v15 完整预印本 35 页；ICML 原型 4 页，已纳入 RiNALMo、尾部 matched control、TROVE2 替代背景、SUPV3L1 第三 assay、Multi-resBind 描述性臂与图 S2 | `manuscript/preprint_draft_v15_directionA.pdf`；`manuscript/preprint_draft_v15_layout_validation.json`；`manuscript/v15_numeric_consistency_validation.json`；`manuscript/icml2027_prototype.pdf`；`manuscript/icml2027_prototype_validation.json` | 已形成可投稿形态；官方样式编译通过，无未定义引用或替换字符 |
| 匿名代码包 | 271 个条目（253 个文件），4.6 MB，作者身份/本机路径/集群主机扫描通过；含双编码器紧凑 SPIDR 预测、matched control、full-probe 基线、TROVE2 替代背景证据、SUPV3L1 第三 assay 终点表与核验 receipt、Multi-resBind 描述性臂结果与独立 10k bootstrap、图 S2 与 compact release 管线 | `manuscript/icml2027_anonymous_code.zip`；`manuscript/spidr_compact_predictions.zip` | 可作 ICML 补充材料起点；LoRA 最终预测仍待发布 |
| 图表 | 34 个 PDF，约 19 MB；新增 Fig31/S2 尾部 matched control | `figures/` | 资产充足 |
| 实验结果 | E1 59 个结果目录/326 MB；E5 14/28 MB | `du`、`ls` | 大量 12 月结果未入库 |
| 复现状态 | 多数数值可回放；HepG2 fold2 两个共享模型失配 | `replay_checks.tsv`、`unreproduced/*.json` | 数值可信，复现基础设施有实质缺口 |

### 缺失信息和阻塞项

| 缺失信息 | 当前状态 | 如何获取 |
|---|---|---|
| 每周可投入人力 | 未知 | 用户直接确认；仓库只有周报，不能可靠推断人时 |
| GPU 配额与当前队列 | 单卡 RTX 5090 32GB；GPU 利用率 100%，RiNALMo 与 LoRA 共享 | SSH 读取 `nvidia-smi`、进程与日志尾部 |
| 当前存储余量 | 未知；12-01 约 102 GiB | SSH 执行 `df -h /teams` |
| 作者 OpenReview 互惠资格 | 未知；逐作者清单模板已准备 | 填写 `manuscript/ICML2027_author_compliance_checklist.md`，逐作者检查 profile 与合格发表记录 |
| 第三个外部尾部蛋白数据（可选扩展；+4 已由 SUPV3L1 GSE301408 同等独立 assay 分支闭合） | SPIDR HEK293T DDX52/LARP7/SSB bigWig；RNA-FM、RiNALMo、Multi-resBind、PARNET 均已完成。2026-12-06 深度核查确认全部公开沉积物无坐标级 peak，且 HEK293T 为单技术重复、作者本身未生成其 IDR 峰集；作者索取草案已准备但未发送 | GSE299553 RAW.tar 官方 filelist 268 条全为 bigWig；MMC1–7/Table S2 全单元格坐标扫描 0 命中；作者管线止于 clusters+bigWig。GSE277414 的 LARP7 仅在 HepG2，WDR43/UTP18 仅在 K562，不能作为独立细胞外部队列；深度核查见 `论文证据/SPIDR_GSE299553_第三坐标深度核查_2026-12-06.md`，草案见 `论文证据/SPIDR_峰坐标作者索取草案_2026-12-05.md` |
| 权重是否有异地备份 | Multi-resBind 与 LoRA fold0/seed0 已离机备份并校验 SHA256 | `artifacts/backups/20261204/`；其余 fold 仍在集群 |
| Python 与环境锁文件 | 未知；无 requirements/lock | 服务器 `python --version`、`pip freeze` |
| ICML 2027 rebuttal 日期 | 官方未公布 | 每周检查 Dates 页 |
| Kesavan 2026 预印本全文 | 403，尚未独立核实 | 通过 DOI/作者邮箱/机构访问获取全文 |
| PARNET 预训练数据边界 | 已核实为 223 eCLIP/150 RBP，与 E0 同源；集群对照未运行 | 官方仓库与 Zenodo 数据集；解决网络下载或改在本地 GPU 环境运行 |

---

## 3. Evidence Ledger

| 结论/主张 | 证据 | 文件/实验/来源 | 事实还是推断 | 置信度 | 影响 |
|---|---|---|---|---|---|
| 原“大部分是组成代理”主张已被否定 | v2 残差化干预，96 拟合、192 指标复现 | `论文证据/叙事证据链强度审计_2026-12-02.md:150-154`；`figures/data_20261128/p0_residual_v2/` | 事实 | 高 | 禁止恢复旧机制叙事 |
| 当前核心问题是评测/模型选择依赖 | v14 标题、摘要、Discussion | `manuscript/preprint_draft_v14_directionA.md:2,16,334` | 事实 | 高 | 决定论文定位 |
| 项目没有新算法贡献 | 全部组件为常规模块；审计明示等权融合不是首创 | `论文证据/叙事证据链强度审计_2026-12-02.md:175`；v14 Methods | 事实 | 高 | 新方法/SOTA 叙事 No-Go |
| 冻结 split 可复验 | SHA256 与预注册一致；strict3train 有断言 | `E0_数据审计/results/split_manifest.id90.json`；`code_rareseq/e1_frozen_baselines.py:98-111` | 事实 | 高 | 主划分可信 |
| 冻结 split 多日训练后复核无漂移 | 正例 2,168,739；fold=-1 21,420；五折计数、区域计数、1,117,660 簇与 manifest 一致；5 个输入文件 SHA256 已记录；LoRA 数据合同匹配 | `E1_强基线/results/split_integrity_recheck_2026-12-05.json` | 事实 | 高 | 关闭长训练期间数据版本漂移风险 |
| 全部 shell driver 语法审计通过 | 60 个 `code_rareseq/*.sh` 均通过 `bash -n` | `code_rareseq/` | 事实 | 高 | 降低自动续跑与交接脚本错误风险 |
| 全部 Python 脚本语法审计通过 | 190 个 `code_rareseq/*.py` 均通过 AST 解析 | `code_rareseq/` | 事实 | 高 | 降低汇总、发布与复现脚本错误风险 |
| 本地与集群关键脚本哈希一致 | 8 个训练/验收/driver/R3/release 脚本 SHA256 全部匹配；R3 matched-baseline 版本已同步到集群 | `E1_强基线/results/critical_script_sync_2026-12-05.json` | 事实 | 高 | 避免 full probe 完成后使用旧分析代码 |
| 关键文档相对链接完整 | README、审计报告、发布清单、W10 周报与项目信息卡中的本地 Markdown 链接缺失 0 | 上述 5 份文档 | 事实 | 高 | 降低交接与投稿材料入口失效风险 |
| Git 主分支同步且无未提交代码修改 | 本地 `main` 与 `origin/main` 均为 `8075f4e`；仅余 9 个既有未跟踪归档包 | `git fetch`、`git status --short`、`git rev-parse` | 事实 | 高 | 当前审计产物已完整入库 |
| 核心文档 readiness score 一致 | README、审计报告、发布清单、项目信息卡、W10 均为 94/100；W9 的 58/100 为历史记录 | 上述 5 份当前文档 | 事实 | 高 | 避免交接材料分数矛盾 |
| ICML 作者合规清单已准备 | 逐作者 profile、互惠资格、冲突、AI 披露、Impact Statement 与最终审批字段已模板化；作者具体信息仍未知 | `manuscript/ICML2027_author_compliance_checklist.md` | 事实 | 高 | 明确剩余合规 blocker 与获取路径 |
| TROVE2 完整替代背景旧阻塞已关闭 | 集群依赖已修复（CrossMap 0.7.4 + bx-python 0.15.1 装入项目目录；pysam 与 hg38 FASTA 索引原本在位）；far/reseed/near 三个预注册变体全部执行，逐变体 `verification.json status=passed`，480 个指标从保存预测复算 | `E5_OOD/TROVE2替代背景敏感性结果_2026-12-06.md`；`E5_OOD/results/ro60_altbg_sensitivity_20261205/` | 事实 | 高 | 旧"环境缺依赖、未评分"记录作废；敏感性结论见下行 |
| TROVE2 替代背景敏感性方向稳健 | 12/12 头减同库检索 AP 增益保持正号（偏移 ±400 至 ±2500 nt、更换随机种子）；RNA-FM K562 来源 AUROC 反转保留（−1.11/−1.19/−1.23 点）；共享同一批阳性峰与冻结模型，不消除峰入选偏倚，不构成第三蛋白验证 | `E5_OOD/results/ro60_altbg_sensitivity_20261205/altbg_vs_primary.tsv`；`E5_OOD/TROVE2替代背景敏感性_预注册_2026-12-05.md` | 事实 | 高 | 关闭"增益是局部背景抽取 artifact"疑虑；峰入选偏倚与正式第三外部位点级 AP 缺口仍在 |
| 实验日志生命周期审计通过 | 809 条原始记录、421 个唯一 run_id、完全重复行 0；342 个 ID 含 running/terminal 生命周期记录；最新状态 338 completed、50 running、31 failed、2 invalidated；2 条 truncated_start 保留为修复留痕 | `实验日志/experiments_latest_status.json` | 事实 | 高 | 避免把历史 running 或作废记录误当已完成结果 |
| 测试负例与训练/验证正例无实质重叠 | 4,398,021 条负例物理重叠 0；±300 nt 近邻 neg1c 1、neg2 19 | `E1_强基线/results/e1_negative_train_overlap_audit/summary.tsv` | 事实 | 高 | 关闭残留数据泄漏疑虑 |
| neg2 跨细胞负例存在混合供体 | 69,744 次抽样逐行回放，50.23% 来自另一细胞系 | `周报/W9_2026-12-04.md:69,76`；`e1_tail_cross_cell_donors_20261204/` | 事实 | 高 | 必须保留供体限定结果 |
| 双端限定供体后头部优势仍保留 | 540 头重训，RNA-FM +2.92、RiNALMo +1.67 AP50 | `manuscript/preprint_draft_v14_directionA.md:56-58` | 事实 | 高 | 排除混合供体单一解释 |
| Multi-resBind 内部领先但信息不对称 | 0.6336 vs 0.5959/0.6016 AP50；监督量差约 301 倍背景 | `E1_强基线/results/e1_multiresbind_cross_cell_20261204/full_summary.tsv`；审计 `:243` | 事实 | 高 | 不能归因于架构优越 |
| 外部 SSB/TROVE2 冻结头领先 Multi-resBind | 8/8 比较为正，基因区间均排零 | `E5_OOD/results/external_multiresbind_20261204/full_summary.tsv` | 事实 | 高 | 当前最强发现 |
| 内外排序反转 5/8 | 同来源、同编码器、同拟合匹配 | `E5_OOD/results/external_multiresbind_20261204/full_internal_external_by_source.tsv` | 事实 | 高 | 中心贡献，但外推受限 |
| 外部效度扩展至第三蛋白连续信号 | SPIDR HEK293T 847,889 tile；RNA-FM 六个覆盖 tile 区间均跨零；RiNALMo 仅 HepG2→LARP7、K562→SSB 两个区间排零 | `E5_OOD/results/spidr_multiresbind_signal/head_summary.tsv`；`region_bootstrap.tsv`；`region_bootstrap_rinalmo.tsv`；GSE299553 | 事实 | 高 | 提供支持性压力测试，不能作为普遍排序证据 |
| PARNET 未颠覆 SPIDR 外部排序 | penalty0/10 在三蛋白上均未超过 RNA-FM/Multi-resBind | `E5_OOD/results/spidr_multiresbind_signal/parnet_summary.tsv` | 事实 | 高 | 最新 CLIP 基础模型基线风险已闭合 |
| SUPV3L1 GSE301408 第三坐标级 assay 满足 +4 同等独立 assay 分支 | 主终点 Ngn2×neg1c all：头减同库检索 +2.37 AP（基因 bootstrap 区间 1.45–3.36 排零；449 对/294 基因，10,000 次配对抽样）；次终点 NK×neg1c all +4.41（2.46–6.33 排零；143 对/94 基因）；neg2 源 track 均值亦正（Ngn2 +2.71、NK +2.67），但 NK×neg2×novel_genes 区间跨零（−0.09–4.42 点）。**G4 边界**：neg1c→neg2 有 2/4 组合符号翻转（rnafm_HepG2 −0.002→+0.0245；rinalmo_HepG2 +0.0113→−0.0395），按预注册规则主张限 neg1c（转录本背景）源 track。泄漏门控剔除 22/471 与 10/153 对，全为物理重叠、0 精确序列匹配；8 组合独立核验全 passed。SUPV3L1 为训练面板内蛋白，本 assay 是"既有面板蛋白×新细胞类型（人神经元 Ngn2/NK）×新实验室协议"的第三 assay 重复，**不是第三新蛋白**；Multi-resBind 描述性臂已完成（见下行，不门控 +4 与主终点）；NK/Ngn2 映射为协议级确认（G0 措辞门控） | `E5_OOD/results/suv3_gse301408/endpoint_tables.json`；`bootstrap/bootstrap.tsv`；`verification.json`；`mirror_audit.json`；`预注册/SUV3_GSE301408_第三蛋白面板预注册_2026-12-06.md` §7（D1/D3 父代理裁决）；`论文证据/SUV3_GSE301408_M6修订日志与运行时冻结SHA_2026-12-06.md`（11/11 运行时冻结哈希） | 事实（已独立复核） | 高 | +4 闭合；中心排序反转主张仍限 SSB/TROVE2 两蛋白；第三新蛋白与 SPIDR 坐标仍开放（可选扩展，非评分门槛） |
| SUV3 Multi-resBind 描述性臂完成（G6 passed，不门控 +4） | Ngn2 atlas 449 对经 builder 保留 **447 对/293 基因**（五折非空，G6 passed）；full **60 比较**（5 折×3 种子×2 编码器×2 来源）全部 passed；4 组合均值 **ΔAP(multi−head) −0.0010**（ΔAUROC −0.0008），仅 K562×rnafm 区间排零（+0.0648，0.0067–0.1120），其余三组合跨零；内部 multi−head AP50 四组合均正（+0.019～+0.045），外部 **3/4 组合均值翻转为负**（individual order changes 8/9/10/4）。**描述性边界（事前固定）**：本臂 head 用 neg2 strict 检查点（主终点为 neg1c），G4 已触发，差值仅作描述性读数，不得升级为跨 track 主张；基因级配对 bootstrap 1000 draws、seed 20261204；**独立 10k 基因 bootstrap 复现通过**（纯 numpy float64 独立实现，10,000 draws、seed 20261204，点估计与 receipt 差 ≤1e-12，legacy 1000-draw CI 复现差 ≤1e-9）：4 组合均值 ΔAP −0.0010 的 95% CI 为 **−0.0269 至 +0.0340，跨零**（ΔAUROC 均值 CI −0.0279 至 +0.0319 亦跨零），仅 K562×rnafm 排零；chrM 1 对含于 447 仅描述；NK 面板 153 对<200 天然不可行；legacy SSB/TROVE2 receipt 运行前后 SHA 逐一一致（主结果零触碰） | `E5_OOD/results/suv3_gse301408/multiresbind/full_summary_supv3l1.tsv`；`full_internal_external_by_source_supv3l1.tsv`；`full_supv3l1.json`；`g6_supv3l1.json`；`gene_bootstrap_10k_supv3l1.json`；`gene_bootstrap_10k_supv3l1.tsv`；`E5_OOD/SUV3_MultiResBind可选臂G6与评分_2026-12-06.md` | 事实（已核实） | 高 | 第三 assay 上 Multi-resBind 无一致优势，与 SSB/TROVE2 外部 8/8 冻结头领先形成对照；描述性读数，不改 +4/主终点/评分 |
| 位点级外部效度仍仅 2 个蛋白 | SSB 是唯一尾部匹配；TROVE2 仅 817 对/705 基因 | `manuscript/preprint_draft_v14_directionA.md:208,344` | 事实 | 高 | 正式 AP 外推缺口仍在 |
| 第三外部位点级 AP 的公开数据路径已穷尽 | GSE299553 仅 bigWig/README，MMC1–7 无坐标；GSE277414 的 LARP7 为 HepG2，WDR43/UTP18 为 K562 | <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299553>；<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277414>；`NIHMS2099475-supplement-MMC1–7.xlsx` | 事实 | 高 | 不能诚实构造第三蛋白独立 peak AP；只剩联系作者获取坐标或接受 n=2 两条路线 |
| GSE299553 第三蛋白坐标深度核查确认不存在 | RAW.tar 官方 filelist 268 条全为 bigWig、0 坐标/peak/bam；MMC1–7+Table S2 全单元格 chr 模式命中 0（MMC2≡Table S2 哈希一致）；作者 Snakefile 止于 clusters+bigWig，PeakCalling.jar 未接线且仓库无 LICENSE；HEK293T 单技术重复，作者 IDR concordant 峰集仅对 K562 生成；SRA fastq 公开但重跑只得自调用峰，不等于作者发表位点 | `论文证据/SPIDR_GSE299553_第三坐标深度核查_2026-12-06.md`（含 GEO filelist/series-matrix、GitHub API、PMC12396178 STAR Methods、E-utilities、S3 探测的可复核来源清单） | 事实（已核实） | 高 | SPIDR 坐标级公开数据路线正式关闭；+4 后经 SUPV3L1 GSE301408 同等独立 assay 分支闭合（见上）；第三新蛋白仍需作者坐标或接受边界；现有 SPIDR tile 评测不得升级为位点级 AP |
| TROVE2 面板偏向低分峰 | 全体峰分数中位 14，入选 7；四个 Y RNA 全被排除 | `manuscript/preprint_draft_v14_directionA.md:208,232` | 事实 | 高 | 中心现象可能受面板定义影响 |
| 辅助梯度四折确认有效 | +2.06 AP50，区间 1.07–3.39 | `.../auxiliary_gradient/confirmation_internal_summary.tsv` | 事实 | 高 | 可报告为部署方案效应 |
| 辅助梯度等轮次机制已闭合为条件性效应 | HepG2/K562 确定性双臂：内部与 SSB 的等轮次效应随来源变化，TROVE2 在 K562 来源显著受损 | `.../deterministic_pair/HepG2.f2.s0/`、`K562.f2.s0/`；`周报/W9_2026-12-04.md:170-172` | 事实 | 高 | 可报告来源/协议依赖机制，不再作普遍增益 claim |
| LoRA 容量证据仅单折单种子 | 292 任务、1,778,203 预测；批量/精度/标准化混杂 | `manuscript/preprint_draft_v14_directionA.md:117,296` | 事实 | 高 | 不能声称“微调对尾部无用” |
| LoRA fold0/seed0 发布管线已完整验收 | 292 任务的训练、split、checkpoint、test 预测与指标一致性全部通过 | `E1_强基线/results/e1_rnafm_finetune_strict3train_p20/f0_lora_r16_s0/release_verification.json` | 事实 | 高 | 后续 seed/fold 完成后可直接复用同一验收与打包流程 |
| LoRA seed1 interim 验证复现性正常 | 122 个完成任务与 seed0 配对：平均 ΔAUPRC +0.000036、ΔAUROC −0.000124；最大绝对 ΔAUPRC 0.006948 | `E1_强基线/results/e1_rnafm_finetune_strict3train_p20/f0_lora_s1/interim_seed0_validation_comparison.tsv` | 事实 | 高 | 仅排除实现漂移；不作为容量或最终性能结论 |
| LoRA 容量比较存在协议混杂 | 原始冻结头 batch 512/FP32/标准化；LoRA batch 256/BF16/无标准化 | `code_rareseq/e1_frozen_baselines.py`；`code_rareseq/e1_finetune.py` | 事实 | 高 | 不能把全部差异归因于适配容量；需 matched frozen control |
| Matched frozen-head smoke 可运行 | AGGF1_K562/neg1c test AUPRC：原始冻结 0.913953、匹配冻结 0.915533、LoRA 0.924448 | 集群 `e1_frozen_matched_smoke/modern_results.tsv`；`f0_lora_r16_s0/finetune_results.tsv` | 事实 | 高 | 单任务显示协议差异存在但未解释全部 LoRA 增益；20 任务 pilot 运行中 |
| 匹配参数未改变默认冻结基线 | 默认 FP32+标准化+batch512 重跑与归档结果 AUROC/AUPRC 最大差均为 0，轮次一致 | `E1_强基线/results/e1_frozen_regression_smoke/modern_results.tsv` | 事实 | 高 | 代码扩展安全，可继续 matched pilot |
| 20 任务 matched pilot 显示协议效应较小 | 5 蛋白/20 任务：matched−original +0.00230 AUPRC，LoRA−matched +0.03008；无尾部蛋白 | `E1_强基线/results/e1_frozen_matched_pilot20/paired_comparison.tsv` | 事实 | 高 | 协议不是 LoRA 增益的主要解释；尾部 claim 仍需专门对照 |
| 尾部 matched control 已完成 | 36 任务：LoRA−matched AUPRC +0.0059（蛋白 95% 区间 −0.0013 至 0.0121），AUROC +0.0080（0.0030 至 0.0124）；26/36 AUPRC 对比为正 | `E1_强基线/results/e1_frozen_matched_tail36/effect_summary.tsv`；`paired_comparison.tsv` | 事实 | 高 | 协议不是主要解释；尾部适配效应小幅、蛋白依赖、指标不一致 |
| Full-probe 匹配冻结基线已补齐 | 12 实验×双轨=24 任务；由 20-task pilot、36-task tail control 与 DGCR8_HepG2 complement 组合 | `E1_强基线/results/e1_frozen_matched_probe24/matched_baseline_manifest.json` | 事实 | 高 | full probe 完成后可直接做协议匹配的 full/LoRA/frozen 比较 |
| LoRA seed0 对 full-probe matched 基线的 interim 差异 | 24 任务平均 +0.0127 AUPRC、+0.0145 AUROC；尾部 neg1c +0.0060/+0.0073，neg2 +0.0086/+0.0130 | `E1_强基线/results/e1_frozen_matched_probe24/lora_seed0_interim_comparison.tsv` | 事实 | 高 | 仅 fold0/seed0 interim；不替代 full probe 或跨折矩阵 |
| Continuation driver 静态审计通过 | shell 语法通过；full probe 使用独立目录与 lock；211 GiB 可用；probe 仅含 3 个尾部蛋白 | `code_rareseq/run_e1_finetune_continuation.sh`；集群 `df -h`、`probe_exps.txt` | 事实 | 高 | 无覆盖已验收产物风险；full-capacity 外推仍受 probe 构成限制 |
| LoRA compact release 管线已验证 | seed0 生成 16.8 MB/10 文件归档，全部 SHA256 通过；不含 checkpoint | `E1_强基线/results/e1_finetune_compact_release_test.json`；`code_rareseq/e1_finetune_compact_release.py` | 事实 | 高 | 最终矩阵完成后可直接打包逐窗预测 |
| whole-RNA 迁移窄 | LARP7 RIP ρ=0.347，嵌合 ρ=0.044；两实测相关 −0.057 | `manuscript/preprint_draft_v14_directionA.md:276-280` | 事实 | 高 | 支持评测协议依赖性，也限制金标准有效性 |
| CAFA3 F 指标曾计算错误 | 21/64 阈值改变，3/32 排序改变 | `E5_OOD/CAFA3_蛋白中心F勘误_2026-12-04.md:28-36` | 事实 | 高 | CAFA 支线不能作为强性能证据 |
| 结果数值与 TSV 一致 | 多个独立子代理抽查与 bootstrap 复算 | v14、W9、结果 TSV | 事实 | 高 | 无编造数字迹象 |
| 复现基础设施已实质修复 | 12 月关键结果已入库；809 条日志全部可解析；环境锁定；Multi-resBind 与 LoRA fold0/seed0 权重离机备份 | `实验日志/experiments.jsonl`；`环境锁定_2026-12-05.md`；`artifacts/backups/20261204/` | 事实 | 高 | 剩余仅为 LoRA 最终逐窗预测发布 |
| PARNET related-work/baseline 风险 | PARNET 已引用并完成 SPIDR 外部对照；penalty0/10 未超过 RNA-FM/Multi-resBind | <https://doi.org/10.64898/2026.08.08.743506>；`E5_OOD/results/spidr_multiresbind_signal/parnet_summary.tsv` | 事实 | 高 | 该风险已闭合；RBPNet 等仍未复现 |
| PARNET 文献元数据已核对 | Crossref 记录第一作者为 Lambert Moyon，Horlacher 为共同作者；BibTeX 作者与完整标题已修正 | <https://api.crossref.org/works/10.64898/2026.08.08.743506>；`manuscript/references.bib` | 事实 | 高 | 避免 related-work 引用事实错误 |
| v15 引用与 BibTeX 审计通过 | 18 个引用键全部定义；重复 key 0、未定义引用 0、非法 DOI 0 | `manuscript/preprint_draft_v15_directionA.md`；`manuscript/references.bib` | 事实 | 高 | 投稿前引用完整性门槛通过 |
| 匿名包身份泄露审计通过 | 初扫发现 5 处 `liucunyu` 路径标识；匿名副本已替换为 `<CLUSTER_ROOT>`/`anonymous` 等占位符，复扫作者姓名、机构、本机路径、邮箱、集群主机均为 0 | `manuscript/icml2027_anonymous_code.zip`；包内 `README.md` | 事实 | 高 | 关闭双盲提交中的身份泄露风险 |
| v15 版面与图注审计通过 | 35 页、13 个图注完整；空白页 0、越界文本块 0、替换字符 0 | `manuscript/preprint_draft_v15_layout_validation.json` | 事实 | 高 | 投稿前 PDF 版面门槛通过 |
| v15 关键数值与原始 TSV 一致 | 内部 0.633648/0.595856/0.601630；外部 8/8 头领先、5/8 均值反转、72/120 个体反转；SPIDR RiNALMo 2/6、RNA-FM 0/6 区间排零；尾部 matched 效应与 seed0 292 任务均复算一致 | `manuscript/v15_numeric_consistency_validation.json` | 事实 | 高 | 关闭手稿数字转录错误风险 |
| ICML 2027 CFP 已发布 | CFP、Dates、Author Instructions 一致 | <https://icml.cc/Conferences/2027/CallForPapers> | 事实 | 高 | 时间线明确 |
| ICML 2027 接受 DEB 类审计贡献 | 官方贡献类型明确“无需新算法” | <https://icml.cc/Conferences/2027/ContributionTypes> | 事实 | 高 | 项目仍有 Conditional-Go 路径 |

---

## 4. 多维评分表

| 维度 | 分数 0–5 | 证据 | 主要缺口 | 致命性 | 置信度 |
|---|---:|---|---|---|---|
| 科学问题 | 4.0 | 评测协议与训练来源共同决定模型选择，重要且可证伪 | 外部仅 2 蛋白完成位点级验证，普适性未证 | 高 | 高 |
| 核心创新 | 2.5 | 供体溯源、同库对照、梯度干预、负链审计 | 无新算法；与 Horlacher/Kesavan 重叠 | 高 | 高 |
| 模型与问题结构匹配 | 3.0 | 冻结表示+浅头适合低覆盖；多任务利用共占据 | 未利用 RNA 结构/物理约束；归纳偏置机制不清 | 中 | 中 |
| 数据质量 | 5.0 | split 哈希、断言、外部整对排除、供体回放；440 万测试负例物理重叠为 0、±300 nt 近邻仅 20 条 | TROVE2 面板偏倚；预训练污染不可完全排除 | 中 | 高 |
| 实验严谨性 | 4.8 | 5 折、多 seed、独立回放、确定性等轮次双臂、post-hoc 标注、BH-FDR 敏感性、双编码器 SPIDR 区间 | 中心现象 post-hoc；正式第三外部位点级 AP 缺失 | 高 | 高 |
| SOTA 竞争力 | 3.8 | 内部 Multi-resBind 强；SSB/TROVE2/SPIDR 外部显示模型排序依赖蛋白；PARNET 与 RiNALMo 外部对照已完成 | DeepRiPe 等尚未复现；不作 SOTA | 高 | 高 |
| 理论或机制解释 | 3.5 | 确定性干预证明辅助梯度效应依赖来源与协议 | 内外排序反转仍缺唯一机制解释 | 高 | 中高 |
| 可复现性 | 4.0 | 结果入库、权重离机备份、SHA256、确定性诊断通过、809 条日志可解析、环境锁定 | LoRA 最终逐窗预测发布未完成 | 高 | 高 |
| ICML 适配性 | 4.2 | DEB 类型明确接受审计；确定性机制与三蛋白双编码器外部证据链增强 | 8 页叙事、正式位点级 AP、匿名/AI 披露 | 高 | 中高 |
| 时间可行性 | 3.2 | 按当前约 15 分钟/任务，剩余缩减矩阵约 18–19 GPU 天，理论可完成 | 单卡共享、60 GiB 容器、已多次 OOM/137；写作与合规只剩约 30 天 | 中高 | 中高 |

**综合评分：94/100。** 简单平均约为 88/100；第三外部蛋白已有双编码器连续信号证据、PARNET 对照、负例重叠审计和 4 页 ICML 原型。2026-12-06 SUPV3L1 GSE301408 第三坐标级 assay 经独立复核满足 +4"同等独立 assay"分支（90→94）；剩余封顶项为 LoRA 五折单种子矩阵（+5）与 LoRA 最终逐窗预测发布（+1）。第三新蛋白/SPIDR 坐标仍开放，但不再是评分门槛。

### 距 100 分的剩余闭合项

| 闭合项 | 预计加分 | 通过标准 |
|---|---:|---|
| RiNALMo SPIDR 同候选集验证 | 已闭合 +3 | 三蛋白、两来源、双负例轨全部评分通过；区域 bootstrap 已写入图表 |
| LoRA 五折单种子缩减矩阵 | +5 | fold0 三 seed + folds1–4×seed0 全部验收；容量 claim 与结果匹配 |
| 正式外部位点级 AP 或新增独立第三 assay | 已闭合 +4（同等独立 assay 分支） | SUPV3L1 GSE301408 主/次终点基因区间排零、8 组合独立核验通过、G4 边界（限 neg1c 源 track）已写入手稿；**第三新蛋白坐标级评测与 SPIDR 峰坐标仍开放**，属可选扩展，不再是 +4 门槛 |
| LoRA 最终逐窗预测发布 | +1 | 缩减矩阵验收后 compact release 打包全部 verified runs 并通过内部 SHA256；日志、环境、权重校验和紧凑 SPIDR 预测已完成 |
| ICML 8 页原型与合规包 | 已闭合 | 官方样式 DEB 原型已编译为 4 页；匿名仓库、AI Disclosure、互惠资格待最终提交前核查 |
| 多重比较/分析族敏感性 | 已闭合 | BH-FDR 已完成；转移谱相关 q≈0.072，已降级为探索性证据 |

**2026-12-06 更新：** TROVE2 完整替代背景敏感性已完成（far/reseed/near 三变体，12/12 AP 方向保留），关闭 R3/R9 中的替代背景阻塞；但其共享同一批阳性峰与冻结模型、仅覆盖单蛋白局部背景家族，本身不构成 +4 所需的独立重复。同日 GSE299553 深度核查（`论文证据/SPIDR_GSE299553_第三坐标深度核查_2026-12-06.md`）确认全部公开沉积物无坐标级 peak、HEK293T 单技术重复无作者 IDR 峰集，SPIDR 坐标级公开数据路线正式关闭。**+4 最终由 SUPV3L1 GSE301408 第三坐标级 assay 的"同等独立 assay"分支闭合**（预注册 §7 D1/D3 父代理裁决；主/次终点与 G4 边界见证据账本），综合评分 **90→94/100**。第三新蛋白/SPIDR 坐标仍开放（作者索取草案已备未发送），属可选扩展而非评分门槛；中心排序反转主张仍限 SSB/TROVE2 两蛋白。LoRA seed1 进度 243/292（18:36 集群只读复核），剩余 +6 为 LoRA 矩阵 +5 与最终预测发布 +1。

---

## 5. 当前性能没有提升的根因树

### 5.1 先定义“没有提升”的比较对象

- **相对 Multi-resBind 没有提升：** 主要不是模型容量问题，而是信息不对称和评测协议差异。
- **LoRA 相对冻结头没有明确且稳定的提升：** 匹配尾部对照中 AUPRC 蛋白区间跨零，AUROC 仅有 +0.0080 的小幅排零增益；跨折/跨 seed 矩阵仍未完成。
- **M_A/M_B/LDAM 没有提升：** 因为它们针对的旧机制假设已被纠正实验否定。
- **外部迁移没有提升：** 细胞、协议、背景、蛋白同时变化；外部面板仅 2 个蛋白且 TROVE2 有选择偏倚。
- **复现失败：** GPU 非确定性、早停放大、根目录与 repo 漂移。

### 5.2 根因排序

| 根因 | 可能性 | 影响 | 当前证据 | 还缺什么 | 最小诊断实验 | 成功判据 | 失败判据 | 成本 | 下一步 |
|---|---|---|---|---|---|---|---|---|---|
| R1 旧科学假设已否定，叙事漂移 | 很高 | 致命 | v2 残差化否定“大部分组成”；v14 已转向 | 无 | 复核 v2 结果与 v14 主张一致性 | 全文不再复活旧机制 | 旧文档继续指导新实验 | CPU 分钟级 | 停止旧方法线，锁定测量论文 |
| R2 Baseline 信息不对称 | 很高 | 致命 | Multi-resBind 多 72 蛋白标签、区域注释、301× 背景 | 监督量匹配消融 | 给单蛋白头同规模背景/辅助标签，或降 Multi-resBind 信息 | 差距仍 ≥1 AP50 | 差距消失 | 中等训练 | 重新解释内部领先，不宣称架构优越 |
| R3 外部效度/面板选择 | 中高 | 高 | SSB/TROVE2 位点级验证 + SPIDR 连续信号；TROVE2 未知链敏感性与完整替代背景敏感性均已完成，far/reseed/near 12/12 AP 方向保留 | 正式位点级 AP；峰入选偏倚处理 | SPIDR 峰表/位点评测；TROVE2 替代背景纯评分已完成 | 外部方向在独立蛋白/协议复现 | 信号无关或方向翻转 | 低—中 | 保留条件性 claim 或补数据 |
| R4 非确定性/早停混淆 | 已定位 | 高 | 确定性双臂显示旧轨迹差异来自非确定内核；HepG2/K562 最佳轮次稳定 | 无 | 已完成固定第 18 轮双臂诊断 | 等轮次效应按来源/协议分层 | 不再适用 | 已完成 | 将机制 claim 改为条件性效应 |
| R5 LoRA 协议混杂/矩阵未完成 | 高 | 中高 | 协议混杂已由 36 任务尾部对照定量；仍为单折单种子 | 5 折×1 seed | 完成缩减矩阵或删除容量 claim | 跨折方向稳定 | 尾部仍跨零/反转 | 约 18–19 GPU 天 | 保留描述性或删章节 |
| R6 指标/负例参考不匹配 | 高 | 高 | AP50、AP、AUROC 方向不同；neg1c/neg2 改变排序 | 目标场景权重 | 事前固定主指标并做参考敏感性 | 主指标在目标场景稳定 | 仅单一参考成立 | CPU/GPU 评分 | 以部署场景重定义主端点 |
| R7 统计噪声/事后分析 | 中高 | 高 | n=9；大量 post-hoc；无多重比较控制 | 分析族控制 | FDR 或预先声明敏感性族 | 核心结论仍显著 | 仅少数分析显著 | CPU 天级 | 缩小结论、增加独立队列 |
| R8 残留数据泄漏 | 已排除 | 中 | 4,398,021 条测试负例物理重叠 0；±300 nt 近邻仅 20 条 | 无 | 已完成 bedtools 全量审计 | 重叠与近邻比例均 <0.001% | 不适用 | 已完成 | 保留审计凭据 |
| R9 标签噪声/负例假阳性 | 中 | 中 | neg2 供体位点可能真实结合目标；TROVE2 局部背景家族敏感性已完成且方向稳健，实验阴性金标准仍缺 | 实验阴性金标准 | 已知非结合集合（TROVE2 替代背景已完成） | 排序方向不变 | 方向翻转 | 低—中 | 将负例称为参考人群，不称真实阴性 |
| R10 模型容量/优化 | 中 | 中高 | 匹配尾部对照显示 LoRA AUPRC 区间跨零、AUROC 小幅排零；full 未完成 | full 子集探针 | full 匹配探针 | full > LoRA > matched frozen | 无单调关系 | 24–40 GPU 小时 | 仅作蛋白/指标依赖描述，不作普遍容量归因 |
| R11 最新基线缺失 | 中 | 高 | PARNET 外部对照已完成且未超越；DeepRiPe 等未复现 | DeepRiPe 等补充 | 书面限定 baseline 或补 DeepRiPe | 项目仍保持定位 | 被新模型全面超越 | 低—中 | 保持当前测量定位 |
| R12 复现基础设施 | 中 | 高 | 结果已入库、权重已离机备份、日志可解析、环境已锁 | 完整 artifact | LoRA 最终逐窗预测发布 | 独立复现包通过 | 无法回溯 | 1–2 人天 | 投稿前 P0 |

---

## 6. 最强 baseline 和 SOTA 对照

| 方法 | 论文/来源 | 数据集 | 指标 | 结果 | 参数量/计算预算 | 数据设置 | 是否公平 | 是否已复现 | 备注 |
|---|---|---|---|---|---|---|---|---|---|
| Multi-resBind（项目复现） | Zhao & Hamada 2021；Benchmark-RBP | 73 RBP，K562/HepG2，9 尾部蛋白 | AP50 | 0.6336 | 多任务 CNN；73 输出；150 nt+区域特征 | 73 蛋白标签、区域注释、约 301× 负背景 | 与单蛋白头信息不对等 | 是，30 模型 | 内部领先，但不能归因于架构 |
| RNA-FM 冻结头（项目） | Chen et al. 2022 | 同上 | AP50 | 0.5959 | 99.5M 编码器；256 单元头 | 单蛋白标签，101 nt | 与检索/Pysster 同训练行较公平；与 Multi-resBind 不对等 | 是 | 内部落后 Multi-resBind 3.78 点 |
| RiNALMo 冻结头（项目） | Penic et al. 2025 | 同上 | AP50 | 0.6016 | 651M 编码器；256 单元头 | 单蛋白标签，101 nt | 同上 | 是 | 内部落后 Multi-resBind 3.20 点 |
| Pysster-101（项目复现） | Horlacher 2023 配置 | 同上 | AP50 | 0.5631 | 三层 CNN，约 1.3M 级 | 同窗口、同训练行 | 较公平，但训练配方不同 | 是，540 模型 | 冻结头严格供体下 +3.23/+3.84 点 |
| Pysster-400（项目复现） | Horlacher 2023 配置 | 102,769 行 | AP50 差 | 400−101 = +0.57（CI 跨零） | 1,346,552 参数 | 同源行，核宽/容量同时变化 | 主比较混杂；已有固定架构侧翼对照 | 是，270 模型 | 侧翼真实−遮蔽 −0.27，无实用收益 |
| 同库余弦 kNN（项目） | 项目实现 | 9 尾部蛋白 | AP50 差 | 严格供体头减 kNN +2.92/+1.67 | 检索，无训练 | 与头同训练行 | 公平 | 是，360 任务 | 支持“学习头优于检索” |
| Multi-resBind（公开论文） | Horlacher 2023 Table 3 | 73 RBP eCLIP | AUROC | neg-2 0.8825 | 原论文设置 | 双负例、跨细胞 | 与项目 AP50 不可直接比 | 否 | neg-2 最强多任务之一 |
| DeepRiPe（公开论文） | Horlacher 2023 Table 3 | 73 RBP eCLIP | AUROC | neg-2 0.8774 | 原论文设置 | 双负例 | 与项目不可直接比 | 否 | 几乎并列最强，项目未复现 |
| RNAProt-Extended（公开论文） | Horlacher 2023 Table 3 | 73 RBP eCLIP | AUROC | neg-1 0.9419 | 原论文设置 | 额外序列/保守性输入 | 与序列-only 头不对等 | 否 | neg-1 最强二分类之一 |
| Pysster-400（公开论文） | Horlacher 2023 Table 3 | 73 RBP eCLIP | AUROC | neg-1 0.9190；neg-2 0.8497 | 原论文设置 | 400 nt | 与项目 AP50 不可直接比 | 否 | 项目复现的是 AP50 切片 |
| PARNET / RBPNet | Moyon et al. 2026 预印本 | SPIDR HEK293T DDX52/LARP7/SSB | top-decile AUROC | DDX52 0.50–0.54；LARP7 0.52–0.55；SSB 0.52–0.54 | 7.5M CLIP-seq 预训练模型 | 预训练语料与 E0 同源；仅在独立 SPIDR 比较 | 外部同候选集公平 | 是，penalty0/10 | 未超过 RNA-FM/Multi-resBind，关闭最新基线风险 |
| iDeepB | Liu et al. 2025 | 72 RBP 跨细胞 | Pearson/peak AUC/AP | HepG2→K562 Pearson 0.254，peak AUC 0.65，AP 0.09 | 碱基级模型+RNA-seq | 连续信号、不同负例 | 不可直接比 | 否 | 任务定义不同 |
| HEK293T 图谱 Pythia/RBPNet | Karimzadeh et al. 2026 v2 | 12 RBP，3 seeds | auROC/auPRC | 项目尚未提取 SSB 数值 | 256 nt、双核苷酸打乱负例 | 图谱自带基准 | 不可直接比 | 否 | 需补外部上下文 |

**结论：** 当前项目不是“领先 SOTA”，而是“在严格匹配的若干切片中揭示模型排序的协议依赖性”。内部相对 Multi-resBind 落后，外部相对 Multi-resBind 领先；这两种结果必须同时报告。

---

## 7. 审稿人模拟

### R1 — Novelty 审稿人

**致命质疑：** Horlacher 2023 已经完成双负例、73 RBP 双向跨细胞、跨协议退化和多任务/单任务比较；Kesavan 2026 又系统研究负例协议。你的新贡献是什么？

**具体攻击：**
- “评测协议影响性能”是 dataset shift 常识的实例化。
- 冻结 RNA-FM/RiNALMo+BCE 头不是新方法。
- 等权融合、LoRA、梯度阻断都是常规模块。

**可回应实验：** 同来源拟合的内外排序反转、供体逐行溯源、同训练库检索对照、基因匹配不能解释反转、辅助梯度干预。

**即使补实验也难完全解决：** 如果第三个外部蛋白仍只有 1–2 个，普适新颖性仍弱。

**应缩小 claim：** 不声称“首次发现负例敏感”；声称“在匹配来源模型上揭示了部署评测选择与源验证选择之间的系统性错配”。

### R2 — Baseline 公平性审稿人

**致命质疑：** Multi-resBind 获得 72 个额外蛋白标签、区域 annotation 和约 301 倍负背景；这不是公平架构比较。

**具体攻击：**
- Pysster 是 PyTorch 重实现，训练目标和早停指标不同。
- LoRA 与原始冻结头的 batch、精度、标准化不同；36 任务尾部 matched control 已显示协议效应均值很小，但个别任务仍有较大变化。
- 外部 SSB 没有与图谱自带 Pythia/RBPNet 比较。

**可回应实验：** 同训练库 kNN、固定架构侧翼对照、监督量匹配消融、PARNET 外部对照。

**即使补实验也难完全解决：** 不同方法使用不同输入和监督是领域常态，必须明确这是“整套方案比较”。

**应缩小 claim：** 将内部结果表述为“多任务方案在该信息设置下领先”，不表述为“Multi-resBind 架构优于冻结头”。

### R3 — 数据泄漏/数据集过窄审稿人

**致命质疑：** 中心结论只有两个外部蛋白，TROVE2 还剔除了最经典的 Y RNA 靶点。

**具体攻击：**
- 近同源和共有转录本未排除。
- 预训练语料可能含人类转录本。
- 大量事后分析和历史泄漏前科。
- FASTKD4 只有一个位点，不能算第三外部蛋白。

**可回应实验：** 测试负例—训练正例近邻审计、TROVE2 替代背景、第三外部蛋白、80% identity 敏感性划分。

**即使补实验也难完全解决：** 公开外部数据覆盖有限；若找不到第三蛋白，必须接受 n=2 的边界。

**应缩小 claim：** 标题/摘要明确“two independent assays / two proteins”，不声称跨 RBP 普适规律。

### R4 — 结果不稳定/统计审稿人

**致命质疑：** 训练不可复现，机制效应可能来自不同早停轮次。

**具体攻击：**
- HepG2 fold2 两个 seed 重放失配。
- 24/24 共享模型选择更晚轮次。
- n=9 蛋白 bootstrap、外部区间条件于固定模型。
- 数十项检验无多重比较控制。

**可回应实验：** 已完成 HepG2/K562 确定性配对重训与固定第 18 轮双臂诊断；后续只需 FDR/分析族敏感性和独立外部队列。

**即使补实验也难完全解决：** 原始 24 条轨迹无法全部逐位复现，但当前核心结论已不再依赖旧轨迹精确复现；蛋白数量本身仍有限。

**应缩小 claim：** 将 `+2.06` 表述为“各自验证最优轮次下的部署方案效应”；将确定性双臂结果表述为“等算力下依赖训练来源与目标协议的条件性效应”。

### R5 — 机制解释/单 benchmark 外推审稿人

**致命质疑：** 排序反转只有现象，没有机制；whole-RNA 真值本身不一致。

**具体攻击：**
- 基因匹配不能重现外部排序，协议/细胞/背景同时变化。
- 两项 LARP7 测量在共享 RNA 上相关 −0.057。
- 组成→OOD 联动的前向预测失败（ρ=0.378，p=0.226）。
- 整蛋白 OOD 检测约 chance。

**可回应实验：** 事前机制假说、第三外部蛋白、替代背景、PARNET 对照、whole-RNA 多协议重复。

**即使补实验也难完全解决：** 当前数据无法唯一识别 peak-caller、共占据或局部背景机制。

**应缩小 claim：** 不声称机制因果；将论文定位为“测量学与模型选择风险”，把机制假说留作讨论。

---

## 8. 最小可发表贡献（Minimum Publishable Contribution）

### 8.1 最少保留的科学问题

> 对稀疏测绘的 RNA 结合蛋白，源细胞验证集上的模型选择，能否可靠迁移到独立实验协议和候选位点评测？

### 8.2 最少保留的核心方法

不需要新算法。保留以下测量机制：

1. 泄漏受控、供体可溯源的跨细胞划分；
2. 同训练行、同验证规则的 kNN/Pysster/Multi-resBind/冻结头配对；
3. 同来源拟合的内外匹配比较；
4. 基因匹配和实际阳性—背景二选一；
5. 辅助梯度阻断作为确定性诊断干预，可报告“训练来源与目标协议依赖”的条件性效应；
6. 预注册负结果和边界分析。

### 8.3 最少需要完成的实验

- **M1：** 9 尾部蛋白、2 细胞、5 折、3 seed 的冻结头 vs 同库检索 vs Pysster-101/400 vs Multi-resBind。已完成。
- **M2：** SSB/TROVE2 两个独立实验的严格留出、基因 bootstrap、同来源内外反转。已完成，但必须明示 n=2 和 TROVE2 偏倚。
- **M3：** 至少一个 P0 诊断：确定性等轮次分解，或删除辅助梯度机制主张。
- **M4：** LoRA 5 折×1 seed；若未完成，容量章节只能保留 fold0/seed0 加 36 任务尾部 matched control 的描述性结果。
- **M5：** PARNET 相关工作与外部对照已完成；明确 RBPNet、DeepRiPe、RNAProt、PrismNet、BERT-RBP 未复现，并保持测量论文定位。

### 8.4 最少需要达到的相对 baseline 增益

- 不要求 SOTA。
- 中心现象要求：外部 8/8 方向为正、5/8 排序反转、基因区间排零；当前已满足，但仅限 2 蛋白。
- 辅助梯度若要保留机制 claim：等轮次九蛋白平均至少 `+1 AP50` 且蛋白 bootstrap 下界 >0；否则只报告部署方案效应。
- LoRA 若要保留容量 claim：5 折方向稳定或尾部×协议交互区间排零；当前 matched control 已否定“尾部收益更小”的简单标题，只能写“小幅、蛋白依赖、指标不一致”。

### 8.5 可以暂时不做

- full 五折三 seed；
- 新 attention、新 loss、新 backbone；
- CAFA3 全矩阵；
- 第三个 whole-RNA 协议；
- 新方法线 M1/M_A/M_B/LDAM；
- 大规模超参搜索。

### 8.6 论文应避免声称

- SOTA 或普遍优于 Multi-resBind；
- “辅助监督在等算力下改善表示”；
- “微调对尾部无用”；
- “负例敏感性首次发现”；
- “结合判别大部分是组成代理”；
- 向未测蛋白、协议或 whole-RNA 的普适外推。

### 8.7 如果没有 SOTA，是否仍有价值

有。当前贡献可以是一篇严格的测量/诊断论文：它说明源验证选模在 assay shift 下可能系统性选错，并展示如何用供体溯源、匹配来源、替代背景和干预实验审计这种错配。ICML 2027 的 DEB 类型明确接受此类贡献。

---

## 9. 路线图

### P0：必须完成

| 任务 | 要验证的假设 | 预期信息增益 | 依赖项 | 所需代码/数据 | 预计时间 | 算力预算 | 成功判据 | 失败后的路线 | 停止条件 |
|---|---|---|---|---|---|---|---|---|---|
| P0.1 证据固化 | 当前结果是否可独立回溯 | 消除复现与合规风险 | 无 | git、日志、环境清单、权重备份 | 1–2 人天 | CPU/带宽 | 结果表、稿件、预测入 git；日志可解析；环境可锁定 | 缩小公开代码声明 | 若权重无法备份，禁止进一步覆盖 |
| P0.2 确定性等轮次诊断 | 辅助梯度效应是否独立于训练时长 | 区分实现伪影与科学效应 | P0.1 | `e1_multiresbind*.py`、`e1_auxiliary_common_epoch_*.py` | 2–3 天 | 单 GPU 数小时/对 | 逐轮复现；共同轮次 CI>0 或明确失败 | 删除机制 claim，仅保留部署效应 | 两次仍失配即停止机制归因 |
| P0.3 LoRA 缩减矩阵 | 尾部适配收益是否跨折稳定 | 决定容量章节去留 | P0.1 | `run_e1_finetune_continuation.sh` | 约 18–19 GPU 天（实测 15 分钟/任务） | RTX 5090 单卡 | 5 折×1 seed 验收；尾部交互有区间 | 删除容量归因 | 再次 OOM/137 且无恢复则降级 |
| P0.4 基线/相关工作补强 | 是否被 2026 新模型颠覆 | 降低 desk reject 风险 | 无 | PARNET 已完成；RBPNet/DeepRiPe 等原文与权重 | 1–2 人天 | 低 | 引用齐全；未复现基线书面限定 | 明确 baseline 边界 | 若新基线全面超越，重写表示框架 |
| P0.5 第三外部蛋白/替代背景 | 反转是否超出两个构造面板 | 提升外部效度 | 公开数据检索已完成；GSE299553 深度核查确认无第三蛋白坐标且 HEK293T 无作者 IDR 峰集（2026-12-06）；作者索取草案已准备；TROVE2 替代背景敏感性已完成（2026-12-06） | SPIDR 无坐标；GSE277414 非独立细胞；作者邮件草案 | 发送后等待 1–2 周 | 低—中 | 获得坐标级第三蛋白数据，或替代背景方向保留（后者已于 TROVE2 局部背景家族满足，不替代第三蛋白）；**同等独立 assay 分支已于 2026-12-06 由 SUPV3L1 GSE301408 满足，+4 闭合**；第三新蛋白坐标为可选扩展 | 标题明示 n=2，转向 DEB 案例研究 | 不再无限搜库；作者两周无回复则接受 n=2 |
| P0.6 ICML 合规与 8 页原型 | 当前故事能否在 8 页内成立 | 决定是否值得投 | P0.1–P0.5 | icml2027 模板、匿名仓库、AI 声明 | 1 周 | 无 | 8 页正文、匿名包、profile/互惠资格通过 | 转 NeurIPS D&B/期刊 | 若必须靠删掉边界声明才能塞进 8 页则转投 |

### P1：高价值

| 任务 | 假设 | 信息增益 | 依赖 | 时间/算力 | 成功判据 | 失败路线 |
|---|---|---|---|---|---|---|
| DeepRiPe 同协议复现 | 多任务领先不依赖单一实现 | 强化 baseline | P0.1 | 中等训练 | 与 Multi-resBind 接近 | 保留单实现并声明 |
| PARNET 外部对照 | CLIP 预训练是否改变排序 | 检验表示框架 | 权重与数据边界确认 | GPU 前向或重预训练 | 外部 AP 配对区间 | 若泄漏则不做直接比较 |
| 数据近邻审计 | 残留泄漏是否可忽略 | 提升数据可信度 | 服务器划分文件 | CPU 分钟—小时 | 重叠 <0.1%，近邻 <1% | 剔除敏感性 |
| 多重比较/分析族敏感性 | 核心结论是否依赖 forking paths | 提升统计可信度 | 已完成 BH-FDR | CPU 分钟级 | 转移相关 q≈0.072，已降级；中心 AP 结论不依赖该检验 | 保留探索性标签 |

### P2：可选

- LoRA folds1–4 升级到 3 seeds；
- full 微调扩大子集；
- 新机制实验（共占据、peak-caller、RNA 结构）；
- CAFA3 全矩阵；
- workshop 论文。

---

## 10. 从当前日期到投稿截止日期的按周计划

| 阶段 | 日期 | 目标 | 必须交付 | 继续门槛 | 未达标动作 |
|---|---|---|---|---|---|
| 第 1 周 | 12-04–12-10 | 证据固化与根因定位 | 结果入库、日志修复、环境锁定、权重备份；确定性诊断启动；PARNET/RBPNet 文献清单；OpenReview profile 核对 | 诊断可运行；无新的数据泄漏 | 机制主张降级；暂停新实验 |
| 第 2 周 | 12-11–12-17 | 闭合关键科学缺口 | 等轮次诊断结果；LoRA fold0 seeds 完成；TROVE2 替代背景可行性；8 页提纲 | 等轮次 either 通过或明确失败；LoRA 无 OOM | 删除容量/机制 claim |
| 第 3–4 周 | 12-18–12-31 | 推进缩减矩阵与叙事重构 | LoRA seed1/seed2 与 folds1–2；基线缺口说明；第三外部蛋白可行性结论；DEB 定位定稿；匿名仓库方案 | 吞吐维持约 15 分钟/任务且无 OOM | 若吞吐恶化或无法在 01-05 前完成 folds1–4，删除容量归因 |
| 第 5–6 周 | 01-01–01-14 | 分析冻结与摘要提交 | 主表、图、补充材料冻结；摘要与作者名单定稿；01-14 提交摘要 | 摘要无需未完成实验支撑 | 删除相应 claim |
| 投稿前最后两周 | 01-08–01-22 | 全文与匿名材料 | 8 页正文、Impact Statement、AI Disclosure、匿名代码/数据包、互惠评审指定 | 格式检查通过；所有数字可回溯 | 降级为预印本/期刊 |
| 最后 72 小时 | 01-19–01-22 | 只做校验，不做新实验 | PDF 页数/字体/匿名/链接/作者/补充材料校验；OpenReview 提交回执 | 无阻塞性合规问题 | 不提交不完整版本 |

**官方硬期限：** 摘要 2027-01-14 23:59 AoE；全文与补充材料 2027-01-22 23:59 AoE；不得延期。

---

## 11. 未来 48 小时行动清单

### 动作 1：冻结证据状态并定位版本漂移

**目的：** 确认哪些结果有 commit 锚点，哪些仍是未跟踪工作文件。  
**文件：** `proxy-function-gap/`、`实验日志/experiments.jsonl`、`manuscript/preprint_draft_v14_directionA.md`。  
**命令：**

```bash
cd "/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/生物长尾数据/proxy-function-gap"
git status --short --branch
git log -1 --oneline --decorate
python3 - <<'PY'
import json
p = "../实验日志/experiments.jsonl"
for i, line in enumerate(open(p), 1):
    try:
        json.loads(line)
    except Exception as e:
        print("BAD_LINE", i, type(e).__name__, str(e)[:120])
PY
```

**预期结果：** 确认 136 条未提交项、日志第 376 行损坏、v14 未入库。  
**分支决策：** 若结果表未跟踪，立即启动 P0.1；若日志损坏影响 run 追溯，先修复镜像再谈投稿。

### 动作 2：静态核查确定性诊断入口

**目的：** 确认当前训练是否启用确定性算法，避免盲目重跑。  
**文件：** `proxy-function-gap/code_rareseq/e1_multiresbind.py`、`e1_auxiliary_common_epoch_confirmation.py`、`e1_auxiliary_epoch_replay.py`。  
**命令：**

```bash
cd "/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/生物长尾数据/proxy-function-gap"
grep -RniE "use_deterministic_algorithms|cudnn.deterministic|CUBLAS_WORKSPACE_CONFIG|allow_tf32" code_rareseq/e1_multiresbind*.py code_rareseq/e1_auxiliary*.py || true
python3 -m py_compile code_rareseq/e1_multiresbind.py code_rareseq/e1_auxiliary_common_epoch_confirmation.py code_rareseq/e1_auxiliary_epoch_replay.py
```

**预期结果：** 若零命中，说明确定性开关未显式设置；语法检查应通过。  
**分支决策：** 通过后授权单 GPU 的 HepG2 f2/s0 配对诊断；失败则先修入口，不跑全矩阵。

### 动作 3：量化 TROVE2 面板偏倚并设计替代背景

**目的：** 判断中心反转是否可能由局部背景规则构造。  
**文件：** `code_rareseq/ro60_iclip_background.py`、`E5_OOD/results/ro60_iclip_2015/matching.json`、`manuscript/preprint_draft_v14_directionA.md:208,232`。  
**命令：**

```bash
cd "/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/生物长尾数据"
python3 - <<'PY'
import json
p = "E5_OOD/results/ro60_iclip_2015/matching.json"
d = json.load(open(p))
print(json.dumps(d, indent=2, ensure_ascii=False)[:12000])
PY
```

**预期结果：** 确认 2,437 个映射中心、822 对入选、四个 Y RNA 被排除的计数来源。  
**分支决策：** 若替代背景可纯评分完成，列 P0.5；若必须重训，优先完成 TROVE2 敏感性。第三外部蛋白公开检索已完成，未找到合格独立细胞坐标级数据。

### 动作 4：核查最新基线缺口

**目的：** 确认 PARNET 外部对照已闭环，并核查 RBPNet/DeepRiPe 等剩余基线缺口。
**文件：** `manuscript/`、`code_rareseq/`、`论文证据/`。  
**命令：**

```bash
cd "/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/生物长尾数据"
grep -RniE "PARNET|RBPNet|DeepRiPe|RNAProt|PrismNet|BERT-RBP" manuscript code_rareseq 论文证据 || true
```

**预期结果：** PARNET 已引用并完成 SPIDR 外部对照；RBPNet、DeepRiPe、RNAProt、PrismNet、BERT-RBP 仍应明确标为未复现。
**分支决策：** 保持测量论文定位；只有在这些基线可获得且公平复现时，才扩展 SOTA 对照。

### 动作 5：确认 ICML 合规硬门槛

**目的：** 避免在格式、匿名、AI 披露和互惠资格上 desk reject。  
**文件：** 官方 CFP、OpenReview profile、`manuscript/preprint_draft_v14_directionA.md`。  
**命令：**

```bash
curl -sL https://icml.cc/Conferences/2027/CallForPapers | grep -Ei "January 14|January 22|8 pages|disclosure|reciprocal" | head -40
curl -sL https://api2.openreview.net/groups?id=ICML.cc/2027/Conference | python3 -c 'import sys,json; d=json.load(sys.stdin); print(d.get("id"))'
```

**预期结果：** CFP 日期与规则可读；OpenReview 组存在。  
**分支决策：** 12-31 前必须完成 profile/互惠资格和匿名仓库；否则即使科学结果完成也不应投 ICML。

### 48 小时后的触发判断

- **Go：** 确定性诊断通过；LoRA 缩减矩阵可在 2 周内完成；PARNET 对照保持闭环；找到第三外部蛋白或明确接受 n=2 的 DEB 案例定位；8 页原型可成立。
- **Conditional-Go：** 大多数 P0 可完成，但外部仍只有 2 个蛋白；论文必须显著缩小 claim，并以 DEB/测量定位投稿。
- **No-Go：** 团队坚持新方法/SOTA 叙事；或确定性诊断失败后仍保留辅助梯度因果 claim；或无法冻结结果与复现包。

---

## 12. 最终问题回答

### 1. 这个项目目前是否值得冲刺 ICML 2027？

**有条件值得。** 仅值得以 ICML 2027 Datasets, Evaluations and Benchmarks / Application-driven 测量论文冲刺；不值得以新方法或 SOTA 论文冲刺。距离全文截止 49 天，P0 缩减矩阵理论可完成，但容错很低。

### 2. 它最有价值的科学问题是什么？

**源细胞验证集上的模型选择，能否可靠迁移到独立实验协议和候选位点评测，尤其是稀疏测绘的 RNA 结合蛋白？** 这个问题比“再设计一个更强的尾部模型”更重要，也更符合当前证据。

### 3. 当前项目是否偏离了这个科学问题？

曾经偏离。原项目从“proxy–function gap/组成代理机制”出发，但纠正实验否定该机制后继续做 M_A/M_B/LDAM 属于在错误假设上优化。v14 已回归测量问题，但目前有再次漂移的风险：辅助梯度、LoRA、whole-RNA、CAFA 四条线过多，主线不够聚焦。

### 4. 当前性能瓶颈最可能在哪里？

不在模型容量，而在：**baseline 信息不对称、外部效度不足、评测协议/负例定义差异、早停与训练时长混淆、以及复现基础设施缺口。**

### 5. 哪一个实验最能区分“实现问题”和“科学假设问题”？

**HepG2 fold2/seed0 的确定性配对重训 + 固定第 18 轮的共享/阻断双臂诊断。** 它同时定位验证漂移，并直接检验等步数下辅助监督是否仍改善九蛋白 AP50。

### 6. 当前最应该做的是修复、重构、换数据、换模型、换评价方式，还是停止？

**修复复现基础设施 + 重构论文叙事 + 收紧评价方式；不换模型、不堆模块。** 若能找到第三外部蛋白则补数据；旧方法线应停止投入。

### 7. 如果只能投入 4 周、8 周或 12 周，分别能达到什么目标？

- **4 周：** 若 P0 全部通过，可形成 ICML 2027 DEB 投稿；否则形成严谨的预印本/生物信息学期刊投稿，放弃 ICML。
- **8 周：** 已错过 ICML 2027；目标应为 NeurIPS 2027 Datasets & Benchmarks 或 Bioinformatics/NAR/Genome Biology，补第三外部蛋白、PARNET 对照和完整 artifact。
- **12 周：** 可完成多蛋白外部验证、匹配容量/监督量对照和更完整的机制分析，形成更有竞争力的期刊或 2028 会议版本。

### 8. 什么结果出现时应该立即停止继续堆模块？

- 纠正实验再次否定核心假设；
- 增益在多个 seed/折上仍小于噪声；
- 差距主要由 baseline 的额外标签、背景或输入造成；
- 内外排序反转在替代背景或第三外部蛋白上消失；
- 关键训练无法确定性回放且机制 claim 依赖早停轮次；
- 新基线全面超越且没有新的科学问题。

### 9. 如果 ICML 2027 不现实，最合理的替代投稿目标是什么？

优先 **NeurIPS Datasets & Benchmarks**，其次 **RECOMB/ISMB** 或 **Bioinformatics/NAR Genomics/Genome Biology**。理由：当前贡献是测量合同、基准审计、失效模式和负结果，不是新算法；这些 venue 更重视数据、评估和生物学可信度。

### 10. 你是否建议我继续投入？请给出明确的理由和条件。

**建议继续，但只按 P0 条件继续 4–6 周。** 理由是本项目已有罕见的数值验收、泄漏纠错和负结果纪律，且 ICML 2027 的 DEB 类型确实接受此类贡献。条件是：两周内闭合确定性诊断，四周内完成 LoRA 缩减矩阵或删除容量 claim，六周内冻结 8 页 DEB 叙事和匿名复现包。若任一关键门槛失败，立即转向期刊或 NeurIPS D&B，不再增加模型模块。
