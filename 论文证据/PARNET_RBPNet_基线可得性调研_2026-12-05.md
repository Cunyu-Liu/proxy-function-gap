# PARNET / RBPNet 基线可得性与污染边界调研（2026-12-05）

> 对应 ICML 就绪审计 P0.4（最大 related work / baseline 风险）。本调研区分已验证事实与推断。

## 已验证事实

- **PARNET（PanRBPNet）**：Horlacher 组（即 73-RBP 系统比较 benchmark 的作者）的多任务 RNA 基础模型，端到端训练于 **223 个 ENCODE eCLIP 实验、150 个 RBP**，直接从序列预测碱基分辨率结合谱。bioRxiv 2026-08-13，DOI `10.64898/2026.08.08.743506`（全文 403，摘要经搜索引擎快照核实）；代码 <https://github.com/mhorlacher/parnet>，`pip install parnet`。
- **训练数据公开**：Zenodo `14176118`（encode.filtered.5.hfds.tar.gz，223 eCLIP tracks）。
- **模型权重**：仓库 `models/` 仅含 **旧 RBPNet 7M 检查点**（RBPNet_7M_20241126.pt、NewRBPNet_7M_Penalty-{0,10}_20250107.pt，各约 30MB）。**PARNET 基础模型权重未公开**：仓库无、HuggingFace 搜索 parnet/panrbpnet 零命中、GitHub releases 为空（2026-12-05 核实）。
- 仓库自述 "under heavy development"，建议 pin commit。

## 推断（标注置信度）

- **内部 benchmark 直接对照不可行且无意义**（高置信）：PARNET 训练集覆盖全部 223 个 ENCODE eCLIP track，包含我们 73 蛋白面板的测试折与两个细胞系 → 我们的内部 test 对其必然泄漏；即使权重公开，内部数字也不可比。
- **外部 SSB/TROVE2 对照在权重公开后可行**（中置信）：外部实验为 HEK293T/GM12878，不在 ENCODE eCLIP 的 HepG2/K562 细胞内；但 SSB/TROVE2 蛋白本身可能在其 150 RBP 训练集中（跨细胞迁移比较仍有意义，需逐 track 核对 Zenodo 清单）。
- **旧 RBPNet 7M 权重可立即用于外部位点对照**（中置信）：权重公开、模型小（7M），但需先核对其训练数据边界与输入约定（RBPNet 用区域注释+序列，信息口径与 Multi-resBind 类似，不能归因架构）。

## 决策

1. **引用义务立即履行**：v14 related work 补 PARNET（同语料基础模型方向）与 RBPNet 原文；声明"权重未公开，无法直接对照"。
2. **不做内部 PARNET 对照**（污染不可排除），在手稿 baseline 边界段明示。
3. **可选补强**（时间允许时）：下载旧 RBPNet 7M 检查点，在 SSB/TROVE2 外部位点面板上按既有配对协议评测，作为"已公开最强可复现基线"的对照；先核对训练 track 清单排除外部泄漏。
4. 每周检查 PARNET 权重是否公开（HF/GitHub releases）；若公开且外部无泄漏，升级为正式外部对照。

## 证据链接

- GitHub 仓库与 models/ 清单：API 核实于 2026-12-05（commit 未 pin，调研快照）。
- HF 搜索零命中：`api/models?search=parnet`、`search=panrbpnet` 均返回 `[]`。
- bioRxiv 摘要快照：Bing 搜索 "PARNET RNA-binding protein eCLIP biorxiv 2026"（2026-12-05）。