# ProxyFunctionGap

## 12 月 5 日 ICML 2027 冲刺状态

- 当前判决：ICML 2027 Datasets, Evaluations and Benchmarks / Application-driven `Conditional-Go`；新方法/SOTA 论文 `No-Go`。
- Readiness score：**94/100**（从 58 分提升；2026-12-06 SUPV3L1 GSE301408 第三 assay 闭合 +4；详见 `ICML_2027_READINESS_REPORT.md`）。
- 最新完整工作稿：`manuscript/preprint_draft_v15_directionA.md` / `.pdf`。
- ICML 2027 官方样式原型：`manuscript/icml2027_prototype.tex` / `.pdf`，当前 4 页。
- 已闭合：确定性辅助梯度诊断、RNA-FM/RiNALMo/Multi-resBind/PARNET SPIDR 外部对照、36 任务尾部协议匹配对照、440 万负例重叠审计、证据入库、权重备份、环境锁定、compact release 管线。
- 仍在运行：LoRA fold0/seed1 及后续缩减矩阵（2026-12-06 02:24 更新：175/292）。
- 本周进展：`周报/W10_2026-12-05.md`。
- 剩余评分缺口：LoRA 五折单种子矩阵（+5）、LoRA 最终预测发布（+1）；第三新蛋白/SPIDR 坐标为可选扩展，不再是评分门槛。
- 最新关键结果：RiNALMo SPIDR 的 6 个蛋白×来源区间中 2 个排零；尾部 matched control 中 LoRA−matched AUPRC +0.0059（蛋白区间跨零）、AUROC +0.0080（排零），因此容量 claim 已收紧为“小幅、蛋白依赖、指标不一致”。
- 最新 artifact：v15 34 页、ICML 原型 4 页、图 S2、匿名包 248 个条目（233 个文件）；compact release 已在 seed0 上通过 16.8 MB/10 文件打包验证。

## 12 月 4 日工作稿 v14

在首折、首种子同细胞的 292 项任务上，RNA-FM 秩 16 LoRA 与冻结 BCE 头在 1,778,203 条测试预测上逐行匹配。两个负例背景按转录本、其他蛋白位点排序。73 个蛋白等权平均 AP50 分别提高 2.26（95% 蛋白重抽区间 1.75 至 2.79）和 2.29（1.77 至 2.89）个百分点。九个低覆盖蛋白共 50,658 条预测，分别提高 0.43（−1.19 至 1.71）和 0.95（0.06 至 1.84），两条轨道各有 6/9 个蛋白提高。50 个高覆盖蛋白分别提高 2.81（2.19 至 3.48）和 2.85（2.15 至 3.66）。SSB 在两背景分别为 −4.73 和 +2.78 点，LARP7 为 −1.99 和 −0.11 点。冻结头与 LoRA 的批量、精度及表示标准化也有差异。该结果只衡量已部署方案，本轮覆盖一个折和一个种子。

正式 rank16 的四个来源模型逐轮复现，并逐条重现原验证和测试分数。在独立 HEK293T SSB 上，HepG2 来源微调相对冻结头 AP 下降 1.06 点（95% 基因区间 −1.45 至 −0.68），K562 来源提高 1.07 点（0.77 至 1.36）。在 GM12878 TROVE2 上，两种来源分别下降 2.94 点（−4.78 至 −1.17）和 3.31 点（−5.11 至 −1.26）。排除与源训练或验证的序列相同或同链位置重叠的整对；两个来源依次保留 SSB 24,553 / 24,548 对，TROVE2 791 / 780 对。后续将两个来源限制到同一批位点，24,460 对 SSB 上 K562 增益减 HepG2 增益为 +2.18 点（1.72 至 2.61）；766 对 TROVE2 上两来源均约 −3.15 点。TROVE2 删去与链未知峰重叠的一个背景后，两个 AP 差仍为负。区间按目标基因重抽 1,000 次，以单折单种子训练为条件。

[英文工作稿](manuscript/preprint_draft_v14_directionA.pdf) · [中文组会](组会_低覆盖RNA结合位点预测_RNAFM微调配对_2026-12-04.pptx) · [工作稿与证据](manuscript/RARESeq_v14_工作稿与证据.tar.gz)


## 12 月 4 日工作稿 v13

在四折九蛋白面板上，以每个模型的验证最优轮次比较共享和阻断辅助梯度。目标细胞没有任何辅助蛋白阳性记录的位点，平均 AP50 提高 1.04 个百分点（95% 蛋白重抽区间 0.42 至 1.62）；有记录的位点提高 2.61（1.32 至 4.20）。两层差值为 1.57（0.32 至 3.02）。这是看到整体结果后提出的分层分析。全套等训练轮次分解仍在运行。

[英文工作稿](manuscript/preprint_draft_v13_directionA.pdf) · [中文组会](组会_低覆盖RNA结合位点预测_辅助蛋白标注分层_2026-12-04.pptx) · [工作稿与证据](manuscript/RARESeq_v13_工作稿与证据.tar.gz)

CAFA3 支线已更正首批 16 个组合的蛋白中心 F，并记录由此改变的三处模型排序。[更正说明和明细](E5_OOD/CAFA3_蛋白中心F勘误_2026-12-04.md)


## 12 月 4 日工作稿 v12

跨细胞 eCLIP 的模型排序与两个外部位点实验相反。独立全 RNA 实验中，K562 来源 RNA-FM 可部分预测 HEK293 的 LARP7 富集，三项嵌合 eCLIP 的整体富集排序仍难以预测。工作稿纳入相同候选的三位置取样比较和另四折的辅助梯度干预。

[英文工作稿](manuscript/preprint_draft_v12_directionA.pdf) · [中文组会](组会_低覆盖RNA结合位点预测_独立位点与整条RNA富集_2026-12-04.pptx) · [私有工作稿与证据](manuscript/RARESeq_v12_工作稿与证据.tar.gz)


## 12 月 4 日工作稿 v11

在跨细胞 eCLIP 中平衡阳性与背景的基因分布，Multi-resBind 仍领先两种冻结头。用实际外部阳性与同基因背景逐对二选一，冻结头的八个平均正确率都更高，五个基因重抽区间高于零。首折的辅助监督收益同时受训练时长影响。

[英文工作稿](manuscript/preprint_draft_v11_directionA.pdf) · [中文组会](组会_低覆盖RNA结合位点预测_同基因位点与辅助监督_2026-12-04.pptx) · [私有证据包](manuscript/RARESeq_v11_工作稿与证据.tar.gz)


## 12 月 4 日工作稿 v10

Multi-resBind 在跨细胞 eCLIP 的九个低覆盖蛋白上均超过两种冻结头。两个独立实验的八项比较均由冻结头领先。匹配相同的来源和编码器，八项中有五项改变领先者。GM12878 的局部背景未覆盖四个经典 Y RNA 位点。

[英文稿](manuscript/preprint_draft_v10_directionA.pdf) · [中文组会](组会_低覆盖RNA结合位点预测_五折强基线与外部验证_2026-12-04.pptx) · [外部八项](E5_OOD/results/external_multiresbind_20261204/full_summary.tsv) · [完整私有材料](manuscript/RARESeq_v10_工作稿与证据.tar.gz)
<!-- v10 end -->

## 工作稿 v9.1：区域加权后的结果

[英文工作稿 v9.1](manuscript/preprint_draft_v9_1_directionA.pdf) · [25 页中文组会](组会_低覆盖RNA结合位点预测_区域加权与外部位点_2026-12-04.pptx) · [逐蛋白数据](E1_强基线/results/e1_tail_context_heads_20261204/region_weighting/per_rbp.tsv)

按有链转录区域等权后，LARP7、SSB 上两种冻结头相对 400 nt CNN 的收益仍为 10.13–13.50 个 AP50 百分点。剔除所有与经典 7SK 基因座重叠的测试输入后，LARP7 的两项收益仍超过 13 点。该结果补充了全部九种蛋白和两个来源的五折比较。

## 当前工作稿 v9

[英文工作稿](manuscript/preprint_draft_v9_directionA.pdf) · [中文可编辑组会](组会_低覆盖RNA结合位点预测_辅助监督与线粒体外部位点_2026-12-04.pptx) · [本周证据与未决问题](周报/W9_2026-12-04.md)

五折九蛋白比较显示，冻结头相对 400 nt CNN 的收益集中于 LARP7 和 SSB。首折干预表明，允许 64 个辅助输出更新共享网络，平均提高跨细胞 AP50，但不同蛋白和外部实验方向有别。HeLa 独立测量增加 FASTKD4/TBRG4 的单个位点排序证据。

## 12 月 4 日工作稿

[英文工作稿 v8.1](manuscript/preprint_draft_v8_directionA.pdf) · [中文组会 PPTX](组会_低覆盖RNA结合位点预测_长窗口与多任务对照_2026-12-04.pptx) · [本周结果与运行状态](周报/W9_2026-12-04.md)

主分析使用 73 个共有 RNA 结合蛋白，重点比较其中 9 个低覆盖蛋白。在严格限定负例细胞来源的跨细胞测评中，两种冻结分类头相对同库检索及同窗口 Pysster-101 的平均 AP50 均提高。HEK293T 的 SSB 与 GM12878 的 TROVE2 分别接受外部检验，使用的背景不同。两个实验均保留分来源结果。上一版材料见[英文稿 v7](manuscript/preprint_draft_v7_directionA.pdf)。

12 月 4 日的首折补充比较已经完成。在各自配对的留出位点上，冻结头的平均 AP50 高于 Pysster-400，低于共享 73 个 RBP 训练标签的 Multi-resBind。九蛋白的差异方向并不一致。完整五折三种子已启动；先查看[两种强基线的逐蛋白图](figures/Fig23_tail_strong_baselines_first-fold.pdf)和[配对区间与输入约定](论文证据/叙事证据链强度审计_2026-12-02.md)。 [英文工作稿 v8.1](manuscript/preprint_draft_v8_directionA.pdf)和[组会演示稿](组会_低覆盖RNA结合位点预测_长窗口与多任务对照_2026-12-04.pptx)也收录了两项外部区域留出结果。

## 早期项目记录


RBP 功能条件化低秩残差与泄漏受控生物序列长尾/OOD 基准。

11 月 26 日阶段记录：G4 基准/分析路线不变；M1a 已止损，M1b–M1f 禁止运行。E1 strict3train 主集 146 实验已最终验收，旧 `fold=-1` 主集结果继续撤回且仅作敏感性审计；E5 整 RBP 留出 72/72 pair 已完成正式汇总与独立三遍复核。PAR-CLIP patience20 三 seed 外部描述性结果及 E6 五划分分类与 pseudo-OOD v2 描述性结果保持各自证据边界。E1 仅支持 frozen RNA-FM BCE 相对簇去重余弦 kNN 的既定比较，E5 不支持统一可靠拒识；均不作 SOTA 或机制因果主张。

## 12 月 4 日研究进展

[英文工作稿 v6](manuscript/preprint_draft_v6_directionA.pdf)与[组会演示稿](组会_低覆盖RNA结合位点预测_供体限定与序列对照_2026-12-04.pptx)纳入全部 540 个 Pysster-101 对照和 540 个限定供体的冻结头。九个低覆盖蛋白的 69,744 次其他 RBP 负例抽样中，50.23% 抽自另一条细胞系。训练与测试分别只保留本细胞供体后，RNA-FM 和 RiNALMo 的冻结头相对同库检索仍高 2.92、1.67 个标准化 AP 百分点。跨细胞其他 RBP 参考下，两种头相对 101 nt CNN 高 2.29、2.67 点；转录本参考下两项区间均跨零。未参与发现的四折中，等权组合提高了跨细胞转录本排序，在其他 RBP 参考和外部 SSB 上未保持。[本周进展](周报/W9_2026-12-04.md) · [预先约定、完整结果与边界](论文证据/叙事证据链强度审计_2026-12-02.md)

## 既有文档

- [预印本科学主线与证据链](论文证据/预印本科学主线与证据链_2026-11-25.md)
- [E1 strict3train 最终报告](E1_强基线/E1_主集严格三折冻结基线最终报告_2026-11-26.md)
- [E5 整 RBP 留出三 seed 双轨最终报告](E5_OOD/E5_整RBP留出三seed双轨最终报告_2026-11-26.md)
- [PAR-CLIP 三 seed 报告](E5_OOD/PAR-CLIP跨协议评测报告_2026-11-25.md)
- [E6 五划分与 OOD v2 报告](E6_蛋白迁移/E6_五划分冻结基线报告_2026-11-25.md)
- [CAFA3 时间留出数据卡 v1.1（仅数据与协议）](论文证据/数据卡_CAFA3_2016-09_v1.1_2026-11-26.md)

## M1 历史入口（方法线已停止）

- `code_rareseq/m1_function_heads.py`：independent/shared/multitask/residual，显式 CUDA，validation tail AUPRC 收敛早停。
- `code_rareseq/m1_evaluate.py`：occurrence 对齐、validation-only 选参、实验内窗口配对 bootstrap。
- `code_rareseq/m1_submit.sh`：M1a 三 seed、双架构并行提交。
- `M1_功能残差/M1_预注册与执行合同_2026-11-24.md`：顺序门与验收合同。
- `M1_功能残差/交接状态_2026-11-24.md`：远程入口证据与恢复步骤。

## 目录纪律

服务器代码与提交放 `/home`；大型数据、嵌入、checkpoint 和 artifacts 放 `/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/`。禁止 CPU 静默降级、test 选参、把 smoke/pilot 写成最终结论。
