# 哪些算法思路能改变本项目的实验决策

本轮检索关注算法选择、决策损失、分布变化下的验证，以及小样本输入的非线性表示。检索词包括 cost-sensitive algorithm selection、decision-focused learning regret、domain generalization model selection、covariate shift cross-validation 和 polynomial ANOVA interactions。材料选自作者技术报告、JMLR、ICML、IJCAI、ICLR、KDD 与期刊原始论文。本记录是围绕已知失效的定向检索。

| 一手工作 | 原工作解决的问题 | 在本项目中如何区分机制 |
|---|---|---|
| Xu 等，SATzilla2012 | 同一个实例上可有多个求解器；选错两个代价近似的求解器与错过优势很大的求解器，后果不同。使用代价敏感的成对选择。 | 决策正确率与相对最佳臂损失并报。后者使用各任务自己的标签标准差归一化，避免单位主导结论。现有元训练单位太少，直接测两个固定臂的配对效用更容易解释。[作者原文](https://www.cs.ubc.ca/labs/algorithms/Projects/SATzilla/SATzilla2012final.pdf) |
| Schutte 等，IJCAI 2024 | 经验最优决策受噪声影响，单纯降低样本内经验 regret 可能偏离目标期望。 | 去掉尾部召回条件，保持相同标签、候选集大小和严格胜出要求。解析期望消除候选集合抽样的蒙特卡洛噪声，200 个校准样本留下的估计误差通过不同先导抽样直接观察。[论文](https://ijcai.org/proceedings/2024/538) |
| Sugiyama 等，JMLR 2007 | 当输入分布有偏移时，通过测试与训练的密度比修正交叉验证；有效重加权需要来源区域覆盖目标。 | 既有开发集缺少部分位置和压力层，直接重分开发集已失败。用目标先导替换相同数量的源标签，单列 200 次额外目标测量以检验代表性的价值。[论文](https://www.jmlr.org/papers/v8/sugiyama07a.html) |
| Gulrajani 与 Lopez-Paz，ICLR 2021；Koh 等，ICML 2021 | 前者指出模型选择协议可影响域泛化排名，后者用有真实群组的分布偏移测评模型。 | 冻结全局门控规则，工程外测按整配方或整测量条件划分，保留两个新任务各自表现。目标先导使用标签，结论属于有监督目标适配；源规则在新任务上无目标标签。[DomainBed](https://arxiv.org/abs/2007.01434) · [WILDS](https://proceedings.mlr.press/v139/koh21a.html) |
| Blondel 等，ICML 2016 | 多项式网络和因子分解机通过特征的组合建模相互作用，ANOVA 型展开排除同一特征的自乘。 | 用相同二元指示、相同数据、损失和正则搜索，逐项增添二阶交互；该实验直接检验交互的增量。这里使用完整二阶核，没有训练原论文的低秩因子分解机。[论文](https://proceedings.mlr.press/v48/blondel16.html) |
| Chen 与 Guestrin，KDD 2016；Hollmann 等，Nature 2025 | XGBoost 提供非线性树集成；TabPFN 展示跨任务预训练对小表格数据的价值。 | 本轮训练 GPU 树模型与可移除的核交互。树允许条件分支，构成不同的非线性归纳偏置。TabPFN 要单独核算预训练及输入表示预算，本轮无同口径实测值。[XGBoost](https://arxiv.org/abs/1603.02754) · [TabPFN](https://www.nature.com/articles/s41586-024-08328-6) |

**新任务的原始数据。** 两项工程数据在实验协议提交后下载。混凝土强度用 MPa，选择较高值；翼型自噪声用声压级，评价时统一取负，选择较安静者。二者分别检验按配方水灰比和风洞风速变化时的模型选择。它们说明门控能否迁移到新的排序决策，不能代替一次新的生物实验。[UCI 混凝土](https://archive.ics.uci.edu/dataset/165/concrete+compressive+strength) · [UCI 翼型](https://archive.ics.uci.edu/dataset/291/airfoil+self+noise)

**项目已有的深模型证据。** 既有 ESM-2 8M→35M 表征规模消融在相同三个生物任务上报告了相对随机选择的遗憾降低幅度。GBA1 从 29.78% 升至 31.50%，RAD51D 从 24.67% 升至 32.72%，GCK 错义从 9.79% 降至 5.82%。8M 与 35M 的三项直接配对比较均未达到 0.05 显著性阈值。可写“两个点估计改善，一个下降，三项各自仍显著胜随机”。“不劣于 8M”需要预定非劣界及相应区间，原检验不足以支持这个结论。旧数据没有证明 CNN、岭回归或更大的预训练模型普遍最优。[既有规模消融](https://github.com/Cunyu-Liu/proxy-function-gap/blob/c016675/docs/reports_20261201/ESM_SCALE_ABLATION_20261201.md)

**何时值得训练更复杂的门头。** Mozannar 与 Sontag 把“预测还是交给专家”转为代价敏感学习，其拒绝器有逐实例监督。本项目的决策单位是库存，历史标签只有十几个面，且部分面共享数据。把几千个候选或 200 次重放直接当成独立库存训练拒绝器，会夸大有效监督量。取得更多独立库存且两臂确实有机会交替获胜后，才有依据比较学习式拒绝器与固定效用规则。[ICML 原文](https://proceedings.mlr.press/v119/mozannar20b.html)

**何时值得顺序取样。** Garivier 与 Kaufmann 研究固定置信度下的最佳臂辨识，其采样分配利用不同臂的收益差。本项目每测一个先导标签，就可同时评价两个模型在该候选上的预测；16 选 1 的效用还由整组候选共同决定。直接套用独立臂随机抽奖的停止界限，不能获得同样的保证。如果固定先导预算显示出实际价值，才值得在独立库存中检验配对取样和提前停止。[COLT 原文](https://proceedings.mlr.press/v49/garivier16a.html)
