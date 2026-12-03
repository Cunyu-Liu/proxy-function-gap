from pathlib import Path
import argparse
import pandas as pd, json

parser=argparse.ArgumentParser(description='Render the published cross-task and architecture tables from the archived numeric summaries.')
parser.add_argument('results',type=Path)
root=parser.parse_args().results
report=json.loads((root/'gate_summary.json').read_text())
stats=pd.read_csv(root/'per_task.csv')
arch=pd.read_csv(root/'architecture.csv')
a=json.loads((root/'architecture_summary.json').read_text())
policies={'source_dual':'源校准，双条件','source_guarded_dual':'源校准，双条件加历史退化保护','source_utility':'源校准，仅实际效用','target_dual':'目标校准，双条件','target_guarded_dual':'目标校准，双条件加历史退化保护','target_utility':'目标校准，仅实际效用','source_ctc':'源校准，CTC','target_ctc':'目标校准，CTC','always_primary':'恒选主臂','always_fallback':'恒选回退'}
lines=['## 六个家族等权的门控比较','','正确率按每次抽样在余池上选择较优臂计。损失是错过的 BoN-16 期望效用除以该余池标签标准差；越小越好。四条 GFP 库存先在家族内平均。','','| 政策 | 新目标标签 | 正确率 | 距 oracle 损失（SD） |','|---|---:|---:|---:|']
for k,label in policies.items():
 v=report['macro'][k]
 lines.append(f'| {label} | {200 if k.startswith("target") else 0} | {v["accuracy"]:.2%} | {v["loss_sd"]:.4f} |')
lines+=['','## 各库存是否存在相同的改进','','每格为在 200 次配对抽样中选中余池较优臂的次数。开发与目标每次各抽 200 个标签。余池对所有策略相同。源规则实际无需 200 个目标标签。','','| 库存 | 开发 / 目标库存 | 源双条件 | 源保护双条件 | 源效用 | 目标双条件 | 目标效用 | 目标 CTC | 恒选主臂 |','|---|---:|---:|---:|---:|---:|---:|---:|---:|']
for info in report['inventories']:
 name=info['task']
 if info['status']!='evaluated':
  lines.append(f'| {name} | {info["n_dev"]} / {info["n_test"]} | 不满足规模门槛 | | | | | | |');continue
 ss=stats.loc[stats.task==name].set_index('policy')
 vals=[round(ss.loc[k,'accuracy']*200) for k in ('source_dual','source_guarded_dual','source_utility','target_dual','target_utility','target_ctc','always_primary')]
 lines.append(f'| {name} | {info["n_dev"]:,} / {info["n_test"]:,} | '+' | '.join(map(str,vals))+' |')
lines+=['','## avGFP 评分器的直接比较','','五种评分器面对同一批 16,000 个五阶及以上测试变体。历史 CNN 和历史 ridge 沿用既有配置，三个新增模型在同一个训练内验证折选超参数。BoN-16 效用为测得的亮度单位，越大越好。MSE 是亮度误差平方。','','| 评分器 | BoN-16 效用 | Spearman ρ | MSE | 对历史最佳臂的增量（SD） | 胜出技术分池 |','|---|---:|---:|---:|---:|---:|']
names={'cnn':'历史 5-CNN 集成','ridge':'历史 one-hot ridge','additive':'单突变加性核','interaction':'加性加二阶交互核','boost':'XGBoost'}
for r in arch.loc[arch.split=='test'].itertuples():
 effect=f'{a[r.model]["delta_sd"]:+.4f}' if r.model in a else '—'
 wins=f'{a[r.model]["pool_wins"]}/16' if r.model in a else '—'
 lines.append(f'| {names[r.model]} | {r.utility:.5f} | {r.spearman:.4f} | {r.mse:.4f} | {effect} | {wins} |')
v=a['interaction_vs_additive']
lines+=['',f'直接移除二阶项的对照中，交互核相对加性核的效用差为 {v["delta_sd"]:+.4f} SD，胜出 {v["pool_wins"]}/16 个技术分池。分池属于同一批样本。','','## 数据和复现','','策略均只评价未被先导抽取的余池。若某个评分档有并列，BoN-16 效用在档内均分命中概率。排名第 i 的候选，在不放回抽取 16 个时胜出的概率由二项式系数直接确定。独立实现还通过对一个 20 行含并列的例子穷举全部 4,845 个候选集合检验了这一点。','']
(root/'RESULTS_TABLES.md').write_text('\n'.join(lines))
