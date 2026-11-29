# GSE349290 资格记录（准前瞻同终点表面，2026-11-30）

- 来源：GEO GSE349290，**2026-11-13 公开**（检索时 17 天前），训练家族（Sample/Castillo/Leppek/Schlusser/Cao/Ogden）之外。
- 标题：Massively Parallel Polyribosome Profiling Reveals Translation Defect of Human Disease-Relevant UTR Mutations。
- 设计：6,555 对 WT/突变 UTR（5' 与 3'），HEK293，多聚核糖体分级（Free/40S/Pol1–Pol8），3 批次 × 2 run。
- 终点语义（冻结草案）：多聚核糖体结合 = Σ i·Pol_i / (Free+40S+ΣPol_i)（MRL 类，与冻结代理同终点族）；**非蛋白产量、非临床**。
- 本地下载：GSE349290_RAW.tar（2,211,840 B）已哈希登记；5'UTR 计数文件 6,237 行/文件。
- **缺口**：计数文件不含 UTR 序列；需由参考转录本（NM_/ENST）+ HGVS 变异（如 c.-134G|A）重建 WT/突变序列（RefSeq 获取 + 变异应用）。列为下一轮数据工程项。
- 评价计划（待序列重建后冻结协议）：冻结 4-mer MLP 零样本 + RGS 门控；等预算 BoN-16 vs RandomN；基因/转录本簇 bootstrap；一次冻结 test。
