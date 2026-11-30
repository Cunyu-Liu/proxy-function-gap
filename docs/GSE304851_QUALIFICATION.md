# GSE304851 外部收益面资格（2026-11-30）
- GEO GSE304851，2026-08-31 公开，训练家族外。GCK-GKRP 相互作用 DMS（Y2H）+ reverse two-hybrid。
- 补充：select_t1_simple_aa.csv.gz（hgvs_pro, score, se, df；8,404 行，tileseqMave 1.3.1）+ sequence.txt.gz（参考 DNA）。
- 终点：select t1 enrichment score（Y2H 相互作用强度），蛋白单点饱和变异。
- 重建：翻译参考 DNA→蛋白；按 hgvs_pro 应用单点替换→变异蛋白序列；按位置簇 split（train/dev/test）；蛋白代理（one-hot ridge / 1D CNN / transformer）训 train，dev 选型，test 等预算评价。
- 目标：外部**收益**面（代理在 held-out test 显著优于随机），把外部锚点从"克制"升级为"收益"。
