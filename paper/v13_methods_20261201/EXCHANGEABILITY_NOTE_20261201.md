# Exchangeability Note — When the CTC Conformal Certificate Survives the Cluster-Split Protocol

> **Status**: standalone theory note, 2026-12-01; candidate appendix section **§12b** of `CTC_THEOREM_APPENDIX_20261130.md`. The original appendix §§1–13 (including §11b) are **not modified** (byte guard verified). This note quantifies the gap that appendix assumption (A2/E) explicitly left open: *"The theorem is stated under (E); it is not claimed unconditionally for the cluster-split protocol."*
> **Pre-registration**: `checks/v11_methods/exchangeability_note_frozen_protocol.json` (SHA-256 `ff3ad5a0d3bd47d344372c9f09e5adf3d506d620fd14b282c9dbc01367e7f51e`) + pre-registered addendum `exchangeability_normrank_addendum_protocol.json` (fractional-rank remedy, frozen before its compute). All audits are read-only on frozen artifacts; the MC uses **cluster size profiles only** — no frozen label or score is read, and no new test evaluation is performed.

## 中文导读（先读这里）

本注记回答：CTC 的 conformal 覆盖证书在本项目**按簇 split**（位置/池/序列簇）的协议下，到底在什么条件下成立、各表面违反到什么程度、以及修正方案是否有效。三个核心结论：

1. **新发现 C0（规模口径）**：冻结 CTC 代码用 **dev 池原始秩**（1..n_dev）作非一致性分数，覆盖事件却比较 **test 池秩**（1..n_test）。附录 (E) 的"两个等大 i.i.d. 池"隐含了 n_dev≈n_test。GB1/GFP/AAV9 的 n_test≫n_dev（冻结 t/n_test=0.235/0.072/0.042），i.i.d. 零模型下覆盖只有 **0.240/0.092/0.165**——证书在这三面**不能按原样解读为 test 池覆盖保证**。修正：分数秩 V=rank/n（单调，不改变门控决策 t_p≤t_f），MC 验证全部 17 面回到名义覆盖（0.944–0.973）。
2. **C1（簇为部署单元）**：簇级 conformal 在簇单元交换时成立，但 **11/17 面 dev 簇数太少**（m_cl<19）落入 cap→t=∞ 平凡证书；ogden/cao/gfp/aav9/upgrade/etis 6 面有限。
3. **C2/C3（行交换性与加权修正）**：簇大小分布失配（TV 最高 GFP=1.000）在分数秩口径下造成的覆盖偏差其实温和（平均 |偏差| 0.0063）；Tibshirani 2019 加权 conformal 以"簇大小"为协变量时，**8/17 面因 test 出现 dev 没有的簇大小值（支撑缺失）而平凡**——加权修正修的是大小偏移，修不了 C0 规模口径，且支撑条件在实践中常常不满足。

**对论文的影响**：17 面门控决策表不变（归一化单调）；需要携带的限定是"覆盖语义在 n_dev≠n_test 面需按分数秩/重标度解读"。这是限定性披露，不是对冻结数字的撤回。

---

## 1. Setup and notation (inherited from appendix §3)

Pool of `n` candidates, labels `Y`, frozen selector score `s`, elite size `k = max(3, ceil(0.1 n))`. Dev calibration: `m` elite score ranks `V_1..V_m` (1 = best), `q = ceil((m+1)(1−α))`, `t = V_(q)` if `q ≤ m` else `t = +∞` (cap regime, vacuous). Coverage event: a uniformly drawn deployment elite member has score rank `≤ t` **within the deployment pool**. Per-arm level `α_arm = 0.05` (CTC v2); nominal coverage `q/(m+1) ∈ [0.95, 0.95 + 1/(m+1))`. The frozen code (`run_ctc_v2_extended.py:ctc_quantile`, `ranks_from_scores`) uses **raw integer ranks within each pool**.

The project's splits are **cluster splits**: clusters are positions (ESM/missense surfaces), pools (Castillo defined/N50 surfaces), genes/transcripts (Cao), tiles (GSE349290), component ids (Ogden), mutation-combination groups (GB1/GFP/AAV9 v2), or upstream 50-nt sequences (eTIS). Rows within a cluster share a latent context; dev and test clusters are disjoint.

## 2. Precise conditions

**(C0) Scale compatibility of raw-rank nonconformity.**
If `V_i` are raw ranks in a dev pool of size `n_dev` and the coverage event compares against ranks in a test pool of size `n_test`, then even under i.i.d. rows and a frozen selector,

`P(coverage) ≈ E[t] / n_test ≈ (1−α) · n_dev / n_test`  (when `n_test > n_dev`; capped at 1 otherwise).

Hence the raw-rank certificate requires `n_dev = n_test` (or the explicit rescaling `t_test = t_dev · n_test / n_dev`). **Fractional-rank remedy.** Define `V_i = rank_i / n_dev` and compare against `rank_test / n_test`. If rows are i.i.d. from a common law in both pools and the elite fraction `k/n` is the same (here 0.1 by construction), the fractional elite ranks are approximately exchangeable across pools of *any* sizes (exactly exchangeable in the `n → ∞` limit; finite-pool dependence `O(k/n)`, the same order already disclosed in appendix A2). The gate decision `t_p ≤ t_f` is **unchanged** because normalization is a common monotone transform within the dev pool; the deployed prefix becomes `ceil(t_frac · n_test)`.

**(C1) Deployment unit = cluster.**
If the deployment unit is the cluster (e.g., cluster-mean label/score aggregates) and the cluster units — *including their sizes and within-cluster laws* — are exchangeable between calibration and deployment, then Lemma 4.1 applies verbatim to cluster-level nonconformity with `m_cl = k_cl = ceil(0.1 · C_dev)` elite clusters, giving coverage `≥ q_cl/(m_cl+1) ≥ 1−α`. Two caveats:
- *Sample complexity*: a finite certificate needs `m_cl ≥ 19` at `α_arm = 0.05` (`q ≤ m ⇔ m ≥ 19`). With few dev clusters the only valid certificate is `t = +∞` (vacuous). This is the cluster-level analogue of the RCPS small-k statement (§11b).
- *Size exchangeability*: unequal cluster-size compositions across dev/test make cluster aggregates non-identically-distributed (aggregate noise variance `∝ 1/size`), breaking cluster-unit exchangeability unless the aggregate law is size-invariant.

**(C2) Row-level exchangeability under cluster splits.**
The row-level certificate requires `(V_1..V_m, V_{m+1})` exchangeable (appendix A2/E). Under a cluster random-effects model `Y_i = μ_{c(i)} + ε_i`, `s_i = ρ μ_{c(i)} + η_i` with i.i.d. cluster effects:
- if cluster effects are absent (`σ_b = 0`), rows are i.i.d. and (E) holds up to `O(k/n)` within-pool dependence;
- if dev/test **size compositions match**, the row laws and dependence structures match across pools and (E) holds approximately;
- with **unequal size compositions**, elite selection is size-biased (large clusters contribute more rows to the elite set), so (E) is a modeling approximation whose error is quantified by MC below (and is small under the tested null once C0 is removed).

**(C3) Weighted conformal for cluster-size shift (Tibshirani et al. 2019).**
Under covariate shift with known likelihood ratio `w(x) = dP_test/dP_calib(x)` and support inclusion `supp(P_test) ⊆ supp(P_calib)`, the weighted split-conformal quantile — weights `w_i` on calibration scores plus a point mass at `+∞` carrying the test-point weight — restores marginal coverage `≥ 1−α` under weighted exchangeability. For cluster-size imbalance the natural covariate is the cluster size `s`, with row-level density ratio `w(s) = p_test(s)/p_dev(s)` (row shares). A conservative marginal version puts the `+∞` mass at `sup_s w(s)` over test sizes. **Limits**: (i) it corrects the size-composition shift, *not* the C0 rank-scale mismatch; (ii) exact size-value support inclusion frequently fails in practice (audit below), forcing the vacuous certificate; (iii) within-cluster dependence remains a modeling approximation (weighted conformal assumes i.i.d. draws under each law).

## 3. Proof sketches

**Proposition 3.1 (C0 scale failure, sketch).** Under i.i.d. rows, a uniform test elite member's raw rank `R_t` is approximately uniform on `{1..n_test}` (elite fraction fixed), and `t ≈ (1−α)·n_dev` in expectation (dev elite ranks approximately uniform on `{1..n_dev}`, q-th order statistic). Hence `P(R_t ≤ t) ≈ t/n_test ≈ (1−α) n_dev/n_test`. The MC R1 regime confirms this on GB1 (0.240 vs 0.95·3705/14080 = 0.250), GFP (0.092 vs 0.084), AAV9 (0.165 vs 0.166), RBM20 (0.737 vs 0.747); eTIS (`n_dev > n_test`) is conservative (1.000). ∎

**Proposition 3.2 (cluster-unit certificate, sketch).** Let `Z_c` be a cluster-level nonconformity score computed by a frozen, size-symmetric rule. If the cluster units `(Z_1..Z_{C_dev}, Z_{test})` are exchangeable, Lemma 4.1 (appendix §4, route 1: rank uniformity under exchangeability) applies with `m = m_cl` and gives `P(Z_test ≤ t_cl) ≥ q_cl/(m_cl+1)`. The cap statement `m_cl < 19 ⇒` no finite order statistic certifies 0.95 follows from appendix §4 (cap regime): the sample max has coverage `m_cl/(m_cl+1) < 0.95`. ∎

**Proposition 3.3 (fractional-rank remedy, sketch).** For i.i.d. rows with common continuous law and elite fraction `κ = k/n` fixed, the fractional rank of a uniform elite member converges in distribution to `Uniform(0,1)` as `n → ∞` (the elite set is the top-κ fraction; a uniform member's fractional rank is the `(1−κ)`-scaled order-statistic position, asymptotically uniform on `(0,1)` after the elite conditioning — exactly the PIT argument of appendix Lemma 4.1 route 2 applied to the elite-rank marginal). The dev quantile `t_frac` and the test fractional rank are then asymptotically exchangeable across pools of any sizes, and Lemma 4.1 gives coverage `≥ q/(m+1)`. Finite-pool error is `O(k/n)` (within-pool dependence of elite ranks, appendix A2). MC N1 confirms 0.944–0.973 across all 17 surfaces. ∎

**Proposition 3.4 (weighted certificate, sketch; Tibshirani et al. 2019, Theorem 1).** Let calibration scores `V_i ~ P_calib` i.i.d., test `V_{m+1} ~ P_test`, `w = dP_test/dP_calib`. The weighted empirical measure `Σ_i w(V_i) δ_{V_i} + w(V_{m+1}) δ_∞` has the property that the weighted rank of `V_{m+1}` among `m+1` weighted draws is uniform (weighted exchangeability: the size-biased permutation of i.i.d. draws with weights equal to the density ratio is exchangeable in law). Taking the `(1−α)`-quantile of this measure gives coverage `≥ 1−α`. Replacing the random test weight `w(V_{m+1})` by `sup w` only adds mass at `+∞`, inflating `t` and preserving validity (conservative). Support inclusion is required for `w` to be finite `P_test`-a.s.; a missing size value forces `t = +∞`. ∎

**Remark 3.5 (what is NOT claimed).** None of these propositions gives *conditional* (per-dev-set) coverage — the impossibility of distribution-free conditional coverage (Barber et al. 2021; appendix Remark 5.5) applies unchanged. The cluster-effect null is a *model* for quantifying violations; real surfaces may have stronger within-cluster dependence than `σ_b = 1, ρ = 0.5`. The MC is a calibration of the assumption gap, not a theorem about the real data.

## 4. Per-surface violation audit (read-only, frozen artifacts)

Cluster assignments reconstructed read-only by `cluster_structure_v1.py` (procedures frozen in the protocol; TIE4 dev frames lack a cluster column, so the frozen tie-audit hash split is reproduced with bitwise id/cluster anchors against the frozen frames). TV = total-variation distance between dev/test **row-level cluster-size distributions**; "absent" = test size values with zero dev mass (weighted-conformal support violations); "cluster cert" = whether the cluster-level certificate at `α_arm = 0.05` is finite (`m_cl ≥ 19`) or cap-vacuous.

| surface | C_dev/C_test | N_dev/N_test | N_dev/N_test | max size d/t | max row share d/t | TV | absent | cluster cert | weighted support-fail freq |
|---|---|---|---|---|---|---|---|---|---|
| defined_tcell_r1 | 4/4 | 256/256 | 1.000 | 64/64 | 0.250/0.250 | 0.000 | 0 | cap | 0.000 |
| defined_tcell_r2 | 4/4 | 256/256 | 1.000 | 64/64 | 0.250/0.250 | 0.000 | 0 | cap | 0.000 |
| defined_hepg2_r1 | 4/4 | 256/256 | 1.000 | 64/64 | 0.250/0.250 | 0.000 | 0 | cap | 0.000 |
| ogden | 828/827 | 850/840 | 1.012 | 4/5 | 0.005/0.006 | 0.024 | 1 | finite | 1.000 |
| n50_hek293t_r1 | 4/4 | 256/256 | 1.000 | 64/64 | 0.250/0.250 | 0.000 | 0 | cap | 0.000 |
| cao_pc3 | 1157/1157 | 3559/3632 | 0.980 | 22/17 | 0.006/0.005 | 0.088 | 0 | finite | 0.000 |
| gse349290 | 157/156 | 409/407 | 1.005 | 10/16 | 0.024/0.039 | 0.123 | 3 | cap | 1.000 |
| gse304851_gck | 67/66 | 1145/1118 | 1.024 | 20/20 | 0.017/0.018 | 0.142 | 4 | cap | 1.000 |
| scenario_gb1 | 25/55 | 3705/14080 | **0.263** | 256/256 | 0.069/0.018 | 0.309 | 0 | cap | 0.000 |
| scenario_gfp | 828/16 | 1410/16000 | **0.088** | 7/1000 | 0.005/0.062 | **1.000** | 1 | finite | 1.000 |
| scenario_aav9 | 11130/63707 | 11165/63941 | **0.175** | 2/2 | 0.000/0.000 | 0.001 | 0 | finite | 0.000 |
| cao_pc3_upgrade | 655/707 | 2141/2138 | 1.001 | 19/18 | 0.009/0.008 | 0.141 | 1 | finite | 1.000 |
| gba1_esm | 80/81 | 1469/1509 | 0.973 | 19/19 | 0.013/0.013 | 0.070 | 0 | cap | 0.000 |
| rad51d_esm | 49/49 | 927/928 | 0.999 | 19/19 | 0.020/0.020 | 0.019 | 0 | cap | 0.000 |
| gck_missense_esm | 67/66 | 1088/1061 | 1.025 | 19/19 | 0.017/0.018 | 0.150 | 3 | cap | 1.000 |
| rbm20_splice_esm | 15/16 | 231/294 | **0.786** | 19/19 | 0.082/0.065 | 0.095 | 2 | cap | 1.000 |
| etis_tie | 754/756 | 1555/1392 | 1.117 | 47/53 | 0.030/0.038 | 0.272 | 4 | finite | 1.000 |

**Audit headlines.**
- **C0 scale mismatch** on 4 surfaces: GB1 (ratio 0.263), GFP (0.088), AAV9 (0.175), RBM20 (0.786); eTIS (1.117) is conservative-side. Frozen corroboration: `selected_t_over_n_test` = 0.2349 (GB1), 0.0721 (GFP), 0.0421 (AAV9) in `paper1_ctc_v2_extended/results/*.json`.
- **C1 cap-vacuity** on **11/17** surfaces (dev clusters 4–157 ⇒ `m_cl ≤ 16 < 19`); finite cluster certificates on 6 surfaces: ogden, cao_pc3, gfp, aav9, cao_pc3_upgrade, etis.
- **C2 size shift**: TV up to 1.000 (GFP: dev mostly singleton mutation-groups vs 16 test clusters of 1000 rows), GB1 0.309, eTIS 0.272.
- **C3 support**: exact size-value support fails on **8/17** surfaces (weighted certificate vacuous with frequency 1.0 in MC).

## 5. MC verification (cluster-level null model; sizes only)

Null: `μ_c ~ N(0, σ_b²)` i.i.d.; `Y = μ_c + ε`, `s = 0.5 μ_c + η`, `ε, η ~ N(0,1)`. Single arm at `α_arm = 0.05`, `m = ceil(0.1 N_dev)`, `q = ceil((m+1)·0.95)`, cap ⇒ coverage 1. 2000 trials/regime; `SeedSequence(20261201+idx).spawn(3)`; MC error scale `sqrt(0.95·0.05/2000) ≈ 0.0049`. Regimes: **R1** i.i.d. rows, observed sizes, raw ranks; **R2** cluster effects, test sizes := dev sizes (matched), row + cluster certificates; **R3** cluster effects, observed sizes, row / weighted / cluster certificates; addendum **N1/N2/N3** fractional ranks (i.i.d. / cluster observed / cluster matched), `SeedSequence(20261202+idx)`.

| surface | nominal | R1 raw iid | R2 row equal | R2 cl equal | R3 row obs | R3 weighted | R3 cl obs | N1 frac iid | N2 frac cl obs |
|---|---|---|---|---|---|---|---|---|---|
| defined_tcell_r1 | 0.963 | 0.968 | 0.957 | 1.000 | 0.953 | 0.945 | 1.000 | 0.964 | 0.953 |
| defined_tcell_r2 | 0.963 | 0.964 | 0.953 | 1.000 | 0.956 | 0.958 | 1.000 | 0.973 | 0.956 |
| defined_hepg2_r1 | 0.963 | 0.973 | 0.956 | 1.000 | 0.948 | 0.955 | 1.000 | 0.972 | 0.959 |
| ogden | 0.953 | 0.966 | 0.957 | 0.957 | 0.962 | 1.000 | 0.952 | 0.944 | 0.954 |
| n50_hek293t_r1 | 0.963 | 0.967 | 0.953 | 1.000 | 0.960 | 0.952 | 1.000 | 0.970 | 0.947 |
| cao_pc3 | 0.952 | 0.928 | 0.955 | 0.967 | 0.956 | 0.939 | 0.960 | 0.952 | 0.959 |
| gse349290 | 0.952 | 0.952 | 0.963 | 1.000 | 0.952 | 1.000 | 1.000 | 0.949 | 0.957 |
| gse304851_gck | 0.957 | 0.979 | 0.958 | 1.000 | 0.976 | 1.000 | 1.000 | 0.962 | 0.960 |
| scenario_gb1 | 0.952 | **0.240** | 0.944 | 1.000 | **0.386** | 0.398 | 1.000 | 0.949 | 0.946 |
| scenario_gfp | 0.951 | **0.092** | 0.948 | 0.958 | **0.163** | 1.000 | 1.000 | 0.952 | 0.941 |
| scenario_aav9 | 0.951 | **0.165** | 0.951 | 0.951 | **0.296** | 0.308 | 0.321 | 0.945 | 0.949 |
| cao_pc3_upgrade | 0.954 | 0.960 | 0.952 | 0.961 | 0.946 | 1.000 | 0.929 | 0.965 | 0.952 |
| gba1_esm | 0.953 | 0.934 | 0.954 | 1.000 | 0.944 | 0.933 | 1.000 | 0.956 | 0.953 |
| rad51d_esm | 0.957 | 0.957 | 0.959 | 1.000 | 0.957 | 0.953 | 1.000 | 0.956 | 0.968 |
| gck_missense_esm | 0.955 | 0.980 | 0.962 | 1.000 | 0.962 | 1.000 | 1.000 | 0.955 | 0.939 |
| rbm20_splice_esm | 0.960 | **0.737** | 0.952 | 1.000 | 0.840 | 1.000 | 1.000 | 0.960 | 0.958 |
| etis_tie | 0.955 | 1.000 | 0.964 | 0.959 | 0.993 | 1.000 | 0.960 | 0.953 | 0.949 |

**Pre-registered predictions, two-sided outcomes.**
- **Q1** (R1/R2 within 3 MC-error of nominal on all surfaces): **FALSIFIED** — R1 fails on GB1/GFP/AAV9/RBM20 exactly as Proposition 3.1 predicts (C0 scale). R2 (matched sizes) passes on all 17. The falsification is the finding, not a bug: it isolates the scale convention as the dominant violation.
- **Q2** (some undercoverage at observed sizes): **CONFIRMED** (min deviation −0.788, GFP).
- **Q3** (weighted reduces mean |deviation|): **CONFIRMED** (0.1328 → 0.0965) **with the honest caveat that most of the reduction is vacuity**: on 8 surfaces the weighted certificate is `t = +∞` (support fail frequency 1.0), and on GB1/AAV9 weighted ≈ raw because weights cannot fix C0.
- **Q4** (cluster certificate valid at matched sizes): **CONFIRMED** where finite (R2 cluster coverage: ogden 0.957, cao_pc3 0.967, gfp 0.958, aav9 0.951, upgrade 0.961, etis 0.959 vs nominals 0.952/0.957/0.952/0.951/0.955/0.961 — all within 3 MC-error; etis is 0.0025 below nominal); 11 surfaces cap-vacuous (coverage 1.0 by construction). Under *observed* sizes (R3 cluster) upgrade drops to 0.929 (size-dependent aggregate noise) and aav9 to 0.321 (cluster-level scale mismatch). Q4b (|cluster deviation| vs TV Spearman): ρ = 0.268, p = 0.298 — **not significant**; deviations are dominated by cap/scale, not TV.
- **NP1** (fractional-rank i.i.d. near nominal on all 17): **CONFIRMED** (0.944–0.973). **NP2** (residual smaller than raw on the 3 scale surfaces): **CONFIRMED**. **NP3** (mean |dev| N2 ≤ parent R3): **CONFIRMED** (0.0063 vs 0.1328) — under this null, once C0 is removed the cluster-size-composition shift alone is mild (max |dev| ≈ 0.016).

## 6. Consequences for the paper (disclosure, not retraction)

1. **Gate decisions unchanged.** `t_p ≤ t_f` is invariant to the common monotone normalization; the 17-surface decision table and all headline counts stand.
2. **Coverage semantics caveat (new, must carry).** On GB1/GFP/AAV9 (and mildly RBM20) the frozen raw-rank `t` is on the dev scale; the marginal coverage claim of Theorem 7.1 applies to the *equal-size idealization* of appendix A2, not literally to the larger deployed test pool. The honest reading is either (i) rescale `t_test = t · n_test/n_dev` (equivalently fractional ranks), or (ii) report `t/n_test` (already delivered: 0.235/0.072/0.042) as the certified prefix fraction. eTIS is conservative-side (`n_dev > n_test`) and already disclosed as near-trivial (`t/n_test = 0.968`).
3. **Cluster-level certificates are mostly vacuous** (11/17 cap) — a sample-complexity statement parallel to §11b RCPS, not a signal denial.
4. **Weighted conformal is not a drop-in fix** here: exact size support fails on 8/17 surfaces; coarsened size bins or a size-stratified design would be needed (future protocol, not claimed).
5. **Recommended future protocol** (not executed here): fractional-rank nonconformity + size-matched or size-stratified calibration; re-freeze before any re-evaluation.

## 7. Verification record (three rounds)

- **R1 main run**: protocol frozen before compute; input manifest before/after identical; appendix byte guard; one-shot guard. Results `paper1_exchangeability_note_v1/results/{audit,mc_results,summary,normrank_addendum}.json`.
- **R2 independent**: cluster arrays re-extracted from raw frozen sources with independent pandas-based code (TIE4 test-cluster bitwise anchors re-checked), audit statistics recomputed with own formulas, MC re-simulated on an **independent RNG stream** (`default_rng(20261201+idx+500000)`) with `scipy.stats.rankdata` ranks and an independent weighted-quantile implementation; coverage agreement tolerance 0.025 (independent-stream sampling noise), nominals/integers exact. Result: `results/round2_results.json`.
- **R3 deterministic + cross-artifact**: main MC and addendum re-run with identical seeds ⇒ exact JSON equality; audit recomputed from delivered cluster npz; TV recomputed from size histograms; cap-regime cross-check (`m_cl < 19 ⇒ cap frequency 1`); protocol/addendum hash guards; appendix byte guard. Result: `results/round3_results.json`.

**Check counts: R2 = 514, R3 = 168, both 0 failures** (round JSONs; Chinese execution report `deliverables/reports/docs/EXCHANGEABILITY_NOTE_REPORT_20261201.md`). The learned-gate companion ablation (subtask A) verified separately: R2 = 109, R3 = 40, 0 failures.

## 8. References

- Tibshirani, R. J., Barber, R. F., Candès, E. J., & Ramdas, A. (2019). Conformal prediction under covariate shift. *NeurIPS 32*. (Weighted exchangeability, Theorem 1.)
- Lei, J., G'Sell, M., Rinaldo, A., Tibshirani, R. J., & Wasserman, L. (2018). Distribution-free predictive inference for regression. *JASA 113*. (Split conformal.)
- Vovk, V., Gammerman, A., & Shafer, G. (2005). *Algorithmic Learning in a Random World*. Springer. (Exchangeability and conformal.)
- Papadopoulos, H., Proedrou, K., Vovk, V., & Gammerman, A. (2002). Inductive confidence machines for regression. *ECML*. (Quantile lemma.)
- Barber, R. F., Candès, E. J., Ramdas, A., & Tibshirani, R. J. (2021). The limits of distribution-free conditional predictive inference. *Information and Inference 10*. (Conditional impossibility.)
- Appendix §§3–8, 11b of `CTC_THEOREM_APPENDIX_20261130.md` (frozen setup, Lemma 4.1, Theorem 7.1, cap regime, RCPS sample-complexity parallel).

## 9. Artifact index

| artifact | path |
|---|---|
| protocol (frozen) | `checks/v11_methods/exchangeability_note_frozen_protocol.json` (sha `ff3ad5a0…`) |
| addendum protocol (frozen) | `checks/v11_methods/exchangeability_normrank_addendum_protocol.json` |
| cluster extraction (read-only) | `checks/v11_methods/cluster_structure_v1.py` |
| audit + MC script | `checks/v11_methods/run_exchangeability_audit.py` |
| fractional-rank addendum script | `checks/v11_methods/run_exchangeability_normrank.py` |
| verification scripts | `checks/v11_methods/verify_exchangeability_round{2,3}.py` |
| remote results | `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_exchangeability_note_v1/` |
| local staging | `.pool_staging/exchangeability_staging/` |
| Chinese execution report | `deliverables/reports/docs/EXCHANGEABILITY_NOTE_REPORT_20261201.md` |