# CTC-Gate Theorem Appendix — Rigorous Proofs, Corrected Statements, and Independent Verification

**Analysis ID:** `ctc_theorem_appendix_v1` · **Date:** 2026-11-30 · **Status:** complete, verified (3 independent passes)
**Update 2026-12-01:** Section 11b added (RCPS-style risk-control variant, frozen 18-surface ablation); Section 11 pointer, section index, 导读 and artifact index updated accordingly. Original §§1–13 proofs, counterexamples and verification record unchanged.
**Update 2026-12-01 (second):** Section 12b added (exchangeability and cluster-split conditions C0–C3, frozen 17-surface audit, sizes-only null-model MC and fractional-rank remedy, integrated from `EXCHANGEABILITY_NOTE_20261201.md`); header, 导读, section index and artifact index updated accordingly. Original §§1–13 and §11b proof text unchanged (byte guard verified).
**Companion to:** `deliverables/paper/PAPER1_RGS_METHODS_V1_20261130.md` §3.3b (CTC-Gate); since 2026-12-01 also `deliverables/paper/PAPER1_RGS_METHODS_V2_2_20261201.md` §2.4–2.5, §3.3d
**Frozen inputs:** `checks/v11_methods/run_ctc_gate.py` (SHA-256 `c6b9ec798a0a35cb0920944e96cc19a11f86d43271c7e88ac75e6c1c0289d174`), `ctc_summary.json` (SHA-256 `e0c5dcdedbddd221869c22bbd590eaeba4611838103186b05ad861768060b719`; three remote copies verified identical). Check protocol frozen before computation: SHA-256 `a721b3f3a31b643c77793becce5dc90f3028a45995b727c6ce651c2d0d9945f4`.
**Constraint compliance:** no training, no GPU, no remote writes; remote artifacts read-only.

---

## 中文导读（先读这里）

本附录把方法论文 §3.3b 的 CTC-Gate opportunity-loss bound 从"陈述+实证"升级为严格证明。**核心结论：原定理陈述存在三处数学漏洞和一处实现缺陷，必须修正后才能作为顶会方法轨的理论贡献。** 修正本身是重要产出。

**发现的问题（均有证明或数值反例）：**
1. **量词漏洞**："top-t set covers the true elite with probability ≥1−α" 若读作"覆盖 oracle（真实最优）"或"同时覆盖全体精英"，是**错误的**。conformal 只保证"一个可交换的新精英成员"的**边际**覆盖。反例：score=−label 的反对称选择器下，oracle 覆盖概率为 0（MC 实测 0.0000），而边际精英覆盖仍 ≈0.96。正确结论是 top-t 与精英集**交集非空**。
2. **损失界量词错误**："opportunity loss ≤ α·(maxY−minY) with probability ≥1−α" 不是覆盖保证的自然推论。正确的一对结论是：**期望界 E[L_opp] ≤ α·Δ_max** 与 **高概率零损失 P(L_opp=0) ≥ 1−α**；且必须先把损失定义钉死（指示器语义 vs 前缀最优语义，后者多出一个精英标签展宽项 Δ_k）。
3. **门控选择偏差**：两臂各按 α 校准、按 t 小者选臂，**不能**保证被选臂的 1−α 覆盖。精确反例：m=26、α=0.1、两独立同分布臂，被选臂覆盖 = E[min(Beta(25,2), Beta(25,2))] = **0.899207 < 0.9**（数值积分+50 万次 MC 0.89836 确认）。修复：每臂按 **α/2** 校准（Bonferroni/union bound）。**现有冻结运行（每臂 α=0.1）只能诚实主张 1−2α = 0.8 覆盖、E[L_opp] ≤ 0.2·Δ_max。**
4. **实现缺陷**：代码 `q = min(q, m)` 截断在 α < 1/(m+1) 时悄悄返回一个**不满足保证**的有限 t（i.i.d. 下覆盖恰为 m/(m+1) < 1−α；MC 演示 m=5、α=0.01：0.833 < 0.99）。正确做法是返回 t=+∞（平凡证书）。冻结运行 α=0.1、m≥26 未触发。另有 n<30 时 `k_dev` 报告值≠实际精英数的报告缺陷（冻结表面未触发）。

**关键数字（冻结 ctc_summary.json 复核，全部通过）：** 7 表面 dev 经验覆盖 q/m = 0.9615/0.9615/0.9615/0.9615/0.9045/0.9268/0.9176（均 ≥0.9）；trust 4/7；选对更优臂 6/7（仅 GSE349290 错）；臂一致性 7/7；论文 t 值 195/210/222/210 vs 233/250/241/347 逐位吻合。被选臂 t/n_test = 0.25（Ogden，最强证书）至 0.949（HEK，接近平凡）；所有 t ≫ B=16，故证书约束的是 top-t 前缀的机会损失，**不是**已部署 BoN-16 的 regret——这一点原文未说清，附录明确。

**复核记录（3 遍独立）：** ①教科书秩均匀性证明 + i.i.d. MC（72 个 (m,α) 格点全部通过）；②概率积分变换/Beta 期望证明 + 双池部署 MC（独立重写精英秩分位数，16 格点全部通过，随机/完美选择器有精确公式吻合）；③小 n 精确枚举（引理排列枚举 m+1≤7 逐位等于 q/(m+1)；n=3,4 双池全枚举；n=4 门控因子化全枚举）+ 精确数值积分。协议先冻结（SHA-256）再计算；脚本与结果见 `.pool_staging/ctc_theorem_appendix/`。

**遗留：** 修正后的 α/2 校准会改变 t 值甚至门控决策，须作为**新的冻结运行**重跑（本任务不跑训练/不重跑评价，未执行）；聚类切分与不等规模 dev/test 池使交换性只是建模假设，附录给出精确成立条件与近似讨论。§3.3b 建议替换文本见 §12。

**2026-12-01 更新（本附录唯一内容变更）：** 新增 **§11b**，并入 RCPS 风格风险控制门控变体消融的英文理论段落（RCPS_GATE_VARIANT_20261201.md §9）及 Ogden 翻转剖面、语义差异与 MC 验证纪律。该变体在 18 个冻结证书面上回顾性、非盲测只读重跑（协议 SHA `ca89a2d3…`，summary SHA `528045b9…`，18/18 CTC v2 锚点逐位一致），trust 9/18 vs CTC 15/18。上文"遗留"中的 α/2 重跑此后已作为 **CTC-Gate v2 冻结运行**完成（论文 V2.2 §3.3：10/12 机械选对、被选臂 0.9 证书）；RCPS 变体是其风险语义消融，两者互补而非替代。原 §§1–13 证明、反例与三遍验证记录不变，`verify_ctc_theorem.py` 重跑全过。

**2026-12-01 第二次更新（§12b 并入）：** 上段"唯一内容变更"指 §11b 并入时点；本次把交换性注记（`EXCHANGEABILITY_NOTE_20261201.md`）并入作 **§12b**，量化 (A2/E) 交换性假设在簇 split 协议下的精确成立条件（C0–C3）与逐面违反程度。**新发现 C0（规模口径）**：冻结 CTC 用 dev 池原始秩对比 test 池秩，隐含等大池假设；GB1/GFP/AAV9（n_dev/n_test=0.263/0.088/0.175）在 i.i.d. 零模型下覆盖仅 0.240/0.092/0.165，名义 0.9 证书在这些面不能按原样解读为 test 池覆盖保证。分数秩修正 V=rank/n 单调、不改门控决策（t_p≤t_f），预注册 MC 验证 17 面全部回到 0.944–0.973≈名义。簇级证书 11/17 面 cap 平凡（样本复杂度陈述，与 §11b 平行）；加权 conformal 因簇大小支撑缺失在 8/17 面平凡。**限定性披露，非冻结数字撤回**：17 面门控决策表与全部 headline 计数不变。原 §§1–13 与 §11b 证明正文逐字未动（字节守卫核验）。

**Section index（目录）：** §1 scope/frozen artifacts · §2 four-defect audit · §3 corrected setup · §4 Lemma 4.1 (two proofs) · §5 coverage → elite access · §6 opportunity-loss bounds · §7 gate semantics / Bonferroni · §8 edge cases · §9 frozen-summary checks · §10 three-pass verification record · §11 related theory (RCPS/CRC/LTT) · **§11b RCPS-style risk-control variant (added 2026-12-01)** · §12 replacement text · **§12b exchangeability and cluster-split conditions (added 2026-12-01)** · §13 limitations · References · Artifact index.

---

## 1. Scope, frozen artifacts, and what the code actually computes

This appendix (i) audits the theorem statement in §3.3b of the methods paper, (ii) gives self-contained proofs of the corrected statements, (iii) reports numerical sanity checks against the frozen `ctc_summary.json`, and (iv) positions CTC-Gate relative to conformal risk control (RCPS/CRC) and Learn-then-Test (LTT).

**Frozen protocol facts** (from `run_ctc_gate.py`, read-only):

- Surface split by biological cluster, deterministic hash order, train/dev/test = 50/25/25 (cluster counts rounded). The fallback ridge is trained on train only; the primary proxy is frozen. Both selectors are therefore functions independent of the dev/test rows — a fact the proofs use.
- On dev with `n` rows: `k = max(3, ceil(0.1 n))`; true elite `T` = top-`k` rows by measured label `Y` (stable argsort). Each row's score rank is its position in the descending score order (stable argsort; ranks are a permutation of `1..n`, hence **distinct by construction even under tied scores**). Elite nonconformity scores `V_i` = ranks of elite members, sorted; `m = |T| = min(k, n)`.
- Quantile index `q = ceil((m+1)(1−α))`, **capped at `m`** (`q = min(q, m)`); `t = V_(q)` (q-th smallest elite rank). Frozen `α = 0.1`.
- Gate: trust primary iff `t_primary ≤ t_fallback`. Deployment evaluation is BoN-16 vs RandomN on test (200 permutation seeds); the certificate itself concerns the **top-t prefix**, with `t` ranging 195–2784 on the frozen surfaces, i.e. `t ≫ B = 16`.

**Original statement under audit** (verbatim, §3.3b):

> **Theorem (opportunity-loss bound).** Under exchangeability of dev/test, a certified selector's top-\(t\) set covers the true elite with probability \(\geq 1-\alpha\); hence the opportunity loss incurred by trusting it is bounded by \(\alpha \cdot (\max Y - \min Y)\) with probability \(\geq 1-\alpha\). The gate therefore trades a controllable, distribution-free coverage risk for the proxy's ranking benefit.

## 2. Audit: four defects in the original statement

**Q1 — Coverage quantifier ("covers the true elite").** Split conformal guarantees *marginal* coverage of **one new exchangeable elite member**, not (a) coverage of the oracle `argmax Y`, nor (b) simultaneous coverage of all elite members, nor (c) coverage conditional on the observed dev split. Reading (a) is **false in general**: Proposition 5.3 below exhibits a frozen selector (score = −Y) whose marginal elite coverage holds exactly (q/k ≥ 1−α) while the oracle's rank exceeds `t` almost surely (oracle coverage 0). Reading (b) would require a multiplicity correction (e.g. α/k per member); reading (c) is impossible distribution-free (Barber et al. 2021). The correct, provable consequence is `P(top-t ∩ E_test ≠ ∅) ≥ 1−α` (Theorem 5.2).

**Q2 — Loss-bound quantifier ("bounded by α·(maxY−minY) with probability ≥1−α").** Coverage does not naturally yield a *high-probability deterministic bound* αΔ; it yields a **high-probability zero-loss event** plus an **expectation bound** `E[L_opp] ≤ α·Δ_max`. The written sentence is at best a weak consequence of the zero-loss event (since 0 ≤ αΔ), and the word "hence" hides an undefined loss: under the indicator semantics `L_opp = Δ·1{top-t misses the elite}` the expectation bound is exactly αΔ; under the prefix-best semantics `L_pre = maxY − max_{top-t} Y` (the paper's own "opportunity" component in §3.3) an extra elite-spread term `E[Δ_k]` is unavoidable (Theorem 6.2). Also, Δ is pool-random; the clean bound uses an almost-sure range bound Δ_max, and all probabilities are **marginal over the dev/test draw**, not conditional on the realized pool.

**Q3 — Gate selection ("the gate therefore trades...").** The gate selects the arm with the smaller dev certificate `t`. Selection by a dev statistic biases the selected arm's certificate: per-arm level-α validity does **not** transfer to the selected arm. Exact counterexample (Proposition 7.2): two independent identical arms, i.i.d. continuous elite ranks, m=26, α=0.1 → selected-arm coverage `E[min(B₁,B₂)] = 0.899207 < 0.9` with `B_i ~ Beta(25,2)` i.i.d. The fix is Bonferroni (each arm at α/2; Theorem 7.1). **For the frozen v1 run (each arm at α=0.1) the honest distribution-free claim is coverage ≥ 1−2α = 0.8 and `E[L_opp] ≤ 0.2·Δ_max`** (Corollary 7.3).

**Q4 — Implementation cap.** `q = min(q, m)` silently returns a finite `t` when `q > m`, i.e. when `α < 1/(m+1)`. Under the exchangeability assumption the capped quantile (sample max) has coverage exactly `m/(m+1) < 1−α` in the continuous i.i.d. case — the guarantee **fails** (MC: m=5, α=0.01 → 0.833 vs target 0.99; m=1, α=0.01 → 0.500 vs 0.99). The correct behavior is `t = +∞` (cover the whole pool; vacuous but valid). Inactive on the frozen run (α=0.1 ≥ 1/27 for all m≥26). Secondary reporting defect: for n<30, `k_dev` reports the requested `k=max(3,·)` rather than the actual `m=min(k,n)`; inactive on all frozen surfaces (n_dev ≥ 251).

**Q5 — Scope (not an error, but must be stated).** The certificate bounds the opportunity component of the **top-t prefix** in the §3.3 regret decomposition. It does **not** bound the realized BoN-B regret for B≠t (frozen B=16 ≪ t), does not bound the within-tail component, and is marginal rather than conditional on dev. Exchangeability of dev/test is a modeling assumption (cluster-hashed split of one finite pool, approximately equal but unequal row counts); §8.4 makes the exact conditions explicit.

## 3. Corrected formal setup

Let a *deployment surface* be a random pool of `n` candidates with measured endpoints `Y ∈ [y_min, y_max]` (write `Δ_max = y_max − y_min`) and scores from a selector `s` frozen before the pool is drawn. Fix `k` (elite size) and `α ∈ (0,1)`.

- **Elite set** `E` = indices of the top-`k` labels (ties broken by a fixed symmetric rule, e.g. stable index order).
- **Nonconformity** of an elite member `i ∈ E`: `V_i = rank of s(i)` among the pool's `n` scores, 1 = best (stable argsort ⇒ ranks distinct).
- **Dev calibration:** `m` elite ranks `V_1,…,V_m` (sorted `V_(1) ≤ … ≤ V_(m)`); `q = ⌈(m+1)(1−α)⌉`; if `q ≤ m`, `t = V_(q)`; else `t = +∞`.
- **Top-t set** `S_t` = the `min(t, n_test)` highest-scoring deployment candidates.
- **Deployment elite rank** `V_{m+1}`: the score rank of a deployment elite member drawn uniformly from `E_test` (independently of everything else).

**Assumptions.**
- **(A1) Frozen selector:** `s` is measurable w.r.t. data independent of the dev/test pools (true by construction: primary proxy frozen across surfaces; fallback trained on the disjoint train split).
- **(A2) Exchangeability (E):** `(V_1,…,V_m, V_{m+1})` is exchangeable. This is the standard split-conformal assumption applied to elite-rank nonconformity. It holds exactly in the idealized model where elite members' ranks are i.i.d. from a fixed distribution; for two i.i.d. equal-size pools with a frozen selector it holds asymptotically (within-pool dependence is O(k/n)); §8.4 and the exact small-n enumeration (§10, Pass 3) delimit its validity. **The theorem is stated under (E); it is not claimed unconditionally for the cluster-split protocol.**
- **(A3) Finite certificate:** `q ≤ m`, equivalently `α ≥ 1/(m+1)`.
- **(A4) Bounded labels** for the Δ_max form of the loss bound.

All probabilities below are **marginal over the joint draw of dev pool, deployment pool, and the uniform elite-member selection** — never conditional on the observed dev split.

## 4. Lemma 1 (split-conformal quantile coverage) — two independent proofs

**Lemma 4.1.** Let `V_1,…,V_{m+1}` be exchangeable real random variables, `α ∈ (0,1)`, `q = ⌈(m+1)(1−α)⌉ ≤ m`, and `t = V_(q)` the q-th smallest of `V_1,…,V_m`. Then

`P(V_{m+1} ≤ t) ≥ q/(m+1) ≥ 1−α.`

If the joint law is continuous (a.s. distinct values), equality holds: `P(V_{m+1} ≤ t) = q/(m+1) ∈ [1−α, 1−α + 1/(m+1))`.

This is the standard split-conformal quantile lemma (Papadopoulos et al. 2002; Vovk et al. 2005; Lei et al. 2018), stated for general exchangeable scores and proved self-containedly.

**Proof route 1 (rank uniformity; works under exchangeability with ties).**
*Step 1 (tie-breaking).* Replace each `V_i` by `(V_i, U_i)` with `U_i` i.i.d. Uniform(0,1) independent of everything, ordered lexicographically. The augmented vector is exchangeable and a.s. distinct, and `V_{m+1} ≤ V_(q)` is implied by the augmented rank event below (tie-breaking only refines `≤`). So assume a.s. distinctness WLOG for the lower bound.
*Step 2 (rank uniformity).* Let `R = #{i ≤ m+1 : V_i ≤ V_{m+1}}`. For each `r`, the events `E_i = {V_i is the r-th smallest}`, `i = 1..m+1`, partition the sample space and have equal probability by exchangeability (any permutation of indices preserves the joint law and maps `E_i` to `E_j`). Hence `P(R = r) = P(E_{m+1}) = 1/(m+1)`: **R is uniform on {1,…,m+1}**. [Basis: exchangeability ⇒ permutation-invariance of the joint law.]
*Step 3 (event inclusion).* `{R ≤ q} ⊆ {V_{m+1} ≤ V_(q)}`: if `R ≤ q`, at most `q−1` calibration values are strictly below `V_{m+1}`, so the q-th smallest calibration value is `≥ V_{m+1}`. [Basis: definition of order statistic.]
*Step 4.* `P(V_{m+1} ≤ t) ≥ P(R ≤ q) = q/(m+1) ≥ (m+1)(1−α)/(m+1) = 1−α`, using `q = ⌈(m+1)(1−α)⌉ ≥ (m+1)(1−α)`. Under continuity the inclusion in Step 3 is an equality a.s. (if `R > q`, at least `q` calibration values are `< V_{m+1}`, so `V_(q) < V_{m+1}`), giving exact coverage `q/(m+1)`. ∎

**Proof route 2 (probability integral transform + Beta expectation; i.i.d. continuous case).**
Let `V_i` i.i.d. with continuous CDF `F`. Then `U_i = F(V_i)` are i.i.d. Uniform(0,1) [Basis: PIT]. The q-th order statistic of `m` i.i.d. uniforms satisfies `U_(q) ~ Beta(q, m+1−q)` [Basis: standard order-statistic density `m!/( (q−1)!(m−q)! ) u^{q−1}(1−u)^{m−q}`]. Since `V_{m+1}` is independent of the calibration sample,
`P(V_{m+1} ≤ V_(q)) = E[ F(V_(q)) ] = E[U_(q)] = q/(m+1)`
[Basis: conditioning on the calibration sample; mean of Beta(a,b) = a/(a+b)]. ∎

Routes 1 and 2 use disjoint machinery (symmetry vs. distribution theory) and agree; §10 Pass 3 confirms both by exact finite enumeration.

**Finite-sample correction (the ⌈(n+1)(1−α)⌉/n quantile).** The naive empirical `(1−α)`-quantile of `m` scores uses index `⌈m(1−α)⌉` and undercovers: e.g. m=26, α=0.1 gives index 24 and coverage 24/27 = 0.8889 < 0.9. The corrected index `⌈(m+1)(1−α)⌉ = 25` gives 25/27 = 0.9259 ≥ 0.9; equivalently, take the empirical quantile at level `⌈(m+1)(1−α)⌉/m ∈ (1−α, 1−α+1/m]`. The `+1` accounts for the test point being the (m+1)-th exchangeable draw. The code implements exactly this index (before the Q4 cap).

**Cap regime (α < 1/(m+1)).** Then `q > m`: no finite order statistic of `m` calibration scores can guarantee `1−α` (the best finite choice, the sample max, has coverage `m/(m+1) < 1−α` under continuity). The only valid certificate is `t = +∞` (`S_t` = whole pool, coverage 1, zero loss, vacuous). The code's `min(q,m)` cap instead returns the sample max and is **invalid** in this regime (Q4; MC demonstration in §10).

## 5. From coverage to elite access — and what coverage does NOT give

**Theorem 5.1 (marginal elite coverage).** Under (A1)–(A3) with `V_i` the elite score ranks of §3, `P(V_{m+1} ≤ t) ≥ 1−α`.
*Proof.* Immediate from Lemma 4.1 applied to the exchangeable vector (E). ∎

**Theorem 5.2 (elite access / non-empty intersection).** Under the same assumptions, `P(S_t ∩ E_test ≠ ∅) ≥ 1−α`.
*Proof.* Let `J` be the uniformly drawn deployment elite member with rank `V_{m+1}`. Then `{V_{m+1} ≤ t} ⊆ {J ∈ S_t} ⊆ {S_t ∩ E_test ≠ ∅}`; take probabilities. [Basis: event monotonicity.] ∎

**Proposition 5.3 (oracle coverage can fail — the original reading is false).** There exists a frozen selector whose marginal elite-coverage conclusion holds exactly (coverage `q/k ≥ 1−α`) yet `P(rank(argmax Y) ≤ t) = 0`.
*Proof (construction).* Take scores `s = −Y` on pools of size `n`, elite size `k`, and `q < k`. Dev elite ranks are exactly `{n−k+1,…,n}`, so `t = n−k+q < n`. The deployment oracle has score rank `n > t` almost surely: oracle coverage 0. A uniform deployment elite rank is uniform on `{n−k+1,…,n}`, so its coverage is `q/k ≥ (k+1)(1−α)/k > 1−α` — the certificate's marginal conclusion is valid, computed directly without invoking (E). Hence "top-t covers the true elite" read as oracle coverage is not a consequence of the certificate. ∎
*Numerical confirmation:* two-pool MC, n=260 and n=850, ρ=−1: uniform-elite coverage 0.9623 / 0.9183 (≥0.9), oracle coverage **0.0000 / 0.0000**, intersection probability 1.0000. Boundary note: if `q = k` (e.g. n=40, k=4, α=0.25), then `t = n` and the oracle is trivially covered — the counterexample requires `q < k`, i.e. α strictly above the cap threshold.

**Remark 5.4 (simultaneous coverage).** Covering *all* `k'` deployment elite members at once would need a union bound over members (per-member level α/k'), inflating `t`; nothing in the code or the certificate provides this. Theorem 5.2's non-empty intersection is the exact semantic content of "covers the true elite" that survives scrutiny.

**Remark 5.5 (marginal, not conditional).** The guarantee averages over dev draws. Conditional on the observed dev set, the deployment coverage probability is `F(t)` for the elite-rank marginal CDF `F`, which is random and can be below `1−α`; distribution-free conditional coverage is impossible in general (Barber et al. 2021; Vovk 2012). The paper's phrasing should not suggest a per-dev-set guarantee.

## 6. The opportunity-loss bound — corrected derivation

**Definition 6.0 (two loss semantics).** On the deployment pool write `Y* = max Y`, `Y_(k)` = k-th largest label, `Δ = Y* − min Y ≤ Δ_max`, `Δ_k = Y* − Y_(k)` (elite label spread).
- *Indicator (elite-miss) loss:* `L_opp = Δ · 1{S_t ∩ E_test = ∅}` — the full-range penalty paid when the certified prefix misses the elite entirely.
- *Prefix-best (opportunity-component) loss:* `L_pre = Y* − max_{x ∈ S_t} Y(x)` — exactly the "opportunity" term of the §3.3 regret decomposition with coverage set `S_C = S_t`.

**Theorem 6.1 (indicator semantics: expectation bound + high-probability zero loss).** Under (A1)–(A4),
`P(L_opp = 0) ≥ 1−α` and `E[L_opp] ≤ α · Δ_max`.
*Proof.* `P(L_opp = 0) = P(S_t ∩ E_test ≠ ∅) ≥ 1−α` by Theorem 5.2. Then
`E[L_opp] = E[Δ · 1{miss}] ≤ Δ_max · P(miss) ≤ Δ_max · α`,
using `Δ ≤ Δ_max` a.s. and Theorem 5.2. [Basis: monotonicity of expectation; no independence between Δ and the miss event is needed.] If the pool range is a.s. equal to a known constant Δ, the bound reads `α·Δ` — the paper's form, now with the correct (expectation) quantifier. ∎

**Theorem 6.2 (prefix-best semantics: the unavoidable elite-spread term).** Under (A1)–(A4),
`E[L_pre] ≤ E[Δ_k] + α · Δ_max`.
*Proof.* On the hit event `{S_t ∩ E_test ≠ ∅}`, `S_t` contains an elite member, so `max_{S_t} Y ≥ Y_(k)` and `L_pre ≤ Δ_k`. Always `L_pre ≤ Δ ≤ Δ_max`. Hence
`E[L_pre] = E[L_pre·1{hit}] + E[L_pre·1{miss}] ≤ E[Δ_k·1{hit}] + Δ_max·P(miss) ≤ E[Δ_k] + α·Δ_max`. ∎

**Remark 6.3 (why the original "hence αΔ" is not derivable for L_pre).** Theorem 6.2's `E[Δ_k]` term vanishes only when the top-k labels are a.s. flat (`Δ_k = 0`); otherwise the prefix-best opportunity loss has an irreducible within-elite component that coverage cannot control. The paper's `α·(maxY−minY)` bound is correct **only** under the indicator semantics of Theorem 6.1 (or as the weak high-probability consequence `P(L_opp ≤ αΔ) ≥ P(L_opp = 0) ≥ 1−α`, which is strictly weaker than both conclusions of Theorem 6.1 and should not be the headline).

**Remark 6.4 (scope against the deployed policy).** The deployed rule is BoN-16 on a random prefix, not "best label within top-t" (unimplementable without labels) nor "top-t as candidate set". The certificate therefore bounds the opportunity component of the *coverage set* `S_t` in the §3.3 decomposition; it does not bound the realized BoN-16 regret (within-tail loss is untouched), and `t ≫ 16` on every frozen surface. This is a reliability certificate used as a *gate statistic*, not a regret guarantee for the deployed selector — the appendix states this explicitly to prevent overclaiming.

## 7. Gate semantics: two arms, selection bias, and the corrected certificate

**Theorem 7.1 (Bonferroni gate certificate).** Let each arm `a ∈ {p, f}` be calibrated on the same dev elite set at level `α/2`, i.e. `q_a = ⌈(m+1)(1−α/2)⌉ ≤ m`, `t_a = V^a_(q_a)`, with each arm's elite-rank vector satisfying (E) jointly with its deployment elite rank. Let `â` be **any dev-measurable** arm selection (in particular `â = p iff t_p ≤ t_f`). Then, marginally over dev/test,
`P(coverage_â) ≥ 1−α` and `E[L_opp,â] ≤ α·Δ_max`.
*Proof.* On every outcome the selected arm is one of `{p, f}`, so `{coverage_â fails} ⊆ {coverage_p fails} ∪ {coverage_f fails}`. By Lemma 4.1 each arm fails with probability ≤ α/2; the union bound gives ≤ α **without any independence assumption between arms** (they share dev labels). Dev-measurability of `â` ensures all events live on the same dev/test probability space and the per-arm marginal guarantees apply unchanged. The loss bound follows by Theorem 6.1 with level α. [Basis: union bound; measurability.] ∎

**Proposition 7.2 (per-arm level α does NOT certify the selected arm — exact counterexample).** Take m=26, α=0.1, two arms whose elite ranks are i.i.d. Uniform(0,1), independent across arms and of the deployment elite ranks (each arm satisfies (E); this is the idealized large-pool limit). Gate: `â = argmin(t_p, t_f)`. Then:
- per-arm coverage = `q/(m+1) = 25/27 ≈ 0.92593 ≥ 0.9` ✓;
- selected-arm coverage = `E[min(B₁, B₂)]` with `B₁, B₂` i.i.d. `Beta(25, 2)` (route-2 representation of `F(t_a)`), which evaluates to **0.899207 < 0.9** (adaptive quadrature, error < 3e−10).

*Direct simulation* (500,000 trials, seed 20261134): per-arm coverage 0.92566, selected-arm coverage **0.89836 < 0.9**. Hence the implication "each arm certified at α ⇒ selected arm certified at α" is **false** even within the stated assumption class; the gate's t-minimizing selection is a post-selection inference problem. ∎

**Corollary 7.3 (honest certificate for the frozen v1 run).** The released `paper1_ctc_gate_v1` calibrates each arm at α=0.1 and selects by `t_p ≤ t_f`. By the union bound (proof of Theorem 7.1 with level α per arm), the valid distribution-free claims for the **selected** arm are
`P(coverage) ≥ 1 − 2α = 0.8`, `E[L_opp] ≤ 2α·Δ_max = 0.2·Δ_max`.
To claim 0.9 coverage, recalibrate each arm at α/2 = 0.05 (q = 26 for m=26; q = 340 for m=356; q = 40 for m=41; q = 82 for m=85) or split dev into selection and calibration halves. **Recalibration changes t and possibly the gate decisions, so it must be executed as a new frozen protocol run, not claimed post hoc for the existing numbers.** This appendix does not rerun it (task constraint: no training/evaluation reruns).

**Empirical magnitude of the bias (design-dependent).** In a shared-label, identical-quality two-arm design (n=260, k=26, ρ=0.5, 100,000 trials, seed 20261132): marginal arm coverage (0.9293, 0.9277), selected-arm coverage **0.9026** (bias ≈ −0.027, yet still ≥ 0.9 in this design), Bonferroni-selected coverage **0.9527 ≥ 0.9**. Exact n=4 enumeration: α=0.3 → selected 0.8906 (target 0.7), Bonferroni 1.0000; α=0.5 → selected 0.5625 (target 0.5), Bonferroni 0.9062. **Conclusion:** the bias is real and quantifiable, but whether it crosses below 1−α depends on the design; a theorem must not rely on it not crossing. Bonferroni (or a selection/calibration split) is the design-agnostic fix, and 1−2α is the always-valid fallback claim.

## 8. Edge cases and boundary audit

**8.1 α → 0 (cap regime).** `α < 1/(m+1)` ⇒ `q > m`: no finite certificate exists; correct `t = +∞`. The code cap returns the sample max with coverage exactly `m/(m+1) < 1−α` under (E)+continuity. MC demonstrations (Pass A): m=1, α=0.01 → 0.5000 vs target 0.99; m=5, α=0.01 → 0.8330 vs 0.99; m=26, α=0.01 → 0.9630 vs 0.99. Frozen run: α=0.1 ≥ 1/(m+1) for all m ≥ 26 ⇒ cap inactive, all certificates finite and valid.

**8.2 α → 1.** `q = 1`, `t` = smallest elite rank, coverage `1/(m+1) ≥ 1−α` (valid but weak). No pathology.

**8.3 n = 1 / m = 1.** A finite certificate requires `α ≥ 1/2` (q = ⌈2(1−α)⌉ ≤ 1); coverage then 1/2. With the code's `k = max(3, ceil(0.1n))`, n=1 gives actual m=1 but reported `k_dev=3` (reporting defect; also n=2 → reported 3, actual 2, verified). Inactive on frozen surfaces (m = k_dev = 26/356/41/85).

**8.4 Exchangeability delimitation (protocol honesty).** (E) is exact when elite ranks are i.i.d. continuous (idealized generative model) and asymptotic for two i.i.d. equal-size pools with a frozen selector (within-pool without-replacement dependence is O(k/n)). Strict exchangeability of the full (m+1)-vector can also be broken by cross-pool ties (ranks are discrete): the deployment elite rank may equal a dev elite rank, an event impossible among the distinct dev ranks themselves; the continuous idealization removes this, and the exact two-pool special cases below plus the small-n enumeration (§10, Pass 3) confirm the coverage conclusion survives in the actual discrete model for all tested configurations. (E) is **not** literally true for the frozen protocol: dev/test are disjoint subsets of one fixed finite pool, split by cluster hash (cluster-level exchangeability is a modeling assumption), with unequal row counts (n_dev ∈ (10(k−1), 10k] vs n_test = 256/3632/407/840) and possibly different elite sizes k_dev ≠ k_test. Exact two-pool results that do not need (E): for a random selector (scores independent of labels), coverage = `q(n+1)/(n(k+1)) ≥ (1−α)(1+1/n) > 1−α` exactly (uniform k-subset order statistics); for a perfect selector, coverage = q/k exactly. MC matches both formulas (§10). Unequal pool sizes break the exact two-pool symmetry; the guarantee then holds only approximately, and the paper should say so.

**8.5 Ties.** Stable argsort makes ranks a permutation of 1..n, so elite ranks are distinct by construction even with tied scores; the `≤` quantile preserves the lower bound under ties in general (Pass A discrete model: scores i.i.d. Uniform{1..5}, m=26, α=0.1 → coverage 0.9954 ≥ 0.9). Using `<` instead of `≤` would lose the guarantee under ties.

**8.6 t beyond the deployment pool / dev range.** `t` is a dev elite rank, so `1 ≤ q ≤ t ≤ n_dev` always (verified on all frozen surfaces); "t outside dev range" cannot occur. If `t ≥ n_test`, `S_t` = whole pool: coverage 1, `L_opp = 0`, certificate **vacuous** (no discrimination). Frozen selected-arm `t/n_test`: Ogden 0.250 (strongest), T-cell r1 0.762, Cao 0.754, T-cell r2 0.820, HepG2 0.867, GSE349290 0.880, HEK 0.949 (near-vacuous). Cross-arm comparison of `t` values is meaningful only under comparable pool sizes (8.4).

## 9. Numerical sanity checks on the frozen ctc_summary.json

Deterministic checks (C1, all pass; `α = 0.1`, `q = ⌈(m+1)·0.9⌉`):

| surface | m=k_dev | q | dev coverage q/m | t_primary | t_fallback | trust (t_p≤t_f) | selected t/n_test | better arm | CTC correct |
|---|---|---|---|---|---|---|---|---|---|
| defined_tcell_r1 | 26 | 25 | 0.9615 | 195 | 233 | true | 0.762 | blind | ✓ |
| defined_tcell_r2 | 26 | 25 | 0.9615 | 210 | 250 | true | 0.820 | blind | ✓ |
| n50_hek293t_r1 | 26 | 25 | 0.9615 | 247 | 243 | false | 0.949 | ridge | ✓ |
| defined_hepg2_r1 | 26 | 25 | 0.9615 | 222 | 241 | true | 0.867 | blind | ✓ |
| cao_pc3 | 356 | 322 | 0.9045 | 2784 | 2740 | false | 0.754 | ridge | ✓ |
| gse349290 | 41 | 38 | 0.9268 | 374 | 358 | false | 0.880 | blind | ✗ |
| ogden | 85 | 78 | 0.9176 | 210 | 347 | true | 0.250 | blind | ✓ |

- `q ≤ m` on all surfaces (cap inactive); dev coverage `q/m ≥ 0.9` on all surfaces.
- Trust flags reproduce `t_primary ≤ t_fallback` exactly; `ctc_trusts_count = 4` ✓.
- Arm consistency: `ctc_minus_random` equals `blind_minus_random` iff trust, else `ridge_minus_random`, on all 7 rows (max abs deviation < 1e−9) ✓.
- Better-arm selection: **6/7** (only GSE349290 wrong, where both arms are null: blind −0.102 vs ridge +0.014) — matches the paper's 6/7 claim; `ctc_equals_rgs` false exactly on HEK and Cao, consistent with RGS 5/7 → CTC 6/7 (CTC fixes HEK, keeps Cao correct, both miss GSE).
- Paper t-values (195/210/222/210 vs 233/250/241/347) match the frozen JSON digit-for-digit ✓.
- `t ∈ [q, n_dev]` with `n_dev ∈ (10(k−1), 10k]` on all surfaces ✓.

**Interpretation caveat.** The dev coverage `q/m` is an *in-sample, deterministic* consequence of the quantile index (the q-th smallest of m distinct ranks covers exactly q of them); it is **not** an empirical test of the deployment guarantee. Test-side coverage cannot be recomputed from the frozen summary alone (it needs raw dev/test scores, which this task does not rerun); the mechanism is instead validated by the three independent passes below.

## 10. Independent verification record (3 passes, protocol frozen first)

Protocol `ctc_theorem_check_protocol.json` frozen **before** computation (SHA-256 `a721b3f3a31b643c77793becce5dc90f3028a45995b727c6ce651c2d0d9945f4`). Script `verify_ctc_theorem.py` (SHA-256 `004047c2828afbf7e0c6957c2833b2309e99f4ba3eaa51cb9da21708096c4065`); results `verification_results.json` (SHA-256 `ef92d3c4f21c5f043e560b7cadec1094d9d09961cb53ff95cebdaffa89227095`); supplement `supplement_gate_counterexample.json` (SHA-256 `354e781db6a856466f52133b0ae56f55e08c113c7f88ab8a115feb7178d6ecf9`). Environment: local macOS python3 3.9.6, numpy 2.0.2, scipy 1.13.1, CPU only. All files under `.pool_staging/ctc_theorem_appendix/`.

**Pass 1 — textbook route (proof route 1 + i.i.d. MC, C2).** 8 values of m × 9 values of α (72 cells, 100,000 trials each, seed 20261130): every non-cap cell satisfies coverage ≥ 1−α within 4 MC standard errors, matching the exact value q/(m+1); all 6 cap-regime cells with α well below 1/(m+1) demonstrate the Q4 flaw (coverage m/(m+1) < 1−α); the t=+∞ fix gives coverage 1. **Result: Lemma 4.1 verified; cap flaw confirmed.**

**Pass 2 — deployment route (proof route 2 + two-pool MC with an independently rewritten elite-rank quantile, C3/C4).** 16 cells (n ∈ {40, 260, 850}, selector quality ρ ∈ {1, 0.5, 0, −1}, 20,000 trials each, seed 20261131): uniform-elite coverage and intersection probability satisfy ≥ 1−α in every cell; indicator and prefix-best loss bounds hold in every cell; random-selector cells match the exact formula q(n+1)/(n(k+1)) (e.g. n=260: MC 0.9258 vs exact 0.92949, ≈2 SE); perfect-selector cells match q/k (0.9621 vs 0.96154); anti-selector cells give oracle coverage 0.0000 when q<k (Proposition 5.3) and 1 when q=k (boundary). Gate MC (C4, 100,000 trials, seed 20261132): marginal (0.9293, 0.9277), selected 0.9026, Bonferroni 0.9527; exact Beta quadrature E[min(B₁,B₂)] = 0.899207 and 500,000-trial direct counterexample MC 0.89836 < 0.9 (Proposition 7.2). **Result: Theorems 5.2/6.1/6.2/7.1 and Propositions 5.3/7.2 verified under a different implementation and generative model.**

**Pass 3 — exact finite enumeration (implementation-independent, C5).** (i) Lemma 4.1 by full permutation enumeration of m+1 distinct values (m+1 ≤ 7): exact coverage equals q/(m+1) digit-for-digit in every cell. (ii) Two-pool deployment semantics by full enumeration of (label-perm × score-perm) dev/test configurations: n=3 (6⁴ = 1,296 pairs; degenerate elite=pool) and n=4 (24⁴ = 331,776 pairs): uniform-elite coverage 0.9375 for α ∈ {0.1, 0.2, 0.25, 0.3} (q=3 or cap) and 0.625 for α=0.5 (q=2), all ≥ 1−α; intersection probability 1.0000 throughout; cap-regime coverage at n=4 (0.9375) exceeds 1−α — showing the cap flaw is a failure *under the stated exchangeability assumption*, while additional without-replacement structure can accidentally rescue small cases (not distribution-free, hence still a defect). (iii) Gate selection by factorized exact enumeration at n=4 (24³ dev configs × precomputed test coverage tables): numbers in §7. **Result: all three derivation routes agree; quantifier audit closed.**

**Quantifier checklist (each claim → exact quantifier → status).**

| claim | quantifier | status |
|---|---|---|
| `P(V_{m+1} ≤ t) ≥ 1−α` | marginal over dev+test+uniform elite draw, under (E) | proved (2 routes) + MC + exact |
| `P(S_t ∩ E_test ≠ ∅) ≥ 1−α` | same | proved + MC + exact |
| oracle coverage ≥ 1−α | — | **false** (Prop 5.3, MC 0.0000) |
| simultaneous elite coverage | — | not claimed; needs α/k union bound |
| `E[L_opp] ≤ αΔ_max`, `P(L_opp=0) ≥ 1−α` | marginal, indicator semantics | proved + MC |
| `E[L_pre] ≤ E[Δ_k] + αΔ_max` | marginal, prefix semantics | proved + MC |
| `L ≤ αΔ` w.p. ≥ 1−α (original) | weak consequence only | demoted, not headline |
| selected-arm ≥ 1−α, per-arm α | — | **false in general** (Prop 7.2: 0.8992 < 0.9) |
| selected-arm ≥ 1−α, per-arm α/2 | any dev-measurable selection | proved (union bound) + MC + exact |
| frozen run selected-arm ≥ 0.8 | per-arm α=0.1 | proved (union bound); honest claim |
| conditional-on-dev coverage | — | impossible distribution-free; not claimed |
| BoN-16 regret bound | — | not provided by certificate; stated |

## 11. Related theory: RCPS, Learn-then-Test, CRC, and learn-to-gate

**Split conformal prediction.** Lemma 4.1 is the classical split-conformal quantile guarantee (Papadopoulos et al. 2002; Vovk, Gammerman & Shafer 2005; Lei et al. 2018; Angelopoulos & Bates 2022), applied to a *nonconformity score of our own design*: the score rank of a true-elite member. The novelty of CTC-Gate is not a new conformal lemma but (i) the elite-rank nonconformity, which turns "tail reliability" into a distribution-free coverage object, (ii) the selection-level opportunity-loss semantics (Theorems 6.1–6.2), and (iii) the corrected gate certificate (Theorem 7.1). We state this plainly to keep the novelty claim honest.

**RCPS (risk-controlling prediction sets; Bates et al. 2021/2023) and CRC (conformal risk control; Angelopoulos et al. 2022).** Both calibrate a set-valued predictor's size parameter λ on calibration data so that `E[loss(λ)] ≤ α` for a monotone bounded loss, RCPS via high-probability UCBs on the calibration risk, CRC via a simpler super-uniform lemma. Our opportunity loss `L_opp(t)` is monotone non-increasing in t and bounded by Δ_max, so **RCPS/CRC could calibrate t directly on dev to obtain `E[L_opp] ≤ α` in absolute units** — a strictly stronger, directly risk-controlled variant than our `α·Δ_max` bound (which scales with the endpoint range and needs no loss grid). Differences: (a) our certificate is *coverage-first* (a top-t coverage statement that implies the loss bound), whereas RCPS/CRC are *risk-first* (no coverage statement); (b) our bound is derived from exchangeability of elite ranks rather than from monotone-risk calibration, and exposes the elite-spread term Δ_k for the prefix-best loss; (c) RCPS/CRC do not by themselves address *arm selection* — that is LTT's territory. An RCPS-calibrated CTC variant is a natural, well-scoped upgrade (and a good reviewer-response ablation); it has since been executed as a frozen 18-surface retrospective ablation — see Section 11b.

**Learn then Test (LTT; Angelopoulos et al. 2021).** LTT frames hyperparameter/algorithm selection as multiple testing over calibration risks with FWER control, precisely to avoid the post-selection invalidity we exhibit in Proposition 7.2. Our two-arm gate is a two-hypothesis instance: the Bonferroni correction of Theorem 7.1 is exactly LTT's simplest correction, and the uncorrected t-minimizing gate is exactly the naive selection LTT warns against. The union-bound fallback claim (1−2α for the frozen run) is the corresponding uncorrected-but-honest statement. This connection also answers the "isn't this just holdout model selection?" objection: the *decision* is holdout model selection, but the *certificate* is a distribution-free coverage object whose post-selection semantics we make precise — something a plain holdout comparison does not provide.

**Learn-to-gate / reliability gating.** RGS (the parent method) gates by a point holdout comparison (tail recall + equal-budget regret); CTC-Gate replaces the point comparison with a finite-sample certificate as the gate statistic. Theorem 7.1 shows what the certificate does and does not buy: marginal, selection-corrected coverage of elite access — not conditional reliability, not a BoN-B regret bound. The empirical gate decisions (6/7 better arm) are unchanged by this appendix; only the *claimed semantics* are corrected.

**Conditional coverage and beyond exchangeability.** Distribution-free conditional coverage is impossible in general (Vovk 2012; Barber, Candès, Ramdas & Tibshirani 2021), which is why Remark 5.5 restricts all claims to marginal quantifiers. Cluster dependence and covariate shift between dev and deployment violate (E); weighted conformal (Tibshirani et al. 2019) and the beyond-exchangeability framework (Barber et al. 2023) are the standard repairs if a future deployment surface exhibits measurable shift. The frozen protocol's cluster-hashed split and unequal pool sizes are exactly the places where (E) is an approximation (§8.4), disclosed rather than hidden.

## 11b. RCPS-style risk control versus CTC coverage certificates (frozen variant ablation, added 2026-12-01)

**Status and frozen artifacts.** This section incorporates the theory paragraph prepared with the RCPS gate-variant ablation (report `deliverables/reports/docs/RCPS_GATE_VARIANT_20261201.md` §9; methods paper V2.2 §3.3d). The ablation is a **retrospective, non-blind** read-only rerun on the 18 frozen certificate surfaces (7 v1 + 5 v2 + 6 ESM rows): no new model computation, no new test evaluation; all 18 CTC v2 anchors reproduced bit-identically (maximum deviation 0.0). Protocol frozen before computation: `rcps_gate_variant_frozen_protocol.json`, SHA-256 `ca89a2d32de25cb168430301e6fe290addd6ddc810771611a2496e4f30fd8f83`; frozen summary SHA-256 `528045b94b30389cdf557ab8024dca62dc50354be1fdea6d404459dd49e3bfeb` (deterministic remote rerun byte-identical). Verification: 356 independent round-2 checks (exact-integer binomial coefficients, 60-digit Decimal Bentkus bisection) + 69 round-3 checks (independent-random-stream MC, mechanism profile, byte-identical rebuild), zero failures. The original §§1–13 proofs and verification record of this appendix are unchanged.

**Theory paragraph (adapted from the RCPS variant report §9; notation aligned with §§3, 7–8).**

> **RCPS-style risk control versus CTC coverage certificates.** CTC-Gate certifies a *coverage quantile*: the top-t prefix covers at least a 1−α fraction of the elite in expectation over joint dev/test draws (marginal, exchangeability-based). A deployer may instead require *finite-sample risk control*: the miscoverage risk itself should not exceed α, with high probability over the calibration draw. Conformal risk control (RCPS; Bates et al. 2021/2023) provides exactly this statement for monotone bounded losses. Instantiating it on our elite miscoverage loss L_i(t)=1{rank(i)>t} with a Bentkus upper confidence bound and per-arm δ/2 Bonferroni calibration (α=0.1, δ=0.05, per-arm δ_arm=δ/2=0.025 — the same union-bound discipline as Theorem 7.1) yields a gate whose selected arm satisfies P(risk>α)≤δ — a statement CTC does not make. The two certificates differ in three ways. *(i) Semantics*: risk-first versus coverage-first; the risk target α=0.1 and CTC's per-arm 0.05 coverage level are different quantities, and the effective stringency crosses over with dev size (at k=85 elites RCPS permits only 2.35% empirical miscoverage, stricter than CTC's 5% quantile; at k=1117 it permits 7.9%, looser). *(ii) Sample complexity*: zero-loss Bentkus feasibility requires k≥⌈ln(δ_arm/e)/ln(1−α)⌉=45 dev elites, versus m≥19 for CTC's finite-sample quantile (and k≥185 for a Hoeffding UCB); on seven small-dev surfaces the RCPS gate is therefore *infeasible for both arms* and rejects, forfeiting three significant mRNA benefits (T-cell r1 22.76%, r2 6.82%, HepG2 20.53%) and the Ogden headline (47.43%). *(iii) Decision sensitivity*: on Ogden (k=85) the two arms' elite-rank order statistics cross between the 82nd and 83rd order statistics, so the risk-first certificate (j≤2) and the coverage quantile (j=3) select different arms, and the risk-first choice is the test-worse one. Empirically, across 18 frozen surfaces the RCPS gate trusts 9/18 versus CTC's 15/18, agrees on 12/18, and agrees on 6/7 strong-signal feasible surfaces; a preregistered without-replacement null Monte Carlo confirms the Bentkus certificate is conservative (maximum violation rate 0.0075 ≤ 0.025). We read this as a complementarity, not a replacement: RCPS-style calibration is the right upgrade when dev elites are plentiful (k≥45, preferably ≥92) and a deployment-grade risk statement is required; CTC's quantile certificate remains preferable on small dev pools; and neither certificate performs degeneracy auditing, which stays the job of the RGS layer. The without-replacement dependence of elite ranks is a modeling approximation shared with CTC's exchangeability assumption (§8.4), disclosed rather than claimed as an exact finite-sample theorem.

**Ogden crossing profile (frozen round-3 mechanism JSON; t = (k−j)-th smallest elite rank, smaller is better).**

| j (missed elites) | Coverage | t_primary (CNN) | t_fallback (ridge) | Better arm |
|---|---|---|---|---|
| 0 | 100% | 742 | 774 | primary |
| 1 | 98.8% | 535 | 506 | fallback |
| 2 (RCPS feasible limit) | 97.6% | 491 | 482 | fallback |
| 3 (CTC q = 82) | 96.5% | 464 | 467 | primary |
| 4 | 95.3% | 372 | 458 | primary |
| 5 | 94.1% | 304 | 399 | primary |

Test ground truth favors the primary (effect −4.7237 vs −3.4413; the 47.43% headline arm). The advantage profile is **non-monotone** — the primary wins again at j=0 — so any single-threshold comparison is one point of a profile, and the preregistered strong-signal-agreement prediction P2 was falsified on Ogden and is disclosed. At k=85 the Bentkus bound permits at most j=2 missed elites (u(2)=0.0964≤0.1<u(3)), i.e. 97.6% elite coverage, while CTC v2's q=82 corresponds to j=3 (96.5%): the two certificate semantics sit on opposite sides of the order-statistic crossing.

**Quantifier and scope discipline (same standards as §§5–8).**

- The RCPS statement `P(risk(t) > α) ≤ δ` is **marginal over the calibration draw** and concerns the **top-t prefix**, not the deployed BoN-16 regret; Remark 6.4 and the quantifier checklist of §10 apply unchanged.
- **Semantic asymmetry:** the α=0.1 risk target is not comparable to CTC's per-arm 0.05 coverage level. Effective stringency (j_max/k) crosses over with k: 2.35% at k=85 versus 7.88% at k=1117 (looser than CTC's ~5%). Secondary diagnostics: matched-α=0.05 trusts 7/18 (Ogden infeasible, k=85<92); Hoeffding trusts 2/18 (feasibility k≥185). Neither is a headline.
- **Without-replacement dependence:** Bentkus assumes i.i.d. calibration draws; elite ranks are a without-replacement (hypergeometric) sample. The preregistered null MC (B=2,000 per (n,k) configuration, 18 configurations, uniform without-replacement elite ranks) gives maximum violation rate **0.0075 ≤ δ_arm=0.025** — the binomial bound is conservative, disclosed as a modeling approximation shared with (E) (§8.4), not an exact finite-sample theorem under without-replacement sampling.
- **Small-k rejections are sample-complexity statements**, not evidence against the primary arm: the seven capped surfaces have k ∈ {24, 26, 27, 41} < 45.
- **No degeneracy auditing:** both certificates trust the degenerate GCK full-pool primary (the RGS layer's job, unchanged); the two RBM20 rows compare against id-artifact arms and carry no benefit claim.
- **Selection validity** comes from the two-certificate Bonferroni union bound (Theorem 7.1 discipline), not from RCPS itself; RCPS calibrates a single arm's threshold.

## 12. Recommended replacement text for §3.3b (paste-ready)

> **Theorem (CTC opportunity-loss certificate; corrected).** Let α ∈ (0,1), let m be the number of dev elite members, and assume (i) the selector is frozen before dev/test, (ii) the dev elite score-ranks and a deployment elite score-rank are exchangeable, and (iii) q = ⌈(m+1)(1−α)⌉ ≤ m. Let t be the q-th smallest dev elite rank. Then a uniformly drawn deployment elite member lies in the selector's top-t set with probability ≥ 1−α (marginal over the dev/test draw), so the top-t set intersects the true elite with probability ≥ 1−α. Consequently the elite-miss opportunity loss L_opp = Δ·1{top-t misses the elite}, with Δ = max Y − min Y bounded by Δ_max, satisfies P(L_opp = 0) ≥ 1−α and E[L_opp] ≤ α·Δ_max; for the prefix-best opportunity component the bound is E[L_pre] ≤ E[Δ_k] + α·Δ_max, where Δ_k is the elite label spread. For a gate choosing between two arms by dev certificates, calibrating each arm at α/2 guarantees the selected arm's certificate at level α (union bound, any dev-measurable selection rule); with per-arm level α the valid claim is 1−2α. The certificate concerns the top-t prefix (t ≫ B on all surfaces), not the realized BoN-B regret, and is marginal, not conditional on the observed dev split. Full proofs, edge cases (α < 1/(m+1) requires t = ∞), and three-pass verification are in the CTC Theorem Appendix.

Accompanying edits: replace "covers the true elite" with "intersects the true elite (marginal coverage of a new elite member)"; replace the high-probability αΔ sentence with the expectation bound + zero-loss pair; state the frozen run's selected-arm level as 1−2α = 0.8 (or rerun at α/2 as a new frozen protocol); fix the `min(q,m)` cap to return +∞ and report actual m when n < 30.

## 12b. Exchangeability and cluster-split conditions: C0–C3, frozen audit, and null-model MC (added 2026-12-01)

**Status and frozen artifacts.** This section integrates the standalone exchangeability note (`deliverables/paper/EXCHANGEABILITY_NOTE_20261201.md`; Chinese execution report `deliverables/reports/docs/EXCHANGEABILITY_NOTE_REPORT_20261201.md`). It quantifies the gap that assumption (A2/E) and §8.4 explicitly left open: *"The theorem is stated under (E); it is not claimed unconditionally for the cluster-split protocol."* All evidence is a **retrospective, non-blind** read-only audit of frozen artifacts plus a cluster-size-only null-model Monte Carlo: the MC uses **cluster size profiles only** — no frozen label or score is read — and **no new test evaluation is performed**. Protocol frozen before computation: `exchangeability_note_frozen_protocol.json`, SHA-256 `ff3ad5a0d3bd47d344372c9f09e5adf3d506d620fd14b282c9dbc01367e7f51e`; the fractional-rank remedy was pre-registered in an addendum frozen before its compute, `exchangeability_normrank_addendum_protocol.json`, SHA-256 `41408bbcb1b2ea5e460f4967ee56aae8775643f081708b6d438399ec0c10e6f5`. Frozen summary SHA-256 `2dfaa27918d6fbaab01c529d1115aac1d4a101ef32ff81665395be6834f1fca0`. Verification: **514** independent round-2 checks (independent RNG stream, `scipy.stats.rankdata` ranks, independent weighted-quantile implementation; coverage tolerance 0.025, nominals/integers exact) + **168** round-3 checks (same-seed deterministic rebuild with exact JSON equality, audit recomputed from the delivered cluster npz, TV recomputed from size histograms, cap-regime cross-check, protocol/addendum hash guards), zero failures. The original §§1–13 and §11b proof text of this appendix is unchanged (byte guard verified).

**Setup addendum (notation of §3).** The project's splits are **cluster splits**: clusters are positions (ESM/missense surfaces), pools (Castillo defined/N50 surfaces), genes/transcripts (Cao), tiles (GSE349290), component ids (Ogden), mutation-combination groups (GB1/GFP/AAV9 v2), or upstream 50-nt sequences (eTIS). Rows within a cluster share a latent context; dev and test clusters are disjoint. Write `n_dev`/`n_test` for the pool row counts, `C_dev`/`C_test` for the cluster counts, and `m_cl = k_cl = ceil(0.1 · C_dev)` for the cluster-level elite size. The frozen code (`run_ctc_v2_extended.py:ctc_quantile`, `ranks_from_scores`) uses **raw integer ranks within each pool**: dev calibration ranks live on `{1..n_dev}` while the coverage event compares against ranks in `{1..n_test}`. Per-arm level `α_arm = α/2 = 0.05` (CTC v2, Theorem 7.1 discipline); nominal coverage `q/(m+1) ∈ [0.95, 0.95 + 1/(m+1))`.

**(C0) Scale compatibility of raw-rank nonconformity.** If `V_i` are raw ranks in a dev pool of size `n_dev` and the coverage event compares against ranks in a test pool of size `n_test`, then even under i.i.d. rows and a frozen selector,

`P(coverage) ≈ E[t] / n_test ≈ (1−α_arm) · n_dev / n_test`  (when `n_test > n_dev`; capped at 1 otherwise).

Hence the raw-rank certificate requires `n_dev = n_test` (or the explicit rescaling `t_test = t_dev · n_test / n_dev`) — the equal-size idealization already flagged in (A2) and §8.4, now with an exact failure rate. **Fractional-rank remedy.** Define `V_i = rank_i / n_dev` and compare against `rank_test / n_test`. If rows are i.i.d. from a common law in both pools and the elite fraction `k/n` is the same (here 0.1 by construction), the fractional elite ranks are approximately exchangeable across pools of *any* sizes (exactly exchangeable in the `n → ∞` limit; finite-pool dependence `O(k/n)`, the same order already disclosed in (A2)). The gate decision `t_p ≤ t_f` is **unchanged** because normalization is a common monotone transform within the dev pool; the deployed prefix becomes `ceil(t_frac · n_test)`.

**(C1) Deployment unit = cluster.** If the deployment unit is the cluster (e.g., cluster-mean label/score aggregates) and the cluster units — *including their sizes and within-cluster laws* — are exchangeable between calibration and deployment, then Lemma 4.1 applies verbatim to cluster-level nonconformity with `m_cl = k_cl = ceil(0.1 · C_dev)` elite clusters, giving coverage `≥ q_cl/(m_cl+1) ≥ 1−α_arm`. Two caveats:
- *Sample complexity*: a finite certificate needs `m_cl ≥ 19` at `α_arm = 0.05` (`q ≤ m ⇔ m ≥ 19`, cap regime of §4/§8.1). With few dev clusters the only valid certificate is `t = +∞` (vacuous). This is the cluster-level analogue of the RCPS small-k statement (§11b).
- *Size exchangeability*: unequal cluster-size compositions across dev/test make cluster aggregates non-identically-distributed (aggregate noise variance `∝ 1/size`), breaking cluster-unit exchangeability unless the aggregate law is size-invariant.

**(C2) Row-level exchangeability under cluster splits.** The row-level certificate requires `(V_1..V_m, V_{m+1})` exchangeable ((A2/E)). Under a cluster random-effects model `Y_i = μ_{c(i)} + ε_i`, `s_i = ρ μ_{c(i)} + η_i` with i.i.d. cluster effects:
- if cluster effects are absent (`σ_b = 0`), rows are i.i.d. and (E) holds up to `O(k/n)` within-pool dependence;
- if dev/test **size compositions match**, the row laws and dependence structures match across pools and (E) holds approximately;
- with **unequal size compositions**, elite selection is size-biased (large clusters contribute more rows to the elite set), so (E) is a modeling approximation whose error is quantified by MC below (and is small under the tested null once C0 is removed).

**(C3) Weighted conformal for cluster-size shift (Tibshirani et al. 2019).** Under covariate shift with known likelihood ratio `w(x) = dP_test/dP_calib(x)` and support inclusion `supp(P_test) ⊆ supp(P_calib)`, the weighted split-conformal quantile — weights `w_i` on calibration scores plus a point mass at `+∞` carrying the test-point weight — restores marginal coverage `≥ 1−α_arm` under weighted exchangeability. For cluster-size imbalance the natural covariate is the cluster size `s`, with row-level density ratio `w(s) = p_test(s)/p_dev(s)` (row shares). A conservative marginal version puts the `+∞` mass at `sup_s w(s)` over test sizes. **Limits**: (i) it corrects the size-composition shift, *not* the C0 rank-scale mismatch; (ii) exact size-value support inclusion frequently fails in practice (audit below), forcing the vacuous certificate; (iii) within-cluster dependence remains a modeling approximation (weighted conformal assumes i.i.d. draws under each law).

**Proof sketches.**

**Proposition 12b.1 (C0 scale failure, sketch).** Under i.i.d. rows, a uniform test elite member's raw rank `R_t` is approximately uniform on `{1..n_test}` (elite fraction fixed), and `t ≈ (1−α_arm)·n_dev` in expectation (dev elite ranks approximately uniform on `{1..n_dev}`, q-th order statistic). Hence `P(R_t ≤ t) ≈ t/n_test ≈ (1−α_arm) n_dev/n_test`. The MC R1 regime confirms this on GB1 (0.240 vs 0.95·3705/14080 = 0.250), GFP (0.092 vs 0.084), AAV9 (0.165 vs 0.166), RBM20 (0.737 vs 0.747); eTIS (`n_dev > n_test`) is conservative (1.000). ∎

**Proposition 12b.2 (cluster-unit certificate, sketch).** Let `Z_c` be a cluster-level nonconformity score computed by a frozen, size-symmetric rule. If the cluster units `(Z_1..Z_{C_dev}, Z_{test})` are exchangeable, Lemma 4.1 (§4, route 1: rank uniformity under exchangeability) applies with `m = m_cl` and gives `P(Z_test ≤ t_cl) ≥ q_cl/(m_cl+1)`. The cap statement `m_cl < 19 ⇒` no finite order statistic certifies 0.95 follows from the cap regime of §4: the sample max has coverage `m_cl/(m_cl+1) < 0.95`. ∎

**Proposition 12b.3 (fractional-rank remedy, sketch).** For i.i.d. rows with common continuous law and elite fraction `κ = k/n` fixed, the fractional rank of a uniform elite member converges in distribution to `Uniform(0,1)` as `n → ∞` (the elite set is the top-κ fraction; a uniform member's fractional rank is the `(1−κ)`-scaled order-statistic position, asymptotically uniform on `(0,1)` after the elite conditioning — exactly the PIT argument of Lemma 4.1 route 2 applied to the elite-rank marginal). The dev quantile `t_frac` and the test fractional rank are then asymptotically exchangeable across pools of any sizes, and Lemma 4.1 gives coverage `≥ q/(m+1)`. Finite-pool error is `O(k/n)` (within-pool dependence of elite ranks, (A2)). MC N1 confirms 0.944–0.973 across all 17 surfaces. ∎

**Proposition 12b.4 (weighted certificate, sketch; Tibshirani et al. 2019, Theorem 1).** Let calibration scores `V_i ~ P_calib` i.i.d., test `V_{m+1} ~ P_test`, `w = dP_test/dP_calib`. The weighted empirical measure `Σ_i w(V_i) δ_{V_i} + w(V_{m+1}) δ_∞` has the property that the weighted rank of `V_{m+1}` among `m+1` weighted draws is uniform (weighted exchangeability: the size-biased permutation of i.i.d. draws with weights equal to the density ratio is exchangeable in law). Taking the `(1−α_arm)`-quantile of this measure gives coverage `≥ 1−α_arm`. Replacing the random test weight `w(V_{m+1})` by `sup w` only adds mass at `+∞`, inflating `t` and preserving validity (conservative). Support inclusion is required for `w` to be finite `P_test`-a.s.; a missing size value forces `t = +∞`. ∎

**Remark 12b.5 (what is NOT claimed).** None of these propositions gives *conditional* (per-dev-set) coverage — the impossibility of distribution-free conditional coverage (Barber et al. 2021; Remark 5.5) applies unchanged. The cluster-effect null is a *model* for quantifying violations; real surfaces may have stronger within-cluster dependence than `σ_b = 1, ρ = 0.5`. The MC is a calibration of the assumption gap, not a theorem about the real data.

**Per-surface violation audit (read-only, frozen artifacts).** Cluster assignments reconstructed read-only by `cluster_structure_v1.py` (procedures frozen in the protocol; TIE4 dev frames lack a cluster column, so the frozen tie-audit hash split is reproduced with bitwise id/cluster anchors against the frozen frames). TV = total-variation distance between dev/test **row-level cluster-size distributions**; "absent" = test size values with zero dev mass (weighted-conformal support violations); "cluster cert" = whether the cluster-level certificate at `α_arm = 0.05` is finite (`m_cl ≥ 19`) or cap-vacuous.

| surface | C_dev/C_test | rows d/t | n_dev/n_test | max size d/t | max row share d/t | TV | absent | cluster cert | weighted support-fail freq |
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
- **C1 cap-vacuity** on **11/17** surfaces (dev clusters 4–157 ⇒ `m_cl ≤ 16 < 19`); finite cluster certificates on 6 surfaces: ogden, cao_pc3, gfp, aav9, cao_pc3_upgrade, etis (gfp is finite but has only 16 test clusters).
- **C2 size shift**: TV up to 1.000 (GFP: dev mostly singleton mutation-groups vs 16 test clusters of 1000 rows), GB1 0.309, eTIS 0.272.
- **C3 support**: exact size-value support fails on **8/17** surfaces (weighted certificate vacuous with frequency 1.0 in MC).

**MC verification (cluster-level null model; sizes only).** Null: `μ_c ~ N(0, σ_b²)` i.i.d.; `Y = μ_c + ε`, `s = 0.5 μ_c + η`, `ε, η ~ N(0,1)`. Single arm at `α_arm = 0.05`, `m = ceil(0.1 N_dev)`, `q = ceil((m+1)·0.95)`, cap ⇒ coverage 1. 2000 trials/regime; `SeedSequence(20261201+idx).spawn(3)`; MC error scale `sqrt(0.95·0.05/2000) ≈ 0.0049`. Regimes: **R1** i.i.d. rows, observed sizes, raw ranks; **R2** cluster effects, test sizes := dev sizes (matched), row + cluster certificates; **R3** cluster effects, observed sizes, row / weighted / cluster certificates; addendum **N1/N2/N3** fractional ranks (i.i.d. / cluster observed / cluster matched), `SeedSequence(20261202+idx)`.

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
- **Q1** (R1/R2 within 3 MC-error of nominal on all surfaces): **FALSIFIED** — R1 fails on GB1/GFP/AAV9/RBM20 exactly as Proposition 12b.1 predicts (C0 scale). R2 (matched sizes) passes on all 17. The falsification is the finding, not a bug: it isolates the scale convention as the dominant violation.
- **Q2** (some undercoverage at observed sizes): **CONFIRMED** (min deviation −0.788, GFP).
- **Q3** (weighted reduces mean |deviation|): **CONFIRMED** (0.1328 → 0.0965) **with the honest caveat that most of the reduction is vacuity**: on 8 surfaces the weighted certificate is `t = +∞` (support fail frequency 1.0), and on GB1/AAV9 weighted ≈ raw because weights cannot fix C0.
- **Q4** (cluster certificate valid at matched sizes): **CONFIRMED** where finite (R2 cluster coverage: ogden 0.957, cao_pc3 0.967, gfp 0.958, aav9 0.951, upgrade 0.961, etis 0.959 vs nominals 0.952/0.957/0.952/0.951/0.955/0.961 — all within 3 MC-error; etis is 0.0025 below nominal); 11 surfaces cap-vacuous (coverage 1.0 by construction). Under *observed* sizes (R3 cluster) upgrade drops to 0.929 (size-dependent aggregate noise) and aav9 to 0.321 (cluster-level scale mismatch). Q4b (|cluster deviation| vs TV Spearman): ρ = 0.268, p = 0.298 — **not significant**; deviations are dominated by cap/scale, not TV.
- **NP1** (fractional-rank i.i.d. near nominal on all 17): **CONFIRMED** (0.944–0.973). **NP2** (residual smaller than raw on the 3 scale surfaces): **CONFIRMED**. **NP3** (mean |dev| N2 ≤ parent R3): **CONFIRMED** (0.0063 vs 0.1328) — under this null, once C0 is removed the cluster-size-composition shift alone is mild (max |dev| ≈ 0.016).

**Consequences for the paper (disclosure, not retraction).**
1. **Gate decisions unchanged.** `t_p ≤ t_f` is invariant to the common monotone normalization; the 17-surface decision table and all headline counts stand.
2. **Coverage semantics caveat (new, must carry).** On GB1/GFP/AAV9 (and mildly RBM20) the frozen raw-rank `t` is on the dev scale; the marginal coverage claim of Theorem 7.1 applies to the *equal-size idealization* of (A2)/§8.4, not literally to the larger deployed test pool. The honest reading is either (i) rescale `t_test = t · n_test/n_dev` (equivalently fractional ranks), or (ii) report `t/n_test` (already delivered: 0.235/0.072/0.042) as the certified prefix fraction. eTIS is conservative-side (`n_dev > n_test`) and already disclosed as near-trivial (`t/n_test = 0.968`).
3. **Cluster-level certificates are mostly vacuous** (11/17 cap) — a sample-complexity statement parallel to §11b RCPS, not a signal denial.
4. **Weighted conformal is not a drop-in fix** here: exact size support fails on 8/17 surfaces; coarsened size bins or a size-stratified design would be needed (future protocol, not claimed).
5. **Recommended future protocol** (not executed here): fractional-rank nonconformity + size-matched or size-stratified calibration; re-freeze before any re-evaluation.

All works cited in this section (Tibshirani et al. 2019; Barber et al. 2021; Lei et al. 2018; Vovk et al. 2005; Papadopoulos et al. 2002) are already listed in the References of this appendix. Frozen artifacts and verification scripts are listed in the Artifact index; the standalone note and its Chinese execution report carry the full audit/MC provenance.

## 13. Limitations and follow-ups

1. **No rerun performed.** The α/2 recalibration (and the cap fix) change t and possibly gate decisions; they require a new frozen protocol run on the remote GPU environment. This appendix is proof + read-only verification only, per task constraint. *(Update 2026-12-01: the α/2 rerun has since been executed as the CTC-Gate v2 frozen run — paper V2.2 §3.3 — and the RCPS-style variant as the frozen retrospective ablation incorporated in §11b; the original proof-only scope of this appendix is unchanged.)*
2. **(E) is an assumption, not a protocol fact.** Cluster-hashed splits of a fixed finite pool, unequal dev/test sizes, and k_dev ≠ k_test make the guarantee approximate in practice; exact special cases and small-n enumeration delimit the gap (§8.4, §10). A weighted-conformal or cluster-robust variant is future work.
3. **Certificate ≠ deployed-regret guarantee.** t ≫ B=16; the bound is on the top-t prefix's opportunity component. Closing the gap to BoN-B regret would need a different nonconformity (e.g. prefix-regret scores) and is not claimed.
4. **Empirical gate performance unchanged.** 6/7 better-arm selection stands; the appendix corrects the *theory semantics*, not the experiments. The GSE349290 miss is on a null surface (both arms insignificant), consistent with the paper's boundary narrative.
5. **Citation hygiene.** All cited works are standard, verified-from-memory references (listed below); no network verification was possible in this session (data-source credentials absent, arXiv fetch failed). The post-selection validity argument is self-contained (union bound / LTT framing) and does not depend on any unverifiable citation.

## References

- Vovk, V., Gammerman, A., & Shafer, G. (2005). *Algorithmic Learning in a Random World*. Springer.
- Papadopoulos, H., Proedrou, K., Vovk, V., & Gammerman, A. (2002). Inductive confidence machines for regression. *ECML 2002*.
- Lei, J., G'Sell, M., Rinaldo, A., Tibshirani, R. J., & Wasserman, L. (2018). Distribution-free predictive inference for regression. *JASA* 113(523).
- Angelopoulos, A. N., & Bates, S. (2022). A gentle introduction to conformal prediction and distribution-free uncertainty quantification. arXiv:2107.07511.
- Bates, S., Angelopoulos, A. N., Lei, L., Malik, J., & Jordan, M. I. (2021/2023). Distribution-free, risk-controlling prediction sets. arXiv:2101.02703 (Journal of the ACM, 2023).
- Angelopoulos, A. N., Bates, S., Candès, E. J., Jordan, M. I., & Lei, L. (2021). Learn then Test: Calibrating predictive algorithms to achieve risk control. arXiv:2110.01052.
- Angelopoulos, A. N., Bates, S., Candès, E. J., Jordan, M. I., & Lei, L. (2022). Conformal risk control. arXiv:2208.02814.
- Vovk, V. (2012). Conditional validity of inductive conformal predictors. *ACML 2012*.
- Barber, R. F., Candès, E. J., Ramdas, A., & Tibshirani, R. J. (2021). The limits of distribution-free conditional predictive inference. *Information and Inference* (arXiv:1903.04684).
- Barber, R. F., Candès, E. J., Ramdas, A., & Tibshirani, R. J. (2023). Conformal prediction beyond exchangeability. *Annals of Statistics* (arXiv:2202.13415).
- Tibshirani, R. J., Barber, R. F., Candès, E. J., & Ramdas, A. (2019). Conformal prediction under covariate shift. *NeurIPS 2019* (arXiv:1904.06019).

## Artifact index

| artifact | path | SHA-256 |
|---|---|---|
| frozen summary (read-only copy) | `.pool_staging/ctc_theorem_appendix/ctc_summary.json` | `e0c5dcde…60b719` |
| frozen code (read-only copy) | `.pool_staging/ctc_theorem_appendix/run_ctc_gate.py` | `c6b9ec79…c0289d174` |
| check protocol (frozen before computation) | `.pool_staging/ctc_theorem_appendix/ctc_theorem_check_protocol.json` | `a721b3f3…d9945f4` |
| verification script | `.pool_staging/ctc_theorem_appendix/verify_ctc_theorem.py` | `004047c2…096c4065` |
| verification results | `.pool_staging/ctc_theorem_appendix/verification_results.json` | `ef92d3c4…89227095` |
| gate counterexample supplement | `.pool_staging/ctc_theorem_appendix/supplement_gate_counterexample.json` | `354e781d…8d6ecf9` |
| run log | `.pool_staging/ctc_theorem_appendix/verification_run.log` | — |
| this appendix | `deliverables/paper/CTC_THEOREM_APPENDIX_20261130.md` | — |
| RCPS variant frozen summary (§11b, read-only copy) | `.pool_staging/rcps_staging/results/summary.json` | `528045b9…49e3bfeb` |
| RCPS variant frozen protocol (§11b) | `.pool_staging/rcps_staging/rcps_gate_variant_frozen_protocol.json` | `ca89a2d3…30fd8f83` |
| RCPS variant round-2/3 verification (§11b) | `.pool_staging/rcps_staging/round{2,3}_results.json` | — |
| §11b number-check script | `.pool_staging/ctc_theorem_appendix/verify_ctc_appendix_11b.py` | — |
| §11b number-check results | `deliverables/reports/docs/CTC_APPENDIX_11B_VERIFICATION_20261201.json` | — |
| exchangeability note (integrated as §12b) | `deliverables/paper/EXCHANGEABILITY_NOTE_20261201.md` | `95279e27…602933db3` |
| exchangeability frozen protocol (§12b) | `.pool_staging/exchangeability_staging/protocol/exchangeability_note_frozen_protocol.json` | `ff3ad5a0…67e7f51e` |
| fractional-rank addendum protocol (§12b, frozen before its compute) | `.pool_staging/exchangeability_staging/protocol/exchangeability_normrank_addendum_protocol.json` | `41408bbc…c0c10e6f5` |
| exchangeability frozen summary (§12b, read-only copy) | `.pool_staging/exchangeability_staging/results/summary.json` | `2dfaa279…834f1fca0` |
| exchangeability audit / MC / addendum (§12b) | `.pool_staging/exchangeability_staging/results/{audit,mc_results,normrank_addendum}.json` | — |
| exchangeability round-2/3 verification (§12b) | `.pool_staging/exchangeability_staging/results/round{2,3}_results.json` | — |
| exchangeability Chinese execution report (§12b) | `deliverables/reports/docs/EXCHANGEABILITY_NOTE_REPORT_20261201.md` | — |
| §12b integration protocol (frozen before edit; byte-guard block hashes) | `.pool_staging/ctc_theorem_appendix/appendix_12b_integration_protocol.json` | `e11d42e6…957af8ec5` |
| pre-§12b appendix snapshot (byte guard) | `.pool_staging/ctc_theorem_appendix/appendix_pre_12b_snapshot.md` | `614b17b8…51f0c601` |
| §12b number-check script | `.pool_staging/ctc_theorem_appendix/verify_ctc_appendix_12b.py` | — |
| §12b number-check results | `deliverables/reports/docs/CTC_APPENDIX_12B_VERIFICATION_20261201.json` | — |
| §12b integration report (Chinese) | `deliverables/reports/docs/APPENDIX_12B_INTEGRATION_20261201.md` | — |

Reproduce: `cd .pool_staging/ctc_theorem_appendix && python3 verify_ctc_theorem.py` (CPU, ~3 min, deterministic seeds 20261130–20261134). Section 11b numbers: `python3 verify_ctc_appendix_11b.py` (CPU, <1 min; checks §11b against the frozen RCPS summary `528045b9…` and the v3.1 surface summaries). Section 12b numbers and byte guard: `python3 verify_ctc_appendix_12b.py` (CPU, <1 min; checks §12b against the frozen exchangeability summary `2dfaa279…`, audit/MC/addendum JSONs, and the pre-§12b appendix snapshot `614b17b8…`).