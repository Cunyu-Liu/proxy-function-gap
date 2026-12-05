"""Tie-robust caliber tests for the released RGS harness (src/proxy_function_gap/rgs.py).

Proves (a) backward compatibility of the default legacy caliber and (b) byte-level
agreement of ``tie_robust=True`` with the frozen run-script caliber in
``checks/v11_methods/esm_common.py`` (ROUND_DECIMALS=9, deterministic (-score, id, row)
keys in tail recall and BoN selection), including degenerate near-constant arms.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

from proxy_function_gap import rgs

_CHECKS = Path(__file__).resolve().parents[1] / "checks" / "v11_methods"
if str(_CHECKS) not in sys.path:
    sys.path.insert(0, str(_CHECKS))
esm_common = pytest.importorskip("esm_common", reason="frozen caliber reference script not available")


def _legacy_tail_recall(labels, scores, fraction=0.1, min_k=3):
    n = len(labels)
    k = max(min_k, int(np.ceil(fraction * n)))
    proxy_top = set(np.argsort(-scores, kind="stable")[:k].tolist())
    true_top = set(np.argsort(-labels, kind="stable")[:k].tolist())
    return len(proxy_top & true_top) / k


def _legacy_bon(labels, scores, ids, seeds, cap=16):
    oracle_value = labels[rgs.oracle_index(labels, ids)]
    rand = np.empty(len(seeds))
    bon = np.empty(len(seeds))
    for k, seed in enumerate(seeds):
        order = np.random.default_rng(seed).permutation(len(labels))
        rand[k] = oracle_value - labels[int(order[0])]
        if scores is None:
            bon[k] = rand[k]
            continue
        prefix = order[:cap]
        best = scores[prefix].max()
        tied = [int(i) for i in prefix if scores[i] == best]
        chosen = min(tied, key=lambda i: (ids[i], i)) if len(tied) > 1 else tied[0]
        bon[k] = oracle_value - labels[chosen]
    return rand, bon


def _shuffled_ids(rng, n):
    ids = [f"id{v:05d}" for v in rng.permutation(n)]
    return ids


def test_round_decimals_matches_frozen_constant():
    assert rgs.ROUND_DECIMALS == esm_common.ROUND_DECIMALS == 9


def test_tie_robust_helper_matches_frozen():
    rng = np.random.default_rng(7)
    for n in (1, 17, 200):
        scores = rng.normal(size=n) * rng.choice([1e-8, 1.0, 1e3])
        assert np.array_equal(rgs.tie_robust(scores), esm_common.tie_robust(scores))


def test_tie_robust_mode_requires_ids():
    with pytest.raises(ValueError):
        rgs.tail_recall(np.arange(10.0), np.arange(10.0), tie_robust=True)


def test_legacy_tail_recall_default_unchanged():
    rng = np.random.default_rng(11)
    for n in (37, 100, 257):
        labels = rng.normal(size=n)
        scores = np.round(labels + rng.normal(scale=0.1, size=n), 3)  # exact ties
        assert rgs.tail_recall(labels, scores) == _legacy_tail_recall(labels, scores)


def test_legacy_bon_default_unchanged():
    rng = np.random.default_rng(12)
    n = 120
    labels = rng.normal(size=n)
    scores = np.round(labels + rng.normal(scale=0.2, size=n), 2)
    ids = _shuffled_ids(rng, n)
    seeds = list(range(20261129, 20261149))
    rand, bon = rgs.bon_random_regrets(labels, scores, ids, seeds)
    erand, ebon = _legacy_bon(labels, scores, ids, seeds)
    assert np.array_equal(rand, erand) and np.array_equal(bon, ebon)
    rand0, bon0 = rgs.bon_random_regrets(labels, None, ids, seeds)
    assert np.array_equal(rand0, bon0)


@pytest.mark.parametrize("trial", range(30))
def test_tail_recall_tie_robust_matches_frozen_randomized(trial):
    rng = np.random.default_rng(1000 + trial)
    n = int(rng.choice([37, 100, 257]))
    labels = rng.normal(size=n)
    ids = _shuffled_ids(rng, n)
    mode = trial % 3
    if mode == 0:  # informative scores with sub-1e-9 near-ties
        scores = labels + rng.normal(scale=0.1, size=n) + rng.uniform(-4e-10, 4e-10, size=n)
    elif mode == 1:  # degenerate near-constant arm (span < 1e-7)
        scores = 5.0 + rng.uniform(-1e-10, 1e-10, size=n)
    else:  # heavy exact ties after rounding
        scores = np.round(labels + rng.normal(scale=0.3, size=n), 1)
    got = rgs.tail_recall(labels, scores, ids=ids, tie_robust=True)
    want = esm_common.tail_recall(labels, esm_common.tie_robust(scores), ids)
    assert got == want


@pytest.mark.parametrize("trial", range(20))
def test_bon_tie_robust_matches_frozen_randomized(trial):
    rng = np.random.default_rng(2000 + trial)
    n = int(rng.choice([40, 120]))
    labels = rng.normal(size=n)
    ids = _shuffled_ids(rng, n)
    if trial % 2 == 0:
        scores = labels + rng.normal(scale=0.1, size=n) + rng.uniform(-4e-10, 4e-10, size=n)
    else:
        scores = 3.0 + rng.uniform(-1e-10, 1e-10, size=n)  # degenerate arm
    seeds = list(range(20261130, 20261150))
    perms = [np.random.default_rng(s).permutation(n) for s in seeds]
    want_regrets, _ = esm_common.selected_regrets(labels, esm_common.tie_robust(scores), ids, perms)
    rand, bon = rgs.bon_random_regrets(labels, scores, ids, seeds, tie_robust=True)
    assert np.array_equal(bon, want_regrets)
    erand, _ = esm_common.selected_regrets(labels, None, ids, perms)
    assert np.array_equal(rand, erand)


def test_degenerate_arm_selection_follows_id_key():
    # All scores collapse to one round-9 group: BoN must pick the lexicographic id,
    # not the largest raw float (the id-artifact protection of the frozen caliber).
    n = 64
    labels = np.arange(n, dtype=float)
    ids = [f"id{v:05d}" for v in np.random.default_rng(5).permutation(n)]
    scores = 2.0 + np.linspace(0, 4e-10, n)  # span < half of 1e-9: one round-9 group
    seeds = list(range(20261130, 20261140))
    _, bon = rgs.bon_random_regrets(labels, scores, ids, seeds, tie_robust=True)
    perms = [np.random.default_rng(s).permutation(n) for s in seeds]
    for k, order in enumerate(perms):
        chosen = esm_common.choose(order, esm_common.tie_robust(scores), ids, 16)
        assert bon[k] == labels[rgs.oracle_index(labels, ids)] - labels[chosen]
        prefix = order[:16]
        assert ids[chosen] == min(ids[i] for i in prefix)
    # legacy caliber on the same degenerate arm follows raw float noise instead
    _, bon_legacy = rgs.bon_random_regrets(labels, scores, ids, seeds)
    assert not np.array_equal(bon, bon_legacy)


def test_sub_round9_gap_can_flip_caliber():
    # Two candidates differ by 1e-12 (< round-9 resolution): legacy picks the larger
    # raw score, tie-robust picks by id. Demonstrates the released-vs-frozen gap (F2).
    labels = np.array([0.0, 1.0])
    ids = ["z", "a"]
    scores = np.array([1.0 + 1e-12, 1.0])
    seeds = [0]
    _, bon_legacy = rgs.bon_random_regrets(labels, scores, ids, seeds)
    _, bon_tr = rgs.bon_random_regrets(labels, scores, ids, seeds, tie_robust=True)
    assert bon_legacy[0] == 1.0  # picked row 0 (raw max), label 0 -> regret 1
    assert bon_tr[0] == 0.0      # id 'a' wins the round-9 tie -> label 1 -> regret 0


def test_gate_tie_robust_matches_frozen_gate_randomized():
    rng = np.random.default_rng(3000)
    for trial in range(10):
        n = 200
        labels = rng.normal(size=n)
        ids = _shuffled_ids(rng, n)
        primary = labels + rng.normal(scale=0.2, size=n) + rng.uniform(-4e-10, 4e-10, size=n)
        fallback = 1.0 + rng.uniform(-1e-10, 1e-10, size=n)  # degenerate fallback
        seeds = list(range(20261130, 20261140))
        perms = [np.random.default_rng(s).permutation(n) for s in seeds]
        rp = esm_common.tail_recall(labels, esm_common.tie_robust(primary), ids)
        rf = esm_common.tail_recall(labels, esm_common.tie_robust(fallback), ids)
        gp = float(esm_common.selected_regrets(labels, esm_common.tie_robust(primary), ids, perms)[0].mean())
        gf = float(esm_common.selected_regrets(labels, esm_common.tie_robust(fallback), ids, perms)[0].mean())
        trusts, audit = rgs.rgs_gate(labels, primary, fallback, ids, seeds, tie_robust=True)
        assert trusts == bool(rp > rf and gp < gf)
        assert audit["primary_tail_recall"] == rp and audit["fallback_tail_recall"] == rf
        assert audit["primary_dev_regret"] == gp and audit["fallback_dev_regret"] == gf


def test_gate_default_matches_legacy_caliber():
    rng = np.random.default_rng(3001)
    n = 200
    labels = rng.normal(size=n)
    ids = _shuffled_ids(rng, n)
    primary = labels + rng.normal(scale=0.2, size=n)
    fallback = rng.normal(size=n)
    seeds = list(range(20261129, 20261139))
    rp = _legacy_tail_recall(labels, primary)
    rf = _legacy_tail_recall(labels, fallback)
    gp = float(_legacy_bon(labels, primary, ids, seeds)[1].mean())
    gf = float(_legacy_bon(labels, fallback, ids, seeds)[1].mean())
    trusts, audit = rgs.rgs_gate(labels, primary, fallback, ids, seeds)
    assert trusts == bool(rp > rf and gp < gf)
    assert audit["primary_tail_recall"] == rp and audit["fallback_tail_recall"] == rf
    assert audit["primary_dev_regret"] == gp and audit["fallback_dev_regret"] == gf