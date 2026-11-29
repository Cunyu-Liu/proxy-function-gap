"""Tests for the released RGS / equal-budget harness (src/proxy_function_gap/rgs.py)."""
import numpy as np
import pytest

from proxy_function_gap import rgs


def test_tail_recall_perfect_and_chance():
    labels = np.arange(100, dtype=float)
    assert rgs.tail_recall(labels, labels) == 1.0
    rng = np.random.default_rng(0)
    scores = rng.permutation(labels)
    assert 0.0 <= rgs.tail_recall(labels, scores) <= 1.0


def test_oracle_tie_rule():
    labels = np.array([1.0, 3.0, 3.0, 2.0])
    ids = ["b", "a", "c", "d"]
    assert rgs.oracle_index(labels, ids) == 1  # tie 3.0 broken by lexicographic id 'a'


def test_bon_beats_random_on_informative_scores():
    rng = np.random.default_rng(1)
    labels = rng.normal(size=200)
    scores = labels + rng.normal(scale=0.1, size=200)
    ids = [f"x{i}" for i in range(200)]
    seeds = list(range(20261129, 20261149))
    rand, bon = rgs.bon_random_regrets(labels, scores, ids, seeds, cap=16)
    assert (bon - rand).mean() < 0  # informative proxy reduces regret


def test_random_arm_equals_random():
    labels = np.arange(50, dtype=float)
    ids = [f"x{i}" for i in range(50)]
    seeds = list(range(20261129, 20261139))
    rand, bon = rgs.bon_random_regrets(labels, None, ids, seeds)
    assert np.allclose(rand, bon)


def test_gate_trusts_informative_proxy():
    rng = np.random.default_rng(2)
    labels = rng.normal(size=400)
    primary = labels + rng.normal(scale=0.1, size=400)
    fallback = rng.normal(size=400)
    ids = [f"x{i}" for i in range(400)]
    seeds = list(range(20261129, 20261149))
    trusts, audit = rgs.rgs_gate(labels, primary, fallback, ids, seeds)
    assert trusts is True
    assert audit["primary_tail_recall"] > audit["fallback_tail_recall"]


def test_gate_rejects_uninformative_proxy():
    rng = np.random.default_rng(3)
    labels = rng.normal(size=400)
    primary = rng.normal(size=400)
    fallback = labels + rng.normal(scale=0.1, size=400)
    ids = [f"x{i}" for i in range(400)]
    seeds = list(range(20261129, 20261149))
    trusts, audit = rgs.rgs_gate(labels, primary, fallback, ids, seeds)
    assert trusts is False


def test_bootstrap_ci_sign():
    values = np.full(20, -1.0)
    ci, p = rgs.cluster_bootstrap_ci(values, replicates=500, seed=0)
    assert ci[1] < 0 and p < 0.05
    values = np.zeros(20)
    ci, p = rgs.cluster_bootstrap_ci(values, replicates=500, seed=0)
    assert ci == [0.0, 0.0]
