"""Local tests for the agent706 C1-C3 closure (no scoring, no cluster, no GPU).

Uses the real frozen SUV3 panel/leakage/author files with SYNTHETIC predictions
to exercise the independent verifier's recomputation, grid and population
checks, the C1 matrix freeze, G1 assertions, sentinel logic, the full-matrix
gate, and the gene-weighted bootstrap against sklearn.
"""

import json
import tempfile
from argparse import Namespace
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import average_precision_score, roc_auc_score

import suv3_bootstrap as bs
import suv3_score_verify as vf
from suv3_ecclip_evaluate import FOLDS, N_SEEDS, SLICES, assert_g1, resolve_matrix, retained_pairs, slice_masks

ROOT = Path(__file__).resolve().parent.parent
PANEL = ROOT / "artifacts/suv3/panel"
LEAK = ROOT / "artifacts/suv3/leakage"
DOWNLOADS = ROOT / "artifacts/suv3"
AUTHOR = DOWNLOADS / "GSE301408_SUV3_eCLIP_Ngn2-09-04-2025-14-53-49.reproducible_enriched_windows.tsv.gz"
SOURCES = ["SUPV3L1_HepG2", "SUPV3L1_K562"]
RNG = np.random.default_rng(7)


def base_args(**kw):
    d = dict(folds=None, seeds=None, only_source=None, only_fold=None,
             partial_not_for_readout=False, rbp="SUPV3L1")
    d.update(kw)
    return Namespace(**d)


def test_c1_freeze():
    sources, folds, seeds, partial = resolve_matrix(base_args())
    assert sources == SOURCES and folds == FOLDS and seeds == [0, 1, 2] and not partial
    for kw in (dict(folds="0"), dict(seeds=1), dict(only_source="SUPV3L1_K562"), dict(only_fold=0)):
        try:
            resolve_matrix(base_args(**kw))
            raise AssertionError(f"deviation accepted without partial flag: {kw}")
        except SystemExit:
            pass
    sources, folds, seeds, partial = resolve_matrix(base_args(only_fold=0, partial_not_for_readout=True))
    assert folds == [0] and partial and sources == SOURCES
    sources, folds, seeds, partial = resolve_matrix(base_args(folds="0,2", seeds=2, partial_not_for_readout=True))
    assert folds == [0, 2] and seeds == [0, 1] and partial
    try:
        resolve_matrix(base_args(folds="2,0", partial_not_for_readout=True))
        raise AssertionError("unsorted folds accepted")
    except SystemExit:
        pass
    print("C1 freeze/partial: OK")


def test_g1():
    pos = pd.read_csv(PANEL / "SUV3_Ngn2_ecCLIP.windows.tsv", sep="\t")
    leak, keep = retained_pairs(LEAK, "SUV3_Ngn2_ecCLIP", "neg1c")
    pos = pos[pos.pair_id.isin(keep)]
    g1 = assert_g1("SUV3_Ngn2_ecCLIP", pos)
    assert g1["n_pairs"] == 449 and g1["n_genes"] == 294
    try:
        assert_g1("SUV3_Ngn2_ecCLIP", pos.iloc[:399])
        raise AssertionError("G1 did not fail below 400 pairs")
    except ValueError:
        pass
    nk = pd.read_csv(PANEL / "SUV3_NK_ecCLIP.windows.tsv", sep="\t")
    leak_nk, keep_nk = retained_pairs(LEAK, "SUV3_NK_ecCLIP", "neg1c")
    assert assert_g1("SUV3_NK_ecCLIP", nk[nk.pair_id.isin(keep_nk)])["n_pairs"] == 143
    print("G1 assertions: OK")


def synthetic_combo(tmp, name="SUV3_Ngn2_ecCLIP", track="neg1c"):
    pos = pd.read_csv(PANEL / f"{name}.windows.tsv", sep="\t")
    neg = pd.read_csv(PANEL / f"{name}.negatives.tsv", sep="\t")
    leak, keep = retained_pairs(LEAK, name, track)
    pos = pos[pos.pair_id.isin(keep)].reset_index(drop=True)
    neg = neg[neg.pair_id.isin(keep)].reset_index(drop=True)
    masks = slice_masks(pos, leak, AUTHOR if name.endswith("Ngn2_ecCLIP") else
                        DOWNLOADS / "GSE301408_SUV3_eCLIP_NK-09-04-2025-14-53-49.reproducible_enriched_windows.tsv.gz")
    joined = pd.concat([pos, neg], ignore_index=True)
    y = np.repeat([1, 0], len(pos))
    combo = tmp / f"scores_rnafm/{name}_{track}"
    combo.mkdir(parents=True)
    rows = []
    for s in SOURCES:
        for f in FOLDS:
            head = RNG.normal(size=(N_SEEDS, len(y)))
            knn = RNG.normal(size=len(y))
            np.savez_compressed(combo / f"{s}.f{f}.npz",
                                ids=joined.window_id.to_numpy(dtype=str), pair=joined.pair_id.to_numpy(),
                                label=y, gene=pos.gene.to_numpy(dtype=str), is_chrm=pos.is_chrm.to_numpy(),
                                head=head, knn=knn, k=20, track=track,
                                **{f"slice_{sl}": np.concatenate([m, m]) for sl, m in masks.items()})
            for seed in range(N_SEEDS):
                for sl, m in masks.items():
                    w = np.concatenate([m, m])
                    n = int(m.sum())
                    if n == 0 or len(np.unique(y[w])) != 2:
                        rows.append((s, f, seed, 20, track, sl, n, 0, np.nan, np.nan, np.nan, np.nan,
                                     "empty" if n == 0 else "single_class"))
                        continue
                    rows.append((s, f, seed, 20, track, sl, n, int(pos.gene[m].nunique()),
                                 roc_auc_score(y[w], head[seed][w]), average_precision_score(y[w], head[seed][w]),
                                 roc_auc_score(y[w], knn[w]), average_precision_score(y[w], knn[w]), "ok"))
    scores = pd.DataFrame(rows, columns=["source", "fold", "seed", "k", "track", "slice", "n_pairs",
                                         "n_genes", "head_auroc", "head_ap", "knn_auroc", "knn_ap", "status"])
    scores.to_csv(combo / "scores.tsv", sep="\t", index=False)
    choices = tmp / "source_validation.tsv"
    pd.DataFrame([(f, c, track, 20, 0.8) for f in FOLDS for c in ("HepG2", "K562")],
                 columns=["fold", "source_cell", "track", "k", "source_val_ap"]).to_csv(choices, sep="\t", index=False)
    return combo, choices, pos, masks


def test_verifier_recompute():
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        combo, choices, pos, masks = synthetic_combo(tmp)
        ch = pd.read_csv(choices, sep="\t").set_index(["fold", "source_cell"]).k
        problems, scores = vf.check_grid(combo, SOURCES, "neg1c", ch)
        assert not problems, problems
        assert len(scores) == 2 * 4 * 15
        problems, diff = vf.recompute_metrics(combo, scores, SOURCES)
        assert not problems and diff < 1e-12, (problems, diff)
        problems, g1, n = vf.check_population(combo, SOURCES, "SUV3_Ngn2_ecCLIP", "neg1c", PANEL, LEAK, AUTHOR)
        assert not problems and n == 449, problems
        # tamper: one metric must be caught
        scores.loc[0, "head_ap"] += 1e-3
        scores.to_csv(combo / "scores.tsv", sep="\t", index=False)
        problems, _ = vf.recompute_metrics(combo, scores, SOURCES)
        assert problems, "tampered metric not detected"
        # tamper: missing NPZ must be caught
        (combo / f"{SOURCES[0]}.f0.npz").unlink()
        problems, _ = vf.check_grid(combo, SOURCES, "neg1c", ch)
        assert problems, "missing NPZ not detected"
        # partial marker rejection
        (combo / "partial_not_for_readout.json").write_text("{}")
        try:
            vf.verify_combo(Namespace(combo=combo, log=tmp / "log.jsonl"))
            raise AssertionError("partial marker accepted")
        except SystemExit:
            pass
    print("verifier recompute/grid/population/tamper/partial: OK")


def test_summary_check():
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        combo, choices, pos, masks = synthetic_combo(tmp)
        scores = pd.read_csv(combo / "scores.tsv", sep="\t")
        ok = scores[scores.status == "ok"].copy()
        ok["ap_gain"] = ok.head_ap - ok.knn_ap
        summary = (ok.groupby(["source", "track", "slice"])
                   .agg(n_rows=("ap_gain", "size"), mean_head_ap=("head_ap", "mean"),
                        mean_knn_ap=("knn_ap", "mean"), mean_ap_gain=("ap_gain", "mean"),
                        mean_head_auroc=("head_auroc", "mean"), mean_knn_auroc=("knn_auroc", "mean"))
                   .reset_index())
        summary.to_csv(combo / "source_summary.tsv", sep="\t", index=False)
        problems, info = vf.check_summary(combo, scores)
        assert not problems and info["n_groups"] == 8, (problems, info)
        summary.loc[0, "mean_ap_gain"] += 1e-3
        summary.to_csv(combo / "source_summary.tsv", sep="\t", index=False)
        problems, _ = vf.check_summary(combo, scores)
        assert problems, "tampered summary not detected"
    print("F2 summary 15-row equal-weight recompute: OK")


def test_sentinel():
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        emb, ext, panel = tmp / "emb", tmp / "ext", tmp / "panel"
        for d in (emb, ext, panel):
            d.mkdir()
        ids = [f"SUPV3L1_K562|chr1|{1000 + i}|+" for i in range(8)]
        pd.DataFrame({"window_id": ids}).to_csv(panel / "SUPV3L1_encoder_check.windows.tsv", sep="\t", index=False)
        v = RNG.normal(size=(8, 16))
        np.save(emb / "SUPV3L1_K562.pos.rnafm.npy", v)
        (emb / "SUPV3L1_K562.pos.rnafm.ids").write_text("\n".join(ids))
        np.save(ext / "SUPV3L1_encoder_check.pos.rnafm.npy", v)
        (ext / "SUPV3L1_encoder_check.pos.rnafm.ids").write_text("\n".join(ids))
        pd.DataFrame({"window_id": ids[:1]}).to_csv(panel / "SUPV3L1_encoder_check.negatives.tsv", sep="\t", index=False)
        np.save(emb / "SUPV3L1_K562.neg.rnafm.npy", v[:1])
        (emb / "SUPV3L1_K562.neg.rnafm.ids").write_text(ids[0])
        np.save(ext / "SUPV3L1_encoder_check.neg.rnafm.npy", v[:1])
        (ext / "SUPV3L1_encoder_check.neg.rnafm.ids").write_text(ids[0])
        problems, cos = vf.check_sentinel(None, "rnafm", emb, ext, panel)
        assert not problems and min(cos.values()) > 0.999, (problems, cos)
        np.save(ext / "SUPV3L1_encoder_check.pos.rnafm.npy", v + RNG.normal(scale=0.5, size=v.shape))
        problems, cos = vf.check_sentinel(None, "rnafm", emb, ext, panel)
        assert problems, "perturbed sentinel not detected"
    print("sentinel recompute: OK")


def test_full_matrix_gate():
    from log_run import sha256_file
    vsha = sha256_file(vf.__file__)
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        log = root / "log.jsonl"
        for enc in vf.ENCODERS:
            for name in vf.EXPERIMENTS:
                for track in vf.TRACKS:
                    d = root / f"scores_{enc}/{name}_{track}"
                    d.mkdir(parents=True)
                    (d / "verification.json").write_text(json.dumps(
                        {"status": "passed", "retained_pairs": 449 if "Ngn2" in name else 143,
                         "code_version": vsha}))
        vf.verify_full_matrix(Namespace(scores_root=root, log=log))
        assert json.loads((root / "verification.json").read_text())["status"] == "passed"
        # neg2 infeasible declaration is tolerated; neg1c is not
        d = root / "scores_rnafm/SUV3_Ngn2_ecCLIP_neg2"
        (d / "verification.json").unlink()
        (d / "infeasible.json").write_text("{}")
        vf.verify_full_matrix(Namespace(scores_root=root, log=log))
        # R7: stale code_version rejected
        d = root / "scores_rinalmo/SUV3_NK_ecCLIP_neg1c"
        (d / "verification.json").write_text(json.dumps(
            {"status": "passed", "retained_pairs": 143, "code_version": "stale"}))
        try:
            vf.verify_full_matrix(Namespace(scores_root=root, log=log))
            raise AssertionError("stale code_version accepted")
        except SystemExit:
            pass
        (d / "verification.json").write_text(json.dumps(
            {"status": "passed", "retained_pairs": 143, "code_version": vsha}))
        d = root / "scores_rnafm/SUV3_Ngn2_ecCLIP_neg1c"
        (d / "verification.json").write_text(json.dumps({"status": "failed", "retained_pairs": 449,
                                                         "code_version": vsha}))
        try:
            vf.verify_full_matrix(Namespace(scores_root=root, log=log))
            raise AssertionError("failed neg1c combo accepted")
        except SystemExit:
            pass
    print("full-matrix gate (incl. R7 stale rejection): OK")


def test_bootstrap_main_path():
    """F1 regression: synthetic full matrix through bootstrap main; 5 rows per group."""
    from log_run import sha256_file
    assert bs.DRAWS == 10000 and bs.SEED == 20261204
    vsha = sha256_file(vf.__file__)
    n_pairs, n_genes = 8, 4
    genes = np.repeat([f"G{i}" for i in range(n_genes)], 2)
    is_chrm = np.zeros(n_pairs, dtype=bool)
    is_chrm[-1] = True
    pair_id = np.arange(n_pairs)
    masks = {"all": np.ones(n_pairs, dtype=bool),
             "novel_genes": np.arange(n_pairs) < 6,
             "q05": np.arange(n_pairs) < 5,
             "non_chrm": ~is_chrm}
    y = np.repeat([1, 0], n_pairs)
    ids = np.array([f"w{i}" for i in range(2 * n_pairs)])
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        log = root / "log.jsonl"
        for enc in vf.ENCODERS:
            for name in vf.EXPERIMENTS:
                for track in vf.TRACKS:
                    d = root / f"scores_{enc}/{name}_{track}"
                    d.mkdir(parents=True)
                    rows = []
                    for src in SOURCES:
                        for f in FOLDS:
                            head = RNG.normal(size=(N_SEEDS, len(y)))
                            knn = RNG.normal(size=len(y))
                            np.savez_compressed(d / f"{src}.f{f}.npz",
                                                ids=ids, pair=np.concatenate([pair_id, pair_id]),
                                                label=y, gene=genes, is_chrm=is_chrm,
                                                head=head, knn=knn, k=20, track=track,
                                                **{f"slice_{sl}": np.concatenate([m, m]) for sl, m in masks.items()})
                            for seed in range(N_SEEDS):
                                for sl, m in masks.items():
                                    w = np.concatenate([m, m])
                                    rows.append((src, f, seed, 20, track, sl, int(m.sum()),
                                                 len(np.unique(genes[m])),
                                                 roc_auc_score(y[w], head[seed][w]),
                                                 average_precision_score(y[w], head[seed][w]),
                                                 roc_auc_score(y[w], knn[w]),
                                                 average_precision_score(y[w], knn[w]), "ok"))
                    sc = pd.DataFrame(rows, columns=["source", "fold", "seed", "k", "track", "slice",
                                                     "n_pairs", "n_genes", "head_auroc", "head_ap",
                                                     "knn_auroc", "knn_ap", "status"])
                    sc.to_csv(d / "scores.tsv", sep="\t", index=False)
                    ok = sc.copy()
                    ok["ap_gain"] = ok.head_ap - ok.knn_ap
                    (ok.groupby(["source", "track", "slice"])
                     .agg(n_rows=("ap_gain", "size"), mean_head_ap=("head_ap", "mean"),
                          mean_knn_ap=("knn_ap", "mean"), mean_ap_gain=("ap_gain", "mean"),
                          mean_head_auroc=("head_auroc", "mean"), mean_knn_auroc=("knn_auroc", "mean"))
                     .reset_index()).to_csv(d / "source_summary.tsv", sep="\t", index=False)
                    (d / "verification.json").write_text(json.dumps(
                        {"status": "passed", "retained_pairs": n_pairs, "code_version": vsha}))
        vf.verify_full_matrix(Namespace(scores_root=root, log=log))
        bs.DRAWS = 256  # test-only acceleration; production constant asserted above
        try:
            import sys
            argv = sys.argv
            sys.argv = ["suv3_bootstrap.py", "--scores-root", str(root), "--out", str(root / "bs"),
                        "--log", str(log), "--device", "cpu"]
            bs.main()
            sys.argv = argv
        finally:
            bs.DRAWS = 10000
        frame = pd.read_csv(root / "bs/bootstrap.tsv", sep="\t")
        assert len(frame) == 2 * 2 * 4 * 5, len(frame)  # 5 rows x 4 slices x 2 tracks x 2 experiments
        labels = [f"{enc}_{src}" for enc in vf.ENCODERS for src in SOURCES] + ["mean_4combos"]
        for (name, track, sl), g in frame.groupby(["external_name", "track", "slice"]):
            assert list(g.combo) == labels, (name, track, sl, list(g.combo))
            mean_row = g[g.combo == "mean_4combos"].iloc[0]
            combos = g[g.combo != "mean_4combos"]
            np.testing.assert_allclose(mean_row.delta_ap, combos.delta_ap.mean(), atol=1e-12)
            np.testing.assert_allclose(mean_row.delta_auroc, combos.delta_auroc.mean(), atol=1e-12)
            assert (g.ap_lo <= g.ap_hi).all() and (g.auroc_lo <= g.auroc_hi).all()
            assert (g.draws == 256).all() and (g.seed == 20261204).all()
        allg = frame[(frame.external_name == "SUV3_Ngn2_ecCLIP") & (frame.track == "neg1c") & (frame.slice == "all")]
        assert (allg.genes == 4).all() and (allg.pairs == 8).all()
        nog = frame[(frame.slice == "non_chrm") & (frame.external_name == "SUV3_Ngn2_ecCLIP") & (frame.track == "neg1c")]
        assert (nog.pairs == 7).all()
        recs = [json.loads(l) for l in open(log)]
        kinds = {r["kind"] for r in recs}
        assert {"suv3_full_matrix_verify", "suv3_bootstrap"} <= kinds, kinds
        assert any(r["kind"] == "suv3_bootstrap" and r["status"] == "completed" for r in recs)
    print("F1 bootstrap main path (synthetic full matrix, 5 rows/group) + F3 logging: OK")


def test_bootstrap_math():
    device = "cpu"
    n_pairs, n_genes = 12, 4
    y = np.repeat([1.0, 0.0], n_pairs)
    genes = np.repeat(np.arange(n_genes), 3)
    window_genes = np.concatenate([genes, genes])
    scores = RNG.normal(size=2 * n_pairs)
    scores[::7] = scores[::7].round()  # induce ties
    ranking = bs.ranked(scores, torch.as_tensor(y, dtype=torch.float64), device)
    w = torch.ones((1, len(y)), dtype=torch.float64)
    got = bs.weighted_metrics(w, ranking)[0].numpy()
    want = [average_precision_score(y, scores), roc_auc_score(y, scores)]
    np.testing.assert_allclose(got, want, atol=1e-9)
    # gene weights carry both pair members
    counts = np.zeros((2, n_genes + 1), dtype=np.int64)
    counts[0, 0] = 2
    counts[0, 1] = 1
    counts[1, 2] = 3
    codes = torch.as_tensor(window_genes)
    ww = torch.as_tensor(counts, dtype=torch.float64)[:, codes]
    assert torch.equal(ww[:, :n_pairs], ww[:, n_pairs:]), "pair members not carried together"
    # effect over a mini grid: 2 cells x 3 heads, observed equals sklearn mean gain
    rankings = []
    heads = RNG.normal(size=(2, N_SEEDS, len(y)))
    knns = RNG.normal(size=(2, len(y)))
    yt = torch.as_tensor(y, dtype=torch.float64)
    for c in range(2):
        rankings.append(([bs.ranked(h, yt, device) for h in heads[c]], bs.ranked(knns[c], yt, device)))
    obs = bs.effect(w, rankings)[0].numpy()
    ref_ap = np.mean([average_precision_score(y, heads[c, s]) - average_precision_score(y, knns[c])
                      for c in range(2) for s in range(N_SEEDS)])
    ref_roc = np.mean([roc_auc_score(y, heads[c, s]) - roc_auc_score(y, knns[c])
                       for c in range(2) for s in range(N_SEEDS)])
    np.testing.assert_allclose(obs, [ref_ap, ref_roc], atol=1e-9)
    samples = bs.bootstrap_group([rankings], codes, n_genes, draws=256, seed=20261204, device=device)
    assert samples.shape == (2, 256, 2), samples.shape
    assert np.isfinite(samples).all()
    lo, hi = np.quantile(samples, [0.025, 0.975], axis=1)
    assert (lo <= hi).all()
    print("bootstrap weighted metrics vs sklearn / pair carrying / draws: OK")


def test_replay_device_path():
    """Own-test replay must ride require_cuda()'s device (CUDA fp32, same as evaluate
    and the frozen E1 run). CPU drift ~3.1e-7 would falsely fail the unchanged 2e-7
    gate; no CPU fallback is allowed."""
    import e1_frozen_baselines as fb
    import e1_cross_cell_checkpoints as ck
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        for f in FOLDS:
            for s in range(N_SEEDS):
                d = root / f"f{f}_modern_bce_s{s}"
                (d / "checkpoints").mkdir(parents=True)
                pd.DataFrame([(src, "neg1c", "test", 0.8, 0.6) for src in SOURCES],
                             columns=["experiment", "track", "split", "auroc", "auprc"]).to_csv(
                    d / "modern_results.tsv", sep="\t", index=False)
        calls, state = [], {"drift": 0.0, "force_drift": False}

        class StubLoader:
            def __init__(self, args):
                pass

            def tasks(self, srcs):
                for src in srcs:
                    for f in FOLDS:
                        yield dict(experiment=src, fold=f,
                                   splits=[(["a"], np.array([1])), (["b"], np.array([0])),
                                           (["c", "d"], np.array([1, 0]))])

            def embeddings(self, name, ids):
                return np.zeros((len(ids), 4), dtype=np.float32)

        def stub_metrics(y, pred):
            return (0.8, 0.6 + state["drift"])

        def stub_scp(path, task, seed, sx, tx, device):
            calls.append(str(device))
            state["drift"] = 3.102556878e-7 if (str(device) == "cpu" or state["force_drift"]) else 0.0
            return np.zeros(2), np.zeros(1)

        def stub_cuda():
            return torch.device("cuda:0"), {"name": "stub"}

        orig = (fb.require_cuda, fb.metrics, fb.TaskLoader, ck.score_checkpoint)
        fb.require_cuda, fb.metrics, fb.TaskLoader, ck.score_checkpoint = stub_cuda, stub_metrics, StubLoader, stub_scp
        args = Namespace(checkpoints=root)
        try:
            problems, max_diff, device = vf.check_replay(None, SOURCES, "neg1c", args)
            assert not problems and max_diff == 0.0 and device == "cuda:0", (problems, max_diff, device)
            assert len(calls) == len(SOURCES) * len(FOLDS) * N_SEEDS and all(c == "cuda:0" for c in calls)
            # threshold unchanged: a 3.1e-7 drift on the CUDA path must still fail
            state["force_drift"] = True
            problems, max_diff, _ = vf.check_replay(None, SOURCES, "neg1c", args)
            assert problems and max_diff > 2e-7
            state["force_drift"] = False
            # demonstrate the CPU-drift false-failure the fix removes
            fb.require_cuda = lambda: (torch.device("cpu"), {})
            problems, max_diff, device = vf.check_replay(None, SOURCES, "neg1c", args)
            assert problems and abs(max_diff - 3.102556878e-7) < 1e-15 and device == "cpu"
            # no silent CPU fallback: require_cuda failure propagates
            def raise_cuda():
                raise RuntimeError("CUDA is required for E1; CPU fallback is forbidden")
            fb.require_cuda = raise_cuda
            try:
                vf.check_replay(None, SOURCES, "neg1c", args)
                raise AssertionError("CPU fallback allowed")
            except RuntimeError:
                pass
        finally:
            fb.require_cuda, fb.metrics, fb.TaskLoader, ck.score_checkpoint = orig
    print("replay device path (CUDA routing / 2e-7 threshold / no CPU fallback): OK")


if __name__ == "__main__":
    test_c1_freeze()
    test_g1()
    test_verifier_recompute()
    test_summary_check()
    test_sentinel()
    test_full_matrix_gate()
    test_bootstrap_math()
    test_bootstrap_main_path()
    test_replay_device_path()
    print("ALL LOCAL C1-C3 + F1-F3 + REPLAY-DEVICE TESTS PASSED")