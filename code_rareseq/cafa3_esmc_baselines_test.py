import gzip
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd
from scipy import sparse

from cafa3_esmc_audit import validation_checkpoint
from cafa3_esmc_baselines import (ancestor_closure, frequency_bucket, macro_auprc,
                                  metric_at_threshold, read_whitelist, validation_thresholds)


class Cafa3BaselineMetricTest(unittest.TestCase):
    def setUp(self):
        self.y = sparse.csr_matrix(np.array([[1, 0], [0, 1]], dtype=np.uint8))
        self.p = np.array([[0.8, 0.2], [0.7, 0.6]], dtype=np.float32)
        self.ic = np.array([1.0, 2.0], dtype=np.float32)

    def test_protein_metric_and_smin(self):
        result = metric_at_threshold(self.y, self.p, self.ic, 0.5)
        self.assertAlmostEqual(result["fmax_at_val_threshold"], 6 / 7)
        self.assertAlmostEqual(result["coverage"], 1.0)
        self.assertAlmostEqual(result["ru"], 0.0)
        self.assertAlmostEqual(result["mi"], 0.5)
        self.assertAlmostEqual(result["smin_at_val_threshold"], 0.5)

    def test_protein_f_full_mode_and_ontology_denominators(self):
        truth = sparse.csr_matrix([[1, 0], [0, 1], [0, 0]])
        pred = np.array([[0.8, 0.2], [0.1, 0.1], [0.8, 0.8]], dtype=np.float32)
        result = metric_at_threshold(truth, pred, self.ic, 0.5, batch=1)
        self.assertEqual(result["f_precision"], 1)
        self.assertEqual(result["f_recall"], 0.5)
        self.assertEqual(result["f_evaluable"], 2)
        self.assertEqual(result["fmax_coverage"], 0.5)
        self.assertAlmostEqual(result["fmax_at_val_threshold"], 2 / 3)
        self.assertEqual(metric_at_threshold(truth, pred, self.ic, 1)["fmax_at_val_threshold"], 0)

    def test_f_threshold_keeps_the_same_boundary_on_validation_and_test(self):
        truth = sparse.csr_matrix([[1]])
        rounded = np.array([[0.7]], dtype=np.float32)
        for threshold in (np.float64(0.7), float(0.7)):
            result = metric_at_threshold(truth, rounded, np.array([1.0]), threshold)
            self.assertEqual(result["fmax_at_val_threshold"], 0)
            self.assertEqual(result["fmax_coverage"], 0)

    def test_macro_auprc_excludes_undefined_and_masks_inactive_logits(self):
        y = sparse.csr_matrix(np.array([[1, 0, 0], [1, 0, 1]], dtype=np.uint8))
        logits = np.log(np.array([[0.8, 0.9, 0.9], [0.7, 0.8, 0.8]]) /
                        np.array([[0.2, 0.1, 0.1], [0.3, 0.2, 0.2]])).astype(np.float32)
        values, table = macro_auprc(y, logits, np.array([2, 0, 4]), active=np.array([True, False, True]),
                                    logits=True, return_table=True)
        self.assertTrue(np.isnan(table.loc[1, "auprc"]))
        self.assertEqual(values["overall"][1], 2)
        self.assertAlmostEqual(table.loc[1, "n_positive"], 0)
        self.assertGreater(values["overall"][0], 0.5)

    def test_nan_is_not_accepted_as_a_negative_or_probability(self):
        invalid = self.p.copy()
        invalid[0, 0] = np.nan
        with self.assertRaises(ValueError):
            metric_at_threshold(self.y, invalid, self.ic, 0.5)

    def test_validation_threshold_grid_is_fixed(self):
        fmax, smin, grid = validation_thresholds(self.y, self.p, self.ic)
        self.assertEqual(len(grid), 100)
        self.assertEqual(grid.threshold.iloc[0], 0.01)
        self.assertEqual(grid.threshold.iloc[-1], 1.0)
        self.assertTrue(0.01 <= fmax <= 1.0)
        self.assertTrue(0.01 <= smin <= 1.0)

    def test_checkpoint_replay_respects_min_delta_not_history_minimum(self):
        history = pd.DataFrame({"epoch": [1, 2, 3], "validation_bce": [0.5, 0.49995, 0.4999]})
        loss, epoch = validation_checkpoint(history)
        self.assertEqual(epoch, 1)
        self.assertEqual(loss, 0.5)

    def test_frozen_whitelist_header_is_not_a_protein(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "whitelist.txt.gz"
            with gzip.open(path, "wt") as handle:
                handle.write("protein_id\nP1\nP2\n")
            self.assertEqual(read_whitelist(path), ["P1", "P2"])

    def test_frequency_boundaries_and_ontology_cycle(self):
        expected = {0: "0", 1: "1-4", 4: "1-4", 5: "5-19", 19: "5-19",
                    20: "20-99", 99: "20-99", 100: "100-499", 499: "100-499", 500: ">=500"}
        self.assertEqual({key: frequency_bucket(key) for key in expected}, expected)
        with self.assertRaises(ValueError):
            ancestor_closure({"A": ["B"], "B": ["A"]})("A")


if __name__ == "__main__":
    unittest.main()
