import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import gremlin_numpy


class GremlinNumpyTests(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(42)
        self.targets = np.array(
            [[0, 1, 2], [1, 2, 0], [2, 0, 1]],
            dtype=np.int8,
        )
        self.one_hot = np.zeros((3, 3, 3), dtype=np.float32)
        rows, columns = np.where(self.targets < 3)
        self.one_hot[rows, columns, self.targets[rows, columns]] = 1.0
        self.weights = np.array([0.5, 0.25, 0.25], dtype=np.float32)
        self.v = rng.normal(0, 0.1, size=(3, 3)).astype(np.float32)
        self.w_tmp = rng.normal(0, 0.01, size=(3, 3, 3, 3)).astype(
            np.float32
        )

    def test_loss_gradients_match_finite_differences(self):
        epsilon = 1e-3
        _, grad_v, grad_w = gremlin_numpy._loss_and_gradient(
            self.one_hot,
            self.targets,
            self.weights,
            self.v,
            self.w_tmp,
            0.02,
            0.03,
        )

        for index in ((0, 0), (2, 1)):
            original = self.v[index]
            self.v[index] = original + epsilon
            upper = gremlin_numpy._loss_and_gradient(
                self.one_hot, self.targets, self.weights, self.v,
                self.w_tmp, 0.02, 0.03
            )[0]
            self.v[index] = original - epsilon
            lower = gremlin_numpy._loss_and_gradient(
                self.one_hot, self.targets, self.weights, self.v,
                self.w_tmp, 0.02, 0.03
            )[0]
            self.v[index] = original
            numeric = (upper - lower) / (2 * epsilon)
            self.assertAlmostEqual(numeric, float(grad_v[index]), delta=2e-3)

        for index in ((0, 0, 1, 1), (2, 2, 0, 1)):
            original = self.w_tmp[index]
            self.w_tmp[index] = original + epsilon
            upper = gremlin_numpy._loss_and_gradient(
                self.one_hot, self.targets, self.weights, self.v,
                self.w_tmp, 0.02, 0.03
            )[0]
            self.w_tmp[index] = original - epsilon
            lower = gremlin_numpy._loss_and_gradient(
                self.one_hot, self.targets, self.weights, self.v,
                self.w_tmp, 0.02, 0.03
            )[0]
            self.w_tmp[index] = original
            numeric = (upper - lower) / (2 * epsilon)
            self.assertAlmostEqual(numeric, float(grad_w[index]), delta=3e-3)

    def test_small_alignment_returns_ranked_contact_pairs(self):
        fasta = (
            ">ref\nACDEFGHIKL\n"
            ">s2\nACDEYGHIKL\n"
            ">s3\nACDEFGHIKM\n"
            ">s4\nACDEYGHIKM\n"
            ">s5\nACDEFGHIKL\n"
        )
        result = gremlin_numpy.analyze(
            fasta,
            {
                "reference": "ref",
                "gap_cutoff": 0.5,
                "eff_cutoff": 0.8,
                "iterations": 3,
                "learning_rate": 0.2,
                "lam_v": 0.01,
                "lam_w": 0.01,
                "min_sep": 0,
                "filter_on_reference": True,
            },
        )

        self.assertEqual(result["n_sequences"], 5)
        self.assertEqual(result["n_columns"], 10)
        self.assertEqual(result["total_pairs"], 45)
        self.assertEqual(len(result["contacts"]), 45)
        scores = [contact["zscore"] for contact in result["contacts"]]
        self.assertEqual(scores, sorted(scores, reverse=True))
        self.assertGreaterEqual(result["contacts"][0]["msa_i"], 1)

    def test_boxcox_normalization_handles_negative_mle(self):
        values = np.array(
            [0.0] * 100
            + [
                0.01, 0.02, 0.03, 0.04, 0.05, 0.07, 0.1, 0.12, 0.15,
                0.2, 0.25, 0.3, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0,
                5.0, 8.0, 10.0, 12.0,
            ]
        )
        actual = gremlin_numpy._boxcox_normalize(values)
        indices = [0, 100, 105, 110, 115, 120, 121, 122]
        expected = np.array(
            [
                -0.42435538, -0.21236238, 0.77183029, 2.11354250,
                2.80460875, 2.83468673, 2.83468759, 2.83468779,
            ]
        )

        np.testing.assert_allclose(actual[indices], expected, atol=1e-6, rtol=0)

    def test_rejects_unequal_alignment_lengths(self):
        with self.assertRaisesRegex(ValueError, "same non-zero length"):
            gremlin_numpy.parse_fasta(">a\nACDE\n>b\nACD\n")

    def test_rejects_excessive_browser_workload(self):
        with self.assertRaisesRegex(ValueError, "compute budget"):
            gremlin_numpy._validate_workload(500, 96, 20)


if __name__ == "__main__":
    unittest.main()
