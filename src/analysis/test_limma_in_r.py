"""Unit tests for the limma_in_r analysis module.

Tests cover block-label construction, behaviour when no valid rows exist,
signal detection, and the output contract of the high-level do_limma_r
wrapper.  Tests that require R, rpy2, and the Bioconductor limma package are
skipped automatically when those dependencies are unavailable.
"""

import unittest

import numpy as np

from src.analysis.limma_in_r import do_limma_r, limma_ebayes_r, _build_block_labels_for_two_groups


def _has_r_limma():
    """Checks whether R, rpy2, and the limma Bioconductor package are available.

    Returns:
        True if rpy2 can be imported and limma is loadable in R, False otherwise.
    """
    try:
        import rpy2.robjects as ro
        out = ro.r('requireNamespace("limma", quietly = TRUE)')[0]
        return bool(out)
    except Exception:
        return False


class TestLimmaInR(unittest.TestCase):
    """Tests for the limma_in_r module functions."""

    def test_build_block_labels_for_replicates(self):
        """Verifies that block labels are built correctly for a paired replicate order."""
        order = ["1:1", "1:2", "2:1", "2:2", "3:1", "3:2"]
        blocks = _build_block_labels_for_two_groups(6, 6, order)

        self.assertEqual(
            blocks,
            [
                "control_bio_1", "control_bio_1", "control_bio_2", "control_bio_2", "control_bio_3", "control_bio_3",
                "treatment_bio_1", "treatment_bio_1", "treatment_bio_2", "treatment_bio_2", "treatment_bio_3", "treatment_bio_3",
            ],
        )

    def test_build_block_labels_invalid_format(self):
        """Verifies that a ValueError is raised when the replicate order entries lack the expected colon format."""
        with self.assertRaises(ValueError):
            _build_block_labels_for_two_groups(2, 2, ["1", "2"])

    def test_empty_when_no_valid_rows(self):
        """Verifies that all-zero input matrices produce NaN fold-changes and an empty significant-ID list."""
        g1 = np.zeros((5, 3), dtype=float)
        g2 = np.zeros((5, 3), dtype=float)
        res = limma_ebayes_r(g1, g2, min_samples_needed=2, FDR=0.05)

        self.assertEqual(res["fc"].shape[0], 5)
        self.assertTrue(np.isnan(res["fc"]).all())
        self.assertEqual(len(res["sig_ids"]), 0)

    @unittest.skipUnless(_has_r_limma(), "Requires R + rpy2 + Bioconductor limma")
    def test_detects_signal(self):
        """Verifies that limma_ebayes_r identifies differentially expressed features when a real signal is present."""
        np.random.seed(7)
        genes = 600

        g1 = np.random.normal(0, 1, (genes, 4))
        g2 = np.random.normal(0, 1, (genes, 4))
        g2[:50] += 2.3

        # mimic missing values encoded as zero
        g1[g1 < -1.9] = 0
        g2[g2 < -1.9] = 0

        res = limma_ebayes_r(g1, g2, min_samples_needed=2, FDR=0.05)
        sig = res["sig_ids"]

        self.assertGreater(len(sig), 0)
        self.assertTrue(np.nanmax(res["adj_p"]) <= 1.0)

    @unittest.skipUnless(_has_r_limma(), "Requires R + rpy2 + Bioconductor limma")
    def test_wrapper_output_contract(self):
        """Verifies that do_limma_r returns a dict with the expected keys and array shape."""
        np.random.seed(11)
        genes = 120
        v1 = np.random.lognormal(mean=8.5, sigma=0.25, size=(genes, 3))
        v2 = np.random.lognormal(mean=8.5, sigma=0.25, size=(genes, 3))
        v2[:10] *= 2.0

        res = do_limma_r(v1, v2, min_samples=2, FDR=0.05, do_log_transform=True)
        self.assertEqual(set(res.keys()), {"fc", "p", "adj_p", "sig_ids"})
        self.assertEqual(res["fc"].shape[0], genes)

    @unittest.skipUnless(_has_r_limma(), "Requires R + rpy2 + Bioconductor limma")
    def test_wrapper_accepts_replicate_order(self):
        """Verifies that do_limma_r handles a replicate_order_per_group argument without error."""
        np.random.seed(19)
        genes = 200
        order = ["1:1", "1:2", "2:1", "2:2", "3:1", "3:2"]

        v1 = np.random.lognormal(mean=8.3, sigma=0.30, size=(genes, 6))
        v2 = np.random.lognormal(mean=8.3, sigma=0.30, size=(genes, 6))
        v2[:20] *= 1.8

        res = do_limma_r(
            v1,
            v2,
            min_samples=2,
            FDR=0.05,
            do_log_transform=True,
            replicate_order_per_group=order,
        )
        self.assertEqual(res["fc"].shape[0], genes)


if __name__ == "__main__":
    unittest.main()
