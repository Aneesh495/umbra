"""Check that post-processing compares the same grid, not broadcastable samples."""
import unittest
import numpy as np
from umbra.analysis import compute_error_norms


class ErrorNormsTest(unittest.TestCase):
    def test_rejects_mismatched_broadcastable_fields(self):
        with self.assertRaisesRegex(ValueError, "same shape"):
            compute_error_norms(np.ones((2, 1)), np.ones((2, 3)))

    def test_rejects_empty_equal_fields(self):
        with self.assertRaisesRegex(ValueError, "nonempty"):
            compute_error_norms(np.empty((0, 2)), np.empty((0, 2)))

    def test_compares_matching_spatial_fields(self):
        reference = np.array([[2.0, 4.0], [1.0, 3.0]])
        norms = compute_error_norms(reference * 1.5, reference)
        for name in ("l1", "l2", "linf"):
            self.assertAlmostEqual(norms[name], 0.5)
        self.assertEqual(norms["max_abs"], 2.0)


if __name__ == "__main__":
    unittest.main()
