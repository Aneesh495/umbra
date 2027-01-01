"""Check that post-processing compares the same grid, not broadcastable samples."""
import unittest
import numpy as np
from umbra.analysis import compute_convergence_rate, compute_error_norms


class ErrorNormsTest(unittest.TestCase):
    def test_rejects_mismatched_broadcastable_fields(self):
        with self.assertRaisesRegex(ValueError, "same shape"):
            compute_error_norms(np.ones((2, 1)), np.ones((2, 3)))

    def test_rejects_empty_equal_fields(self):
        with self.assertRaisesRegex(ValueError, "nonempty"):
            compute_error_norms(np.empty((0, 2)), np.empty((0, 2)))

    def test_integer_fields_do_not_wrap_before_norm_calculation(self):
        reference = np.array([50, 200], dtype=np.uint8)
        numerical = np.array([40, 100], dtype=np.uint8)
        unsigned = compute_error_norms(numerical, reference)
        expected = compute_error_norms(numerical.astype(float), reference.astype(float))
        self.assertEqual(unsigned, expected)
        self.assertEqual(unsigned["max_abs"], 100.0)

    def test_complex_l2_uses_magnitudes(self):
        reference = np.array([3 + 4j, 12j])
        numerical = reference + np.array([4j, 3 + 0j])
        norms = compute_error_norms(numerical, reference)
        self.assertAlmostEqual(norms["l2"], 5 / 13)
        self.assertAlmostEqual(norms["max_abs"], 4.0)

    def test_scaled_norms_remain_finite_at_extreme_magnitude(self):
        for scale in (1e200, 1e308):
            reference = np.full(8, scale)
            numerical = reference * 0.5
            with self.subTest(scale=scale), np.errstate(all="raise"):
                norms = compute_error_norms(numerical, reference)
                for name in ("l1", "l2", "linf"):
                    self.assertAlmostEqual(norms[name], 0.5)
                self.assertEqual(norms["max_abs"], scale * 0.5)

    def test_l2_uses_independent_scales_for_extreme_relative_error(self):
        for ref_scale, diff_scale in ((1e100, 1e280), (1e-10, 1e180), (1e200, 1e-100)):
            with self.subTest(reference=ref_scale, difference=diff_scale):
                reference = np.array([ref_scale, ref_scale])
                numerical = np.array([diff_scale, diff_scale]) + reference if diff_scale > ref_scale else np.zeros(2)
                # Compare to an independent stable two-component norm, preserving
                # the existing additive denominator floor.
                import math
                delta = numerical - reference
                expected = math.hypot(*delta) / (math.hypot(*reference) + 1e-14)
                with np.errstate(all="raise"):
                    result = compute_error_norms(numerical, reference)
                self.assertAlmostEqual(result["l2"] / expected, 1.0)

    def test_tiny_supported_relative_error_survives_square_underflow(self):
        reference = np.array([1e200, 0.0])
        numerical = np.array([1e200, 1.0])
        with np.errstate(all="raise"):
            result = compute_error_norms(numerical, reference)
        for name in ("l1", "l2", "linf"):
            self.assertAlmostEqual(result[name] / 1e-200, 1.0)

    def test_rejects_nonfinite_or_unrepresentable_difference(self):
        for numerical, exact in (([np.nan], [1.0]), ([1.0], [np.inf]), ([1e308], [-1e308])):
            with self.subTest(numerical=numerical, exact=exact):
                with self.assertRaisesRegex(ValueError, "finite"):
                    compute_error_norms(np.array(numerical), np.array(exact))

    def test_compares_matching_spatial_fields(self):
        reference = np.array([[2.0, 4.0], [1.0, 3.0]])
        norms = compute_error_norms(reference * 1.5, reference)
        for name in ("l1", "l2", "linf"):
            self.assertAlmostEqual(norms[name], 0.5)
        self.assertEqual(norms["max_abs"], 2.0)


class ConvergenceRateTests(unittest.TestCase):
    def test_power_law_refinements_recover_the_known_order(self):
        self.assertAlmostEqual(compute_convergence_rate([16, 32, 64], [1/256, 1/1024, 1/4096]), 2.0)
        self.assertEqual(compute_convergence_rate([16], [1.0]), 0.0)

    def test_nonpositive_and_nonfinite_errors_are_not_a_rate(self):
        for error in (0.0, -0.1, np.nan, np.inf):
            with self.subTest(error=error):
                with self.assertRaisesRegex(ValueError, "positive finite errors"):
                    compute_convergence_rate([16, 32], [0.25, error])

    def test_regression_requires_paired_samples(self):
        with self.assertRaisesRegex(ValueError, "paired"):
            compute_convergence_rate([16, 32], [0.25])
    def test_regression_requires_distinct_resolutions(self):
        with self.assertRaisesRegex(ValueError, "distinct resolutions"):
            compute_convergence_rate([16, 16], [0.25, 0.125])


class ShadowMaskTests(unittest.TestCase):
    def test_nonpositive_resolution_is_rejected_before_native_or_fallback_render(self):
        from unittest.mock import patch
        from umbra.raytracer import BlackHoleRaytracer

        raytracer = BlackHoleRaytracer()
        with patch("umbra.raytracer.get_lib", return_value=None) as loader:
            for resolution in (0, -1):
                with self.subTest(resolution=resolution):
                    with self.assertRaisesRegex(ValueError, "positive resolution"):
                        raytracer.render_shadow_mask(resolution)
            loader.assert_not_called()
            pixels = raytracer.render_shadow_mask(4)
            self.assertEqual(pixels.shape, (4, 4))
            self.assertEqual(set(pixels.flat), {0, 1})

    def test_failed_native_mask_is_not_published_as_a_binary_image(self):
        from unittest.mock import patch
        from umbra.raytracer import BlackHoleRaytracer

        class NativeMask:
            def __init__(self, value):
                self.value = value

            def umbra_c_render_shadow(self, spin, inc, fov, nx, ny, mask):
                mask[:] = self.value

        raytracer = BlackHoleRaytracer()
        for invalid in (-1, 2):
            with self.subTest(value=invalid), patch("umbra.raytracer.get_lib", return_value=NativeMask(invalid)):
                with self.assertRaisesRegex(RuntimeError, "native ray tracing failed"):
                    raytracer.render_shadow_mask(3)
        with patch("umbra.raytracer.get_lib", return_value=NativeMask(1)):
            np.testing.assert_array_equal(raytracer.render_shadow_mask(3), np.ones((3,3), dtype=np.int32))


if __name__ == "__main__":
    unittest.main()
