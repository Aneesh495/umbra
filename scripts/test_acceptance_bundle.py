"""The public evidence command must not bless an out-of-bound metric."""
import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

from run_acceptance import main
from verify_evidence import bounded_metric


class AcceptanceBundleTests(unittest.TestCase):
    def test_multiple_unit_summaries_cannot_publish_success(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "evidence.json"
            path.write_text("previous verified evidence")
            metrics = {"sod_initial_mass": 1.0, "briowu_transverse_jump": 1.0,
                       "orszag_tang_initial_divergence": 0, "carter_drift": 0,
                       "shadow_discrepancy": 0}
            outputs = [(0, "OVERALL RESULT: 260 tests (260 passed, 0 failed)\n"
                           "OVERALL RESULT: 260 tests (259 passed, 1 failed)\n", "", 0),
                       (0, "".join(f"METRIC {key} {value}\n" for key, value in metrics.items()), "", 0)]
            with patch("run_acceptance.run_command", side_effect=outputs), \
                 patch.object(sys, "argv", ["run_acceptance.py", "--output", str(path)]), \
                 contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(SystemExit, "exactly one"):
                    main()
            self.assertEqual(path.read_text(), "previous verified evidence")

    def test_excessive_measurement_fails_before_writing_evidence(self):
        for field, invalid in (("orszag_tang_initial_divergence", 1e-8),
                               ("carter_drift", 0.01),
                               ("shadow_discrepancy", 0.41)):
            with self.subTest(field=field), tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "evidence.json"
                metrics = {"sod_initial_mass": 1.0, "briowu_transverse_jump": 1.0,
                           "orszag_tang_initial_divergence": 0, "carter_drift": 0,
                           "shadow_discrepancy": 0}
                metrics[field] = invalid
                outputs = [(0, "OVERALL RESULT: 260 tests (260 passed, 0 failed)\n", "", 0),
                           (0, "".join(f"METRIC {key} {value}\n"
                                       for key, value in metrics.items()), "", 0)]
                with patch("run_acceptance.run_command", side_effect=outputs), \
                     patch.object(sys, "argv", ["run_acceptance.py", "--output", str(path)]), \
                     contextlib.redirect_stdout(io.StringIO()):
                    with self.assertRaisesRegex(SystemExit, field + ".*tolerance"):
                        main()
                self.assertFalse(path.exists())

    def test_negative_error_measurements_cannot_publish_success(self):
        for field in ("orszag_tang_initial_divergence", "carter_drift", "shadow_discrepancy"):
            with self.subTest(field=field), tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "evidence.json"
                metrics = {"sod_initial_mass": 1.0, "briowu_transverse_jump": 1.0,
                           "orszag_tang_initial_divergence": 0, "carter_drift": 0,
                           "shadow_discrepancy": 0}
                metrics[field] = -1
                outputs = [(0, "OVERALL RESULT: 260 tests (260 passed, 0 failed)\n", "", 0),
                           (0, "".join(f"METRIC {key} {value}\n"
                                       for key, value in metrics.items()), "", 0)]
                with patch("run_acceptance.run_command", side_effect=outputs), \
                     patch.object(sys, "argv", ["run_acceptance.py", "--output", str(path)]), \
                     contextlib.redirect_stdout(io.StringIO()):
                    with self.assertRaisesRegex(SystemExit, field + ".*nonnegative"):
                        main()
                self.assertFalse(path.exists())

    def test_bounded_error_verifier_requires_fixed_nonnegative_finite_measurement(self):
        for value in (-0.1, float("nan"), float("inf"), True, 0.2):
            with self.subTest(value=value):
                self.assertFalse(bounded_metric({"value":value,"tolerance":0.1},0.1))
        self.assertFalse(bounded_metric({"value":0.2,"tolerance":1.0},0.1))
        self.assertFalse(bounded_metric({"value":0.0,"tolerance":None},0.1))
        self.assertTrue(bounded_metric({"value":0.0,"tolerance":0.1},0.1))
        self.assertTrue(bounded_metric({"value":0.1,"tolerance":0.1},0.1))


if __name__ == "__main__":
    unittest.main()
