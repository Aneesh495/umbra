"""Regression checks for caching only fully bound native handles."""
import unittest
from unittest.mock import Mock, patch

from umbra import core


class NativeLoaderTests(unittest.TestCase):
    def test_incompatible_library_does_not_poison_the_cache(self):
        incomplete = object()
        compatible = Mock()
        with (
            patch.object(core, "_LIB_UMBRA", None),
            patch.object(core, "find_library", return_value="/example/libumbra.so"),
            patch.object(core.ctypes, "CDLL", side_effect=[incomplete, compatible]) as load,
        ):
            self.assertIsNone(core.get_lib())
            self.assertIsNone(core._LIB_UMBRA)
            self.assertIs(core.get_lib(), compatible)
            self.assertIs(core.get_lib(), compatible)
            self.assertEqual(load.call_count, 2)
            self.assertEqual(compatible.umbra_version_major.argtypes, [])

    def test_missing_shared_object_is_not_cached(self):
        with (
            patch.object(core, "_LIB_UMBRA", None),
            patch.object(core, "find_library", return_value="/example/libumbra.so"),
            patch.object(core.ctypes, "CDLL", side_effect=OSError("not a library")),
        ):
            self.assertIsNone(core.get_lib())
            self.assertIsNone(core._LIB_UMBRA)


if __name__ == "__main__":
    unittest.main()
