"""Unit tests for the MultiQC_SAV entry-point hook and package version."""

import copy
import importlib.metadata
import unittest

from multiqc import config

import multiqc_sav
from multiqc_sav.multiqc_sav import sav_execution_start


class TestSavHook(unittest.TestCase):
    def setUp(self) -> None:
        self._orig_module_order = copy.deepcopy(config.module_order)
        self._orig_top_modules = copy.deepcopy(config.top_modules)
        self._orig_avail_modules = copy.deepcopy(config.avail_modules)
        self._orig_run_modules = copy.deepcopy(config.run_modules)
        self._orig_sp = copy.deepcopy(config.sp)

    def tearDown(self) -> None:
        config.module_order = self._orig_module_order
        config.top_modules = self._orig_top_modules
        config.avail_modules = self._orig_avail_modules
        config.run_modules = self._orig_run_modules
        config.sp = self._orig_sp

    def test_package_version_matches_installed_metadata(self) -> None:
        self.assertEqual(multiqc_sav.__version__, importlib.metadata.version("multiqc_sav"))

    def test_sav_execution_start_is_idempotent(self) -> None:
        sample_ep = next(iter(self._orig_avail_modules.values()))
        config.avail_modules["interop"] = sample_ep
        config.run_modules = []
        config.top_modules = []
        config.module_order = []

        sav_execution_start()
        sav_execution_start()

        self.assertNotIn("interop", config.avail_modules)
        top_entries = [
            entry for entry in config.top_modules if entry == "SAV" or (isinstance(entry, dict) and "SAV" in entry)
        ]
        order_entries = [entry for entry in config.module_order if isinstance(entry, dict) and "SAV" in entry]
        self.assertEqual(len(top_entries), 1)
        self.assertEqual(len(order_entries), 1)
        self.assertIn("module_tag", order_entries[0]["SAV"])

    def test_sav_execution_start_respects_explicit_interop_module_request(self) -> None:
        sample_ep = next(iter(self._orig_avail_modules.values()))
        config.avail_modules["interop"] = sample_ep
        config.run_modules = ["interop"]

        sav_execution_start()

        self.assertIn("interop", config.avail_modules)

    def test_sav_execution_start_registers_only_active_search_patterns(self) -> None:
        config.sp.pop("SAV/RunInfo", None)
        config.sp.pop("SAV/RunParameters", None)
        config.sp.pop("SAV/InterOp", None)

        sav_execution_start()

        self.assertIn("SAV/RunInfo", config.sp)
        self.assertIn("bclconvert/runinfo", config.sp)
        self.assertNotIn("SAV/RunParameters", config.sp)
        self.assertNotIn("SAV/InterOp", config.sp)


if __name__ == "__main__":
    unittest.main()
