"""Unit and CLI integration tests for MultiQC_SAV hooks and package version."""

import copy
import importlib.metadata
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from multiqc import config

import multiqc_sav
from multiqc_sav.multiqc_sav import sav_config_loaded, sav_execution_start

REPO_ROOT = Path(__file__).resolve().parent.parent
TEST_DATA_DIR = REPO_ROOT / "test_data"


class TestSavHook(unittest.TestCase):
    def setUp(self) -> None:
        self._orig_module_order = copy.deepcopy(config.module_order)
        self._orig_top_modules = copy.deepcopy(config.top_modules)
        self._orig_avail_modules = copy.deepcopy(config.avail_modules)
        self._orig_run_modules = copy.deepcopy(config.run_modules)
        self._orig_exclude_modules = copy.deepcopy(config.exclude_modules)
        self._orig_sp = copy.deepcopy(config.sp)

    def tearDown(self) -> None:
        config.module_order = self._orig_module_order
        config.top_modules = self._orig_top_modules
        config.avail_modules = self._orig_avail_modules
        config.run_modules = self._orig_run_modules
        config.exclude_modules = self._orig_exclude_modules
        config.sp = self._orig_sp

    def test_package_version_matches_installed_metadata(self) -> None:
        self.assertEqual(multiqc_sav.__version__, importlib.metadata.version("multiqc_sav"))

    def test_sav_execution_start_is_idempotent(self) -> None:
        config.top_modules = []
        config.module_order = []

        sav_execution_start()
        sav_execution_start()

        top_entries = [
            entry for entry in config.top_modules if entry == "SAV" or (isinstance(entry, dict) and "SAV" in entry)
        ]
        order_entries = [entry for entry in config.module_order if isinstance(entry, dict) and "SAV" in entry]
        self.assertEqual(len(top_entries), 1)
        self.assertEqual(len(order_entries), 1)
        self.assertIn("module_tag", order_entries[0]["SAV"])

    def test_sav_config_loaded_excludes_interop_only_on_default_runs(self) -> None:
        sample_ep = next(iter(self._orig_avail_modules.values()))
        config.avail_modules["interop"] = sample_ep

        # Default run: excludes built-in interop idempotently without mutating avail_modules
        config.run_modules = []
        config.exclude_modules = []
        sav_config_loaded()
        sav_config_loaded()
        self.assertEqual(config.exclude_modules.count("interop"), 1)
        self.assertIn("interop", config.avail_modules)

        # Explicit -m interop: does not exclude interop
        config.run_modules = ["interop"]
        config.exclude_modules = []
        sav_config_loaded()
        self.assertNotIn("interop", config.exclude_modules)

        # Explicit -e SAV: allows built-in interop to run
        config.run_modules = []
        config.exclude_modules = ["SAV"]
        sav_config_loaded()
        self.assertNotIn("interop", config.exclude_modules)

    def test_sav_execution_start_registers_only_active_search_patterns(self) -> None:
        config.sp.pop("SAV/RunInfo", None)
        config.sp.pop("SAV/RunParameters", None)
        config.sp.pop("SAV/InterOp", None)

        sav_execution_start()

        self.assertIn("SAV/RunInfo", config.sp)
        self.assertIn("bclconvert/runinfo", config.sp)
        self.assertNotIn("SAV/RunParameters", config.sp)
        self.assertNotIn("SAV/InterOp", config.sp)

    def test_cli_default_auto_discovery_and_explicit_interop_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            # Default run (no -m SAV): SAV runs automatically and suppresses built-in interop
            default_out = Path(tmpdir) / "default"
            proc_default = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "multiqc",
                    "--strict",
                    "--no-version-check",
                    str(TEST_DATA_DIR / "NovaSeqX"),
                    "-o",
                    str(default_out),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc_default.returncode, 0, msg=proc_default.stderr)
            self.assertTrue((default_out / "multiqc_data" / "multiqc_sav.txt").is_file())
            self.assertFalse((default_out / "multiqc_data" / "multiqc_interop_summary.txt").exists())

            # Explicit -m interop must still be recognized as a valid module
            interop_out = Path(tmpdir) / "interop"
            proc_interop = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "multiqc",
                    "--no-version-check",
                    "-m",
                    "interop",
                    str(TEST_DATA_DIR / "MiSeq"),
                    "-o",
                    str(interop_out),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc_interop.returncode, 0, msg=proc_interop.stderr)
            self.assertNotIn("unknown: interop", proc_interop.stderr)
            self.assertFalse((interop_out / "multiqc_data" / "multiqc_sav.txt").exists())


if __name__ == "__main__":
    unittest.main()
