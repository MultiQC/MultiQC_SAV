"""Unit and integration tests for SAV metrics extraction, plots, and multi-run behavior."""

import functools
import json
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Any

import interop
from multiqc import config

from multiqc_sav.modules.sav.headers import get_summary_headers
from multiqc_sav.modules.sav.sav import (
    VALID_METRIC_GROUPS,
    _build_qscore_heatmap_data,
    _build_qscore_histogram_data,
    _clusters_lane_plot,
    _extract_intensity_by_cycle,
    _extract_occ_vs_pf,
    _LaneReadEntry,
    _render_occ_vs_pf_html,
    _summarize_run,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
TEST_DATA_DIR = REPO_ROOT / "test_data"


@functools.cache
def _load_run_metrics(dataset: str) -> Any:
    return interop.read(
        run=str(TEST_DATA_DIR / dataset),
        valid_to_load=VALID_METRIC_GROUPS,
        finalize=True,
    )


class TestSavSummariesAndHeaders(unittest.TestCase):
    def test_summarize_run_single_pass_returns_read_lane_and_total(self) -> None:
        rm = _load_run_metrics("NovaSeqX")

        summary = _summarize_run(rm)
        read_data = summary.read_data
        lane_data = summary.lane_data
        total_data = summary.total_data

        self.assertIn("Read 1", read_data)
        self.assertIn("Read 2 (I)", read_data)
        self.assertIn("Non-Indexed", read_data)
        self.assertIn("Total", read_data)
        self.assertIn("Lane 1 - Read 1", lane_data)
        self.assertIn("Lane 2 - Read 4", lane_data)
        self.assertNotIn("IsIndex", lane_data["Lane 1 - Read 1"])
        # SummaryRun metric group must be loaded so % Occupancy Proxy matches full read
        full_rm = interop.read(run=str(TEST_DATA_DIR / "NovaSeqX"), finalize=True)
        full_summary = _summarize_run(full_rm)
        self.assertIn("% Occupancy Proxy", read_data["Total"])
        self.assertAlmostEqual(
            read_data["Total"]["% Occupancy Proxy"],
            full_summary.read_data["Total"]["% Occupancy Proxy"],
            places=4,
        )
        self.assertAlmostEqual(
            total_data["% Occupied"],
            full_summary.total_data["% Occupied"],
            places=4,
        )
        self.assertAlmostEqual(
            total_data["% Pf"], 100.0 * total_data["Cluster Count Pf"] / total_data["Cluster Count"], places=2
        )
        self.assertGreater(total_data["% Pf"], 80.0)
        self.assertLessEqual(total_data["% Pf"], 100.0)

    def test_headers_reflect_runtime_config_and_density_in_thousands(self) -> None:
        orig_prefix = config.base_count_prefix
        orig_mult = config.base_count_multiplier
        try:
            config.base_count_prefix = "Gb"
            config.base_count_multiplier = 1e-9
            headers = get_summary_headers()
        finally:
            config.base_count_prefix = orig_prefix
            config.base_count_multiplier = orig_mult

        self.assertEqual(headers["Yield G"]["title"], "Yield (Gb)")
        yield_mod = headers["Yield G"].get("modify")
        density_mod = headers["Density"].get("modify")
        density_pf_mod = headers["Density Pf"].get("modify")
        assert callable(yield_mod) and callable(density_mod) and callable(density_pf_mod)
        self.assertAlmostEqual(float(yield_mod(752.24)), 752.24, places=2)
        # Density header claims thousands per mm2; raw clusters/mm2 must divide by 1000
        self.assertAlmostEqual(float(density_mod(7_241_858.5)), 7_241.8585, places=2)
        self.assertAlmostEqual(float(density_pf_mod(6_000_000.0)), 6_000.0, places=2)
        # Dead index-summary columns should no longer clutter headers
        self.assertNotIn("Mapped Reads Cv", headers)
        self.assertNotIn("Index1", headers)
        # Descriptions must not have unclosed parentheses
        for key, hcfg in headers.items():
            desc = str(hcfg.get("description", ""))
            self.assertEqual(desc.count("("), desc.count(")"), msg=f"Unbalanced parens in header {key}: {desc}")

    def test_clusters_lane_plot_does_not_inflate_across_reads(self) -> None:
        rm = _load_run_metrics("NovaSeqX")
        summary = _summarize_run(rm)

        plot = _clusters_lane_plot(summary.lane_entries, plot_id="sav-clusters-test", title="SAV: Clusters")
        self.assertIsNotNone(plot)
        assert plot is not None

        # Dataset 0 = Clusters (1x lane clusters = ~1.39B, NOT 4x per-tile mean 19.9M)
        # Dataset 1 = Reads (2x non-index reads = ~2.79B, NOT 4x all reads 5.58B)
        ds_clusters = plot.datasets[0]
        ds_reads = plot.datasets[1]
        l1_idx = ds_clusters.samples.index("Lane 1")

        cluster_total = sum(cat.data[l1_idx] for cat in ds_clusters.cats)
        read_total = sum(cat.data[l1_idx] for cat in ds_reads.cats)

        lane1_r1_reads = summary.lane_data["Lane 1 - Read 1"]["Reads"]
        self.assertAlmostEqual(cluster_total, lane1_r1_reads, delta=lane1_r1_reads * 0.001)
        self.assertAlmostEqual(read_total, 2 * lane1_r1_reads, delta=lane1_r1_reads * 0.001)

    def test_clusters_lane_plot_handles_empty_and_non_finite_non_index_rows(self) -> None:
        self.assertIsNone(_clusters_lane_plot([], plot_id="sav-empty", title="Empty"))

        # If non-index row is NaN while index row is valid, reads dataset must fall back cleanly
        entries = [
            _LaneReadEntry(lane=1, is_index=False, reads=float("nan"), reads_pf=float("nan")),
            _LaneReadEntry(lane=1, is_index=True, reads=100.0, reads_pf=80.0),
        ]
        plot = _clusters_lane_plot(entries, plot_id="sav-nan-non-index", title="Fallback")
        self.assertIsNotNone(plot)
        assert plot is not None
        self.assertEqual(plot.datasets[1].samples, ["Lane 1"])


class TestSavQscoreAndImagingPlots(unittest.TestCase):
    def test_qscore_heatmap_transposes_cycles_to_x_and_qscores_to_y(self) -> None:
        rm = _load_run_metrics("NovaSeqX")

        result = _build_qscore_heatmap_data(rm)
        self.assertIsNotNone(result)
        assert result is not None
        matrix, x_cats, y_cats = result

        # NovaSeqX has 318 cycles (X) and 50 Q-score bins (Y), 1-based, Q50 at top
        self.assertEqual(len(x_cats), 318)
        self.assertEqual(x_cats[0], 1)
        self.assertEqual(x_cats[-1], 318)
        self.assertEqual(len(y_cats), 50)
        self.assertEqual(y_cats[0], 50)
        self.assertEqual(y_cats[-1], 1)
        self.assertEqual(len(matrix), 50)
        self.assertEqual(len(matrix[0]), 318)

    def test_qscore_histogram_uses_interop_units_and_handles_rta4_bins(self) -> None:
        rm_miseq = _load_run_metrics("MiSeq")
        hist_miseq = _build_qscore_histogram_data(rm_miseq)
        self.assertIsNotNone(hist_miseq)
        assert hist_miseq is not None
        _, ylab_miseq = hist_miseq
        self.assertIn("million", ylab_miseq.lower())

        rm_novaseq = _load_run_metrics("NovaSeqX")
        hist_novaseq = _build_qscore_histogram_data(rm_novaseq)
        self.assertIsNotNone(hist_novaseq)
        assert hist_novaseq is not None
        series_novaseq, ylab_novaseq = hist_novaseq
        self.assertIn("billion", ylab_novaseq.lower())
        # RTA4 bins (0, width=19), (18, width=13), (30, width=21): bin 0 covers 0..17, bin 18 covers 18..29
        first_series = next(iter(series_novaseq.values()))
        self.assertAlmostEqual(first_series[17], first_series[0], places=2)
        self.assertAlmostEqual(first_series[18], first_series[29], places=2)
        self.assertNotAlmostEqual(first_series[17], first_series[18], places=1)

    def test_intensity_by_cycle_works_on_all_7_sequencers_with_mean_not_sum(self) -> None:
        for dataset in ("MiSeq", "MiSeqI100", "HiSeq3000", "NextSeq500", "NextSeq2000", "NovaSeq6000", "NovaSeqX"):
            with self.subTest(dataset=dataset):
                rm = _load_run_metrics(dataset)
                data, colors = _extract_intensity_by_cycle(rm)

                self.assertTrue(data, msg=f"No intensity channels extracted for {dataset}")
                for ch, cycle_map in data.items():
                    self.assertGreater(len(cycle_map), 0)
                    # True per-cycle P90 intensity is ~100..5000, never summed ~5,000,000
                    self.assertLess(max(cycle_map.values()), 50_000.0)
                    self.assertIn(ch, colors)

        # Verify blue channel actually renders blue (not InterOp's default 'Red' slot color)
        _, nx_colors = _extract_intensity_by_cycle(_load_run_metrics("NovaSeqX"))
        self.assertIn("blue", nx_colors)
        self.assertNotEqual(nx_colors["blue"].lower(), "red")

    def test_extract_occ_vs_pf_is_lossless_and_skips_non_patterned_runs(self) -> None:
        self.assertEqual(_extract_occ_vs_pf(_load_run_metrics("MiSeq")), {})
        self.assertEqual(_extract_occ_vs_pf(_load_run_metrics("HiSeq3000")), {})

        nx_occ = _extract_occ_vs_pf(_load_run_metrics("NovaSeqX"))
        self.assertEqual(set(nx_occ.keys()), {"Lane 1", "Lane 2"})
        # NovaSeqX has 560 tiles total (280 per lane); none should be dropped
        self.assertEqual(sum(len(pts) for pts in nx_occ.values()), 560)

        ns6_occ = _extract_occ_vs_pf(_load_run_metrics("NovaSeq6000"))
        self.assertEqual(sum(len(pts) for pts in ns6_occ.values()), 3744)

        # HTML widget must render 1 trace per lane via Plotly.react (no Kaleido blowup) and escape hovertemplate
        html_out = _render_occ_vs_pf_html(ns6_occ, widget_id="sav-occ-pf-test")
        self.assertIn("Plotly.react", html_out)
        self.assertIn("escapeHtml(lane.name)", html_out)
        match = re.search(
            r'<script type="application/json" id="sav-occ-pf-test-data">(.*?)</script>',
            html_out,
            flags=re.DOTALL,
        )
        self.assertIsNotNone(match)
        assert match is not None
        payload = json.loads(match.group(1))
        self.assertEqual(len(payload["lanes"]), 4)


class TestSavMultiRunAndExports(unittest.TestCase):
    def test_multi_run_strict_preserves_run_names_and_hides_internal_run_dir(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            proc = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "multiqc",
                    "--strict",
                    "--no-version-check",
                    "-m",
                    "SAV",
                    str(TEST_DATA_DIR / "MiSeq"),
                    str(TEST_DATA_DIR / "NovaSeqX"),
                    "-o",
                    tmpdir,
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, msg=proc.stderr)

            report_html = (Path(tmpdir) / "multiqc_report.html").read_text(encoding="utf-8")
            self.assertEqual(report_html.count('class="sav-flowcell-widget"'), 2)
            self.assertIn("Flowcell Tile Intensities (MiSeq)", report_html)
            self.assertIn("Flowcell Tile Intensities (NovaSeqX)", report_html)

            sav_txt = (Path(tmpdir) / "multiqc_data" / "multiqc_sav.txt").read_text(encoding="utf-8")
            self.assertIn("MiSeq", sav_txt)
            self.assertIn("NovaSeqX", sav_txt)
            self.assertNotIn("_run_dir", sav_txt)
            self.assertNotIn("test_data", sav_txt)

            gs_txt = (Path(tmpdir) / "multiqc_data" / "multiqc_general_stats.txt").read_text(encoding="utf-8")
            self.assertIn("MiSeq", gs_txt)
            self.assertIn("NovaSeqX", gs_txt)
            self.assertNotIn("SAV: sav", gs_txt)


if __name__ == "__main__":
    unittest.main()
