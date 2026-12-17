"""Unit tests for the SAV flowcell tile intensity module."""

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
import numpy as np
import pandas as pd
from interop import py_interop_plot, py_interop_run

from multiqc_sav.modules.sav.flowcell import (
    FlowcellGeometry,
    FlowcellIntensityData,
    IntensityView,
    add_flowcell_section,
    extract_flowcell_geometry,
    extract_flowcell_intensities,
    render_flowcell_html,
    select_cycle_views,
    serialize_flowcell_payload,
)
from multiqc_sav.modules.sav.sav import _add_imaging_sections

REPO_ROOT = Path(__file__).resolve().parent.parent
TEST_DATA_DIR = REPO_ROOT / "test_data"


@functools.cache
def _load_run_metrics(dataset: str) -> Any:
    return interop.read(
        run=str(TEST_DATA_DIR / dataset),
        valid_to_load=interop.load_imaging_metrics(),
        finalize=True,
    )


class TestFlowcellViewSelection(unittest.TestCase):
    def test_select_cycle_views_paired_end_deduplicates_cycle_1(self) -> None:
        rm = _load_run_metrics("NovaSeqX")
        available = set(range(1, 319))

        views = select_cycle_views(rm, available)

        self.assertEqual(
            views,
            [
                ("cycle_1", "Cycle 1 (Read 1)", 1),
                ("cycle_168", "Cycle 168 (Read 4)", 168),
                ("median", "Median across cycles", None),
            ],
        )

    def test_select_cycle_views_index_first_includes_cycle_1_and_non_index_reads(self) -> None:
        rm = _load_run_metrics("MiSeqI100")
        available = set(range(1, 319))

        views = select_cycle_views(rm, available)

        self.assertEqual(
            views,
            [
                ("cycle_1", "Cycle 1 (Index Read 1)", 1),
                ("cycle_17", "Cycle 17 (Read 3)", 17),
                ("cycle_168", "Cycle 168 (Read 4)", 168),
                ("median", "Median across cycles", None),
            ],
        )

    def test_select_cycle_views_truncated_run_omits_unavailable_read_starts(self) -> None:
        rm = _load_run_metrics("NovaSeqX")
        available = set(range(1, 51))

        views = select_cycle_views(rm, available)

        self.assertEqual(
            views,
            [
                ("cycle_1", "Cycle 1 (Read 1)", 1),
                ("median", "Median across cycles", None),
            ],
        )

    def test_select_cycle_views_empty_available_cycles_returns_empty(self) -> None:
        rm = _load_run_metrics("MiSeq")

        self.assertEqual(select_cycle_views(rm, set()), [])


class TestFlowcellGeometry(unittest.TestCase):
    def test_extract_flowcell_geometry_all_sequencers(self) -> None:
        expected = {
            "MiSeq": (1, 2, 1, 14),
            "MiSeqI100": (1, 1, 9, 2),
            "HiSeq3000": (8, 2, 2, 28),
            "NextSeq500": (4, 2, 3, 36),
            "NextSeq2000": (1, 2, 4, 4),
            "NovaSeq6000": (4, 2, 6, 78),
            "NovaSeqX": (2, 2, 2, 70),
        }

        for dataset, (lanes, surfaces, swaths_per_surface, tiles_per_swath) in expected.items():
            with self.subTest(dataset=dataset):
                rm = _load_run_metrics(dataset)
                geom = extract_flowcell_geometry(rm, cycle=1)

                self.assertIsNotNone(geom)
                assert geom is not None
                self.assertEqual(geom.lanes, lanes)
                self.assertEqual(geom.surfaces, surfaces)
                self.assertEqual(geom.swaths_per_surface, swaths_per_surface)
                self.assertEqual(geom.tiles_per_swath, tiles_per_swath)
                self.assertEqual(len(geom.tile_ids), lanes)
                self.assertEqual(len(geom.tile_ids[0]), surfaces * swaths_per_surface)
                self.assertEqual(len(geom.tile_ids[0][0]), tiles_per_swath)

    def test_nextseq500_five_digit_section_tile_ordering_and_surfaces(self) -> None:
        rm = _load_run_metrics("NextSeq500")
        geom = extract_flowcell_geometry(rm, cycle=1)

        assert geom is not None
        # Swath 0 (Top Surface, Swath 1) spans 3 sections of 12 tiles each: 11101..11312
        self.assertEqual(geom.tile_ids[0][0][0], 11101)
        self.assertEqual(geom.tile_ids[0][0][11], 11112)
        self.assertEqual(geom.tile_ids[0][0][12], 11201)
        self.assertEqual(geom.tile_ids[0][0][35], 11312)
        # First swath of Bottom Surface (index 3) starts with surface digit 2
        self.assertEqual(geom.tile_ids[0][3][0], 21101)


class TestFlowcellIntensities(unittest.TestCase):
    def test_extract_intensities_matches_interop_flowcell_map(self) -> None:
        datasets = ["MiSeq", "MiSeqI100", "HiSeq3000", "NextSeq500", "NextSeq2000", "NovaSeq6000", "NovaSeqX"]

        for dataset in datasets:
            with self.subTest(dataset=dataset):
                rm = _load_run_metrics(dataset)
                imaging = pd.DataFrame(interop.imaging(rm))
                result = extract_flowcell_intensities(rm, dataset, imaging)

                self.assertIsNotNone(result)
                assert result is not None
                self.assertEqual(result.channels, list(rm.run_info().channels()))

                view_by_id = {v.id: v for v in result.views}
                self.assertIn("cycle_1", view_by_id)
                self.assertIn("median", view_by_id)

                # Verify Cycle 1 channel 0 matches InterOp's plot_flowcell_map directly
                fc = rm.run_info().flowcell()
                opts = py_interop_plot.filter_options(fc.naming_method())
                opts.surface(0)
                opts.cycle(1)
                opts.channel(0)
                fc_data = py_interop_plot.flowcell_data()
                py_interop_plot.plot_flowcell_map(rm, py_interop_run.Intensity, opts, fc_data)

                ch0 = result.channels[0]
                c1_grid = view_by_id["cycle_1"].values[ch0]
                tiles = result.geometry.tiles_per_swath
                for lane_idx in range(result.geometry.lanes):
                    for swath_idx in range(result.geometry.surfaces * result.geometry.swaths_per_surface):
                        for tile_idx in range(tiles):
                            expected_val = float(fc_data.at(lane_idx, swath_idx * tiles + tile_idx))
                            actual_val = c1_grid[lane_idx][swath_idx][tile_idx]
                            self.assertIsNotNone(actual_val)
                            assert actual_val is not None
                            self.assertAlmostEqual(actual_val, expected_val, delta=0.11)

    def test_all_channels_read_starts_and_median_values_are_accurate(self) -> None:
        rm = _load_run_metrics("MiSeqI100")
        imaging = pd.DataFrame(interop.imaging(rm))
        result = extract_flowcell_intensities(rm, "MiSeqI100", imaging)

        assert result is not None
        view_by_id = {v.id: v for v in result.views}
        self.assertIn("cycle_17", view_by_id)
        self.assertIn("cycle_168", view_by_id)

        tid = result.geometry.tile_ids[0][0][0]
        for ch in result.channels:
            col = f"P90/{ch}"
            tile_rows = imaging[(imaging["Lane"] == 1) & (imaging["Tile"] == tid)]
            expected_c17 = round(float(tile_rows.loc[tile_rows["Cycle"] == 17, col].iloc[0]), 1)
            expected_med = round(float(tile_rows[col].median()), 1)
            self.assertEqual(view_by_id["cycle_17"].values[ch][0][0][0], expected_c17)
            self.assertEqual(view_by_id["median"].values[ch][0][0][0], expected_med)

    def test_extract_geometry_returns_none_on_interop_base_exception(self) -> None:
        rm = _load_run_metrics("MiSeq")
        # cycle=0 triggers InterOp's invalid_filter_option (inherits py_interop_run.base_exception)
        self.assertIsNone(extract_flowcell_geometry(rm, cycle=0))

    def test_extract_intensities_ignores_non_positive_cycles_and_truncated_reads(self) -> None:
        rm = _load_run_metrics("NovaSeqX")
        imaging = pd.DataFrame(interop.imaging(rm))
        truncated = imaging[imaging["Cycle"] <= 10].copy()
        zero_row = truncated.iloc[[0]].copy()
        zero_row["Cycle"] = 0
        combined = pd.concat([zero_row, truncated], ignore_index=True)

        result = extract_flowcell_intensities(rm, "NovaSeqX", combined)

        assert result is not None
        self.assertEqual([v.id for v in result.views], ["cycle_1", "median"])

    def test_nullable_pd_na_and_missing_tile_map_to_none(self) -> None:
        rm = _load_run_metrics("MiSeq")
        imaging = pd.DataFrame(interop.imaging(rm))
        imaging["P90/A"] = imaging["P90/A"].astype("Float64")
        mask_na = (imaging["Lane"] == 1) & (imaging["Tile"] == 1101) & (imaging["Cycle"] == 1)
        imaging.loc[mask_na, "P90/A"] = pd.NA
        imaging = imaging[~((imaging["Lane"] == 1) & (imaging["Tile"] == 1102) & (imaging["Cycle"] == 1))]

        result = extract_flowcell_intensities(rm, "MiSeq", imaging)

        assert result is not None
        c1_a = {v.id: v for v in result.views}["cycle_1"].values["A"]
        self.assertIsNone(c1_a[0][0][0])
        self.assertIsNone(c1_a[0][0][1])

    def test_add_imaging_sections_isolates_interop_base_exception(self) -> None:
        class _BrokenRunInfo:
            def flowcell(self) -> Any:
                raise py_interop_plot.invalid_filter_option("simulated interop failure")

            def channels(self) -> list[str]:
                return ["A"]

            def reads(self) -> list[Any]:
                return []

        class _BrokenRunMetrics:
            def run_info(self) -> Any:
                return _BrokenRunInfo()

            def extended_tile_metric_set(self) -> Any:
                raise py_interop_plot.invalid_filter_option("simulated interop failure")

        rm = _load_run_metrics("MiSeq")
        imaging = pd.DataFrame(interop.imaging(rm))
        mod = _RecordingModule()
        # Direct call with broken run_metrics must not raise py_interop_run.base_exception
        add_flowcell_section(mod, _BrokenRunMetrics(), "broken", imaging)
        self.assertEqual(mod.sections, [])

        # _add_imaging_sections must also catch interop base_exception without crashing
        _add_imaging_sections(mod, _BrokenRunMetrics(), "broken")

    def test_zero_intensity_preserved_and_nan_becomes_none(self) -> None:
        rm = _load_run_metrics("MiSeq")
        imaging = pd.DataFrame(interop.imaging(rm))
        # Set tile 1101 at cycle 1 to 0.0 (dead/bubble tile) and tile 1102 to NaN (missing)
        mask_dead = (imaging["Lane"] == 1) & (imaging["Tile"] == 1101) & (imaging["Cycle"] == 1)
        mask_nan = (imaging["Lane"] == 1) & (imaging["Tile"] == 1102) & (imaging["Cycle"] == 1)
        imaging.loc[mask_dead, "P90/A"] = 0.0
        imaging.loc[mask_nan, "P90/A"] = np.nan

        result = extract_flowcell_intensities(rm, "MiSeq", imaging)

        assert result is not None
        c1_a = {v.id: v for v in result.views}["cycle_1"].values["A"]
        self.assertEqual(result.geometry.tile_ids[0][0][0], 1101)
        self.assertEqual(result.geometry.tile_ids[0][0][1], 1102)
        self.assertEqual(c1_a[0][0][0], 0.0)
        self.assertIsNone(c1_a[0][0][1])

    def test_empty_or_missing_p90_columns_returns_none(self) -> None:
        rm = _load_run_metrics("MiSeq")
        self.assertIsNone(extract_flowcell_intensities(rm, "MiSeq", pd.DataFrame()))
        self.assertIsNone(
            extract_flowcell_intensities(rm, "MiSeq", pd.DataFrame({"Lane": [1], "Tile": [1101], "Cycle": [1]}))
        )

    def test_novaseq6000_payload_size_bounded(self) -> None:
        rm = _load_run_metrics("NovaSeq6000")
        imaging = pd.DataFrame(interop.imaging(rm))
        result = extract_flowcell_intensities(rm, "NovaSeq6000", imaging)

        assert result is not None
        raw = serialize_flowcell_payload(result)
        self.assertLess(len(raw.encode("utf-8")), 300_000)

        parsed = json.loads(raw)
        self.assertEqual(parsed["geometry"]["lanes"], 4)
        self.assertEqual(len(parsed["views"]), 3)
        self.assertEqual(parsed["channels"], ["RED", "GREEN"])

    def test_serialize_payload_escapes_html_script_breakers(self) -> None:
        geom = FlowcellGeometry(lanes=1, surfaces=1, swaths_per_surface=1, tiles_per_swath=1, tile_ids=[[[1101]]])
        data = FlowcellIntensityData(
            run_name="run</script><!--&>",
            instrument="inst",
            geometry=geom,
            channels=["ch</script>"],
            views=[IntensityView(id="cycle_1", label="Cycle 1", values={"ch</script>": [[[42.0]]]})],
        )

        raw = serialize_flowcell_payload(data)

        self.assertNotIn("</script>", raw)
        self.assertNotIn("<!--", raw)
        self.assertNotIn("<", raw)
        self.assertNotIn(">", raw)
        parsed = json.loads(raw)
        self.assertEqual(parsed["run_name"], "run</script><!--&>")
        self.assertEqual(parsed["channels"], ["ch</script>"])


class _RecordingModule:
    """Minimal recorder matching BaseMultiqcModule.add_section for unit testing."""

    def __init__(self, custom_anchor: str | None = None) -> None:
        self.sections: list[dict[str, Any]] = []
        self.mod_cust_config: dict[str, Any] | None = {"anchor": custom_anchor} if custom_anchor else {}

    def add_section(self, **kwargs: Any) -> None:
        self.sections.append(kwargs)


class TestFlowcellRenderer(unittest.TestCase):
    def test_render_html_escapes_script_injection_and_attributes(self) -> None:
        geom = FlowcellGeometry(
            lanes=1, surfaces=2, swaths_per_surface=1, tiles_per_swath=1, tile_ids=[[[1101], [2101]]]
        )
        data = FlowcellIntensityData(
            run_name='run"><script>alert(1)</script>',
            instrument="inst",
            geometry=geom,
            channels=['blue"</option><script>'],
            views=[
                IntensityView(
                    id="cycle_1",
                    label="Cycle 1 <Read 1>",
                    values={'blue"</option><script>': [[[300.0], [310.0]]]},
                )
            ],
        )

        malicious_wid = 'sav-flowcell"</script><script>alert(2)</script>'
        html_out = render_flowcell_html(data, widget_id=malicious_wid)

        self.assertNotIn("<script>alert(1)</script>", html_out)
        self.assertNotIn("<script>alert(2)</script>", html_out)
        self.assertNotIn('blue"</option><script>', html_out)
        self.assertIn('title: { text: "Intensity (" + escapeHtml(channel) + ")"', html_out)

        safe_html = render_flowcell_html(data, widget_id="sav-flowcell-test")
        match = re.search(
            r'<script type="application/json" id="sav-flowcell-test-data">(.*?)</script>',
            safe_html,
            flags=re.DOTALL,
        )
        self.assertIsNotNone(match)
        assert match is not None
        parsed = json.loads(match.group(1))
        self.assertEqual(parsed["channels"], ['blue"</option><script>'])

    def test_hovertemplate_uses_unicode_middot_not_html_entity(self) -> None:
        rm = _load_run_metrics("MiSeq")
        data = extract_flowcell_intensities(rm, "MiSeq", pd.DataFrame(interop.imaging(rm)))
        assert data is not None
        html_out = render_flowcell_html(data, widget_id="sav-flowcell-miseq")

        self.assertNotIn("&middot;", html_out)
        self.assertIn("·", html_out)

    def test_fix_scale_handles_constant_view_and_invalid_bounds(self) -> None:
        rm = _load_run_metrics("MiSeq")
        data = extract_flowcell_intensities(rm, "MiSeq", pd.DataFrame(interop.imaging(rm)))
        assert data is not None
        html_out = render_flowcell_html(data, widget_id="sav-flowcell-miseq")

        self.assertIn("is-invalid", html_out)
        widen_idx = html_out.index("if (zmax - zmin < 0.1)")
        min_assign_idx = html_out.index("minEl.value = zmin.toFixed(1)")
        self.assertLess(widen_idx, min_assign_idx)

    def test_short_flowcell_uses_integer_yaxis_dtick(self) -> None:
        rm = _load_run_metrics("MiSeqI100")
        data = extract_flowcell_intensities(rm, "MiSeqI100", pd.DataFrame(interop.imaging(rm)))
        assert data is not None
        html_out = render_flowcell_html(data, widget_id="sav-flowcell-miseqi100")

        self.assertIn("dtick:", html_out)

    def test_second_run_section_name_escapes_html_and_custom_anchor_isolates_instances(self) -> None:
        rm = _load_run_metrics("MiSeq")
        imaging = pd.DataFrame(interop.imaging(rm))
        mod1 = _RecordingModule(custom_anchor="sav_a")
        mod2 = _RecordingModule(custom_anchor="sav_b")

        add_flowcell_section(mod1, rm, "run1", imaging)
        add_flowcell_section(mod1, rm, "run<img src=x>", imaging)
        add_flowcell_section(mod2, rm, "run1", imaging)

        self.assertNotIn("<img", mod1.sections[1]["name"])
        self.assertIn("&lt;img", mod1.sections[1]["name"])

        id1 = re.search(r'id="(sav-flowcell-[^"]+)-plot"', mod1.sections[0]["content"])
        id2 = re.search(r'id="(sav-flowcell-[^"]+)-plot"', mod2.sections[0]["content"])
        assert id1 is not None and id2 is not None
        self.assertNotEqual(id1.group(1), id2.group(1))

    def test_trailing_underscore_run_name_produces_clean_anchor_and_handles_none_cust_config(self) -> None:
        rm = _load_run_metrics("MiSeq")
        imaging = pd.DataFrame(interop.imaging(rm))
        mod = _RecordingModule()
        mod.mod_cust_config = None

        add_flowcell_section(mod, rm, "run_1", imaging, total_runs=2)
        add_flowcell_section(mod, rm, "run_2_", imaging, total_runs=2)

        self.assertEqual(mod.sections[0]["name"], "Flowcell Tile Intensities (run_1)")
        self.assertEqual(mod.sections[0]["anchor"], "sav-flowcell-intensities-1-run_1")
        self.assertFalse(mod.sections[1]["anchor"].endswith("_"))

    def test_nullable_cycle_dtype_with_na_does_not_raise(self) -> None:
        rm = _load_run_metrics("MiSeq")
        imaging = pd.DataFrame(interop.imaging(rm))
        imaging["Cycle"] = imaging["Cycle"].astype("Int64")
        imaging.loc[imaging.index[0], "Cycle"] = pd.NA

        result = extract_flowcell_intensities(rm, "MiSeq", imaging)
        self.assertIsNotNone(result)

    def test_median_view_excludes_non_positive_cycles(self) -> None:
        rm = _load_run_metrics("MiSeq")
        imaging = pd.DataFrame(interop.imaging(rm))
        base = extract_flowcell_intensities(rm, "MiSeq", imaging)
        assert base is not None
        base_med = {v.id: v for v in base.views}["median"].values["A"][0][0][0]

        bad_row = imaging[(imaging["Lane"] == 1) & (imaging["Tile"] == 1101) & (imaging["Cycle"] == 1)].copy()
        bad_row["Cycle"] = 0
        bad_row["P90/A"] = 999_999.0
        corrupted = pd.concat([bad_row] * 500 + [imaging], ignore_index=True)

        filtered = extract_flowcell_intensities(rm, "MiSeq", corrupted)
        assert filtered is not None
        filtered_med = {v.id: v for v in filtered.views}["median"].values["A"][0][0][0]
        self.assertEqual(filtered_med, base_med)

    def test_single_surface_hides_bottom_surface_option(self) -> None:
        rm_single = _load_run_metrics("MiSeqI100")
        data_single = extract_flowcell_intensities(rm_single, "MiSeqI100", pd.DataFrame(interop.imaging(rm_single)))
        assert data_single is not None
        html_single = render_flowcell_html(data_single, widget_id="sav-flowcell-miseqi100")

        self.assertNotIn('id="sav-flowcell-miseqi100-surface"', html_single)
        self.assertNotIn('<option value="bottom">', html_single)
        self.assertNotIn('<option value="both"', html_single)

        rm_dual = _load_run_metrics("NovaSeqX")
        data_dual = extract_flowcell_intensities(rm_dual, "NovaSeqX", pd.DataFrame(interop.imaging(rm_dual)))
        assert data_dual is not None
        html_dual = render_flowcell_html(data_dual, widget_id="sav-flowcell-novaseqx")

        self.assertIn('id="sav-flowcell-novaseqx-surface"', html_dual)
        self.assertIn("Both Surfaces", html_dual)
        self.assertIn("Top Surface", html_dual)
        self.assertIn("Bottom Surface", html_dual)

    def test_render_html_includes_controls_and_plotly_hook(self) -> None:
        rm = _load_run_metrics("MiSeq")
        data = extract_flowcell_intensities(rm, "MiSeq", pd.DataFrame(interop.imaging(rm)))
        assert data is not None
        html_out = render_flowcell_html(data, widget_id="sav-flowcell-miseq")

        for token in (
            'id="sav-flowcell-miseq-channel"',
            'id="sav-flowcell-miseq-view"',
            'id="sav-flowcell-miseq-fix-scale"',
            'id="sav-flowcell-miseq-min"',
            'id="sav-flowcell-miseq-max"',
            'id="sav-flowcell-miseq-plot"',
            "Plotly.react",
            "hoverongaps",
            "data-bs-theme",
        ):
            self.assertIn(token, html_out)

    def test_add_flowcell_section_multi_run_unique_ids(self) -> None:
        rm = _load_run_metrics("MiSeq")
        imaging = pd.DataFrame(interop.imaging(rm))
        mod = _RecordingModule()

        add_flowcell_section(mod, rm, "run/a", imaging)
        add_flowcell_section(mod, rm, "run_a", imaging)

        self.assertEqual(len(mod.sections), 2)
        anchors = [s["anchor"] for s in mod.sections]
        self.assertEqual(len(set(anchors)), 2)

        ids = [re.search(r'id="(sav-flowcell-[^"]+)-plot"', s["content"]) for s in mod.sections]
        self.assertTrue(all(m is not None for m in ids))
        widget_ids = [m.group(1) for m in ids if m is not None]
        self.assertEqual(len(set(widget_ids)), 2)


class TestFlowcellMultiQCIntegration(unittest.TestCase):
    def test_multiqc_strict_report_contains_flowcell_section(self) -> None:
        for dataset in ("NovaSeqX", "MiSeqI100"):
            with self.subTest(dataset=dataset), tempfile.TemporaryDirectory() as tmpdir:
                proc = subprocess.run(
                    [
                        sys.executable,
                        "-m",
                        "multiqc",
                        "--strict",
                        "--no-version-check",
                        "-m",
                        "SAV",
                        str(TEST_DATA_DIR / dataset),
                        "-o",
                        tmpdir,
                    ],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(proc.returncode, 0, msg=proc.stderr)
                report_html = (Path(tmpdir) / "multiqc_report.html").read_text(encoding="utf-8")
                self.assertIn("Flowcell Tile Intensities", report_html)
                self.assertIn('class="sav-flowcell-widget"', report_html)
                self.assertIn("sav-flowcell-1-", report_html)


if __name__ == "__main__":
    unittest.main()
