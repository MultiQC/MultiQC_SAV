"""
InterOp-based visualizations for the SAV module.

This module parses Illumina InterOp binary files and generates summary tables,
Q-score plots, imaging charts, and flowcell tile intensity maps.
"""

import html
import logging
import math
import os
from typing import Any

import interop
import numpy as np
import pandas as pd
from interop import py_interop_plot, py_interop_run, py_interop_summary
from multiqc import config
from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound
from multiqc.plots import bargraph, heatmap, linegraph, table
from multiqc.plots.table_object import ColumnDict, ValueT
from multiqc.types import ColumnKey, LoadedFileDict, SampleName
from multiqc.utils import mqc_colour

from .flowcell import _json_for_script, _sanitize_slug, add_flowcell_section

log = logging.getLogger(__name__)

# Load only the InterOp metric files required by SAV summaries, Q-score plots, and tile maps
VALID_METRIC_GROUPS: list[str] = [
    "Error",
    "Extraction",
    "Q",
    "Tile",
    "QByLane",
    "QCollapsed",
    "EmpiricalPhasing",
    "ExtendedTile",
]

_CHANNEL_COLORS: dict[str, str] = {
    "red": "#d62728",
    "green": "#2ca02c",
    "blue": "#1f77b4",
    "a": "#d62728",
    "c": "#2ca02c",
    "g": "#1f77b4",
    "t": "#222222",
}


def _get_summary_headers() -> dict[str, ColumnDict]:
    """Build summary table header definitions using current MultiQC config settings."""
    base_mult = config.base_count_multiplier
    read_mult = config.read_count_multiplier
    return {
        "Error Rate": {
            "title": "Error Rate (%)",
            "description": "The calculated error rate, as determined by a PhiX spike-in",
            "min": 0,
            "max": 100,
            "suffix": "%",
            "format": "{:,.2f}",
            "scale": "OrRd",
        },
        "Error Rate 35": {
            "title": "Error Rate 35 (%)",
            "description": "The calculated error rate for cycles 1-35.",
            "min": 0,
            "max": 100,
            "suffix": "%",
            "format": "{:,.2f}",
            "scale": "OrRd",
            "hidden": True,
        },
        "Error Rate 50": {
            "title": "Error Rate 50 (%)",
            "description": "The calculated error rate for cycles 1-50.",
            "min": 0,
            "max": 100,
            "suffix": "%",
            "format": "{:,.2f}",
            "scale": "OrRd",
            "hidden": True,
        },
        "Error Rate 75": {
            "title": "Error Rate 75 (%)",
            "description": "The calculated error rate for cycles 1-75.",
            "min": 0,
            "max": 100,
            "suffix": "%",
            "format": "{:,.2f}",
            "scale": "OrRd",
            "hidden": True,
        },
        "Error Rate 100": {
            "title": "Error Rate 100 (%)",
            "description": "The calculated error rate for cycles 1-100.",
            "min": 0,
            "max": 100,
            "suffix": "%",
            "format": "{:,.2f}",
            "scale": "OrRd",
            "hidden": True,
        },
        "First Cycle Intensity": {
            "title": "Intensity Cycle 1",
            "description": "The average intensity measured at the first cycle",
            "scale": "Blues",
        },
        "% Aligned": {
            "title": "Aligned (%)",
            "description": "Percentage of reads that aligned to the PhiX genome",
            "suffix": "%",
            "min": 0,
            "max": 100,
            "format": "{:,.2f}",
            "scale": "RdYlGn",
        },
        "% >= Q30": {
            "title": "% >= Q30",
            "description": "Percentage of reads with quality phred score of 30 or above",
            "min": 0,
            "max": 100,
            "suffix": "%",
            "format": "{:,.2f}",
            "scale": "RdYlGn",
        },
        "% Occupancy Proxy": {
            "title": "Occupancy Proxy (%)",
            "suffix": "%",
            "format": "{:,.2f}",
            "scale": "Blues",
        },
        "% Occupied": {
            "title": "Occupied (%)",
            "description": "The percentage of nanowells occupied by clusters, +/- 1 standard deviation.",
            "suffix": "%",
            "format": "{:,.2f}",
            "scale": "Blues",
        },
        "Projected Yield G": {
            "title": f"Projected Yield ({config.base_count_prefix})",
            "description": f"The expected number of bases sequenced ({config.base_count_desc} base pairs over all usable cycles)",
            "shared_key": "base_count",
            "modify": lambda x: (float(x) * 1_000_000_000.0) * base_mult,
            "scale": "Greens",
            "hidden": True,
        },
        "Yield G": {
            "title": f"Yield ({config.base_count_prefix})",
            "description": f"The number of bases sequenced ({config.base_count_desc} base pairs over all usable cycles)",
            "shared_key": "base_count",
            "modify": lambda x: (float(x) * 1_000_000_000.0) * base_mult,
            "scale": "Greens",
        },
        "Cluster Count": {
            "title": f"Clusters ({config.read_count_prefix})",
            "description": f"Number of clusters ({config.read_count_desc})",
            "shared_key": "cluster_count",
            "modify": lambda x: float(x) * read_mult,
            "scale": "Blues",
        },
        "Cluster Count Pf": {
            "title": f"Clusters PF ({config.read_count_prefix})",
            "description": f"Number of clusters passing filter ({config.read_count_desc})",
            "shared_key": "cluster_count",
            "modify": lambda x: float(x) * read_mult,
            "scale": "Blues",
        },
        "% Pf": {
            "title": "Reads PF (%)",
            "description": "Percentage of clusters passing filter",
            "min": 0,
            "max": 100,
            "suffix": "%",
            "format": "{:,.2f}",
            "scale": "RdYlGn",
        },
        "Density": {
            "title": "Density (K/mm2)",
            "description": "The density of clusters (in thousands per mm2) detected by image analysis.",
            "modify": lambda x: float(x) / 1000.0,
            "scale": "Purples",
            "hidden": True,
        },
        "Density Pf": {
            "title": "Density PF (K/mm2)",
            "description": "The density of clusters PF (in thousands per mm2) detected by image analysis.",
            "modify": lambda x: float(x) / 1000.0,
            "scale": "Purples",
            "hidden": True,
        },
        "Phasing": {
            "title": "Phasing",
            "description": "The value used by RTA for the percentage of molecules in a cluster for which sequencing falls behind (phasing) the current cycle within a read.",
            "scale": "OrRd",
        },
        "Phasing Offset": {
            "title": "Phasing Offset",
            "description": "The best-fit offset of the phasing corrections, calculated from the entire read.",
            "scale": "Greys",
            "hidden": True,
        },
        "Phasing Slope": {
            "title": "Phasing Slope",
            "description": "The best-fit slope of the phasing corrections, calculated from the entire read.",
            "scale": "Greys",
            "hidden": True,
        },
        "Prephasing": {
            "title": "Prephasing",
            "description": "The value used by RTA for the percentage of molecules in a cluster for which sequencing jumps ahead (prephasing) the current cycle within a read.",
            "scale": "OrRd",
        },
        "Prephasing Offset": {
            "title": "Prephasing Offset",
            "description": "The best-fit offset of the prephasing corrections, calculated from the entire read.",
            "scale": "Greys",
            "hidden": True,
        },
        "Prephasing Slope": {
            "title": "Prephasing Slope",
            "description": "The best-fit slope of the prephasing corrections, calculated from the entire read.",
            "scale": "Greys",
            "hidden": True,
        },
        "Reads": {
            "title": f"{config.read_count_prefix} Reads",
            "description": f"The number of reads ({config.read_count_desc})",
            "shared_key": "read_count",
            "modify": lambda x: float(x) * read_mult,
            "scale": "Blues",
        },
        "Reads Pf": {
            "title": f"{config.read_count_prefix} PF Reads",
            "description": f"The number of passing filter reads ({config.read_count_desc})",
            "shared_key": "read_count",
            "modify": lambda x: float(x) * read_mult,
            "scale": "Blues",
        },
        "Tile Count": {
            "title": "Tiles",
            "description": "The number of tiles per lane.",
            "scale": "Greys",
            "hidden": True,
        },
    }


def _extract_summary_row(summary_obj: Any, column_map: dict[str, tuple[str, Any]], run_info: Any) -> dict[str, float]:
    """Extract finite numeric columns from an InterOp summary object."""
    row: dict[str, float] = {}
    for column, (method_name, subcols) in column_map.items():
        if callable(subcols):
            subcols = subcols(run_info)
        val = getattr(summary_obj, method_name)()
        if hasattr(val, "mean"):
            val = val.mean()
        if len(subcols) > 1:
            for sub_name, sub_val in zip(subcols, val):
                fval = float(sub_val)
                if math.isfinite(fval):
                    row[sub_name] = fval
        else:
            fval = float(val)
            if math.isfinite(fval):
                row[column] = fval
    return row


def _summarize_run(run_metrics: Any) -> tuple[dict[str, dict[str, Any]], dict[str, dict[str, Any]], dict[str, float]]:
    """Run InterOp summarization once and return (read_data, lane_data, total_data)."""
    if run_metrics.empty():
        return {}, {}, {}

    run_summary = py_interop_summary.run_summary()
    py_interop_summary.summarize_run_metrics(run_metrics, run_summary, False, False)
    run_info = run_metrics.run_info()

    read_col_map = interop.summary_columns("Read", ret_dict=True)
    lane_col_map = interop.summary_columns("Lane", ret_dict=True)
    total_col_map = interop.summary_columns("Total", ret_dict=True)
    nonindex_col_map = interop.summary_columns("NonIndex", ret_dict=True)

    read_data: dict[str, dict[str, Any]] = {}
    lane_data: dict[str, dict[str, Any]] = {}

    for read_idx in range(run_summary.size()):
        read_summary = run_summary.at(read_idx)
        read_info = read_summary.read()
        read_num = int(read_info.number())
        is_index = bool(read_info.is_index())
        read_label = f"Read {read_num} (I)" if is_index else f"Read {read_num}"

        read_row = _extract_summary_row(read_summary.summary(), read_col_map, run_info)
        if read_row:
            read_data[read_label] = read_row

        for lane_idx in range(read_summary.size()):
            lane_summary = read_summary.at(lane_idx)
            lane_num = int(lane_summary.lane())
            lane_row = _extract_summary_row(lane_summary, lane_col_map, run_info)
            if lane_row:
                lane_row["Lane"] = lane_num
                lane_row["IsIndex"] = is_index
                lane_data[f"Lane {lane_num} - {read_label}"] = lane_row

    nonindex_row = _extract_summary_row(run_summary.nonindex_summary(), nonindex_col_map, run_info)
    if nonindex_row:
        read_data["Non-Indexed"] = nonindex_row

    total_data = _extract_summary_row(run_summary.total_summary(), total_col_map, run_info)
    if total_data:
        read_data["Total"] = dict(total_data)
        clusters = total_data.get("Cluster Count")
        clusters_pf = total_data.get("Cluster Count Pf")
        if clusters and clusters > 0 and clusters_pf is not None:
            total_data["% Pf"] = 100.0 * clusters_pf / clusters

    return read_data, lane_data, total_data


def _scope_section(
    *,
    run_name: str,
    run_idx: int,
    total_runs: int,
    base_name: str,
    base_anchor: str,
    base_id: str,
    base_title: str,
) -> tuple[str, str, str, str]:
    """Return unique (name, anchor, plot_id, title) scoped per run when multiple runs exist."""
    if total_runs <= 1 and run_idx == 1:
        return base_name, base_anchor, base_id, base_title
    slug = _sanitize_slug(run_name, "run")
    suffix = f"-{run_idx}-{slug}"
    escaped_run = html.escape(run_name)
    return (
        f"{base_name} ({escaped_run})",
        f"{base_anchor}{suffix}",
        f"{base_id}{suffix}",
        f"{base_title} ({run_name})",
    )


def _clusters_lane_plot(lane_data: dict[str, dict[str, Any]], *, plot_id: str, title: str) -> Any:
    """Generate stacked bar plot of total Clusters and non-index Reads per lane."""
    cluster_data: dict[str, dict[str, float]] = {}
    read_data: dict[str, dict[str, float]] = {}
    has_non_index = any(not row.get("IsIndex", False) for row in lane_data.values() if row.get("Lane") is not None)

    for value in lane_data.values():
        lane = value.get("Lane")
        if lane is None:
            continue
        lane_key = f"Lane {int(lane)}"

        # In InterOp Lane summaries, `Reads` / `Reads Pf` equal total lane clusters / PF clusters
        # repeated on every read row; `Cluster Count` is the per-tile average.
        lane_clusters = value.get("Reads")
        lane_clusters_pf = value.get("Reads Pf")
        if lane_clusters is None or lane_clusters_pf is None:
            continue
        if not (math.isfinite(float(lane_clusters)) and math.isfinite(float(lane_clusters_pf))):
            continue

        total_val = float(lane_clusters)
        pf_val = float(lane_clusters_pf)
        diff_val = max(0.0, total_val - pf_val)

        if lane_key not in cluster_data:
            cluster_data[lane_key] = {
                "clusters_pf": pf_val,
                "clusters_diff": diff_val,
            }

        is_index = bool(value.get("IsIndex", False))
        if not has_non_index or not is_index:
            if lane_key not in read_data:
                read_data[lane_key] = {"reads_pf": pf_val, "reads_diff": diff_val}
            else:
                read_data[lane_key]["reads_pf"] += pf_val
                read_data[lane_key]["reads_diff"] += diff_val

    if not cluster_data:
        return None

    cats = [
        {"clusters_pf": {"name": "Clusters PF"}, "clusters_diff": {"name": "Clusters not PF"}},
        {"reads_pf": {"name": "Reads PF"}, "reads_diff": {"name": "Reads not PF"}},
    ]

    return bargraph.plot(
        [cluster_data, read_data],
        cats,
        pconfig={
            "id": plot_id,
            "title": title,
            "data_labels": ["Clusters", "Reads"],
            "ylab": "Count",
        },
    )


def _build_qscore_heatmap_data(run_metrics: Any) -> tuple[list[list[float]], list[int], list[int]] | None:
    """Extract (matrix[qscore][cycle], x_cycles, y_qscores) oriented with Q-max at top."""
    options = py_interop_plot.filter_options(run_metrics.run_info().flowcell().naming_method())
    rows = int(py_interop_plot.count_rows_for_heatmap(run_metrics))
    cols = int(py_interop_plot.count_columns_for_heatmap(run_metrics))
    if rows <= 0 or cols <= 0:
        return None

    # InterOp fills data_buffer as (rows=cycles, cols=qscores)
    data_buffer = np.zeros((rows, cols), dtype=np.float32)
    heatmap_data = py_interop_plot.heatmap_data()
    try:
        py_interop_plot.plot_qscore_heatmap(run_metrics, options, heatmap_data, data_buffer.ravel())
    except py_interop_run.base_exception as e:
        log.debug("Could not generate Q-score heatmap: %s", e)
        return None

    # Transpose to (qscores, cycles) and reverse rows so highest Q-score sits at top
    matrix = data_buffer.T[::-1].tolist()
    x_cats = list(range(1, rows + 1))
    y_cats = list(range(cols, 0, -1))
    return matrix, x_cats, y_cats


def _build_qscore_histogram_data(run_metrics: Any) -> tuple[dict[str, dict[int, float]], str] | None:
    """Extract Q-score histogram series and InterOp's Y-axis unit label."""
    bar_data = py_interop_plot.bar_plot_data()
    options = py_interop_plot.filter_options(run_metrics.run_info().flowcell().naming_method())
    try:
        py_interop_plot.plot_qscore_histogram(run_metrics, options, bar_data)
    except py_interop_run.base_exception as e:
        log.debug("Could not generate Q-score histogram: %s", e)
        return None

    series_map: dict[str, dict[int, float]] = {}
    for i in range(bar_data.size()):
        series = bar_data.at(i)
        bins = sorted(
            (int(round(series.at(j).x())), max(1, int(round(series.at(j).width()))), float(series.at(j).y()))
            for j in range(series.size())
            if math.isfinite(float(series.at(j).y()))
        )
        if not bins:
            continue

        hist: dict[int, float] = {}
        for idx, (start, width, count) in enumerate(bins):
            end = start + width
            if idx + 1 < len(bins):
                end = min(end, bins[idx + 1][0])
            end = max(end, start + 1)
            for q in range(start, end):
                hist[q] = count

        if hist:
            label = str(series.title() or bar_data.title() or f"Series {i + 1}")
            series_map[label] = hist

    if not series_map:
        return None

    y_label = str(bar_data.y_axis().label() or "Bases")
    return series_map, y_label


def _extract_intensity_by_cycle(run_metrics: Any) -> tuple[dict[str, dict[int, float]], dict[str, str]]:
    """Extract per-cycle median P90 intensity and channel colors via InterOp plot_by_cycle."""
    options = py_interop_plot.filter_options(run_metrics.run_info().flowcell().naming_method())
    candle_data = py_interop_plot.candle_stick_plot_data()
    py_interop_plot.plot_by_cycle(run_metrics, "Intensity", options, candle_data)

    series_data: dict[str, dict[int, float]] = {}
    colors: dict[str, str] = {}
    for i in range(candle_data.size()):
        series = candle_data.at(i)
        name = str(series.title() or f"Channel {i + 1}")
        points: dict[int, float] = {}
        for j in range(series.size()):
            pt = series.at(j)
            val = float(pt.p50())
            if math.isfinite(val):
                points[int(round(pt.x()))] = round(val, 2)
        if points:
            series_data[name] = points
            colors[name] = _CHANNEL_COLORS.get(name.lower(), str(series.color() or "#1f77b4").lower())

    return series_data, colors


def _extract_occ_vs_pf(run_metrics: Any) -> dict[str, list[dict[str, float | int]]]:
    """Extract per-tile (% Occupied, % Pass Filter) directly from tile and extended-tile metrics."""
    ext_metrics = run_metrics.extended_tile_metric_set()
    if ext_metrics.size() == 0:
        return {}

    tile_metrics = run_metrics.tile_metric_set()
    by_lane: dict[int, list[dict[str, float | int]]] = {}
    for i in range(ext_metrics.size()):
        em = ext_metrics.at(i)
        lane = int(em.lane())
        tile = int(em.tile())
        if not tile_metrics.has_metric(lane, tile):
            continue
        occ = float(em.percent_occupied())
        pf = float(tile_metrics.get_metric(lane, tile).percent_pf())
        if math.isfinite(occ) and math.isfinite(pf):
            by_lane.setdefault(lane, []).append({"x": round(occ, 2), "y": round(pf, 2), "tile": tile})

    return {f"Lane {lane}": by_lane[lane] for lane in sorted(by_lane)}


def _render_occ_vs_pf_html(occ_pf_by_lane: dict[str, list[dict[str, float | int]]], widget_id: str) -> str:
    """Render a 1-trace-per-lane interactive Plotly scatter plot (avoids MultiQC 1-trace-per-point blowup)."""
    palette = mqc_colour.mqc_colour_scale().get_colours("Dark2")
    lanes_payload = [
        {
            "name": lane_name,
            "color": palette[idx % len(palette)],
            "x": [pt["x"] for pt in pts],
            "y": [pt["y"] for pt in pts],
            "tiles": [pt["tile"] for pt in pts],
        }
        for idx, (lane_name, pts) in enumerate(occ_pf_by_lane.items())
    ]

    wid = html.escape(widget_id, quote=True)
    payload_json = _json_for_script({"lanes": lanes_payload})
    widget_id_js = _json_for_script(widget_id)
    return f"""<div class="sav-occ-pf-widget" id="{wid}-container">
  <div id="{wid}-plot" style="width: 100%;"></div>
  <script type="application/json" id="{wid}-data">{payload_json}</script>
  <script type="text/javascript">
  (function () {{
    var wid = {widget_id_js};
    function init() {{
      var dataEl = document.getElementById(wid + "-data");
      var plotEl = document.getElementById(wid + "-plot");
      if (!dataEl || !plotEl || plotEl.dataset.savOccPfInit === "1") return;
      plotEl.dataset.savOccPfInit = "1";
      if (typeof window.Plotly === "undefined") {{
        plotEl.textContent = "Interactive % PF vs % Occupied plot requires Plotly.js.";
        return;
      }}
      var payload = JSON.parse(dataEl.textContent || "{{}}");

      function render() {{
        var isDark = document.documentElement.getAttribute("data-bs-theme") === "dark";
        var fg = isDark ? "#dee2e6" : "#212529";
        var grid = isDark ? "rgba(255,255,255,0.12)" : "rgba(0,0,0,0.1)";

        var traces = payload.lanes.map(function (lane) {{
          return {{
            type: "scatter",
            mode: "markers",
            name: lane.name,
            x: lane.x,
            y: lane.y,
            customdata: lane.tiles,
            marker: {{ color: lane.color, size: 5, opacity: 0.75 }},
            hovertemplate:
              lane.name + " · Tile %{{customdata}}<br>" +
              "% Occupied: %{{x:.2f}}%<br>" +
              "% Passing Filter: %{{y:.2f}}%<extra></extra>"
          }};
        }});

        var layout = {{
          height: 460,
          margin: {{ t: 24, r: 24, b: 56, l: 64 }},
          paper_bgcolor: "rgba(0,0,0,0)",
          plot_bgcolor: "rgba(0,0,0,0)",
          font: {{ color: fg }},
          hovermode: "closest",
          legend: {{ orientation: "h", y: 1.08, x: 0 }},
          xaxis: {{
            title: {{ text: "% Occupied", font: {{ color: fg }} }},
            range: [0, 100],
            gridcolor: grid,
            zerolinecolor: grid
          }},
          yaxis: {{
            title: {{ text: "% Passing Filter", font: {{ color: fg }} }},
            range: [0, 100],
            gridcolor: grid,
            zerolinecolor: grid
          }}
        }};

        window.Plotly.react(plotEl, traces, layout, {{
          responsive: true,
          displayModeBar: "hover",
          modeBarButtonsToRemove: ["select2d", "lasso2d", "autoScale2d"]
        }});
      }}

      if (typeof MutationObserver !== "undefined") {{
        new MutationObserver(render).observe(document.documentElement, {{
          attributes: true,
          attributeFilter: ["data-bs-theme"]
        }});
      }}
      render();
    }}

    if (document.readyState === "loading") {{
      document.addEventListener("DOMContentLoaded", init);
    }} else {{
      init();
    }}
  }})();
  </script>
</div>
"""


class SAVModule(BaseMultiqcModule):
    """
    SAV (Sequencing Analysis Viewer) module for Illumina InterOp metrics.

    Parses InterOp binary files from Illumina sequencing runs and generates
    quality metrics similar to Illumina's SAV application.
    """

    def __init__(self) -> None:
        super().__init__(
            name="SAV",
            anchor="sav",
            href="https://github.com/Illumina/interop",
            info="Parses Illumina InterOp binary files for sequencing run metrics.",
        )

        # Discover sequencing run directories containing RunInfo.xml and InterOp/*.bin
        run_dirs: dict[str, str] = {}
        run_sources: dict[str, LoadedFileDict[Any]] = {}
        for f in self.find_log_files("SAV/RunInfo", filecontents=False):
            run_dir = f["root"]
            interop_dir = os.path.join(run_dir, "InterOp")
            if not os.path.isdir(interop_dir):
                log.debug("No InterOp directory found in %s", run_dir)
                continue

            if not any(entry.name.endswith(".bin") for entry in os.scandir(interop_dir) if entry.is_file()):
                log.debug("No InterOp .bin files found in %s", interop_dir)
                continue

            raw_name = os.path.basename(os.path.abspath(run_dir)) or f["s_name"]
            run_name = self.clean_s_name(raw_name, f)
            if run_name in run_dirs:
                log.debug("Duplicate run name found! Overwriting: %s", run_name)

            run_dirs[run_name] = run_dir
            run_sources[run_name] = f

        run_dirs = self.ignore_samples(run_dirs)
        if not run_dirs:
            raise ModuleNoSamplesFound

        self.sav_data: dict[SampleName | str, dict[ColumnKey | str, ValueT]] = {}
        total_runs = len(run_dirs)
        log.info(f"Found {total_runs} sequencing run(s)")

        loaded_runs = 0
        for run_idx, (run_name, run_dir) in enumerate(run_dirs.items(), start=1):
            log.info(f"Loading InterOp metrics from {run_dir}")
            try:
                run_metrics = interop.read(
                    run=run_dir,
                    valid_to_load=VALID_METRIC_GROUPS,
                    finalize=True,
                )
            except (OSError, py_interop_run.base_exception) as e:
                log.warning(f"Failed to load InterOp metrics from {run_dir}: {e}")
                continue

            loaded_runs += 1
            self.add_data_source(run_sources[run_name], s_name=run_name)
            self.add_software_version(None, sample=run_name)

            total_data = _add_summary_sections(self, run_metrics, run_name, run_idx, total_runs)
            _add_qscore_sections(self, run_metrics, run_name, run_idx, total_runs)
            _add_imaging_sections(self, run_metrics, run_name, run_idx, total_runs)
            _store_summary_data(self, total_data, run_name)

        if loaded_runs == 0:
            raise ModuleNoSamplesFound

        _add_general_stats(self)
        if self.sav_data:
            self.write_data_file(self.sav_data, "multiqc_sav")


def _add_summary_sections(
    module: SAVModule,
    run_metrics: Any,
    run_name: str,
    run_idx: int,
    total_runs: int,
) -> dict[str, float]:
    """Add read summary table, lane summary table, and clusters/reads per lane plot."""
    log.info(f"Gathering summary metrics for {run_name}")
    try:
        read_data, lane_data, total_data = _summarize_run(run_metrics)
    except (ValueError, TypeError, KeyError, py_interop_run.base_exception) as e:
        log.debug("Could not summarize run %s: %s", run_name, e)
        return {}

    all_headers = _get_summary_headers()

    if read_data:
        read_headers = {h: all_headers[h] for h in interop.summary_columns(level="Read") if h in all_headers}
        name, anchor, plot_id, title = _scope_section(
            run_name=run_name,
            run_idx=run_idx,
            total_runs=total_runs,
            base_name="Summary Read Metrics",
            base_anchor="sav-read-summary",
            base_id="sav-read-metrics-summary-table",
            base_title="SAV: Read Metrics Summary",
        )
        module.add_section(
            name=name,
            anchor=anchor,
            description="Summary metrics per Read",
            plot=table.plot(
                read_data,
                read_headers,
                pconfig={
                    "title": title,
                    "namespace": "SAV",
                    "id": plot_id,
                    "col1_header": "Read",
                },
            ),
        )

    if lane_data:
        lane_headers = {h: all_headers[h] for h in interop.summary_columns(level="Lane") if h in all_headers}
        name, anchor, plot_id, title = _scope_section(
            run_name=run_name,
            run_idx=run_idx,
            total_runs=total_runs,
            base_name="Summary Lane Metrics",
            base_anchor="sav-lane-summary",
            base_id="sav-lane-metrics-summary-table",
            base_title="SAV: Lane Metrics Summary",
        )
        lane_table_rows = {k: {ck: cv for ck, cv in v.items() if ck != "IsIndex"} for k, v in lane_data.items()}
        module.add_section(
            name=name,
            anchor=anchor,
            description="Summary metrics per Lane per Read",
            plot=table.plot(
                lane_table_rows,
                lane_headers,
                pconfig={
                    "title": title,
                    "namespace": "SAV",
                    "id": plot_id,
                    "col1_header": "Lane - Read",
                },
            ),
        )

        c_name, c_anchor, c_id, c_title = _scope_section(
            run_name=run_name,
            run_idx=run_idx,
            total_runs=total_runs,
            base_name="Clusters/Reads per Lane",
            base_anchor="sav-clusters-lane",
            base_id="sav-summary-clusters-reads-lane-plot",
            base_title="SAV: Cluster/Reads per Lane",
        )
        clusters_plot = _clusters_lane_plot(lane_data, plot_id=c_id, title=c_title)
        if clusters_plot is not None:
            module.add_section(
                name=c_name,
                anchor=c_anchor,
                description="Total cluster count and non-index read count per lane",
                plot=clusters_plot,
            )

    return total_data


def _add_qscore_sections(
    module: SAVModule,
    run_metrics: Any,
    run_name: str,
    run_idx: int,
    total_runs: int,
) -> None:
    """Add Q-score heatmap and histogram sections."""
    log.info(f"Generating Q-score plots for {run_name}")

    try:
        hm = _build_qscore_heatmap_data(run_metrics)
        if hm is not None:
            matrix, x_cats, y_cats = hm
            name, anchor, plot_id, title = _scope_section(
                run_name=run_name,
                run_idx=run_idx,
                total_runs=total_runs,
                base_name="Qscore Heatmap",
                base_anchor="sav-qscore-heatmap",
                base_id="sav-qscore-heatmap-plot",
                base_title="SAV: Qscore Heatmap",
            )
            module.add_section(
                name=name,
                anchor=anchor,
                description="The Qscore Heat Map provides an overview of quality scores across cycles.",
                plot=heatmap.plot(
                    matrix,
                    xcats=x_cats,
                    ycats=y_cats,
                    pconfig={
                        "id": plot_id,
                        "title": title,
                        "xlab": "Cycle",
                        "ylab": "Qscore",
                        "square": False,
                        "xcats_samples": False,
                        "ycats_samples": False,
                        "cluster_rows": False,
                        "cluster_cols": False,
                        "colstops": [
                            [0, "#FFFFFF"],
                            [0.1, "#1a9850"],
                            [0.2, "#66bd63"],
                            [0.3, "#a6d96a"],
                            [0.4, "#d9ef8b"],
                            [0.5, "#ffffbf"],
                            [0.6, "#fee08b"],
                            [0.7, "#fdae61"],
                            [0.8, "#f46d43"],
                            [0.9, "#d73027"],
                            [1, "#a50026"],
                        ],
                    },
                ),
            )
    except (ValueError, TypeError, py_interop_run.base_exception) as e:
        log.debug("Could not generate Q-score heatmap: %s", e)

    try:
        hist_result = _build_qscore_histogram_data(run_metrics)
        if hist_result is not None:
            series_map, y_label = hist_result
            name, anchor, plot_id, title = _scope_section(
                run_name=run_name,
                run_idx=run_idx,
                total_runs=total_runs,
                base_name="Qscore Histogram",
                base_anchor="sav-qscore-histogram",
                base_id="sav-qscore-histogram-plot",
                base_title="SAV: Qscore Histogram",
            )
            module.add_section(
                name=name,
                anchor=anchor,
                description=(
                    "Qscore Histogram graphs the number of bases by quality score. "
                    "Only bases from reads that pass the quality filter are included."
                ),
                plot=linegraph.plot(
                    series_map,
                    pconfig={
                        "id": plot_id,
                        "title": title,
                        "xlab": "Qscore",
                        "ylab": y_label,
                    },
                ),
            )
    except (ValueError, TypeError, py_interop_run.base_exception) as e:
        log.debug("Could not generate Q-score histogram: %s", e)


def _add_imaging_sections(
    module: SAVModule,
    run_metrics: Any,
    run_name: str,
    run_idx: int = 1,
    total_runs: int = 1,
) -> None:
    """Add imaging-related sections (intensity per cycle, % PF vs % occupied, flowcell map)."""
    log.info(f"Gathering imaging metrics for {run_name}")

    try:
        intensity_data, channel_colors = _extract_intensity_by_cycle(run_metrics)
        if intensity_data:
            name, anchor, plot_id, title = _scope_section(
                run_name=run_name,
                run_idx=run_idx,
                total_runs=total_runs,
                base_name="Intensity per Cycle",
                base_anchor="sav-intensity-cycle",
                base_id="sav-intensity-vs-cycle-plot",
                base_title="SAV: Intensity per cycle",
            )
            module.add_section(
                name=name,
                anchor=anchor,
                description="Median across tiles of 90th percentile (P90) intensity by color channel and cycle.",
                plot=linegraph.plot(
                    intensity_data,
                    pconfig={
                        "id": plot_id,
                        "title": title,
                        "xlab": "Cycle",
                        "ylab": "Intensity (P90)",
                        "colors": channel_colors,
                    },
                ),
            )
    except (ValueError, TypeError, py_interop_run.base_exception) as e:
        log.debug("Could not generate intensity per cycle plot: %s", e)

    try:
        occ_pf = _extract_occ_vs_pf(run_metrics)
        if occ_pf:
            name, anchor, plot_id, _ = _scope_section(
                run_name=run_name,
                run_idx=run_idx,
                total_runs=total_runs,
                base_name="% PF vs % Occupied",
                base_anchor="sav-imaging-pf-vs-occ",
                base_id="sav-pf-vs-occ-plot",
                base_title="SAV: % Passing Filter vs % Occupied",
            )
            cust_anchor = (getattr(module, "mod_cust_config", None) or {}).get("anchor")
            anchor_prefix = f"{_sanitize_slug(str(cust_anchor), 'sav')}-" if cust_anchor else ""
            widget_id = f"{anchor_prefix}{plot_id}"
            module.add_section(
                name=name,
                anchor=anchor,
                description="% Clusters passing filter vs % Wells Occupied per tile.",
                content=_render_occ_vs_pf_html(occ_pf, widget_id=widget_id),
            )
    except (ValueError, TypeError, py_interop_run.base_exception) as e:
        log.debug("Could not generate % PF vs % Occupied plot: %s", e)

    try:
        imaging = pd.DataFrame(interop.imaging(run_metrics))
        add_flowcell_section(module, run_metrics, run_name, imaging)
    except (ValueError, TypeError, RuntimeError, py_interop_run.base_exception) as e:
        log.debug("Could not generate flowcell tile intensity map: %s", e)


def _store_summary_data(module: SAVModule, total_data: dict[str, float], run_name: str) -> None:
    """Store key finite summary metrics for General Statistics and multiqc_sav data export."""
    keys = ("% >= Q30", "Yield G", "% Pf", "Error Rate", "Cluster Count", "Cluster Count Pf")
    stored: dict[ColumnKey | str, ValueT] = {
        k: total_data[k] for k in keys if k in total_data and math.isfinite(total_data[k])
    }
    if stored:
        module.sav_data[run_name] = stored


def _add_general_stats(module: SAVModule) -> None:
    """Add key run-level metrics to MultiQC's General Statistics table."""
    if not module.sav_data:
        return

    summary_headers = _get_summary_headers()
    headers: dict[str, ColumnDict] = {
        "% >= Q30": summary_headers["% >= Q30"].copy(),
        "Yield G": summary_headers["Yield G"].copy(),
        "% Pf": {**summary_headers["% Pf"], "title": "% PF", "hidden": True},
        "Error Rate": {**summary_headers["Error Rate"], "title": "Error %", "hidden": True},
    }

    filtered = module.get_general_stats_headers(all_headers=headers)
    if filtered:
        module.general_stats_addcols(module.sav_data, filtered)
