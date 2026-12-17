"""Flowcell-wide per-tile P90 intensity visualization for the SAV module."""

import html
import json
import logging
import math
import re
from dataclasses import dataclass
from typing import Any, Protocol
from weakref import WeakKeyDictionary

import pandas as pd
from interop import py_interop_plot, py_interop_run

log = logging.getLogger(__name__)

_MODULE_WIDGET_COUNTS: WeakKeyDictionary[Any, int] = WeakKeyDictionary()


class SectionHost(Protocol):
    """Minimal MultiQC module protocol needed to attach SAV report sections."""

    def add_section(
        self,
        *,
        name: str,
        anchor: str,
        description: str,
        plot: Any = None,
        content: str = "",
    ) -> Any: ...


@dataclass(frozen=True)
class FlowcellGeometry:
    """Physical tile layout of an Illumina flowcell."""

    lanes: int
    surfaces: int
    swaths_per_surface: int
    tiles_per_swath: int
    tile_ids: list[list[list[int]]]


@dataclass(frozen=True)
class IntensityView:
    """Per-tile P90 intensity values for a single cycle or cross-cycle aggregation."""

    id: str
    label: str
    values: dict[str, list[list[list[float | None]]]]


@dataclass(frozen=True)
class FlowcellIntensityData:
    """Complete flowcell tile intensity payload for one sequencing run."""

    run_name: str
    instrument: str
    geometry: FlowcellGeometry
    channels: list[str]
    views: list[IntensityView]


def select_cycle_views(run_metrics: Any, available_cycles: set[int]) -> list[tuple[str, str, int | None]]:
    """Select key cycle snapshots (Cycle 1, non-index read starts, and median)."""
    if not available_cycles:
        return []

    reads_vec = run_metrics.run_info().reads()
    reads = [reads_vec[i] for i in range(len(reads_vec))]
    read_by_start = {int(read.first_cycle()): read for read in reads}

    views: list[tuple[str, str, int | None]] = []
    seen_cycles: set[int] = set()

    if 1 in available_cycles:
        read1 = read_by_start.get(1)
        if read1 is None:
            label = "Cycle 1"
        elif read1.is_index():
            label = f"Cycle 1 (Index Read {read1.number()})"
        else:
            label = f"Cycle 1 (Read {read1.number()})"
        views.append(("cycle_1", label, 1))
        seen_cycles.add(1)

    for read in reads:
        first_cycle = int(read.first_cycle())
        if not read.is_index() and first_cycle in available_cycles and first_cycle not in seen_cycles:
            views.append((f"cycle_{first_cycle}", f"Cycle {first_cycle} (Read {read.number()})", first_cycle))
            seen_cycles.add(first_cycle)

    views.append(("median", "Median across cycles", None))
    return views


def extract_flowcell_geometry(run_metrics: Any, cycle: int) -> FlowcellGeometry | None:
    """Extract canonical flowcell tile layout via InterOp's plot_flowcell_map."""
    try:
        flowcell = run_metrics.run_info().flowcell()
        options = py_interop_plot.filter_options(flowcell.naming_method())
        options.surface(0)
        options.cycle(cycle)
        options.channel(0)

        data = py_interop_plot.flowcell_data()
        py_interop_plot.plot_flowcell_map(run_metrics, py_interop_run.Intensity, options, data)
    except py_interop_run.base_exception as e:
        log.debug("InterOp flowcell map unavailable for cycle %s: %s", cycle, e)
        return None

    lanes = int(data.lane_count())
    total_swaths = int(data.swath_count())
    tiles_per_swath = int(data.tile_count())
    if lanes <= 0 or total_swaths <= 0 or tiles_per_swath <= 0:
        return None

    surfaces = int(flowcell.surface_count())
    fc_swaths = int(flowcell.swath_count())
    valid_surfaces = (
        surfaces in (1, 2) and total_swaths % surfaces == 0 and (fc_swaths <= 0 or total_swaths == surfaces * fc_swaths)
    )
    if not valid_surfaces:
        surfaces = 1
    swaths_per_surface = total_swaths // surfaces

    tile_ids = [
        [
            [int(data.tile_id(lane_idx, swath_idx * tiles_per_swath + tile_idx)) for tile_idx in range(tiles_per_swath)]
            for swath_idx in range(total_swaths)
        ]
        for lane_idx in range(lanes)
    ]

    return FlowcellGeometry(
        lanes=lanes,
        surfaces=surfaces,
        swaths_per_surface=swaths_per_surface,
        tiles_per_swath=tiles_per_swath,
        tile_ids=tile_ids,
    )


def _build_channel_grids(
    geometry: FlowcellGeometry,
    channels: list[str],
    tile_table: pd.DataFrame,
) -> dict[str, list[list[list[float | None]]]]:
    """Map a (Lane, Tile)-indexed DataFrame of P90/<channel> values onto flowcell geometry."""
    grids: dict[str, list[list[list[float | None]]]] = {}
    for ch in channels:
        ch_map = {
            (int(lane), int(tile)): round(fval, 1)
            for (lane, tile), val in tile_table[f"P90/{ch}"].dropna().items()
            if math.isfinite(fval := float(val))
        }
        grids[ch] = [
            [[ch_map.get((lane_num, tid)) if tid > 0 else None for tid in swath_tiles] for swath_tiles in lane_swaths]
            for lane_num, lane_swaths in enumerate(geometry.tile_ids, start=1)
        ]
    return grids


def extract_flowcell_intensities(
    run_metrics: Any,
    run_name: str,
    imaging: pd.DataFrame,
) -> FlowcellIntensityData | None:
    """Extract flowcell tile intensity snapshots (Cycle 1, read starts, median) across channels."""
    if imaging.empty or not {"Lane", "Tile", "Cycle"}.issubset(imaging.columns):
        return None

    channels = [str(ch) for ch in run_metrics.run_info().channels() if f"P90/{ch}" in imaging.columns]
    if not channels:
        return None

    available_cycles = {
        int(fval) for c in imaging["Cycle"].dropna().unique() if math.isfinite(fval := float(c)) and int(fval) > 0
    }
    selected_views = select_cycle_views(run_metrics, available_cycles)
    if not selected_views:
        return None

    ref_cycle = next((cyc for _, _, cyc in selected_views if cyc is not None), min(available_cycles))
    geometry = extract_flowcell_geometry(run_metrics, cycle=ref_cycle)
    if geometry is None:
        return None

    p90_cols = [f"P90/{ch}" for ch in channels]
    positive_imaging = imaging.loc[imaging["Cycle"].gt(0).fillna(False)]
    views: list[IntensityView] = []
    for view_id, label, cycle in selected_views:
        if cycle is None:
            tile_table = positive_imaging.groupby(["Lane", "Tile"], sort=False)[p90_cols].median()
        else:
            cycle_df = imaging.loc[imaging["Cycle"].eq(cycle).fillna(False), ["Lane", "Tile", *p90_cols]]
            tile_table = cycle_df.groupby(["Lane", "Tile"], sort=False)[p90_cols].first()

        views.append(
            IntensityView(
                id=view_id,
                label=label,
                values=_build_channel_grids(geometry, channels, tile_table),
            )
        )

    instrument = str(run_metrics.run_info().instrument_name())
    return FlowcellIntensityData(
        run_name=run_name,
        instrument=instrument,
        geometry=geometry,
        channels=channels,
        views=views,
    )


def json_for_script(value: Any) -> str:
    """Serialize any JSON value safely for embedding inside HTML <script> tags."""
    raw = json.dumps(value, separators=(",", ":"), allow_nan=False)
    return (
        raw.replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("&", "\\u0026")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def serialize_flowcell_payload(data: FlowcellIntensityData) -> str:
    """Serialize flowcell data to compact, HTML-script-safe JSON."""
    payload = {
        "run_name": data.run_name,
        "instrument": data.instrument,
        "geometry": {
            "lanes": data.geometry.lanes,
            "surfaces": data.geometry.surfaces,
            "swaths_per_surface": data.geometry.swaths_per_surface,
            "tiles_per_swath": data.geometry.tiles_per_swath,
            "tile_ids": data.geometry.tile_ids,
        },
        "channels": data.channels,
        "views": [
            {
                "id": view.id,
                "label": view.label,
                "values": view.values,
            }
            for view in data.views
        ],
    }
    return json_for_script(payload)


def _next_widget_index(module: Any) -> int:
    """Return a monotonic 1-based widget index scoped to the given MultiQC module instance."""
    idx = _MODULE_WIDGET_COUNTS.get(module, 0) + 1
    _MODULE_WIDGET_COUNTS[module] = idx
    return idx


def render_flowcell_html(data: FlowcellIntensityData, widget_id: str) -> str:
    """Render a self-contained Bootstrap + Plotly interactive flowcell intensity widget."""
    wid = html.escape(widget_id, quote=True)
    payload_json = serialize_flowcell_payload(data)

    channel_options = "\n".join(
        f'          <option value="{html.escape(ch, quote=True)}">{html.escape(ch)}</option>' for ch in data.channels
    )
    view_options = "\n".join(
        f'          <option value="{html.escape(v.id, quote=True)}">{html.escape(v.label)}</option>' for v in data.views
    )

    surface_control = ""
    if data.geometry.surfaces > 1:
        surface_control = (
            f'      <div class="d-flex align-items-center gap-2">\n'
            f'        <label class="form-label mb-0 small fw-semibold" for="{wid}-surface">Surface</label>\n'
            f'        <select class="form-select form-select-sm w-auto" id="{wid}-surface">\n'
            f'          <option value="both" selected>Both Surfaces</option>\n'
            f'          <option value="top">Top Surface</option>\n'
            f'          <option value="bottom">Bottom Surface</option>\n'
            f"        </select>\n"
            f"      </div>\n"
        )

    widget_id_js = json_for_script(widget_id)
    return f"""<div class="sav-flowcell-widget" id="{wid}-container">
  <div class="d-flex flex-wrap align-items-center gap-3 mb-2">
    <div class="d-flex align-items-center gap-2">
      <label class="form-label mb-0 small fw-semibold" for="{wid}-channel">Channel</label>
      <select class="form-select form-select-sm w-auto" id="{wid}-channel">
{channel_options}
      </select>
    </div>
    <div class="d-flex align-items-center gap-2">
      <label class="form-label mb-0 small fw-semibold" for="{wid}-view">Cycle</label>
      <select class="form-select form-select-sm w-auto" id="{wid}-view">
{view_options}
      </select>
    </div>
{surface_control}    <div class="d-flex align-items-center gap-2">
      <div class="form-check mb-0">
        <input class="form-check-input" type="checkbox" id="{wid}-fix-scale">
        <label class="form-check-label small fw-semibold" for="{wid}-fix-scale">Fix Scale</label>
      </div>
      <input type="number" step="any" class="form-control form-control-sm" id="{wid}-min" style="width: 5.5rem;" aria-label="Minimum intensity" disabled>
      <span class="small text-muted">&ndash;</span>
      <input type="number" step="any" class="form-control form-control-sm" id="{wid}-max" style="width: 5.5rem;" aria-label="Maximum intensity" disabled>
    </div>
  </div>
  <div id="{wid}-plot" style="width: 100%;"></div>
  <script type="application/json" id="{wid}-data">{payload_json}</script>
  <script type="text/javascript">
  (function () {{
    var wid = {widget_id_js};
    function init() {{
      var dataEl = document.getElementById(wid + "-data");
      var plotEl = document.getElementById(wid + "-plot");
      if (!dataEl || !plotEl || plotEl.dataset.savFlowcellInit === "1") return;
      plotEl.dataset.savFlowcellInit = "1";
      if (typeof window.Plotly === "undefined") {{
        plotEl.textContent = "Interactive flowcell plot requires Plotly.js.";
        return;
      }}
      var payload = JSON.parse(dataEl.textContent || "{{}}");
      var g = payload.geometry;
      var viewMap = {{}};
      payload.views.forEach(function (v) {{ viewMap[v.id] = v; }});

      var chEl = document.getElementById(wid + "-channel");
      var viewEl = document.getElementById(wid + "-view");
      var surfEl = document.getElementById(wid + "-surface");
      var fixEl = document.getElementById(wid + "-fix-scale");
      var minEl = document.getElementById(wid + "-min");
      var maxEl = document.getElementById(wid + "-max");

      function escapeHtml(str) {{
        return String(str).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
      }}

      function getSwathIndices(mode) {{
        var sps = g.swaths_per_surface;
        var out = [];
        var start = mode === "bottom" && g.surfaces > 1 ? sps : 0;
        var end = mode === "top" || g.surfaces === 1 ? sps : g.surfaces * sps;
        for (var s = start; s < end; s++) out.push(s);
        return out;
      }}

      function render() {{
        var channel = chEl.value;
        var view = viewMap[viewEl.value];
        if (!view || !view.values[channel]) return;
        var grid = view.values[channel];
        var surfMode = surfEl ? surfEl.value : "top";
        var swathIndices = getSwathIndices(surfMode);
        var showBothSurfaces = g.surfaces > 1 && surfMode === "both";

        var cols = [];
        var laneMeta = [];
        for (var l = 0; l < g.lanes; l++) {{
          if (l > 0) cols.push(null);
          var laneStart = cols.length;
          for (var si = 0; si < swathIndices.length; si++) {{
            var sIdx = swathIndices[si];
            var surfNum = Math.floor(sIdx / g.swaths_per_surface) + 1;
            var swathNum = (sIdx % g.swaths_per_surface) + 1;
            cols.push({{
              laneIdx: l,
              laneNum: l + 1,
              sIdx: sIdx,
              surface: g.surfaces > 1 ? (surfNum === 1 ? "Top Surface" : "Bottom Surface") : "Surface 1",
              swathNum: swathNum
            }});
          }}
          laneMeta.push({{
            laneNum: l + 1,
            start: laneStart,
            end: cols.length - 1,
            splitX: showBothSurfaces ? laneStart + g.swaths_per_surface - 0.5 : null
          }});
        }}

        var yVals = [];
        var z = [];
        var customdata = [];
        var autoMin = Infinity;
        var autoMax = -Infinity;
        for (var t = 0; t < g.tiles_per_swath; t++) {{
          yVals.push(t + 1);
          var zRow = [];
          var cdRow = [];
          for (var c = 0; c < cols.length; c++) {{
            var col = cols[c];
            if (!col) {{
              zRow.push(null);
              cdRow.push(null);
              continue;
            }}
            var val = grid[col.laneIdx][col.sIdx][t];
            var tid = g.tile_ids[col.laneIdx][col.sIdx][t];
            zRow.push(val);
            cdRow.push([col.laneNum, col.surface, col.swathNum, tid]);
            if (val !== null && Number.isFinite(val)) {{
              if (val < autoMin) autoMin = val;
              if (val > autoMax) autoMax = val;
            }}
          }}
          z.push(zRow);
          customdata.push(cdRow);
        }}

        var zmin = Number.isFinite(autoMin) ? autoMin : 0;
        var zmax = Number.isFinite(autoMax) ? autoMax : 1;
        if (zmax - zmin < 0.1) {{
          var mid = (zmin + zmax) / 2;
          zmin = mid - 1;
          zmax = mid + 1;
        }}
        var invalidBounds = false;
        if (fixEl.checked) {{
          var pMin = parseFloat(minEl.value);
          var pMax = parseFloat(maxEl.value);
          if (Number.isFinite(pMin) && Number.isFinite(pMax) && pMin < pMax) {{
            zmin = pMin;
            zmax = pMax;
          }} else {{
            invalidBounds = true;
          }}
        }} else {{
          minEl.value = zmin.toFixed(1);
          maxEl.value = zmax.toFixed(1);
        }}
        minEl.classList.toggle("is-invalid", invalidBounds);
        maxEl.classList.toggle("is-invalid", invalidBounds);

        var isDark = document.documentElement.getAttribute("data-bs-theme") === "dark";
        var fg = isDark ? "#dee2e6" : "#212529";
        var muted = isDark ? "#adb5bd" : "#6c757d";
        var dividerColor = isDark ? "rgba(255,255,255,0.5)" : "rgba(0,0,0,0.45)";

        var annotations = [];
        var shapes = [];
        laneMeta.forEach(function (lm) {{
          annotations.push({{
            x: (lm.start + lm.end) / 2,
            y: 1.02,
            xref: "x",
            yref: "paper",
            text: "<b>Lane " + lm.laneNum + "</b>",
            showarrow: false,
            yanchor: "bottom",
            font: {{ size: 12, color: fg }}
          }});
          if (lm.splitX !== null) {{
            shapes.push({{
              type: "line",
              x0: lm.splitX,
              x1: lm.splitX,
              y0: 0,
              y1: 1,
              xref: "x",
              yref: "paper",
              line: {{ color: dividerColor, width: 1.5, dash: "dot" }}
            }});
            annotations.push({{
              x: lm.start + (g.swaths_per_surface - 1) / 2,
              y: -0.02,
              xref: "x",
              yref: "paper",
              text: "Top",
              showarrow: false,
              yanchor: "top",
              font: {{ size: 10, color: muted }}
            }});
            annotations.push({{
              x: lm.start + g.swaths_per_surface + (g.swaths_per_surface - 1) / 2,
              y: -0.02,
              xref: "x",
              yref: "paper",
              text: "Bottom",
              showarrow: false,
              yanchor: "top",
              font: {{ size: 10, color: muted }}
            }});
          }}
        }});

        var trace = {{
          type: "heatmap",
          z: z,
          y: yVals,
          customdata: customdata,
          hoverongaps: false,
          xgap: cols.length > 30 ? 0.5 : 1,
          ygap: g.tiles_per_swath > 50 ? 0.5 : 1,
          zmin: zmin,
          zmax: zmax,
          colorscale: [
            [0.0, "#0000cc"],
            [0.25, "#00d4ff"],
            [0.5, "#33e65c"],
            [0.75, "#f5f500"],
            [1.0, "#ff8c00"]
          ],
          colorbar: {{
            title: {{ text: "Intensity (" + escapeHtml(channel) + ")", side: "right", font: {{ color: fg, size: 12 }} }},
            tickfont: {{ color: fg, size: 11 }},
            thickness: 16,
            len: 0.92
          }},
          hovertemplate:
            "Lane %{{customdata[0]}} · %{{customdata[1]}} · Swath %{{customdata[2]}}<br>" +
            "Tile %{{customdata[3]}}<br>" +
            "Intensity (" + escapeHtml(channel) + "): %{{z:.1f}}<extra></extra>"
        }};

        var height = Math.min(760, Math.max(260, g.tiles_per_swath * 9 + 120));
        var layout = {{
          height: height,
          margin: {{ t: 42, r: 105, b: showBothSurfaces ? 38 : 24, l: 58 }},
          paper_bgcolor: "rgba(0,0,0,0)",
          plot_bgcolor: "rgba(0,0,0,0)",
          font: {{ color: fg }},
          xaxis: {{ showgrid: false, zeroline: false, showticklabels: false, ticks: "" }},
          yaxis: {{
            autorange: "reversed",
            showgrid: false,
            zeroline: false,
            dtick: g.tiles_per_swath <= 15 ? 1 : undefined,
            title: {{ text: "Tile Position", font: {{ size: 12, color: fg }} }},
            tickfont: {{ color: fg, size: 11 }}
          }},
          annotations: annotations,
          shapes: shapes
        }};

        window.Plotly.react(plotEl, [trace], layout, {{
          responsive: true,
          displayModeBar: "hover",
          modeBarButtonsToRemove: ["select2d", "lasso2d", "autoScale2d"]
        }});
      }}

      chEl.addEventListener("change", render);
      viewEl.addEventListener("change", render);
      if (surfEl) surfEl.addEventListener("change", render);
      fixEl.addEventListener("change", function () {{
        minEl.disabled = !fixEl.checked;
        maxEl.disabled = !fixEl.checked;
        render();
      }});
      minEl.addEventListener("change", render);
      maxEl.addEventListener("change", render);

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


def sanitize_slug(raw: str, fallback: str) -> str:
    """Convert an arbitrary identifier into a safe DOM/anchor slug."""
    return re.sub(r"[^a-zA-Z0-9_-]+", "-", raw).strip("-_").lower() or fallback


def widget_anchor_prefix(module: object) -> str:
    """Return a sanitized custom anchor prefix (with trailing dash) when configured on a module."""
    cust_anchor = (getattr(module, "mod_cust_config", None) or {}).get("anchor")
    return f"{sanitize_slug(str(cust_anchor), 'sav')}-" if cust_anchor else ""


def add_flowcell_section(
    module: SectionHost,
    run_metrics: Any,
    run_name: str,
    imaging: pd.DataFrame,
    total_runs: int = 1,
) -> None:
    """Add an interactive flowcell per-tile intensity map section to the SAV module."""
    data = extract_flowcell_intensities(run_metrics, run_name, imaging)
    if data is None:
        log.debug("No flowcell tile intensity data available for %s", run_name)
        return

    idx = _next_widget_index(module)
    slug = sanitize_slug(run_name, "run")
    anchor_prefix = widget_anchor_prefix(module)
    widget_id = f"sav-flowcell-{anchor_prefix}{idx}-{slug}"
    scoped = total_runs > 1 or idx > 1
    anchor = f"sav-flowcell-intensities-{idx}-{slug}" if scoped else "sav-flowcell-intensities"
    name = f"Flowcell Tile Intensities ({html.escape(run_name)})" if scoped else "Flowcell Tile Intensities"

    module.add_section(
        name=name,
        anchor=anchor,
        description=(
            "Spatial map of per-tile P90 intensities across all flowcell lanes, surfaces, and swaths "
            "to inspect for air bubbles and intensity gradients."
        ),
        content=render_flowcell_html(data, widget_id=widget_id),
    )
