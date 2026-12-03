#!/usr/bin/env python3
"""Draw the result figures of the documentation from the CSV files in data/.

    python3 docs/figures/make_figures.py            # every figure
    python3 docs/figures/make_figures.py memory     # figures whose name contains "memory"

Needs matplotlib (a developer tool, not a build dependency). Each figure is
written twice, as <name>-light.svg and <name>-dark.svg, for GitHub's light and
dark themes; the Markdown pages pick one with a <picture> element.

To add a benchmark case: add its rows to the data file and its name to the
case list of the figure that should show it (PRODUCTION_3D, OTHER_3D, ...).
To add a figure: write a function that takes the data and a theme and returns
a matplotlib figure, and list it in FIGURES.
"""

import csv
import math
import re
import sys
from dataclasses import dataclass
from html import escape
from pathlib import Path

import matplotlib

matplotlib.use("agg")  # draws the layout for check_text_fits; savefig still writes SVG
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.font_manager import FontProperties  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.textpath import TextToPath  # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

SPEEDUP_TARGET = 10.0
THREAD_COUNTS = [1, 2, 4, 8, 16]
GB_PER_CORE = 7  # memory per requested core on the maintainers' cluster nodes
MIB_PER_CORE = 7000  # the same limit in SLURM's unit (MiB), used by memory-options-4096
MIB_TO_GB = 1024**2 / 1e9

# Width of every figure in inches. GitHub shows an SVG at its own width up to
# the width of the page, and scales it down on a phone, so the text sizes below
# are chosen to stay readable at about 75% of this width.
WIDTH = 5.0
FONT_STACK = "system-ui, -apple-system, 'Segoe UI', Helvetica, Arial, sans-serif"

PRODUCTION_3D = ["mode2_slip_weakening_3d", "mode2_rate_state_3d", "rough_surface_3d"]
OTHER_3D = ["asperity_3d", "asperity_restart_3d", "asperity_restart_3d_output",
            "bimaterial_3d", "rate_state_3d"]
CASES_2D = ["mode2_slip_weakening_2d", "mode2_rate_state_2d", "bimaterial_2d",
            "rate_state_2d", "viscoelastic_2d"]
INTEL_CASES = PRODUCTION_3D + ["asperity_3d", "rate_state_3d"]
# Cases of the single-precision history figure, at the grid of their longest run
SINGLE_PRECISION_CASES = ["viscoelastic_2d", "mode2_slip_weakening_3d", "rough_surface_3d",
                          "mode2_rate_state_3d", "mode2_rate_state_2d"]
FIELD_TOLERANCE = 1e-9  # benchmarks/compare.py --field-tol default
# Largest difference of the default build from upstream on the benchmark cases
# (mode2_rate_state_2d after 20 000 steps, docs/benchmark-tables.md)
UPSTREAM_DIFFERENCE = 4.17e-12

# Each series of a figure gets a marker as well as a colour, so that it can be
# told apart without colour.
MARKERS = ["o", "s", "^", "D", "v"]


@dataclass(frozen=True)
class Theme:
    name: str
    surface: str  # the page behind the figure; used for the gaps around markers
    ink: str
    muted: str
    grid: str
    axis: str
    upstream: str
    fork: str
    on_upstream: str  # text drawn on an upstream bar
    on_fork: str  # text drawn on a fork bar
    series: tuple  # categorical colours, in fixed order (validated for colour-vision deficiencies)
    stages: tuple  # one hue from light to strong, for ordered stages such as successive runs


LIGHT = Theme("light", surface="#ffffff", ink="#1f2328", muted="#59636e", grid="#e7e7e7",
              axis="#c2c2c2", upstream="#9198a1", fork="#257de0", on_upstream="#0b0b0b", on_fork="#ffffff",
              series=("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"),
              stages=("#84b9f3", "#2370cd", "#0e3d7e"))
DARK = Theme("dark", surface="#0d1117", ink="#f0f6fc", muted="#9198a1", grid="#262c36",
             axis="#3d444d", upstream="#656c76", fork="#338ced", on_upstream="#ffffff", on_fork="#ffffff",
             series=("#338ced", "#e76624", "#00a888", "#d28e05", "#e24d8b"),
             stages=("#1757ac", "#338ced", "#9dc8f7"))
THEMES = (LIGHT, DARK)


# ---------------------------------------------------------------- data ----

# Columns that hold names; every other cell is a number (or empty).
TEXT_COLUMNS = {"case", "dim", "group", "tier", "grid", "binding", "run", "variant", "stage", "fork_commit",
                "label", "effort", "exact", "law"}


def read_csv(name):
    """Rows of data/<name>.csv, with the numeric cells converted to numbers.

    Lines starting with "#" are comments (a file of estimates says so there).
    """
    def convert(column, value):
        if column in TEXT_COLUMNS or value == "":
            return value
        return int(value) if value.isdigit() else float(value)

    with open(DATA / f"{name}.csv", newline="") as fh:
        lines = (line for line in fh if not line.startswith("#"))
        return [{k: convert(k, v) for k, v in row.items()} for row in csv.DictReader(lines)]


def grid_points(grid):
    """Number of points of a grid written as "512" (2D) or "256x64" (3D)."""
    nx, _, nz = grid.partition("x")
    return int(nx) * (int(nz) if nz else 1)


def speedup(row):
    return row["upstream_s"] / row["fork_s"]


def rows_of(rows, **match):
    return [r for r in rows if all(r[k] == v for k, v in match.items())]


def below_target(rows):
    return [r for r in rows if speedup(r) < SPEEDUP_TARGET]


# ------------------------------------------------------------- styling ----

def base_style(theme):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",  # used for layout; the SVG names FONT_STACK
        "font.size": 11,
        "axes.edgecolor": theme.axis,
        "axes.labelcolor": theme.muted,
        "axes.labelsize": 10.5,
        "axes.linewidth": 1.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.facecolor": "none",
        "figure.facecolor": "none",
        "xtick.color": theme.axis,
        "ytick.color": theme.axis,
        "xtick.labelcolor": theme.muted,
        "ytick.labelcolor": theme.muted,
        "xtick.labelsize": 10.5,
        "ytick.labelsize": 10.5,
        "legend.frameon": False,
        "legend.fontsize": 10.5,
        "legend.labelcolor": theme.ink,
        "svg.fonttype": "none",
        "svg.hashsalt": "cracklet-fast",
    })


def wrap(text, size, weight="normal", width_in=WIDTH - 0.2):
    """Break text into lines no wider than width_in, measured in the layout font."""
    font = FontProperties(family="DejaVu Sans", size=size, weight=weight)
    measure = TextToPath()
    lines = []
    for paragraph in text.split("\n"):
        line = ""
        for word in paragraph.split():
            trial = f"{line} {word}".strip()
            width_pt = measure.get_text_width_height_descent(trial, font, ismath=False)[0]
            if line and width_pt / 72 > width_in:
                lines.append(line)
                line = word
            else:
                line = trial
        lines.append(line)
    return "\n".join(lines)


def new_figure(theme, title, subtitle, height, nrows=1, legend_rows=0, right=0.3,
               left=0.75, bottom=0.7, hspace=0.45, sharex=True):
    """A figure with a left-aligned title and subtitle above the plot area.

    Sizes are in inches so that every figure has the same margins and type.
    legend_rows reserves room for a legend between the subtitle and the plot.
    """
    base_style(theme)
    fig, axes = plt.subplots(nrows, 1, figsize=(WIDTH, height), sharex=sharex, squeeze=False)
    axes = list(axes[:, 0])
    pad = 0.1
    y = 0.14
    title = wrap(title, 12.5, "bold")
    subtitle = wrap(subtitle, 10)
    fig.text(pad / WIDTH, 1 - y / height, title, ha="left", va="top", fontsize=12.5,
             fontweight="bold", color=theme.ink, linespacing=1.25)
    y += 0.235 * (title.count("\n") + 1) + 0.06
    fig.text(pad / WIDTH, 1 - y / height, subtitle, ha="left", va="top", fontsize=10,
             color=theme.muted, linespacing=1.35)
    y += 0.19 * (subtitle.count("\n") + 1) + 0.12
    fig.legend_top = 1 - y / height  # where a legend placed by add_legend starts
    fig.accessible_title = title.replace("\n", " ")  # written into the SVG by write_svg
    y += 0.22 * legend_rows + (0.12 if legend_rows else 0.05)
    if nrows > 1:
        y += 0.2  # room for the panel titles
    fig.subplots_adjust(left=left / WIDTH, right=1 - right / WIDTH, top=1 - y / height,
                        bottom=bottom / height, hspace=hspace)
    for ax in axes:
        ax.tick_params(length=3, width=0.8)
    return fig, axes


def add_legend(fig, handles, ncol):
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.1 / WIDTH, fig.legend_top),
               ncol=ncol, handlelength=1.8, columnspacing=1.2, handletextpad=0.5,
               borderaxespad=0, borderpad=0, labelspacing=0.35)


def horizontal_grid(ax, theme):
    ax.yaxis.grid(True, color=theme.grid, linewidth=0.8)
    ax.xaxis.grid(False)
    ax.set_axisbelow(True)


def target_line(ax, theme):
    """The 10x target as a dashed line, labelled in the right margin."""
    ax.axhline(SPEEDUP_TARGET, color=theme.muted, linewidth=1.2, linestyle=(0, (5, 3)), zorder=1)
    ax.annotate("10x\ntarget", xy=(1, SPEEDUP_TARGET), xycoords=("axes fraction", "data"),
                xytext=(5, 0), textcoords="offset points", ha="left", va="center",
                fontsize=9, color=theme.muted, linespacing=1.1)


def thread_axis(ax, counts, label=True):
    ax.set_xscale("log", base=2)
    ax.xaxis.set_major_locator(FixedLocator(counts))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels([str(c) for c in counts])
    lo, hi = min(counts), max(counts)
    ax.set_xlim(lo / 1.25, hi * 1.25)
    if label:
        ax.set_xlabel("OpenMP threads")


def speedup_axis(ax, theme, top=25, bottom=5):
    ax.set_ylim(bottom, top)
    ax.yaxis.set_major_locator(FixedLocator(range(bottom, top + 1, 5)))
    ax.set_yticklabels([f"{v}x" for v in range(bottom, top + 1, 5)])
    ax.set_ylabel("Speedup over upstream")
    horizontal_grid(ax, theme)


def plot_speedup_series(ax, theme, rows, color, marker):
    """One case: speedup against threads, open markers on rows below the target."""
    rows = sorted(rows, key=lambda r: r["threads"])
    x = [r["threads"] for r in rows]
    y = [speedup(r) for r in rows]
    ax.plot(x, y, color=color, linewidth=2, solid_capstyle="round", zorder=2)
    for xi, yi in zip(x, y):
        below = yi < SPEEDUP_TARGET
        ax.plot([xi], [yi], marker=marker, markersize=7.5, color=color,
                markerfacecolor=theme.surface if below else color,
                markeredgecolor=color if below else theme.surface,
                markeredgewidth=1.8 if below else 1.5, zorder=3)


def swatch(label, color):
    return Patch(facecolor=color, edgecolor="none", label=label)


def series_handle(label, color, marker, theme):
    return Line2D([], [], color=color, linewidth=2, marker=marker, markersize=7,
                  markeredgecolor=theme.surface, markeredgewidth=1.2, label=label)


def below_target_handle(theme):
    return Line2D([], [], linestyle="none", marker="o", markersize=7, color=theme.muted,
                  markerfacecolor=theme.surface, markeredgewidth=1.6, label="open marker: below 10x")


def bar_value_labels(ax, bars, texts, theme, horizontal=True):
    for bar, text in zip(bars, texts):
        if horizontal:
            ax.annotate(text, xy=(bar.get_width(), bar.get_y() + bar.get_height() / 2),
                        xytext=(4, 0), textcoords="offset points", va="center", ha="left",
                        fontsize=9.5, color=theme.ink)
        else:
            ax.annotate(text, xy=(bar.get_x() + bar.get_width() / 2, bar.get_height()),
                        xytext=(0, 3), textcoords="offset points", va="bottom", ha="center",
                        fontsize=9.5, color=theme.ink)


def fmt_seconds(s):
    return f"{s:.0f} s" if s >= 10 else f"{s:.1f} s"


# ------------------------------------------------------------- figures ----

def fig_speedup_production_3d(data, theme):
    rows = [r for r in data["final-run"] if r["case"] in PRODUCTION_3D and r["tier"] == "standard"]
    lowest = min(rows, key=speedup)
    title = "Production 3D cases: every row is above 10x"
    subtitle = ("Whole run, 256x256 grid, standard tier, 16-core AMD EPYC Milan.\n"
                f"Lowest: {lowest['case']} at {lowest['threads']} "
                f"thread{'s' if lowest['threads'] > 1 else ''}, {speedup(lowest):.1f}x.")
    fig, (ax,) = new_figure(theme, title, subtitle, height=4.6, legend_rows=2, right=0.65)
    handles = []
    for i, case in enumerate(PRODUCTION_3D):
        color, marker = theme.series[i], MARKERS[i]
        plot_speedup_series(ax, theme, rows_of(rows, case=case), color, marker)
        handles.append(series_handle(case, color, marker, theme))
    add_legend(fig, handles, ncol=2)
    target_line(ax, theme)
    thread_axis(ax, THREAD_COUNTS)
    speedup_axis(ax, theme)
    return fig


def fig_speedup_other_3d(data, theme):
    rows = [r for r in data["final-run"] if r["case"] in OTHER_3D]
    low = below_target(rows)
    title = f"Other 3D cases: {len(low)} of {len(rows)} rows just under 10x"
    subtitle = (f"Lowest {min(speedup(r) for r in low):.1f}x. Whole run, 16-core AMD EPYC Milan.\n"
                "Top: standard grids. Bottom: four times the grid points.")
    fig, axes = new_figure(theme, title, subtitle, height=7.2, nrows=2, legend_rows=3, right=0.65)
    handles = []
    for i, case in enumerate(OTHER_3D):
        color, marker = theme.series[i], MARKERS[i]
        handles.append(series_handle(case, color, marker, theme))
        for ax, tier in zip(axes, ["standard", "large"]):
            case_rows = rows_of(rows, case=case, tier=tier)
            if case_rows:
                plot_speedup_series(ax, theme, case_rows, color, marker)
    handles.append(below_target_handle(theme))
    add_legend(fig, handles, ncol=2)
    for ax, tier in zip(axes, ["standard", "large"]):
        grids = sorted({r["grid"] for r in rows if r["tier"] == tier},
                       key=lambda g: [int(v) for v in g.split("x")])
        ax.set_title(("standard grids: " if tier == "standard" else "four times the points: ")
                     + ", ".join(grids), loc="left", fontsize=9.5, color=theme.muted, pad=4)
        target_line(ax, theme)
        thread_axis(ax, THREAD_COUNTS, label=ax is axes[-1])
        speedup_axis(ax, theme)
    return fig


def fig_speedup_2d(data, theme):
    rows = [r for r in data["final-run"] if r["case"] in CASES_2D]
    low = below_target(rows)
    title = "2D cases miss 10x from four threads up, and viscoelastic_2d misses at every thread count"
    subtitle = (f"{len(low)} of {len(rows)} rows below 10x, the lowest {min(speedup(r) for r in low):.1f}x; "
                "every row faster than upstream. Whole run, standard tier, 16-core AMD EPYC Milan.")
    fig, (ax,) = new_figure(theme, title, subtitle, height=5.2, legend_rows=3, right=0.65)
    handles = []
    for i, case in enumerate(CASES_2D):
        color, marker = theme.series[i], MARKERS[i]
        plot_speedup_series(ax, theme, rows_of(rows, case=case), color, marker)
        handles.append(series_handle(case, color, marker, theme))
    handles.append(below_target_handle(theme))
    add_legend(fig, handles, ncol=2)
    target_line(ax, theme)
    thread_axis(ax, THREAD_COUNTS)
    speedup_axis(ax, theme)
    return fig


def fig_wall_time_largest(data, theme):
    rows = {r["case"]: r for r in data["final-run"] if r["tier"] == "xlarge"}
    sw = rows["mode2_slip_weakening_3d"]
    title = (f"At 1024x1024 on 16 threads, a run that took upstream "
             f"{sw['upstream_s']:.0f} s takes the fork {sw['fork_s']:.0f} s")
    subtitle = "Whole run, xlarge tier, one run each, 16-core AMD EPYC Milan."
    fig, (ax,) = new_figure(theme, title, subtitle, height=3.6, legend_rows=1, left=2.15, right=0.5)
    cases = [c for c in PRODUCTION_3D if c in rows]
    bar_h = 0.34
    for i, case in enumerate(cases):
        r = rows[case]
        up = ax.barh(i - bar_h / 2 - 0.02, r["upstream_s"], height=bar_h, color=theme.upstream)
        fk = ax.barh(i + bar_h / 2 + 0.02, r["fork_s"], height=bar_h, color=theme.fork)
        bar_value_labels(ax, up, [fmt_seconds(r["upstream_s"])], theme)
        bar_value_labels(ax, fk, [fmt_seconds(r["fork_s"])], theme)
    ax.set_yticks(range(len(cases)))
    ax.set_yticklabels([f"{c}\n{rows[c]['steps']} steps" for c in cases], color=theme.ink)
    ax.tick_params(axis="y", length=0)
    ax.invert_yaxis()
    ax.set_xlabel("Wall time of the whole run (seconds)")
    ax.xaxis.grid(True, color=theme.grid, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    add_legend(fig, [swatch("upstream", theme.upstream), swatch("fork", theme.fork)], ncol=2)
    return fig


def fig_speedup_grid_size(data, theme):
    rows = [r for r in data["final-run"] if r["case"] in PRODUCTION_3D]
    sides = sorted({int(r["grid"].split("x")[0]) for r in rows})
    title = "The speedup falls from 256x256 to 512x512, then holds; larger grids were not measured"
    subtitle = ("Whole run, 16-core AMD EPYC Milan. The maintainers run 4096x4096.\n"
                "Top: 16 threads. Bottom: 4 threads, where 1024x1024 was not run.")
    fig, axes = new_figure(theme, title, subtitle, height=6.9, nrows=2, legend_rows=2, right=0.65)
    measured_max = max(sides)
    unmeasured = [2 * measured_max, 4 * measured_max]
    handles = []
    for i, case in enumerate(PRODUCTION_3D):
        color, marker = theme.series[i], MARKERS[i]
        handles.append(series_handle(case, color, marker, theme))
        for ax, threads in zip(axes, [16, 4]):
            pts = sorted((int(r["grid"].split("x")[0]), r) for r in rows_of(rows, case=case, threads=threads))
            if not pts:
                continue
            ax.plot([p[0] for p in pts], [speedup(p[1]) for p in pts], color=color, linewidth=2, zorder=2)
            ax.plot([p[0] for p in pts], [speedup(p[1]) for p in pts], linestyle="none", marker=marker,
                    markersize=7.5, color=color, markeredgecolor=theme.surface, markeredgewidth=1.5, zorder=3)
    add_legend(fig, handles, ncol=2)
    ticks = sides + unmeasured
    for ax, threads in zip(axes, [16, 4]):
        ax.axvspan(measured_max * 1.41, ticks[-1] * 1.3, color=theme.grid, alpha=0.6, linewidth=0, zorder=0)
        ax.text(unmeasured[0] * 1.41, 23.5, "not measured", ha="center", va="top", fontsize=9.5,
                color=theme.muted)
        ax.set_title(f"{threads} threads", loc="left", fontsize=9.5, color=theme.muted, pad=4)
        target_line(ax, theme)
        ax.set_xscale("log", base=2)
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xticklabels([f"{s}x{s}" for s in ticks], fontsize=9)
        ax.set_xlim(ticks[0] / 1.3, ticks[-1] * 1.3)
        speedup_axis(ax, theme)
    axes[-1].set_xlabel("Grid")
    return fig


def fig_memory_ratio(data, theme):
    rows = data["final-run"]
    largest = {}
    for r in rows:  # each case at its largest grid
        if r["case"] not in largest or grid_points(r["grid"]) > grid_points(largest[r["case"]]["grid"]):
            largest[r["case"]] = r
    ratio = {c: max(x["fork_rss_mib"] / x["upstream_rss_mib"] for x in rows_of(rows, case=c, grid=r["grid"]))
             for c, r in largest.items()}
    order = sorted(ratio, key=ratio.get)
    above = [c for c in order if ratio[c] > 1]
    if above:
        title = f"The fork uses less memory than upstream in every case except {', '.join(above)}"
    else:
        title = "The fork uses less memory than upstream in every case"
    subtitle = "Peak memory (RSS) of the fork divided by upstream's, each case at its largest grid, largest over its thread counts."
    fig, (ax,) = new_figure(theme, title, subtitle, height=5.8, left=2.85, right=0.45)
    y = range(len(order))
    bars = ax.barh(list(y), [ratio[c] for c in order], height=0.62, color=theme.fork)
    bar_value_labels(ax, bars, [f"{ratio[c]:.2f}" for c in order], theme)
    ax.axvline(1.0, color=theme.muted, linewidth=1.2, linestyle=(0, (5, 3)))
    ax.annotate("upstream", xy=(1.0, 1), xycoords=("data", "axes fraction"), xytext=(0, 2),
                textcoords="offset points", ha="center", va="bottom", fontsize=9, color=theme.muted)
    ax.set_yticks(list(y))
    ax.set_yticklabels([f"{c}, {largest[c]['grid']}" for c in order], color=theme.ink, fontsize=9.5)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, 1.15)
    ax.set_xlabel("Peak memory, fork ÷ upstream")
    ax.xaxis.grid(True, color=theme.grid, linewidth=0.8)
    ax.set_axisbelow(True)
    return fig


def fig_memory_4096(data, theme):
    side = 4096
    laws = ["mode2_slip_weakening_3d", "mode2_rate_state_3d"]  # the maintainers' two production laws
    rows = [r for r in data["final-run"] if r["case"] in laws and r["tier"] == "xlarge"]
    measured = max(rows, key=lambda r: r["upstream_rss_mib"])
    scale = side * side / grid_points(measured["grid"])
    upstream_gb = measured["upstream_rss_mib"] * scale * MIB_TO_GB
    fork_gb = measured["fork_rss_mib"] * scale * MIB_TO_GB
    requests = [16, 32, 64]
    title = "At 4096x4096 both need the 64-core request"
    subtitle = (f"Peak memory extrapolated from the measured {measured['grid']} runs, against what "
                f"a request of 16, 32 or 64 cores gives at {GB_PER_CORE} GB per core.")
    fig, (ax,) = new_figure(theme, title, subtitle, height=3.5, legend_rows=1.6, left=0.25, right=0.35)
    values = [("upstream", upstream_gb, theme.upstream, theme.on_upstream),
              ("fork", fork_gb, theme.fork, theme.on_fork)]
    for y, (name, gb, color, text_color) in enumerate(values):
        ax.barh(y, gb, height=0.55, color=color, zorder=2)
        ax.annotate(f"{name}: about {round(gb, -1):.0f} GB", xy=(0, y), xytext=(6, 0),
                    textcoords="offset points", va="center", ha="left", fontsize=10, color=text_color)
    for cores in requests:
        gb = cores * GB_PER_CORE
        ax.axvline(gb, color=theme.muted, linewidth=1.2, linestyle=(0, (5, 3)), zorder=1)
        ax.annotate(f"{cores} cores\n{gb} GB", xy=(gb, 1), xycoords=("data", "axes fraction"),
                    xytext=(0, 3), textcoords="offset points", ha="center", va="bottom",
                    fontsize=9, color=theme.muted)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, requests[-1] * GB_PER_CORE * 1.12)
    ax.set_ylim(1.5, -0.95)
    ax.set_xlabel("Peak memory at 4096x4096 (GB, extrapolated)")
    return fig


def fig_epyc9654_speedup(data, theme):
    rows = sorted(data["epyc9654-speedup"], key=lambda r: r["threads"])
    lo, hi = min(map(speedup, rows)), max(map(speedup, rows))
    title = f"On one socket of a 96-core server the fork stays {lo:.0f}x to {hi:.0f}x faster at 16, 32 and 64 threads"
    subtitle = ("rough_surface_3d 1024x1024, 600 steps, whole run, AMD EPYC 9654 shared with "
                "other users; 64 threads bound, two runs each. Two sockets: not measured.")
    fig, (ax,) = new_figure(theme, title, subtitle, height=4.2, legend_rows=1)
    width = 0.36
    x = range(len(rows))
    up = ax.bar([i - width / 2 - 0.02 for i in x], [r["upstream_s"] for r in rows], width, color=theme.upstream)
    fk = ax.bar([i + width / 2 + 0.02 for i in x], [r["fork_s"] for r in rows], width, color=theme.fork)
    bar_value_labels(ax, up, [fmt_seconds(r["upstream_s"]) for r in rows], theme, horizontal=False)
    bar_value_labels(ax, fk, [fmt_seconds(r["fork_s"]) for r in rows], theme, horizontal=False)
    ax.set_xticks(list(x))
    ax.set_xticklabels([f"{r['threads']} threads" for r in rows], color=theme.ink)
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("Wall time (seconds)")
    horizontal_grid(ax, theme)
    add_legend(fig, [swatch("upstream", theme.upstream), swatch("fork", theme.fork)], ncol=2)
    return fig


def fig_epyc9654_scaling(data, theme):
    rows = data["epyc9654-scaling"]
    one = rows_of(rows, threads=1)[0]["fork_time_loop_s"]
    title = "The time loop gains little beyond 32 threads; two 64-thread runs differed twofold"
    subtitle = ("rough_surface_3d 1024x1024, 600 steps, time loop only, AMD EPYC 9654 shared "
                "with other users.")
    fig, (ax,) = new_figure(theme, title, subtitle, height=4.6, legend_rows=2)
    counts = sorted({r["threads"] for r in rows})
    ax.plot(counts, [one / t for t in counts], color=theme.muted, linewidth=1.2, linestyle=(0, (5, 3)), zorder=1)
    styles = {("none", "timed"): ("o", theme.series[0], True, "unbound threads"),
              ("close", "timed"): ("s", theme.series[1], True, "bound threads"),
              ("close", "profiled"): ("s", theme.series[1], False, "bound threads, the profiled run")}
    handles = []
    for key, (marker, color, filled, label) in styles.items():
        pts = sorted((r["threads"], r["fork_time_loop_s"]) for r in rows if (r["binding"], r["run"]) == key)
        if key == ("none", "timed"):
            ax.plot([p[0] for p in pts], [p[1] for p in pts], color=color, linewidth=2, zorder=2)
        ax.plot([p[0] for p in pts], [p[1] for p in pts], linestyle="none", marker=marker, markersize=7.5,
                color=color, markerfacecolor=color if filled else theme.surface,
                markeredgecolor=theme.surface if filled else color, markeredgewidth=1.5 if filled else 1.8,
                zorder=3)
        handles.append(Line2D([], [], linestyle="none", marker=marker, markersize=7, color=color,
                              markerfacecolor=color if filled else theme.surface,
                              markeredgecolor=theme.surface if filled else color, label=label))
    handles.append(Line2D([], [], color=theme.muted, linewidth=1.2, linestyle=(0, (5, 3)),
                          label="perfect scaling from 1 thread"))
    add_legend(fig, handles, ncol=2)
    sixty_four = sorted(r["fork_time_loop_s"] for r in rows_of(rows, threads=64))
    ax.plot([64, 64], sixty_four, color=theme.series[1], linewidth=1.2, zorder=2)
    thread_axis(ax, counts)
    ax.set_yscale("log")
    ticks = [5, 10, 20, 50, 100, 200, 400]
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_yticklabels([str(t) for t in ticks])
    ax.set_ylim(4, 450)
    ax.set_ylabel("Time loop (seconds, log scale)")
    horizontal_grid(ax, theme)
    return fig


def fig_epyc9654_huge_pages(data, theme):
    rows = data["epyc9654-huge-pages"]
    title = "On fragmented memory, turning the huge-page hint off shortens every run, mostly in set-up"
    subtitle = ("rough_surface_3d 1024x1024, 600 steps, AMD EPYC 9654 shared with other users.\n"
                "CRACKLET_HUGE_PAGES=0 turns the hint off; it stays on by default.")
    fig, (ax,) = new_figure(theme, title, subtitle, height=3.9, legend_rows=1, left=1.75, right=0.55)
    labels, loops, rests = [], [], []
    for r in sorted(rows, key=lambda r: (r["threads"], r["variant"] != "huge page hint")):
        labels.append(f"{r['threads']} threads, {'hint on' if r['variant'] == 'huge page hint' else 'hint off'}")
        loops.append(r["fork_time_loop_s"])
        rests.append(r["fork_wall_s"] - r["fork_time_loop_s"])
    y = list(range(len(labels)))
    ax.barh(y, loops, height=0.55, color=theme.fork)
    total = ax.barh(y, rests, left=loops, height=0.55, color=theme.upstream,
                    edgecolor=theme.surface, linewidth=1.5)
    for bar, loop, rest in zip(total, loops, rests):
        ax.annotate(fmt_seconds(loop + rest), xy=(loop + rest, bar.get_y() + bar.get_height() / 2),
                    xytext=(4, 0), textcoords="offset points", va="center", fontsize=9.5, color=theme.ink)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, color=theme.ink)
    ax.tick_params(axis="y", length=0)
    ax.invert_yaxis()
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Wall time of the whole run (seconds)")
    ax.xaxis.grid(True, color=theme.grid, linewidth=0.8)
    ax.set_axisbelow(True)
    add_legend(fig, [swatch("time loop", theme.fork), swatch("set-up and output", theme.upstream)], ncol=2)
    return fig


def fig_intel_icelake(data, theme):
    rows = data["intel-icelake"]
    low = below_target(rows)
    title = ("On a 4-core Intel Ice Lake machine every measured row is above 10x" if not low
             else f"On a 4-core Intel Ice Lake machine {len(low)} rows are below 10x")
    subtitle = ("Whole run, upstream and fork in one session, two repetitions. 8 threads "
                f"means 4 cores with two hardware threads each. Lowest {min(map(speedup, rows)):.1f}x.")
    fig, (ax,) = new_figure(theme, title, subtitle, height=5.1, legend_rows=3, right=0.65)
    handles = []
    for i, case in enumerate(INTEL_CASES):
        color, marker = theme.series[i], MARKERS[i]
        plot_speedup_series(ax, theme, rows_of(rows, case=case), color, marker)
        handles.append(series_handle(case, color, marker, theme))
    add_legend(fig, handles, ncol=2)
    target_line(ax, theme)
    thread_axis(ax, sorted({r["threads"] for r in rows}))
    speedup_axis(ax, theme)
    return fig


def fig_speedup_progress(data, theme):
    rows = data["official-runs"]
    stages = list(dict.fromkeys(r["stage"] for r in rows))  # in file order, oldest first
    cases = [c for c in PRODUCTION_3D + OTHER_3D + CASES_2D if any(r["case"] == c for r in rows)]
    title = "Speedup in the three official runs: the 3D cases gained most at 16 threads, the 2D cases least"
    subtitle = ("Whole run, standard tier, 16-core AMD EPYC Milan, each run against the same upstream "
                "baseline. Agent jobs disturbed some 16-thread runs of the first.")
    fig, axes = new_figure(theme, title, subtitle, height=7.6, nrows=2, legend_rows=2, left=2.05, right=0.65,
                           hspace=0.3)
    markers = ["o", "s", "D"]
    for ax, threads in zip(axes, [1, 16]):
        for y, case in enumerate(cases):
            values = [speedup(rows_of(rows, case=case, threads=threads, stage=st)[0]) for st in stages]
            ax.plot([min(values), max(values)], [y, y], color=theme.grid, linewidth=2.5, zorder=1,
                    solid_capstyle="round")
            for i, v in enumerate(values):
                ax.plot([v], [y], marker=markers[i], markersize=7, linestyle="none", color=theme.stages[i],
                        markeredgecolor=theme.surface, markeredgewidth=1.2, zorder=2 + i)
        ax.axvline(SPEEDUP_TARGET, color=theme.muted, linewidth=1.2, linestyle=(0, (5, 3)), zorder=0)
        ax.set_yticks(range(len(cases)))
        ax.set_yticklabels(cases, color=theme.ink, fontsize=9.5)
        ax.set_ylim(len(cases) - 0.5, -0.5)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_title(f"{threads} thread{'s' if threads > 1 else ''}", loc="left", fontsize=9.5,
                     color=theme.muted, pad=4, x=-0.8)
        ax.set_xlim(4, 21)
        ax.xaxis.set_major_locator(FixedLocator(range(5, 21, 5)))
        ax.set_xticklabels([f"{v}x" for v in range(5, 21, 5)])
        ax.xaxis.grid(True, color=theme.grid, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.annotate("10x", xy=(SPEEDUP_TARGET, 1), xycoords=("data", "axes fraction"), xytext=(0, 2),
                    textcoords="offset points", ha="center", va="bottom", fontsize=9, color=theme.muted)
    axes[-1].set_xlabel("Speedup over upstream")
    commits = {r["stage"]: r["run"] for r in rows}
    add_legend(fig, [Line2D([], [], linestyle="none", marker=markers[i], markersize=7, color=theme.stages[i],
                            markeredgecolor=theme.surface, label=f"{commits[st]}, {st}")
                     for i, st in enumerate(stages)], ncol=2)
    return fig


def fig_single_precision_history(data, theme):
    rows = data["single-precision-history"]
    worst = max(r["max_rel"] for r in rows)
    bound_exponent = math.ceil(math.log10(worst))
    growing = []  # cases whose difference at the end is more than twice their first value
    for case in SINGLE_PRECISION_CASES:
        series = sorted(rows_of(rows, case=case), key=lambda r: r["step"])
        if series and series[-1]["max_rel"] > 2 * series[0]["max_rel"]:
            growing.append(case)
    title = f"Single-precision history: below 1e{bound_exponent} of the default build"
    if growing:
        title += ", growing in " + (" and ".join(growing) if len(growing) < 3
                                    else ", ".join(growing[:-1]) + " and " + growing[-1])
    else:
        title += ", not growing with the run"
    subtitle = ("Largest difference over each field, relative to the field's largest value, "
                "at several steps of one run of each case. Dashed: the 1e-9 tolerance; dotted: "
                "the default build against upstream.")
    fig, (ax,) = new_figure(theme, title, subtitle, height=5.4, legend_rows=5, right=0.35)
    for i, case in enumerate(SINGLE_PRECISION_CASES):
        series = sorted(rows_of(rows, case=case), key=lambda r: r["step"])
        if not series:
            continue
        color, marker = theme.series[i], MARKERS[i]
        ax.plot([r["step"] for r in series], [r["max_rel"] for r in series], color=color, linewidth=2,
                marker=marker, markersize=6, markeredgecolor=theme.surface, markeredgewidth=1.2,
                solid_capstyle="round", zorder=3, label=f"{case}, {series[0]['grid']}")
    for value, style in ((FIELD_TOLERANCE, (0, (5, 3))), (UPSTREAM_DIFFERENCE, (0, (1, 2)))):
        ax.axhline(value, color=theme.muted, linewidth=1.2, linestyle=style, zorder=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-12, 1e-5)
    ax.xaxis.set_major_locator(FixedLocator([100, 1000, 10000]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels(["100", "1000", "10 000"])
    ax.set_xlabel("Time steps run")
    ax.set_ylabel("Difference / field maximum")
    horizontal_grid(ax, theme)
    add_legend(fig, ax.get_legend_handles_labels()[0], ncol=1)
    return fig


# The two figures of docs/further-improvements.md draw estimates from desk
# studies, not measurements; their data files say so in their first lines.
EFFORT_GROUPS = {"hours": "Hours", "days": "Days", "weeks": "Weeks", "months": "One to five months"}
SPEEDUP_TICKS = [1, 1.5, 2, 3, 10, 50]
COMPRESSED_SPEEDUP = 5  # above this the axis is a narrow strip, so the range is also written out


def time_saved(speedup_factor):
    """Share of the run time a speedup saves: 1.25x saves 20%, 2x 50%, 10x 90%."""
    return 1 - 1 / speedup_factor


def fig_improvements_effort(data, theme):
    rows = data["further-improvements"]
    title = ("Among exact changes, one engine gains most for weeks of work; "
             "larger factors take months and other hardware")
    subtitle = ("Estimated speedup of a 4096x4096 production run, grouped by the effort of one person "
                "without AI. Bar: the range; marker: its middle. Estimates, not measurements.")
    # One line per idea, under a heading line per effort group, sorted by the middle of the range
    lines = []  # (label, row or None for a heading)
    for group, heading in EFFORT_GROUPS.items():
        members = [r for r in rows if r["effort"] == group]
        members.sort(key=lambda r: -(time_saved(r["speed_lo"]) + time_saved(r["speed_hi"])))
        lines.append((heading, None))
        lines += [(r["label"], r) for r in members]
    height = 2.6 + 0.24 * len(lines)
    fig, (ax,) = new_figure(theme, title, subtitle, height=height, legend_rows=1, left=2.2, right=0.4)
    for y, (label, row) in enumerate(lines):
        if row is None:
            continue
        exact = row["exact"] == "yes"
        color = theme.fork if exact else theme.series[1]
        lo, hi = time_saved(row["speed_lo"]), time_saved(row["speed_hi"])
        compressed = row["speed_lo"] >= COMPRESSED_SPEEDUP
        ax.plot([lo, hi], [y, y], color=color, linewidth=5, alpha=0.45, solid_capstyle="butt", zorder=2)
        ax.plot([lo, hi], [y, y], marker="|", markersize=9, markeredgewidth=1.5, linestyle="none",
                color=color, zorder=2)  # the ends of the range, visible beside the marker on short bars
        ax.plot([(lo + hi) / 2], [y], marker="o", markersize=4.5 if compressed else 7, linestyle="none",
                color=color, markerfacecolor=color if exact else theme.surface,
                markeredgecolor=theme.surface if exact else color,
                markeredgewidth=(0.8 if compressed else 1.2) if exact else 1.8, zorder=3)
        if compressed:
            ax.annotate(f"{row['speed_lo']:g}x to {row['speed_hi']:g}x", xy=(lo, y), xytext=(-6, 0),
                        textcoords="offset points", ha="right", va="center", fontsize=9, color=theme.ink)
    ax.set_yticks(range(len(lines)))
    ax.set_yticklabels([label for label, _ in lines], fontsize=9.5)
    for tick, (_, row) in zip(ax.get_yticklabels(), lines):
        tick.set_color(theme.ink if row else theme.muted)
        if row is None:
            tick.set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(lines) - 0.5, -0.6)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, time_saved(SPEEDUP_TICKS[-1]) + 0.015)  # bars from 1x start at the axis
    ax.xaxis.set_major_locator(FixedLocator([time_saved(f) for f in SPEEDUP_TICKS]))
    ax.set_xticklabels([f"{f:g}x" for f in SPEEDUP_TICKS])
    # 10x and 50x are close on this axis: their labels lean away from each other
    labels = ax.get_xticklabels()
    labels[-2].set_horizontalalignment("right")
    labels[-1].set_horizontalalignment("left")
    ax.xaxis.grid(True, color=theme.grid, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.set_xlabel("Speedup (spaced by time saved)")
    add_legend(fig, [Line2D([], [], linestyle="none", marker="o", markersize=7, color=theme.fork,
                            markeredgecolor=theme.surface, label="same results"),
                     Line2D([], [], linestyle="none", marker="o", markersize=7, color=theme.series[1],
                            markerfacecolor=theme.surface, markeredgewidth=1.8, label="results change")],
               ncol=2)
    return fig


def fig_memory_options_4096(data, theme):
    rows = data["memory-options-4096"]
    requests = [16, 32, 64]
    limit_gb = {cores: cores * MIB_PER_CORE * 1024**2 / 1e9 for cores in requests}  # the data are decimal GB
    smallest = limit_gb[requests[0]]
    closest_exact = min(r["gb_hi"] for r in rows if r["exact"] == "yes")
    if closest_exact <= 0.9 * smallest:
        sixteen = "exact changes reach 16 cores too"
    elif closest_exact <= smallest:
        sixteen = "exact changes only reach the edge of 16 cores"
    else:
        sixteen = "16 cores need an approximation"
    title = f"With one engine both laws fit the 32-core request; {sixteen}"
    subtitle = (f"Estimated peak memory at 4096x4096 (only today's figure is extrapolated from measured runs), "
                f"against what 16, 32 or 64 cores give at {MIB_PER_CORE} MiB per core.")
    fig, (ax,) = new_figure(theme, title, subtitle, height=5.9, legend_rows=2.4, left=2.2, right=0.2)
    for y, row in enumerate(rows):
        color = (theme.upstream if row["label"] == "today"
                 else theme.fork if row["exact"] == "yes" else theme.series[1])
        middle = (row["gb_lo"] + row["gb_hi"]) / 2
        ax.barh(y, middle, height=0.6, color=color, zorder=2)
        if row["gb_hi"] - row["gb_lo"] > 10:
            ax.plot([row["gb_lo"], row["gb_hi"]], [y, y], color=theme.ink, linewidth=1.2, zorder=3)
        if row["gb_hi"] > row["gb_lo"]:
            text = f"{row['gb_lo']:.0f} to {row['gb_hi']:.0f} GB"
        else:
            text = f"about {middle:.0f} GB"
        ax.annotate(text, xy=(row["gb_hi"], y), xytext=(4, 0), textcoords="offset points",
                    va="center", ha="left", fontsize=9, color=theme.ink, zorder=4,
                    bbox=dict(boxstyle="square,pad=0.15", facecolor=theme.surface, edgecolor="none"))
    for cores in requests:
        gb = limit_gb[cores]
        ax.axvline(gb, color=theme.muted, linewidth=1.2, linestyle=(0, (5, 3)), zorder=1)
        ax.annotate(f"{cores} cores\n{gb:.0f} GB", xy=(gb, 1), xycoords=("data", "axes fraction"),
                    xytext=(0, 3), textcoords="offset points", ha="center", va="bottom",
                    fontsize=9, color=theme.muted)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r["label"] + (f"\n({r['law']} only)" if r["law"] else "") for r in rows],
                       color=theme.ink, fontsize=9.5)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, limit_gb[requests[-1]] * 1.04)
    ax.set_xlabel("Peak memory (GB, estimated)")
    add_legend(fig, [swatch("today", theme.upstream), swatch("same results", theme.fork),
                     swatch("results change", theme.series[1])], ncol=3)
    return fig


FIGURES = {
    "speedup-production-3d": fig_speedup_production_3d,
    "speedup-other-3d": fig_speedup_other_3d,
    "speedup-2d": fig_speedup_2d,
    "wall-time-1024": fig_wall_time_largest,
    "speedup-grid-size": fig_speedup_grid_size,
    "memory-ratio": fig_memory_ratio,
    "memory-4096": fig_memory_4096,
    "intel-icelake": fig_intel_icelake,
    "epyc9654-speedup": fig_epyc9654_speedup,
    "epyc9654-scaling": fig_epyc9654_scaling,
    "epyc9654-huge-pages": fig_epyc9654_huge_pages,
    "speedup-progress": fig_speedup_progress,
    "improvements-effort": fig_improvements_effort,
    "memory-options-4096": fig_memory_options_4096,
    "single-precision-history": fig_single_precision_history,
}


# --------------------------------------------------------------- output ----

def check_text_fits(fig, name):
    """Stop if any text sticks out of the figure, which a long title or label would do."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    box = fig.bbox
    artists = list(fig.texts) + [t for ax in fig.axes for t in ax.texts]
    for ax in fig.axes:  # tick labels inside the axis limits; matplotlib hides the others
        x0, x1 = sorted(ax.get_xlim())
        y0, y1 = sorted(ax.get_ylim())
        artists += [t for t in ax.get_xticklabels() if x0 <= t.get_position()[0] <= x1]
        artists += [t for t in ax.get_yticklabels() if y0 <= t.get_position()[1] <= y1]
    artists += [ax.xaxis.label for ax in fig.axes] + [ax.yaxis.label for ax in fig.axes]
    artists += [t for legend in fig.legends for t in legend.get_texts()]
    for artist in artists:
        if not artist.get_visible() or not artist.get_text():
            continue
        ext = artist.get_window_extent(renderer)
        if ext.x0 < box.x0 - 0.5 or ext.x1 > box.x1 + 0.5 or ext.y0 < box.y0 - 0.5 or ext.y1 > box.y1 + 0.5:
            sys.exit(f"{name}: text {artist.get_text()!r} does not fit in the figure")


def write_svg(fig, path):
    check_text_fits(fig, path.name)
    title = escape(fig.accessible_title)
    fig.savefig(path, format="svg", metadata={"Date": None})
    plt.close(fig)
    svg = path.read_text()
    svg = re.sub(r"(<svg [^>]*>)", lambda m: f"{m.group(1)}\n <title>{title}</title>", svg, count=1)
    # Layout was measured with DejaVu Sans, which is wider than the fonts of the
    # stack, so text drawn in any of them fits the space it was given.
    svg = re.sub(r"font-family:\s*'?DejaVu Sans'?", f"font-family: {FONT_STACK}", svg)
    svg = re.sub(r"font: (\d+(?:\.\d+)?px) 'DejaVu Sans'", rf"font: \1 {FONT_STACK}", svg)
    path.write_text(svg)


def main(selection):
    data = {p.stem: read_csv(p.stem) for p in DATA.glob("*.csv")}
    names = [n for n in FIGURES if not selection or any(s in n for s in selection)]
    if not names:
        sys.exit(f"no figure matches {selection}; figures: {', '.join(FIGURES)}")
    for name in names:
        for theme in THEMES:
            path = HERE / f"{name}-{theme.name}.svg"
            write_svg(FIGURES[name](data, theme), path)
            print(path.relative_to(HERE.parent.parent))


if __name__ == "__main__":
    main(sys.argv[1:])
