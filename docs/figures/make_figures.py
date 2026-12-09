#!/usr/bin/env python3
"""Draw the result figures of the documentation from the CSV files in data/.

    python3 docs/figures/make_figures.py            # every figure and diagram
    python3 docs/figures/make_figures.py memory     # those whose name contains "memory"

Needs matplotlib (a developer tool, not a build dependency). Each figure is
written twice, as <name>-light.svg and <name>-dark.svg, for GitHub's light and
dark themes; the Markdown pages pick one with a <picture> element. The diagram
of docs/diagrams/ that shows measured numbers (gains-multiply.svg) is drawn by
hand; this script rewrites the text of its elements that carry an id from the
same data (DIAGRAMS at the end).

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
MIB_PER_CORE = 7000  # memory per requested core on the maintainers' cluster nodes (SLURM's unit)
CORE_REQUESTS = [16, 32, 64]  # the requests the memory figures compare with
MIB_TO_GB = 1024**2 / 1e9  # GB = 1e9 bytes: 16, 32 and 64 cores give 117, 235 and 470 GB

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
# Cases of the single-precision history figure, each from one run with field
# dumps at several steps (slip weakening at 512x512, where the crack grows for
# the whole run)
SINGLE_PRECISION_CASES = ["viscoelastic_2d", "mode2_slip_weakening_3d", "rough_surface_3d",
                          "mode2_rate_state_3d", "mode2_rate_state_2d"]
FIELD_TOLERANCE = 1e-9  # benchmarks/compare.py --field-tol default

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
                "label", "effort", "exact", "law", "kind", "projected", "key", "branch"}


def read_csv(name):
    """Rows of data/<name>.csv, with the numeric cells converted to numbers.

    Lines starting with "#" are comments (a file of estimates says so there).
    """
    def convert(column, value):
        if column in TEXT_COLUMNS or value == "":
            return value
        if column == "value":  # final-run-info.csv: a number or a text
            try:
                return float(value)
            except ValueError:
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


def run_info(data):
    """The facts of the benchmark run behind final-run.csv, from final-run-info.csv."""
    return {r["key"]: r["value"] for r in data["final-run-info"]}


def request_gb(cores):
    """Memory a request of this many cores gives, in GB (1e9 bytes)."""
    return cores * MIB_PER_CORE * MIB_TO_GB


def smallest_request(gb):
    """Smallest core request whose memory holds gb, or None if none of them does."""
    return next((c for c in CORE_REQUESTS if gb <= request_gb(c)), None)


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
    """A thin dashed line at 10x, labelled "10x" in the right margin. The pages that
    show it say what it is (the fork's own target, docs/appendix/measurements.md)."""
    ax.axhline(SPEEDUP_TARGET, color=theme.muted, linewidth=1.2, linestyle=(0, (5, 3)), zorder=1)
    ax.annotate("10x", xy=(1, SPEEDUP_TARGET), xycoords=("axes fraction", "data"),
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
    """Speedup from bottom to top, raised in steps of 5x so that every point of the figure shows."""
    lines = [line for panel in ax.figure.axes for line in panel.get_lines()]
    highest = max((max(line.get_ydata(), default=0) for line in lines), default=0)
    top = max(top, 5 * math.ceil(highest * 1.04 / 5))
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


def text_on(theme, color):
    """Colour of a text drawn on a bar of this colour."""
    if color == theme.upstream:
        return theme.on_upstream
    if color == theme.fork:
        return theme.on_fork
    return "#0b0b0b"  # the orange of "results change", in both themes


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


def fmt_factor(x):
    """A speedup or ratio with one decimal, without a trailing ".0": 12.5, 8.1, 22."""
    text = f"{x:.1f}"
    return text[:-2] if text.endswith(".0") else text


def fmt_speedup(x):
    """A speedup in a title: whole from 10 up, else with one decimal: 6.5, 22."""
    return f"{x:.0f}" if x >= 10 else fmt_factor(x)


# ------------------------------------------------------------- figures ----

def fig_speedup_production_3d(data, theme):
    rows = [r for r in data["final-run"] if r["case"] in PRODUCTION_3D and r["tier"] == "standard"]
    lowest = min(rows, key=speedup)
    lo, hi = min(map(speedup, rows)), max(map(speedup, rows))
    grids = ", ".join(sorted({r["grid"] for r in rows}))
    grows = all(speedup(max(rows_of(rows, case=c), key=lambda r: r["threads"]))
                > speedup(min(rows_of(rows, case=c), key=lambda r: r["threads"])) for c in PRODUCTION_3D)
    title = (f"Production 3D cases at {grids}: {fmt_speedup(lo)}x to {fmt_speedup(hi)}x"
             + (", higher with more threads" if grows else ""))
    subtitle = (f"Whole run, {run_info(data)['machine']}.\n"
                f"Lowest: {lowest['case']} at {lowest['threads']} "
                f"thread{'s' if lowest['threads'] > 1 else ''}, {speedup(lowest):.1f}x.")
    fig, (ax,) = new_figure(theme, title, subtitle, height=4.6, legend_rows=2, right=0.3)
    handles = []
    for i, case in enumerate(PRODUCTION_3D):
        color, marker = theme.series[i], MARKERS[i]
        plot_speedup_series(ax, theme, rows_of(rows, case=case), color, marker)
        handles.append(series_handle(case, color, marker, theme))
    add_legend(fig, handles, ncol=2)
    thread_axis(ax, THREAD_COUNTS)
    speedup_axis(ax, theme)
    return fig


def fig_speedup_other_3d(data, theme):
    rows = [r for r in data["final-run"] if r["case"] in OTHER_3D]
    low = below_target(rows)
    machine = run_info(data)["machine"]
    title = f"Other 3D cases: {fmt_speedup(min(map(speedup, rows)))}x to {fmt_speedup(max(map(speedup, rows)))}x"
    lowest = f"{len(low)} of {len(rows)} rows below 10x, the lowest {min(speedup(r) for r in low):.1f}x. " if low else ""
    subtitle = (f"{lowest}Whole run, {machine}.\n"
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
    count = f"{len(low)} of {len(rows)} rows below 10x" if low else ""
    falls = all(speedup(max(rows_of(rows, case=c), key=lambda r: r["threads"]))
                < speedup(min(rows_of(rows, case=c), key=lambda r: r["threads"])) for c in CASES_2D)
    title = (f"2D cases: {fmt_speedup(min(map(speedup, rows)))}x to {fmt_speedup(max(map(speedup, rows)))}x"
             + (", lower with more threads" if falls else ""))
    faster = "Every row faster than upstream" if min(map(speedup, rows)) > 1 else "Some rows slower than upstream"
    lowest = f"; the lowest {min(map(speedup, low)):.1f}x" if low else ""
    subtitle = (f"{count + '. ' if count else ''}{faster}{lowest}. "
                f"Whole run, {run_info(data)['machine']}.")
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
    subtitle = f"Whole run, {run_info(data)['machine']}."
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

    def mean_speedup(side, threads):
        values = [speedup(r) for r in rows if r["threads"] == threads and int(r["grid"].split("x")[0]) == side]
        return sum(values) / len(values) if values else None

    # How the mean over the cases at 16 threads moves from one grid to the next: by more than
    # 10% is a fall or a rise, less is level
    means = [m for m in (mean_speedup(side, 16) for side in sides) if m is not None]
    moves = ["falls" if b < 0.9 * a else "rises" if b > 1.1 * a else "holds" for a, b in zip(means, means[1:])]
    if moves and all(m == "holds" for m in moves):
        trend = "The speedup holds as the grid grows"
    elif len(moves) >= 2 and moves[0] != "holds" and all(m == "holds" for m in moves[1:]):
        trend = f"The speedup {moves[0]} from {sides[0]}x{sides[0]} to {sides[1]}x{sides[1]}, then holds"
    elif "falls" in moves and "rises" not in moves:
        trend = "The speedup falls as the grid grows"
    else:
        trend = "The speedup changes with the grid"
    title = f"{trend}; larger grids were not measured"
    missing_4 = [s for s in sides if mean_speedup(s, 4) is None]
    bottom = "Bottom: 4 threads" + (f", where {', '.join(f'{s}x{s}' for s in missing_4)} was not run."
                                    if missing_4 else ".")
    subtitle = (f"Whole run, {run_info(data)['machine']}. The maintainers run 4096x4096.\n"
                f"Top: 16 threads. {bottom}")
    fig, axes = new_figure(theme, title, subtitle, height=6.9, nrows=2, legend_rows=2, right=0.3)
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
        ax.text(unmeasured[0] * 1.41, 0.93, "not measured", ha="center", va="top", fontsize=9.5,
                color=theme.muted, transform=ax.get_xaxis_transform())
        ax.set_title(f"{threads} threads", loc="left", fontsize=9.5, color=theme.muted, pad=4)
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


MEMORY_SIDE = 4096  # the maintainers' production grid


def memory_4096_bars(data):
    """Peak memory at 4096x4096 in GB of upstream and of three builds of the fork, and the grid measured.

    Upstream and the fork with two engines come from the largest grid of the two
    production laws in final-run.csv; slip weakening is the law that keeps two
    engines. One engine and single precision scale the fork's two-engine peak by
    the ratio data/memory-4096.csv measured against two engines. Every peak grows
    with the grid points, so each is extrapolated linearly in them.
    """
    laws = {"slip weakening": "mode2_slip_weakening_3d", "rate and state": "mode2_rate_state_3d"}
    rows = [r for r in data["final-run"] if r["case"] in laws.values()]
    largest = max(grid_points(r["grid"]) for r in rows)
    rows = [r for r in rows if grid_points(r["grid"]) == largest]
    scale = MEMORY_SIDE * MEMORY_SIDE / largest * MIB_TO_GB
    two_engines = max(r["fork_rss_mib"] for r in rows if r["case"] == laws["slip weakening"]) * scale
    ratio = {r["variant"]: r["variant_rss_mib"] / r["default_rss_mib"] for r in data["memory-4096"]}
    bars = {
        "upstream": max(r["upstream_rss_mib"] for r in rows) * scale,
        "two engines": two_engines,
        "one engine": two_engines * ratio["one engine"],
        "single precision": two_engines * ratio["single precision"],
    }
    return bars, rows[0]["grid"]


def fig_memory_4096(data, theme):
    bars, grid = memory_4096_bars(data)

    def cores(gb):
        n = smallest_request(gb)
        return str(n) if n else f"more than {CORE_REQUESTS[-1]}"
    one, two = (cores(bars[k]) for k in ("one engine", "two engines"))
    title = f"At 4096x4096 rate and state fits {one} cores; slip weakening needs {two}"
    if cores(bars["upstream"]) == two:
        title += ", as upstream does"
    # The single-precision option is not offered in the title: for slip weakening it
    # needs an exactly zero normal load, which the subtitle says
    subtitle = (f"Peak memory extrapolated from {grid} runs, against what a request of 16, 32 or 64 cores "
                f"gives at {MIB_PER_CORE} MiB per core. Orange: an option that moves results by about 1e-6, "
                "for slip weakening only with an exactly zero normal load.")
    fig, (ax,) = new_figure(theme, title, subtitle, height=4.9, left=0.8, right=0.8, bottom=0.75)
    columns = [("upstream", "upstream", theme.upstream),
               ("two engines", "fork, two\nengines (slip\nweakening)", theme.fork),
               ("one engine", "fork, one\nengine (rate\nand state)", theme.fork),
               ("single precision", "fork, single-\nprecision\noption", theme.series[1])]
    limits = [request_gb(c) for c in CORE_REQUESTS]
    top = limits[-1] * 1.1
    for x, (key, _, color) in enumerate(columns):
        ax.bar(x, bars[key], width=0.62, color=color, zorder=2)
    for cores_, gb in zip(CORE_REQUESTS, limits):
        ax.axhline(gb, color=theme.muted, linewidth=1.2, linestyle=(0, (5, 3)), zorder=1)
        ax.annotate(f"{cores_} cores\n{gb:.0f} GB", xy=(1, gb), xycoords=("axes fraction", "data"),
                    xytext=(5, 0), textcoords="offset points", ha="left", va="center",
                    fontsize=9, color=theme.muted, linespacing=1.1)
    ax.set_xlim(-0.55, len(columns) - 0.45)
    ax.set_ylim(0, top)
    # A value sits above its bar unless a request line runs through that place;
    # then it goes inside the top of the bar
    fig.canvas.draw()
    to_display = ax.transData.transform
    for x, (key, _, color) in enumerate(columns):
        gb = bars[key]
        label = ax.annotate(f"{gb:.0f} GB", xy=(x, gb), xytext=(0, 3),
                            textcoords="offset points", ha="center", va="bottom", fontsize=9.5,
                            color=theme.ink, zorder=3)
        box = label.get_window_extent(fig.canvas.get_renderer())
        if any(box.y0 - 2 <= to_display((0, g))[1] <= box.y1 + 2 for g in limits):
            label.set_position((0, -4))
            label.set_va("top")
            label.set_color(text_on(theme, color))
    ax.set_xticks(range(len(columns)))
    ax.set_xticklabels([text for _, text, _ in columns], color=theme.ink, fontsize=9.5, linespacing=1.15)
    ax.tick_params(axis="x", length=0)
    ax.set_yticks([0, 100, 200, 300, 400, 500])
    ax.set_ylabel("Peak memory at 4096x4096 (GB)")
    ax.grid(False)
    return fig


def fig_speedup_all_cases(data, theme):
    """One row per case: the speedup at 1 thread and at 16 threads, joined by an arrow
    from the first to the second, so that the direction shows which cases gain from
    threads and which lose."""
    rows = [r for r in data["final-run"] if r["tier"] == "standard"]
    groups = [("Production 3D", PRODUCTION_3D), ("Other 3D", OTHER_3D), ("2D", CASES_2D)]
    ends = {}  # case: (speedup at 1 thread, speedup at 16 threads)
    for case in PRODUCTION_3D + OTHER_3D + CASES_2D:
        by_threads = {r["threads"]: r for r in rows_of(rows, case=case)}
        if 1 in by_threads and 16 in by_threads:
            ends[case] = (speedup(by_threads[1]), speedup(by_threads[16]))

    def described(cases, what, kind):
        n = sum(1 for c in cases if c in ends and what(*ends[c]))
        total = sum(1 for c in cases if c in ends)
        return f"every {kind} case" if n == total else f"{n} of {total} {kind} cases"
    cases_3d = PRODUCTION_3D + OTHER_3D
    title = (f"From 1 to 16 threads the speedup grows on {described(cases_3d, lambda a, b: b > a, '3D')} "
             f"and falls on {described(CASES_2D, lambda a, b: b < a, '2D')}")
    lo = min(min(e) for e in ends.values())
    hi = max(max(e) for e in ends.values())
    lowest = min(map(speedup, rows))
    faster = (f"Every case is faster than upstream at every thread count, at least {fmt_factor(lowest)}x."
              if lowest > 1 else "Some cases are slower than upstream.")
    subtitle = f"Whole run, {run_info(data)['machine']}. {faster}"
    lines = []  # (label, case or None for a heading)
    for heading, cases in groups:
        lines.append((heading, None))
        lines += [(case, case) for case in cases if case in ends]
    fig, (ax,) = new_figure(theme, title, subtitle, height=2.2 + 0.25 * len(lines), legend_rows=1,
                            left=2.2, right=0.3)
    for y, (_, case) in enumerate(lines):
        if case is None:
            continue
        one, sixteen = ends[case]
        ax.annotate("", xy=(sixteen, y), xytext=(one, y), zorder=1,
                    arrowprops=dict(arrowstyle="-|>", color=theme.muted, linewidth=1.3,
                                    shrinkA=4.5, shrinkB=4.5, mutation_scale=9))
        ax.plot([one], [y], marker="o", markersize=7, linestyle="none", color=theme.fork,
                markerfacecolor=theme.surface, markeredgewidth=1.6, zorder=2)
        ax.plot([sixteen], [y], marker="o", markersize=7, linestyle="none", color=theme.fork,
                markeredgecolor=theme.surface, markeredgewidth=1.0, zorder=3)
    ax.set_yticks(range(len(lines)))
    ax.set_yticklabels([label for label, _ in lines], fontsize=9.5)
    for tick, (_, case) in zip(ax.get_yticklabels(), lines):
        tick.set_color(theme.ink if case else theme.muted)
        if case is None:
            tick.set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(lines) - 0.5, -0.7)
    ax.spines["left"].set_visible(False)
    left, right = 5 * math.floor(lo / 5 - 0.05), 5 * math.ceil(hi / 5 + 0.05)  # a dot plot needs no zero
    ax.set_xlim(left, right)
    ax.xaxis.set_major_locator(FixedLocator(range(left, right + 1, 5)))
    ax.set_xticklabels([f"{v}x" for v in range(left, right + 1, 5)])
    ax.xaxis.grid(True, color=theme.grid, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.set_xlabel("Speedup over upstream")
    handles = [Line2D([], [], linestyle="none", marker="o", markersize=7, color=theme.fork,
                      markerfacecolor=theme.surface, markeredgewidth=1.6, label="1 thread"),
               Line2D([], [], linestyle="none", marker="o", markersize=7, color=theme.fork,
                      markeredgecolor=theme.surface, label="16 threads")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.1 / WIDTH, fig.legend_top), ncol=2,
               handlelength=0.8, columnspacing=1.2, handletextpad=0.4, borderaxespad=0, borderpad=0)
    return fig


def fig_epyc9654_speedup(data, theme):
    rows = sorted(data["epyc9654-speedup"], key=lambda r: r["threads"])
    lo, hi = min(map(speedup, rows)), max(map(speedup, rows))
    title = f"On one socket of a 96-core server the fork stays {lo:.0f}x to {hi:.0f}x faster at 16, 32 and 64 threads"
    subtitle = ("rough_surface_3d 1024x1024, 600 steps, whole run, AMD EPYC 9654 shared with "
                "other users; 64 threads bound, two runs each.")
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


CLUSTER_CASES = ["mode2_slip_weakening_3d", "mode2_rate_state_3d"]  # the two laws of the cluster run


def fig_cluster_speedup(data, theme):
    """Speedup over upstream on the maintainers' cluster node, threads bound one per core."""
    rows = rows_of(data["cluster-run"], variant="bound")
    counts = sorted({r["threads"] for r in rows})
    lo, hi = min(map(speedup, rows)), max(map(speedup, rows))
    grows = all(speedup(a) < speedup(b) for c in CLUSTER_CASES
                for a, b in zip(sorted(rows_of(rows, case=c), key=lambda r: r["threads"]),
                                sorted(rows_of(rows, case=c), key=lambda r: r["threads"])[1:]))
    first, last = counts[0], counts[-1]

    def gain(code, case):
        """Wall time at the first thread count over the best time at more threads."""
        times = {r["threads"]: r[f"{code}_s"] for r in rows_of(rows, case=case)}
        return times[first] / min(t for n, t in times.items() if n > first)

    upstream_gain = max(gain("upstream", c) for c in CLUSTER_CASES)
    fork_gain = min(gain("fork", c) for c in CLUSTER_CASES)
    title = (f"On the maintainers' two-socket node: {fmt_speedup(lo)}x to {fmt_speedup(hi)}x at "
             f"{rows[0]['grid']}" + (", more with more threads" if grows else ""))
    subtitle = (f"Whole run, {rows[0]['steps']} steps, one bound thread per core, one run per point, "
                f"2 x Intel Xeon Platinum 8360Y. Beyond {first} threads upstream gains at most "
                f"{fmt_factor(upstream_gain)}x, the fork at least {fmt_factor(fork_gain)}x.")
    fig, (ax,) = new_figure(theme, title, subtitle, height=4.9, legend_rows=1, right=0.45)
    handles = []
    for i, case in enumerate(CLUSTER_CASES):
        color, marker = theme.series[i], MARKERS[i]
        case_rows = rows_of(rows, case=case)
        plot_speedup_series(ax, theme, case_rows, color, marker)
        # Labels below the lower line and above the higher one
        below = i == min(range(len(CLUSTER_CASES)),
                         key=lambda k: sum(map(speedup, rows_of(rows, case=CLUSTER_CASES[k]))))
        for r in case_rows:
            ax.annotate(f"{fmt_speedup(speedup(r))}x", xy=(r["threads"], speedup(r)),
                        xytext=(0, -15 if below else 9), textcoords="offset points", ha="center",
                        va="center", fontsize=9.5, color=theme.ink)
        handles.append(series_handle(case, color, marker, theme))
    add_legend(fig, handles, ncol=2)
    thread_axis(ax, counts)
    target_line(ax, theme)
    speedup_axis(ax, theme, top=40, bottom=0)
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
    title = (f"On a 4-core Intel Ice Lake machine the fork ran {fmt_speedup(min(map(speedup, rows)))}x "
             f"to {fmt_speedup(max(map(speedup, rows)))}x faster")
    subtitle = ("Whole run, upstream and fork in one session, two repetitions, code of 2 December. "
                "8 threads means 4 cores with two hardware threads each.")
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
    def short(value):  # 9.8e-07 -> "1e-6"
        mantissa, exponent = f"{value:.0e}".split("e")
        return f"{mantissa}e{int(exponent)}"
    lowest = min(r["max_rel"] for r in rows)
    highest = max(r["max_rel"] for r in rows)
    title = f"Single-precision history: {short(lowest)} to {short(highest)} of the default build over the runs"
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
    upstream_difference = run_info(data)["largest_difference"]  # of the default build, every case
    for value, style in ((FIELD_TOLERANCE, (0, (5, 3))), (upstream_difference, (0, (1, 2)))):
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


# The two figures of the further-work page draw estimates from desk studies,
# not measurements; their data files say so in their first lines.
EFFORT_GROUPS = {"hours": "Hours", "days": "Days", "weeks": "Weeks", "months": "One to five months"}
SPEEDUP_TICKS = [1, 1.5, 2, 3, 10, 50]
COMPRESSED_SPEEDUP = 5  # above this the axis is a narrow strip, so the range is also written out


def time_saved(speedup_factor):
    """Share of the run time a speedup saves: 1.25x saves 20%, 2x 50%, 10x 90%."""
    return 1 - 1 / speedup_factor


def fig_improvements_effort(data, theme):
    rows = data["further-improvements"]
    exact_code = [r for r in rows if r["kind"] == "code" and r["exact"] == "yes" and r["effort"] != "months"]
    title = (f"The exact code changes left give at most {fmt_factor(max(r['speed_hi'] for r in exact_code))}x "
             "each; larger factors need months of work, other hardware or changed results")
    subtitle = ("Speedup of a 4096x4096 production run over the fork, grouped by the effort of one person "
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
    projected, _ = memory_4096_bars(data)
    for r in rows:  # the rows built today repeat the projection of memory-4096
        if r["projected"]:
            r["gb_lo"] = r["gb_hi"] = projected[r["projected"]]
    limit_gb = {cores: request_gb(cores) for cores in CORE_REQUESTS}

    def cores(gb):
        n = smallest_request(gb)
        return f"{n} cores" if n else f"more than {CORE_REQUESTS[-1]} cores"
    by_label = {r["label"]: r for r in rows}
    title = (f"Rate and state fits {cores(by_label['one engine']['gb_hi'])} today, "
             f"{cores(by_label['one engine + single precision']['gb_hi'])} with single precision")
    exact_ideas = [r for r in rows if r["group"] == "idea" and r["exact"] == "yes"]
    if not exact_ideas:
        title += "; every idea not built changes the results"
    else:
        closest = min(r["gb_hi"] for r in exact_ideas)
        title += f"; the exact ideas not built need {cores(closest)}"
    subtitle = ("Estimated peak memory at 4096x4096 (the builds of today projected from measured runs), "
                f"against what 16, 32 or 64 cores give at {MIB_PER_CORE} MiB per core.")
    headings = {"built": "Built", "idea": "Not built"}
    lines = []  # (label, row or None for a heading)
    for group, heading in headings.items():
        lines.append((heading, None))
        lines += [(wrap(r["label"], 9.5, width_in=1.45) + (f"\n({r['law']} only)" if r["law"] else ""), r)
                  for r in rows if r["group"] == group]
    fig, (ax,) = new_figure(theme, title, subtitle, height=2.6 + 0.42 * len(lines), legend_rows=2.4,
                            left=1.6, right=0.95)
    for y, (_, row) in enumerate(lines):
        if row is None:
            continue
        color = theme.fork if row["exact"] == "yes" else theme.series[1]
        middle = (row["gb_lo"] + row["gb_hi"]) / 2
        ax.barh(y, middle, height=0.6, color=color, zorder=2)
        if row["gb_hi"] - row["gb_lo"] > 10:
            ax.plot([row["gb_lo"], row["gb_hi"]], [y, y], color=theme.ink, linewidth=1.2, zorder=3)
        if round(row["gb_hi"]) > round(row["gb_lo"]):
            text = f"{row['gb_lo']:.0f}-{row['gb_hi']:.0f} GB"
        else:
            text = f"{middle:.0f} GB"
        # The values stand in a column right of the plot, where no request line runs
        ax.annotate(text, xy=(1, y), xycoords=("axes fraction", "data"), xytext=(4, 0),
                    textcoords="offset points", va="center", ha="left", fontsize=9, color=theme.ink)
    for cores in CORE_REQUESTS:
        gb = limit_gb[cores]
        ax.axvline(gb, color=theme.muted, linewidth=1.2, linestyle=(0, (5, 3)), zorder=1)
        ax.annotate(f"{cores} cores\n{gb:.0f} GB", xy=(gb, 1), xycoords=("data", "axes fraction"),
                    xytext=(0, 3), textcoords="offset points", ha="center", va="bottom",
                    fontsize=9, color=theme.muted)
    ax.set_yticks(range(len(lines)))
    ax.set_yticklabels([label for label, _ in lines], fontsize=9.5)
    for tick, (_, row) in zip(ax.get_yticklabels(), lines):
        tick.set_color(theme.ink if row else theme.muted)
        if row is None:
            tick.set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(lines) - 0.5, -0.5)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, limit_gb[CORE_REQUESTS[-1]] * 1.04)
    ax.set_xlabel("Peak memory (GB, estimated)")
    add_legend(fig, [swatch("same results", theme.fork), swatch("results change", theme.series[1])], ncol=2)
    return fig


def fig_series_speed(data, theme):
    """Speedup over upstream after each branch of the upstream series, at 1 and 16 threads."""
    rows = data["series-speed"]
    branches = [f"{n:02d}" for n in range(1, 15)]
    gains = {"06", "07", "09", "10", "11", "12"}  # the branches the page names as carrying a gain
    title = "Speedup over upstream after each branch: 06 on one thread, 09 to 12 on 16 threads"
    subtitle = ("Three production cases at 256x256, one session on a 16-core AMD EPYC Milan. Markers: "
                "timed; 01 and 02 were not timed alone, 03, 05 and 14 at 16 threads only. The 16-thread "
                "values carry about 10% from the timing of upstream.")
    fig, axes = new_figure(theme, title, subtitle, height=6.4, nrows=2, legend_rows=2, hspace=0.42)
    handles = []
    for i, case in enumerate(PRODUCTION_3D):
        color, marker = theme.series[i], MARKERS[i]
        handles.append(series_handle(case, color, marker, theme))
        for ax, threads in zip(axes, [1, 16]):
            base = rows_of(rows, branch="upstream", case=case, threads=threads)[0]["median_s"]
            timed = {r["branch"]: base / r["median_s"] for r in rows
                     if r["case"] == case and r["threads"] == threads and r["branch"] != "upstream"}
            # a step from upstream (x = 0, 1x) through every timed branch; a branch not timed
            # keeps the value of the one below
            x, y, value = [0], [1.0], 1.0
            for n, b in enumerate(branches, start=1):
                value = timed.get(b, value)
                x.append(n)
                y.append(value)
            ax.step(x, y, where="post", color=color, linewidth=2, zorder=2)
            # markers side by side where the cases nearly coincide
            ax.plot([n + 0.18 * (i - 1) for n, b in enumerate(branches, start=1) if b in timed],
                    [timed[b] for b in branches if b in timed], linestyle="none", marker=marker,
                    markersize=6, color=color, markeredgecolor=theme.surface, markeredgewidth=1.2,
                    zorder=3)
    add_legend(fig, handles, ncol=2)
    for ax, threads in zip(axes, [1, 16]):
        top = 5 * math.ceil(max(max(line.get_ydata()) for line in ax.get_lines()) * 1.04 / 5)
        ax.set_ylim(0, top)
        ax.yaxis.set_major_locator(FixedLocator(range(0, top + 1, 5 if top <= 20 else 10)))
        ax.set_yticklabels([f"{v}x" for v in ax.get_yticks().astype(int)])
        horizontal_grid(ax, theme)
        ax.set_xlim(-0.4, len(branches) + 0.4)
        ax.xaxis.set_major_locator(FixedLocator(range(0, len(branches) + 1)))
        ax.set_xticklabels(["up"] + branches)
        for label, name in zip(ax.get_xticklabels(), ["up"] + branches):
            if name in gains:
                label.set_color(theme.ink)
                label.set_fontweight("bold")
        ax.set_title(f"{threads} thread{'s' if threads > 1 else ''}", loc="left", fontsize=9.5,
                     color=theme.muted, pad=4)
        ax.set_ylabel("Speedup over upstream")
    axes[-1].set_xlabel("After branch (bold: branches with a gain)")
    return fig


FIGURES = {
    "speedup-production-3d": fig_speedup_production_3d,
    "speedup-all-cases": fig_speedup_all_cases,
    "speedup-other-3d": fig_speedup_other_3d,
    "speedup-2d": fig_speedup_2d,
    "wall-time-1024": fig_wall_time_largest,
    "speedup-grid-size": fig_speedup_grid_size,
    "memory-ratio": fig_memory_ratio,
    "memory-4096": fig_memory_4096,
    "intel-icelake": fig_intel_icelake,
    "epyc9654-speedup": fig_epyc9654_speedup,
    "cluster-speedup": fig_cluster_speedup,
    "epyc9654-scaling": fig_epyc9654_scaling,
    "epyc9654-huge-pages": fig_epyc9654_huge_pages,
    "speedup-progress": fig_speedup_progress,
    "improvements-effort": fig_improvements_effort,
    "memory-options-4096": fig_memory_options_4096,
    "single-precision-history": fig_single_precision_history,
    "series-speed": fig_series_speed,
}


# ------------------------------------------------------------- diagrams ----

# The diagrams of docs/diagrams/ are drawn by hand. One of them shows measured
# numbers in elements that carry an id; these functions return the new text of
# each such element, and write_diagram puts it in. Change the drawing by hand,
# never these numbers.
DIAGRAMS_DIR = HERE.parent / "diagrams"
GAINS_CASE = "mode2_slip_weakening_3d"  # the case of gains-multiply.svg, standard tier, 1 and 16 threads


def diagram_gains_multiply(data):
    rows = {r["threads"]: r for r in rows_of(data["final-run"], case=GAINS_CASE, tier="standard")}
    one, sixteen = rows[1], rows[16]
    speedup_1, speedup_16 = speedup(one), speedup(sixteen)
    upstream_scaling = one["upstream_s"] / sixteen["upstream_s"]
    fork_scaling = one["fork_s"] / sixteen["fork_s"]
    a, b, c, d = (fmt_factor(x) for x in (speedup_1, upstream_scaling, fork_scaling, speedup_16))
    return {
        "gains-multiply-desc": (f"On one thread the fork is {a} times faster than upstream; upstream gets "
                                f"{b} times faster from 16 threads and the fork {c} times, so at 16 threads "
                                f"the fork is {d} times faster."),
        "gains-multiply-speedup-1": f"{a}x FASTER",
        "gains-multiply-upstream-scaling": f"{b}x FASTER",
        "gains-multiply-fork-scaling": f"{c}x FASTER",
        "gains-multiply-speedup-16": f"{d}x FASTER",
        "gains-multiply-product": f"{a} x {c} / {b} = {d}",
        "gains-multiply-upstream-1": fmt_seconds(one["upstream_s"]),
        "gains-multiply-fork-1": fmt_seconds(one["fork_s"]),
        "gains-multiply-upstream-16": fmt_seconds(sixteen["upstream_s"]),
        "gains-multiply-fork-16": fmt_seconds(sixteen["fork_s"]),
        "gains-multiply-source": (f"Whole run, {GAINS_CASE} at {one['grid']}, {one['steps']} steps, "
                                  f"benchmark run of {run_info(data)['date']}."),
    }


DIAGRAMS = {
    "gains-multiply": diagram_gains_multiply,
}


def write_diagram(texts, path):
    """Put each text into the element of the SVG with that id.

    A label on a background (an element with the id plus "-bg") gets a
    background as wide as the new text, centred where the old one was.
    """
    svg = path.read_text()
    for ident, text in texts.items():
        pattern = re.compile(rf'(<(text|desc)\b[^>]*\bid="{re.escape(ident)}"[^>]*>)[^<]*(</\2>)')
        svg, n = pattern.subn(lambda m: m.group(1) + escape(text, quote=False) + m.group(3), svg)
        if n != 1:
            sys.exit(f"{path.name}: {n} elements with the id {ident}")
        background = re.search(rf'<rect id="{re.escape(ident)}-bg" x="([0-9.]+)" y="[0-9.]+" width="([0-9.]+)"', svg)
        if background:
            centre = float(background.group(1)) + float(background.group(2)) / 2
            width = 5.6 * len(text) + 8  # 8 px monospace with its letter spacing, and a margin
            new = background.group(0).replace(f'x="{background.group(1)}"', f'x="{centre - width / 2:.1f}"')
            new = new.replace(f'width="{background.group(2)}"', f'width="{width:.1f}"')
            svg = svg.replace(background.group(0), new)
    path.write_text(svg)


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
    diagrams = [n for n in DIAGRAMS if not selection or any(s in n for s in selection)]
    if not names and not diagrams:
        sys.exit(f"nothing matches {selection}; figures: {', '.join(FIGURES)}; diagrams: {', '.join(DIAGRAMS)}")
    for name in names:
        for theme in THEMES:
            path = HERE / f"{name}-{theme.name}.svg"
            write_svg(FIGURES[name](data, theme), path)
            print(path.relative_to(HERE.parent.parent))
    for name in diagrams:
        path = DIAGRAMS_DIR / f"{name}.svg"
        write_diagram(DIAGRAMS[name](data), path)
        print(path.relative_to(HERE.parent.parent))


if __name__ == "__main__":
    main(sys.argv[1:])
