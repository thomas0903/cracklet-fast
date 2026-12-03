# Result figures

The figures of the result pages, the data they are drawn from and the script that draws them. Each figure exists twice, `<name>-light.svg` and `<name>-dark.svg`, and the pages show the one that matches the reader's GitHub theme with a `<picture>` element:

```html
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-2d-dark.svg">
  <img alt="What the figure shows, in one sentence" src="figures/speedup-2d-light.svg">
</picture>
```

## Redrawing

```sh
python3 -m pip install matplotlib        # a developer tool, not a dependency of the build
python3 docs/figures/make_figures.py     # every figure
python3 docs/figures/make_figures.py 2d  # only the figures whose name contains "2d"
```

The script stops with a message if a title or label would not fit in its figure. Titles that state a count, a lowest value or a range are computed from the data, so they stay true when the data changes; read them again after a change all the same.

To add a case, add its rows to the data file and its name to the case list of the figure that should show it (`PRODUCTION_3D`, `OTHER_3D`, `CASES_2D`, `INTEL_CASES` at the top of the script). To add a figure, write a function that takes the data and a theme and returns a matplotlib figure, and list it in `FIGURES`.

## Figures

| figure | what it shows | data | page |
|---|---|---|---|
| `speedup-production-3d` | speedup against threads for the three production 3D cases | `final-run.csv` | [../README.md](../README.md), [../benchmarks.md](../benchmarks.md) |
| `wall-time-1024` | wall time, upstream against fork, at 1024x1024 on 16 threads | `final-run.csv` | [../benchmarks.md](../benchmarks.md) |
| `speedup-grid-size` | speedup of the production 3D cases against grid size, at 16 and 4 threads | `final-run.csv` | [../benchmarks.md](../benchmarks.md) |
| `speedup-other-3d` | speedup against threads for the other 3D cases, open markers below 10x | `final-run.csv` | [../benchmarks.md](../benchmarks.md) |
| `speedup-2d` | speedup against threads for the 2D cases, open markers below 10x | `final-run.csv` | [../benchmarks.md](../benchmarks.md) |
| `memory-ratio` | peak memory of the fork divided by upstream's, every case at its largest grid | `final-run.csv` | [../benchmarks.md](../benchmarks.md) |
| `memory-4096` | peak memory at 4096x4096, extrapolated from 1024x1024, against the core requests | `final-run.csv` | [../benchmarks.md](../benchmarks.md) |
| `intel-icelake` | speedup against threads on a 4-core Intel Ice Lake machine | `intel-icelake.csv` | [../benchmarks.md](../benchmarks.md) |
| `epyc9654-speedup` | wall time, upstream against fork, at 16, 32 and 64 threads on a 96-core server | `epyc9654-speedup.csv` | [../benchmarks.md](../benchmarks.md), [many-threads page](../../benchmarks/results/many-threads-epyc9654.md) |
| `epyc9654-scaling` | time loop of the fork against threads on the 96-core server | `epyc9654-scaling.csv` | [many-threads page](../../benchmarks/results/many-threads-epyc9654.md) |
| `epyc9654-huge-pages` | time loop and set-up with the huge-page hint on and off | `epyc9654-huge-pages.csv` | [many-threads page](../../benchmarks/results/many-threads-epyc9654.md) |
| `speedup-progress` | speedup of nine cases in the three official runs, at 1 and 16 threads | `official-runs.csv` | [../optimisations.md](../optimisations.md), [../process/how-this-was-built.md](../process/how-this-was-built.md) |
| `improvements-effort` | estimated speedup of each further idea, grouped by effort (estimates, not measurements) | `further-improvements.csv` | [../further-improvements.md](../further-improvements.md) |
| `memory-options-4096` | estimated peak memory at 4096x4096 with each memory idea, against the core requests (estimates) | `memory-options-4096.csv` | [../further-improvements.md](../further-improvements.md) |
| `single-precision-history` | difference between the single-precision and the default build against the number of steps, five cases | `single-precision-history.csv` (from field dumps at several steps of one run per case) | [../design/convolution-engine.md](../design/convolution-engine.md#single-precision-history) |

## Data

The measured files in `data/` hold medians of the wall time in seconds (and of the time of the last fifth of the steps, `*_tail_s`, for the production cases) and the largest peak RSS in MiB, as `benchmarks/run.py` records them and `benchmarks/compare.py` compares them. Speedups are not stored; the script divides upstream's time by the fork's. The last two files hold estimates, not measurements, and say so in their first lines; lines starting with `#` are comments.

| file | source |
|---|---|
| `final-run.csv` | The final official run of `main` at `23fa345` on the benchmark machine (16-core AMD EPYC Milan), all three tiers, against the committed upstream baseline in `benchmarks/results/upstream-*.json`. `group` marks the cases that stand for the maintainers' production runs. |
| `official-runs.csv` | The three official runs of `main` (`de76b0e`, `1381ccb`, `23fa345`) at 1 and 16 threads on the nine cases all three ran, against the same baseline. |
| `intel-icelake.csv` | Upstream and the fork timed in one session on a 4-core Intel Ice Lake cloud machine, two repetitions; `fork_commit` gives the build. |
| `epyc9654-speedup.csv` | Upstream and the fork on one socket of a shared 96-core AMD EPYC 9654 server, `rough_surface_3d` 1024x1024, 600 steps (#28). |
| `epyc9654-scaling.csv` | The fork alone on that server at 1 to 64 threads, whole run and time loop; `run` is `profiled` for the single run under `perf`. |
| `epyc9654-huge-pages.csv` | The fork on that server with the huge-page hint on and with transparent huge pages disabled for the process. |
| `further-improvements.csv` | Estimates of [../further-improvements.md](../further-improvements.md): for each idea the effort group of one person without AI and the speedup at 4096x4096 as a range. |
| `memory-options-4096.csv` | Estimates of the same page: peak memory at 4096x4096 with each memory idea, accounted from the history lengths; only the first row comes from measured runs. |

The same numbers are in the tables of [../benchmark-tables.md](../benchmark-tables.md) and [../../benchmarks/results/many-threads-epyc9654.md](../../benchmarks/results/many-threads-epyc9654.md), rounded.
