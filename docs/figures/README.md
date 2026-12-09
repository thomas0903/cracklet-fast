# Figures

The figures of the documentation, their data in `data/` and the script that draws them. Each figure exists as `<name>-light.svg` and `<name>-dark.svg`; a page shows the one for the reader's theme with `<picture><source media="(prefers-color-scheme: dark)" srcset="figures/<name>-dark.svg"><img alt="..." src="figures/<name>-light.svg"></picture>`. The diagrams in [../diagrams/](../diagrams/) are drawn by hand and have one version on a light background; the script rewrites the measured numbers of one of them.

## Redrawing

`python3 docs/figures/make_figures.py` draws every figure and rewrites the numbers of `gains-multiply.svg`; a word as argument (`memory`) draws only the names that contain it. It needs matplotlib, a developer tool and not a build dependency. It stops if a text does not fit its figure. Titles that state a count, a range, a trend or a core request are computed from the data; read them again after a change all the same.

After a new benchmark run, copy its `final-run.csv` (same columns and tiers as today's) into `data/`, write its commit, date, machine and largest difference from upstream into `data/final-run-info.csv`, and run the script. Replace a row of `data/memory-4096.csv` only if the run measured that variant against two engines in one session. The other files hold records of other machines or estimates and stay as they are; a new cluster run gets a file of its own.

## Figures

| Figure | Page | Data | What it shows (for the alt text) |
|---|---|---|---|
| `cluster-speedup` | [overview](../README.md), [results](../results.md#the-maintainers-cluster-node) | `cluster-run.csv` | Speedup over upstream of the two production laws at 1024x1024 on 16, 32 and 64 bound threads of a node of the maintainers' cluster. |
| `speedup-production-3d` | [README](../../README.md) | `final-run.csv` | Speedup over upstream against threads for the three production 3D cases at 256x256. |
| `speedup-all-cases` | [results](../results.md#every-case) | `final-run.csv` | Speedup of every case of the standard tier at 1 and at 16 threads, one row per case, with an arrow from 1 to 16 threads. |
| `wall-time-1024` | [results](../results.md) | `final-run.csv` | Wall time of upstream and the fork for the three production cases at 1024x1024 on 16 threads. |
| `speedup-grid-size` | [results](../results.md#larger-grids) | `final-run.csv` | Speedup of the production cases from 256x256 to 1024x1024 at 16 and 4 threads, with 2048x2048 and 4096x4096 marked as not measured. |
| `memory-4096` | [results](../results.md#memory) | `final-run.csv`, `memory-4096.csv` | Peak memory at 4096x4096 of upstream, the fork with two engines, the fork with one engine (rate and state) and the single-precision option, against the 117, 235 and 470 GB of a 16, 32 or 64-core request. |
| `speedup-other-3d` | [measurements](../appendix/measurements.md#standard-tier) | `final-run.csv` | Speedup against threads for the five other 3D cases, on the standard grids and on grids with four times the points; open markers below 10x. |
| `speedup-2d` | [measurements](../appendix/measurements.md#the-2d-cases) | `final-run.csv` | Speedup against threads for the five 2D cases; open markers below 10x. |
| `memory-ratio` | [measurements](../appendix/measurements.md#memory-and-the-core-requests) | `final-run.csv` | Peak memory of the fork divided by upstream's for every case at its largest grid. |
| `intel-icelake` | [measurements](../appendix/measurements.md#intel-ice-lake) | `intel-icelake.csv` | Speedup against threads for five 3D cases on a 4-core Intel Ice Lake machine. |
| `epyc9654-speedup` | [measurements](../appendix/measurements.md#16-to-64-threads), [many threads](../../benchmarks/results/many-threads-epyc9654.md) | `epyc9654-speedup.csv` | Wall time of upstream and the fork for `rough_surface_3d` at 1024x1024 on 16, 32 and 64 threads of a 96-core server. |
| `epyc9654-scaling` | [many threads](../../benchmarks/results/many-threads-epyc9654.md) | `epyc9654-scaling.csv` | Time loop of the fork against threads on that server, log scale, with perfect scaling from one thread. |
| `epyc9654-huge-pages` | [many threads](../../benchmarks/results/many-threads-epyc9654.md) | `epyc9654-huge-pages.csv` | Whole run split into time loop and set-up, with the huge-page hint on and off, at 16 and 64 threads. |
| `single-precision-history` | [question 54](../appendix/upstream-bugs-and-questions.md#54-is-a-single-precision-history-acceptable-for-your-science) | `single-precision-history.csv`, `final-run-info.csv` | Largest difference of the single-precision build from the default build against the steps run, five cases, with the 1e-9 tolerance and the default build's difference from upstream. |
| `improvements-effort` | [further work](../appendix/further-work.md) | `further-improvements.csv` | Estimated speedup range of each idea not built, grouped by the effort of one person without AI. |
| `memory-options-4096` | [further work](../appendix/further-work.md) | `memory-options-4096.csv`, and `memory-4096`'s projection | Estimated peak memory at 4096x4096 of the builds of today and of the ideas not built, against the three core requests. |
| `series-speed` | [upstream series](../upstream-series.md) | `series-speed.csv` | Speedup over upstream after each branch of the upstream series, 01 to 14, for the three production cases at 256x256, at 1 and at 16 threads, with the branches that carry a gain in bold. |
| `speedup-progress` | [history](../appendix/history.md) | `official-runs.csv` | Speedup of nine cases in the three official runs of the first phase, at 1 and 16 threads. |
| `../diagrams/gains-multiply.svg` | [how it got faster](../how-it-got-faster.md) | `final-run.csv` | The speedup on one thread times the fork's gain from 16 threads, divided by upstream's, gives the speedup on 16 threads (`mode2_slip_weakening_3d`, 256x256). |

## Data

`final-run.csv` holds, per case, tier, grid and thread count, the median wall time in seconds of upstream and of the fork (`*_tail_s`: the last fifth of the steps) and the largest peak RSS in MiB, as `benchmarks/run.py` records them; today it is the run of 4 December 2026 at `5a3b17e` on a 16-core AMD EPYC Milan machine, against the upstream baseline in `benchmarks/results/upstream-*.json`, recorded on 1 and 2 December on another machine of the same type. `final-run-info.csv` names that run. `memory-4096.csv` holds two pairs of peaks at 1024x1024, each measured in one session: one engine (`mode2_rate_state_3d`) against two engines (`mode2_slip_weakening_3d`) from the final run, and the single-precision option against the default build (`mode2_slip_weakening_3d`) from 3 December. `cluster-run.csv` holds the default job of the run on the maintainers' cluster node of 8 December 2026, every variant, one run per row. `official-runs.csv` holds the three official runs of the first phase. `intel-icelake.csv` and the three `epyc9654-*.csv` files hold the runs on those machines ([many threads](../../benchmarks/results/many-threads-epyc9654.md)). `single-precision-history.csv` holds field dumps of one run per case at several steps. `further-improvements.csv` and `memory-options-4096.csv` hold estimates and say so in their first lines. Lines starting with `#` are comments.
