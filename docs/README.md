# cracklet-fast documentation

cracklet-fast is a fork of [cRacklet](https://gitlab.com/cracklet/cracklet) (upstream commit `64520a3`) that gives the same results up to roundoff, with the same C++ API, Python module, output files and restart files, and runs the maintainers' production cases 10x to 22x faster than upstream at 1 to 16 threads. Some other cases, most of them 2D cases from four threads up, stay below 10x, and a two-socket node and the 4096x4096 grid of the production runs have not been measured. The numbers come from the final benchmark run of the first phase of the work (2 December 2026, `main` at `23fa345`); [benchmarks.md](benchmarks.md) has every case, the method and the limits.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-production-3d-dark.svg">
  <img alt="Speedup over upstream against OpenMP threads for the three production 3D cases at 256x256: every point lies above the 10x target line, from about 11x at one thread to about 22x at 16" src="figures/speedup-production-3d-light.svg">
</picture>

New to the code? [how-it-got-faster.md](how-it-got-faster.md) explains in plain words what made the fork faster and why the results stay the same.

`doc/` at the top of the repository is upstream's Sphinx and Doxygen tree, which does not describe the classes this fork added; this directory, `docs/`, is the fork's documentation.

## Reading order for a maintainer

| | Document | What it gives you |
|---|---|---|
| 1 | [architecture.md](architecture.md) | How the code is organised: the objects and who owns what, one time step in order of calls, which object writes which restart file, threads, and a map of the files this fork wrote and changed |
| 2 | [design/convolution-engine.md](design/convolution-engine.md) | The block convolution engine and the shared kernel table: what upstream computes, the three ideas, vectorisation, threads, memory, the evidence that the results are right, what was tried and rejected, known limits |
| | [design/fft.md](design/fft.md) | The FFTs of the interface fields: the two methods, the buffers and who owns them, why the results do not depend on the thread count |
| | [design/threading.md](design/threading.md) | Which stages of a time step run on threads, the one rule of the point loops, the thresholds and the measurements behind them |
| 3 | [compatibility.md](compatibility.md) | Every difference from upstream that a user can observe, by topic and then by pull request, and how the guards in `tests/compat/` check them |
| 4 | [../CONTRIBUTING.md](../CONTRIBUTING.md) | How to build, test, compare and time a change, the rules that protect the results and the speed, and the conventions |
| 5 | [benchmarks.md](benchmarks.md) | The results in figures, the production cases, method and tolerances, other machines, memory at 4096x4096, what is not measured |
| | [benchmark-tables.md](benchmark-tables.md), [figures/](figures/), [../benchmarks/README.md](../benchmarks/README.md) | Every number behind the figures; the figures and the script that draws them; how to run the benchmarks |
| 6 | [upstream-bugs.md](upstream-bugs.md) | Every bug found in upstream while building the fork, fixed or not: an overview to scan, then where each is, what goes wrong and the fork's fix |
| 7 | [questions-for-maintainers.md](questions-for-maintainers.md) | The questions that need an answer or a decision from the maintainers, and the questions already answered |
| 8 | [further-improvements.md](further-improvements.md) | What could still be gained (GPUs, MPI, memory, approximations, settings): estimated speed and memory, effort, pros and cons, and the order we would follow |

## History

How the work was done. These pages record what happened and are not kept up to date with the code.

| Document | Contents |
|---|---|
| [optimisations.md](optimisations.md) | Every merged pull request in order, with its measured effect, its effect on results and the files it touched, and where the time goes in one step |
| [process/how-this-was-built.md](process/how-this-was-built.md) | The first phase (1 and 2 December 2026): what the owner asked for, which models and agents did what, the checks every change passed, what the reviews found, what went wrong |
| [process/ledger.md](process/ledger.md) | The first phase's cloud machines with hourly prices and running cost, and model usage as far as it was recorded |
| [diagrams/](diagrams/) | Each diagram as an HTML page and a standalone SVG: the technical ones (one time step before and after, the block scheme, the rotated basis, threads, and the three of the plain-language page) and those of the process (agent architecture, life of one change, timeline) |
