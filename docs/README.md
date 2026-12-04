# cracklet-fast

cracklet-fast is a fork of [cRacklet](https://gitlab.com/cracklet/cracklet) at upstream commit `64520a3` that runs the same simulations faster, with the same results and interface. For the maintainers: what it gives, what taking it costs, what needs your decision.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-production-3d-dark.svg">
  <img alt="Speedup over upstream against OpenMP threads for the three production 3D cases, with the 10x target line" src="figures/speedup-production-3d-light.svg">
</picture>

## What it gives

- Speed: {{SPEEDUP_PROD_MIN}}x to {{SPEEDUP_PROD_MAX}}x on the three 3D production cases, 1 to 16 threads. Every other case is faster too; small 2D cases gain less from four threads up.
- Memory: about {{MEM_SAVING_PROD}} less than upstream. Rate-and-state runs keep one convolution engine for both sides and need about {{MEM_RATIO_RS}} of upstream's memory, so at 4096x4096 they fit a 32-core request on your nodes.
- The same results within roundoff, whatever the number of threads.
- About {{N_BUGS_FIXED}} upstream bugs fixed, each in a commit of its own.

## What it changes in the code

The new pieces:

- a convolution engine with five history sums per mode instead of eight, one walk through the history per block of 16 steps, and a vectorised sweep with an AVX2 version;
- one table of kernel weights shared by modes and sides;
- one engine for both sides while the bottom moves as the mirror image of the top;
- FFTs of large planes in fixed blocks of rows and columns;
- threads in the whole time step, with one rule for the point loops;
- buffered output, and an opt-in single-precision history.

The library differs from upstream by 3104 added and 416 removed lines in 26 files of `src/`, three of them new. It is prepared as {{N_PRS}} small pull requests, one topic each ([the series](upstream-series.md)). The tests, benchmarks, compatibility guards and CI stay in the fork.

## What stays the same

The C++ API, the Python module, the output files and the restart files, which each code reads from the other. Three things differ: code compiled against upstream must be recompiled; code that includes the cRacklet headers is compiled with OpenMP; and on x86 the last digits depend on whether the processor has AVX2. Details in [what changes for a user](changes.md).

## What needs your decision

Most important first, each told in full in the [appendix](appendix/upstream-bugs-and-questions.md#decisions-needed):

- Should a load along one axis put exactly zero on the others? Slip-weakening runs would then keep one engine (question 8).
- Is the step counter after a restart meant to be one step ahead (bug 27)?
- Is the single-precision history accurate enough for your science, and should the contact test use a tolerance in metres (questions 54, 55)?
- Do your rate-and-state runs ever treat the two sides differently? If not, they keep one engine throughout (questions 56, 57).
- Would you run the benchmark job on one of your nodes (question 6, [the recipe](../benchmarks/cluster/README.md))?

{{N_OPEN_QUESTIONS}} smaller questions are there too, among them keeping OpenMP linked publicly (10) and repairing the K12 kernel files (51).

## What was not measured

A two-socket node, 32 and 64 threads on a quiet machine, and your 4096x4096 grid, where the speedup may be lower. The job of question 6 measures all three ([results](results.md#not-measured)).

## Pages

| Page | Question it answers | Minutes |
|---|---|---:|
| [how-it-got-faster.md](how-it-got-faster.md) | Why is it faster, and why are the results the same? | 7 |
| [results.md](results.md) | How fast, on what, how sure? | 3 |
| [changes.md](changes.md) | What changes for my programs and builds? | 4 |
| [design.md](design.md) | How does the code work? For a reviewer | 10 |
| [upstream-series.md](upstream-series.md) | Which pull requests, in which order? | 3 |
| [../CONTRIBUTING.md](../CONTRIBUTING.md) | How do I build, test, compare and time a change? | 7 |
| Appendix | [Measurements](appendix/measurements.md), [design details](appendix/design-details.md), [compatibility details](appendix/compatibility-details.md), [bugs and questions](appendix/upstream-bugs-and-questions.md), [further work](appendix/further-work.md), [history](appendix/history.md) | as needed |
