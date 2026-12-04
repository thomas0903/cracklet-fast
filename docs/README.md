# cracklet-fast

A fork of [cRacklet](https://gitlab.com/cracklet/cracklet) at upstream commit `64520a3`, faster, with the same results and interface.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-production-3d-dark.svg">
  <img alt="Speedup over upstream of the three production 3D cases at 256x256: from 12x at one thread to 27x at 16" src="figures/speedup-production-3d-light.svg">
</picture>

## What it gives

- Speed on the three 3D production cases: about 15x to 20x at 1024x1024 on 16 threads, the largest grid measured, and 12x to 27x at 256x256 on 1 to 16 threads. The speedup falls as the grid grows; your 4096x4096 was not measured.
- Memory: about 0.74 of upstream's. Rate-and-state runs keep one convolution engine: about 0.40 of upstream's memory (about half of what the fork needs with two engines), which fits a 32-core request at 4096x4096.
- The same results within about 4e-12 of a field's largest value, at any thread count.
- Thirty upstream bugs fixed: 19 crashes, undefined behaviour or wrong results, 11 faults of the build, tests or an example. Ten more are described and left alone, since fixing them changes results or behaviour.

## What it changes in the code

New: a convolution engine (five sums per mode, one pass over the history per 16 steps, an AVX2 version), a shared kernel table, one engine while the sides mirror, blocked FFTs, threads in the whole step, buffered output, an opt-in single-precision history.

The library diff against upstream: 3097 lines added and 417 removed in 26 files of `src/`, three new. It is cut into fourteen branches of this repository, one topic each, to become pull requests (the largest, the convolution engine, adds about 1160 lines to `src/`); nothing has been opened on the upstream project ([the series](upstream-series.md)). Each pull request that changes behaviour carries trimmed unit tests of its topic (04 and 07 carry none); the benchmark harness, the compatibility guards, the fork's CI and the remaining tests stay in the fork.

## What maintaining it costs

A later change must keep [five invariants](design.md#invariants-to-keep): lanes stop at the kernel length, FFT blocks keep their alignment, the mirror stays within its bounds, each value comes from one thread, rate-and-state failures follow the serial order. The AVX2 version exists only on x86-64 with GCC 12 or newer or clang; other builds run the baseline version, which on an AVX2 machine takes about 22% longer on one thread and 7 to 8% on 16. Your tests and CI would need the unit tests that travel, a comparison of test outputs between two builds ([how](../CONTRIBUTING.md)), and runs at several thread counts. `SpectralConvolutionManager` and the other old convolution classes stay: they are public API and your own tests use them. The fork's owner would open the merge requests when you want them; nothing is opened without you.

## What stays the same

The C++ API, the Python module, and the output and restart files. Three things differ: code compiled against upstream must be recompiled; in a multi-threaded build, code that links cRacklet in CMake is compiled with OpenMP; on x86 the last digits depend on AVX2 ([changes](changes.md)).

## What needs your decision

In full in the [appendix](appendix/upstream-bugs-and-questions.md#decisions-needed):

- `setLoadingCase` computes `cos(M_PI/2)`, 6e-17 and not zero, so a load along one axis puts a little on the others: should it put exactly zero, so that slip-weakening runs keep one engine (8)?
- Is the step counter after a restart meant to be one step ahead (27)?
- Is the single-precision history accurate enough, and should the cohesive law's check of whether a point is in contact use a tolerance in metres (54, 55)?
- Do your rate-and-state runs ever treat the two sides differently (56, 57)?
- Would you run the cluster job (6)?

Fourteen smaller open questions follow, among them whether upstream should link OpenMP publicly, as the fork does (10).

## What was not measured

A two-socket node, more than 16 threads on a quiet machine, 4096x4096, a long run on fragmented memory. The [cluster job](../benchmarks/cluster/README.md) runs both production laws at 1024x1024 on one two-socket node at 16, 32 and 64 threads, with several thread and memory placements; 4096x4096 is a separate, longer job per law. It measures the tag named in the recipe.

## Pages

In reading order:

- [Results](results.md): how fast, on what, how sure.
- [What changes for a user](changes.md): programs, builds, results.
- [How the code works](design.md): for a reviewer.
- [The upstream series](upstream-series.md): the branches prepared as pull requests.
- [How it got faster](how-it-got-faster.md): the plain-language explanation, for anyone new to the code or to performance work.
- [Appendix](appendix/): measurements, details, bugs and questions, further work.
