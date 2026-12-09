# cracklet-fast

A fork of [cRacklet](https://gitlab.com/cracklet/cracklet) at upstream commit `64520a3`, faster, with the same results and interface.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/cluster-speedup-dark.svg">
  <img alt="Speedup over upstream on a node of the maintainers' cluster at 1024x1024, 16, 32 and 64 threads: slip weakening 17x, 23x and 29x, rate and state 21x, 27x and 39x" src="figures/cluster-speedup-light.svg">
</picture>

## What it gives

- Speed on a node of your cluster, both production laws at 1024x1024: 17x to 21x on 16 threads, 23x to 27x on 32, 29x to 39x on 64. On a 16-core machine, the three 3D production cases at 256x256: 12x to 27x on 1 to 16 threads.
- Memory: about 0.74 of upstream's. Rate-and-state runs keep one convolution engine: about 0.40 of upstream's memory (about half of what the fork needs with two engines). On your node a 4096x4096 rate-and-state run peaked at 142 GiB, inside a 32-core request, and took about 0.54 s per step.
- The same results within about 4e-12 of a field's largest value, at any thread count.
- Thirty upstream bugs fixed: 19 crashes, undefined behaviour or wrong results, 11 faults of the build, tests or an example. Ten more are described and left alone, since fixing them changes results or behaviour.

## What it changes in the code

New: a convolution engine (five sums per mode, one pass over the history per 16 steps, an AVX2 version), a shared kernel table, one engine while the sides mirror, blocked FFTs, threads in the whole step, buffered output, an opt-in single-precision history.

The library diff against upstream: 3159 lines added and 417 removed in 26 files of `src/`, three new. It is cut into fifteen branches of this repository, one topic each, to become pull requests (the largest, the convolution engine, adds about 1160 lines to `src/`); nothing has been opened on the upstream project ([the series](upstream-series.md)). Each pull request that changes behaviour carries trimmed unit tests of its topic (04, 07 and 15 carry none); the benchmark harness, the compatibility guards, the fork's CI and the remaining tests stay in the fork.

## What maintaining it costs

A later change must keep [five invariants](design.md#invariants-to-keep): lanes stop at the kernel length, FFT blocks keep their alignment, the mirror stays within its bounds, each value comes from one thread, rate-and-state failures follow the serial order. The AVX2 version exists only on x86-64 with GCC 12 or newer or clang; other builds run the baseline version, which on an AVX2 machine takes about 22% longer on one thread and 7 to 8% on 16. Your tests and CI would need the unit tests that travel, a comparison of test outputs between two builds ([how](../CONTRIBUTING.md)), and runs at several thread counts. `SpectralConvolutionManager` and the other old convolution classes stay: they are public API and your own tests use them. The fork's owner would open the merge requests when you want them; nothing is opened without you.

## What stays the same

The C++ API, the Python module, and the output and restart files. Three things differ: code compiled against upstream must be recompiled; in a multi-threaded build, code that links cRacklet in CMake is compiled with OpenMP; on x86 the last digits depend on AVX2 ([changes](changes.md)).

## What needs your decision

In full in the [appendix](appendix/upstream-bugs-and-questions.md#decisions-needed):

- `setLoadingCase` computes `cos(M_PI/2)`, 6e-17 and not zero, so a load along one axis puts a little on the others: should it put exactly zero, so that slip-weakening runs keep one engine (8)?
- Is the step counter after a restart meant to be one step ahead (27)?
- Is the single-precision history accurate enough, and should the cohesive law's check of whether a point is in contact use a tolerance in metres (54, 55)?
- Do your rate-and-state runs ever treat the two sides differently (56)?

Fourteen smaller open questions follow, among them whether upstream should link OpenMP publicly, as the fork does (10).

## What was not measured

Upstream at 4096x4096, so there is no speedup at that size; slip weakening at 4096x4096; a 20 000-step run; the timings on a shared node, apart from the 4096x4096 run; a long run on fragmented memory. On your node `numactl --interleave=all` made the fork 1.2x to 1.4x faster, in one run per point; two optional jobs in the [cluster recipe](../benchmarks/cluster/README.md#two-optional-jobs-interleaved-memory) would check it with repetitions.

## Pages

In reading order:

- [Results](results.md): how fast, on what, how sure.
- [What changes for a user](changes.md): programs, builds, results.
- [How the code works](design.md): for a reviewer.
- [The upstream series](upstream-series.md): the branches prepared as pull requests.
- [How it got faster](how-it-got-faster.md): the plain-language explanation, for anyone new to the code or to performance work.
- [Appendix](appendix/): measurements, details, bugs and questions, further work.
