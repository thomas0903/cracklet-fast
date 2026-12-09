# The upstream series

The library changes of this fork are cut into fifteen branches, `upstream/01-...` to `upstream/15-...`, one topic each, the first on cRacklet `64520a3` and each on the one before. Stacked, they give the library of `main`. Nothing has been opened on the upstream project.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/series-speed-dark.svg">
  <img alt="Speedup over upstream after each branch, three production cases: on one thread 7x to 9x after 06 and 9x to 16x at the top, on 16 threads 23x to 30x after 11" src="figures/series-speed-light.svg">
</picture>

Most of the one-thread gain comes from 06 and the gain on 16 threads from 09, 10 and 11; 12 cuts the memory and the time of rate and state. One session at 256x256, with about 10% of uncertainty on the 16-thread values from the timing of upstream ([full table](appendix/measurements.md#speed-after-each-branch)). 15 came later and was timed only on a two-socket node, since the machine that timed the others is gone, so the figure stops at 14: the same at 16 and 32 threads, 1.08 and 1.11 times faster at 64.

## Taking them

Review a branch against the one below (01 against `64520a3`); a branch contains every branch below it:

```sh
git fetch https://github.com/thomas0903/cracklet-fast.git 'refs/heads/upstream/*:refs/remotes/fork/upstream/*'
git log --reverse -p fork/upstream/08-zero-inputs..fork/upstream/09-blocked-ffts
```

Take one topic alone on a base where it was cherry-picked, built and tested: 03 on 01, 09 on 04, 12 on 10, 13 on 02, 14 on 12. For example:

```sh
git switch -c dumpers fork/upstream/02-bug-fixes
git cherry-pick fork/upstream/12-one-engine..fork/upstream/13-buffered-dumpers
```

## The branches

Lines against the branch below, tests included; each link leads to the text of the pull request.

| Branch | Topic | Lines | Stack base | Can be taken after |
|---|---|---|---|---|
| [01](upstream-series/01-build-and-test-driver.md) | Test driver and build fixes | +164 -36 | upstream | upstream |
| [02](upstream-series/02-bug-fixes.md) | Small library bug fixes | +653 -13 | 01 | 01 |
| [03](upstream-series/03-fft-and-model-lifetime.md) | FFT set-up owned by each profile | +481 -22 | 02 | 01 |
| [04](upstream-series/04-step-without-temporaries.md) | One pass per stage of the time step | +238 -58 | 03 | 03 |
| [05](upstream-series/05-kernel-table.md) | Shared kernel table | +798 | 04 | review with 06 |
| [06](upstream-series/06-convolution-engine.md) | Block convolution engine | +1961 -267 | 05 | 05 |
| [07](upstream-series/07-avx2-and-huge-pages.md) | AVX2 sweep, huge pages | +78 -5 | 06 | 06 |
| [08](upstream-series/08-zero-inputs.md) | Inputs that are exactly zero | +245 -8 | 07 | 07 |
| [09](upstream-series/09-blocked-ffts.md) | FFTs independent of the thread count | +380 -45 | 08 | 04 |
| [10](upstream-series/10-threads.md) | Threads in the step and the cohesive laws | +616 -41 | 09 | 09 |
| [11](upstream-series/11-rate-and-state-threads.md) | Rate and state law on threads | +177 -26 | 10 | 10 |
| [12](upstream-series/12-one-engine.md) | One engine for identical materials | +646 -21 | 11 | 10 |
| [13](upstream-series/13-buffered-dumpers.md) | Buffered dumpers | +274 -11 | 12 | 02 |
| [14](upstream-series/14-single-precision.md) | Single-precision history | +162 -40 | 13 | 12 |
| [15](upstream-series/15-balanced-mode-split.md) | Modes shared between threads in ranges of equal work | +117 -55 | 14 | 14; review with 06 |

Review and merge 05 with 06, which first calls it. 15 replaces the dynamic schedule that 06 brings in at a block start; it sits on top so that 07 to 14 stay as they are, and can be read with 06. 04 writes its loops for a block of points, so that 10 only adds threads; FFTW's own threads stay until 09, so that 03 changes no result.

Every commit builds with GCC and OpenMP and passes upstream's test programs, against their unchanged `.verified` files, and its unit tests; every branch also does with clang without OpenMP. Consecutive branches write the same bytes at one and four threads, except after 06 (summation order) and 07 (AVX2 multiply-adds): 27 restart files change, by at most 3.8e-13 and 3.2e-13 of their largest value, and no printed output.

Two library blocks stay in the fork, the option `CRACKLET_BENCHMARKS` and the `CRACKLET_CXX_FLAGS_<CONFIG>` cache entries that `benchmarks/run.py` reads, with the harness, the compatibility guards, CI, `tools/`, these pages and most unit tests.

## Checking the series

```sh
tools/series/check_series.sh main
```

It checks, on the branches of `origin`, that each contains the one before and touches none of the fork's tooling, and that the last holds the library of `main` apart from the two fork-only blocks. Results are compared with [`tools/compare_test_outputs.sh`](../tools/compare_test_outputs.sh).
