# The upstream series

The library changes of this fork are cut into fourteen branches, `upstream/01-...` to `upstream/14-...`, one topic each, the first on upstream `64520a3` and each on the one before. Stacked, they give the library of the tag `code-slimmed`, that of `main`. Nothing has been opened on the upstream project.

## The branches

Lines added and removed against the branch below, tests included; each pull request text gives the library's share. Each link leads to that text.

| Branch | Topic | Lines | Needs | Alone | Brings |
|---|---|---|---|---|---|
| [01](upstream-series/01-build-and-test-driver.md) | Test driver and build fixes | +164 -36 | upstream | yes | Tests that fail, Release default |
| [02](upstream-series/02-bug-fixes.md) | Small library bug fixes | +896 -13 | 01 | yes | Ten fixes, one commit each |
| [03](upstream-series/03-fft-and-model-lifetime.md) | FFT set-up owned by each profile | +481 -22 | 02 | yes | Safe multi-model scripts |
| [04](upstream-series/04-step-without-temporaries.md) | One pass per stage of the step | +238 -58 | 03 | yes | Fewer passes, loops ready for threads |
| [05](upstream-series/05-kernel-table.md) | Shared kernel table | +798 | 04 | no caller | Used by 06 |
| [06](upstream-series/06-convolution-engine.md) | Block convolution engine | +2031 -265 | 05 | yes | The main gain |
| [07](upstream-series/07-avx2-and-huge-pages.md) | AVX2 sweep, huge pages | +78 -5 | 06 | yes | Machine tuning |
| [08](upstream-series/08-zero-inputs.md) | Inputs that are exactly zero | +245 -8 | 07 | yes | Rate and state, 2D |
| [09](upstream-series/09-blocked-ffts.md) | FFTs independent of the thread count | +379 -45 | 03 | yes | Large grids on threads |
| [10](upstream-series/10-threads.md) | Threads in the step and the cohesive laws | +827 -42 | 09 | yes | Many threads |
| [11](upstream-series/11-rate-and-state-threads.md) | Rate and state on threads | +193 -25 | 10 | yes | Many threads |
| [12](upstream-series/12-one-engine.md) | One engine for identical materials | +854 -22 | 11 | yes | Half the memory with rate and state |
| [13](upstream-series/13-buffered-dumpers.md) | Buffered dumpers | +257 -11 | 01, 02 | yes | Faster output |
| [14](upstream-series/14-single-precision.md) | Single-precision history | +180 -40 | 12 | yes | An option |

"Needs" is what a branch really requires; the stack follows the table. Every branch works on what it needs, except 05, a class nothing calls until 06.

Each branch builds and passes upstream's test programs, against their unchanged `.verified` files, and its own unit tests, with GCC and OpenMP and with clang without OpenMP. Between consecutive branches every test program writes the same bytes at one and four threads, except after 06 (summation order) and 07 (AVX2 multiply-adds): 27 restart files change, by at most 3.8e-13 and 3.2e-13 of their largest value; no printed output changes.

## How it was cut

As planned, with three changes. FFTW's own threads stay until 09, so that 03 changes no result; 09 first makes every plan serial, then adds the blocked transforms. The loops of 04 are written for a block of points, through a helper that runs them as one block, so that 10 only adds the threads. The slimmed rate and state law has no separate invariants, so 11 is the threaded loop alone.

Two blocks of the library stay in the fork: the option `CRACKLET_BENCHMARKS` with its `add_subdirectory(benchmarks)`, and the `CRACKLET_CXX_FLAGS_<CONFIG>` cache entries that `benchmarks/run.py` reads. So do the benchmark harness, the compatibility guards, CI, `tools/`, these pages and most unit tests: each branch carries the tests of its topic, trimmed.

## Checking the series

```sh
git fetch origin
tools/series/check_series.sh code-slimmed
```

It checks that each branch contains the one before and that the last holds the library of the tag, apart from the two fork-only blocks. Results are compared separately, with [`tools/compare_test_outputs.sh`](../tools/compare_test_outputs.sh) on the build trees of two branches.

## Description template

One screen: what it does, why (a gain on the production cases or the bugs fixed), what a user sees, results against the branch before, how to review and check it, size, dependencies, what it brings alone. No fork pull request numbers, no tables.
