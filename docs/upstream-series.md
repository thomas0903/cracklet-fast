# The upstream series

The library changes of this fork are cut into fourteen branches, `upstream/01-...` to `upstream/14-...`, one topic each, the first on cRacklet `64520a3` and each on the one before. Stacked, they give the library of `main`. Nothing has been opened on the upstream project.

## Taking them

Review a branch against the one below it (for 01, against `64520a3`); checking out a branch brings every branch below it:

```sh
git fetch https://github.com/thomas0903/cracklet-fast.git 'refs/heads/upstream/*:refs/remotes/fork/upstream/*'
git log --reverse -p fork/upstream/08-zero-inputs..fork/upstream/09-blocked-ffts
```

Take one topic without the branches between, on a base where it was checked (cherry-picked, built and tested): 03 on 01, 09 on 04, 12 on 10, 13 on 02, 14 on 12. For example the dumpers on the bug fixes:

```sh
git switch -c dumpers fork/upstream/02-bug-fixes
git cherry-pick fork/upstream/12-one-engine..fork/upstream/13-buffered-dumpers
```

## The branches

Lines added and removed against the branch below, tests included; each link leads to the text of the pull request, which gives the library's share.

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

05 adds a class that nothing calls until 06: review and merge the two together. 04 writes its loops for a block of points through a helper that runs them as one block, so that 10 only adds threads. FFTW's own threads stay until 09, so that 03 changes no result.

Every commit of every branch builds with GCC and OpenMP and passes upstream's test programs, against their unchanged `.verified` files, and the unit tests it carries; the last commit of every branch does the same with clang without OpenMP. Between consecutive branches every test program writes the same bytes at one and four threads, except after 06 (summation order) and 07 (AVX2 multiply-adds): 27 restart files change, by at most 3.8e-13 and 3.2e-13 of their largest value, and no printed output changes.

Two blocks of the library stay in the fork: the option `CRACKLET_BENCHMARKS` with its `add_subdirectory(benchmarks)`, and the `CRACKLET_CXX_FLAGS_<CONFIG>` cache entries that `benchmarks/run.py` reads. So do the benchmark harness, the compatibility guards, CI, `tools/`, these pages and most unit tests: the branches carry trimmed copies of the tests of their topics.

## Checking the series

```sh
tools/series/check_series.sh main
```

It fetches the branches from `origin`, checks that each contains the one before and touches none of the fork's tooling, and that the last holds the library of `main` apart from the two fork-only blocks. Results are compared separately, with [`tools/compare_test_outputs.sh`](../tools/compare_test_outputs.sh) on the build trees of two branches.

## Description template

One screen of 120 to 180 words: what it does, why, what a user sees, results against the branch before, how to check it, size, what it needs. No fork pull request or bug numbers, no tables.
