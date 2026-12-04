## FFTs that do not depend on the thread count, blocked on large planes

Two commits. The first makes every FFTW plan serial: FFTW's multi-threaded plans split a transform differently for each number of threads, so results depended on it on grids whose sides are not powers of two. The second gives large transforms their threads back: on planes of 2^16 points or more, a 2D FFT runs as 1D FFTs over fixed blocks of rows, then of columns, each block by one thread, so the results depend on the grid only.

Why: fixes upstream bug 21 ([list](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/upstream-bugs-and-questions.md#fixed-in-the-fork)), and on 16 threads the four transforms of a 1000x1000 step take 10.2 ms instead of 72.9 ms, at 4096x4096 254 ms instead of 324 ms ([FFTs](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/measurements.md#ffts)).

What a user sees: results independent of `OMP_NUM_THREADS`; FFTW's thread library is no longer linked.

Results: the test programs write the same bytes as with the branch before at 1 and 4 threads (their grids are below 2^16 points). On other grids and thread counts results change where FFTW's threaded plans gave thread-dependent bits, by roundoff.
Speed and memory: as above; lines and planes below 2^16 points keep FFTW's plan for the whole grid, on one thread.

How to review:
- `src/crack_profile.cc`: `planRowsThenColumns`, then `transformRowsThenColumns`; the comment on alignment explains the block sizes.
- `src/point_threads.hh`: `useThreads`, the test of whether a loop runs on threads.
- The idea: [the FFTs](https://github.com/thomas0903/cracklet-fast/blob/main/docs/design.md#the-ffts).

How to check: `ctest -R CrackProfileFFT`: the same bits on 1 to 16 threads, agreement with FFTW's plan for the whole grid within 1e-14 of the largest value.
Size: 6 files, 379 lines added, 45 removed; 251 added in the library.
Tests: `tests/unit/test_crack_profile_fft.cc`.
Depends on: 08 in the stack; it needs only 03 and applies on top of it.
Brings on its own: fast large FFTs on threads with results that do not depend on their number.
