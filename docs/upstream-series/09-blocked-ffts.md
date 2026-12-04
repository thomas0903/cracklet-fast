## FFTs that do not depend on the number of threads

Two commits. The first makes every FFTW plan serial: FFTW's threaded plans split a transform differently for each number of threads, and on grids whose sides are not powers of two the results then depended on it. The second gives large transforms threads again: on planes of 2^16 points or more, a 2D FFT runs as 1D FFTs over fixed blocks of rows, then of columns, each block on one thread with a plan made for it.

Speed (production cases, 256x256, 16 cores, against the branch below): 1.18 to 1.51 times faster on 16 threads (1.51 for slip weakening); no measurable change on one thread.

What a user sees: results independent of `OMP_NUM_THREADS`; FFTW's thread library is no longer linked. Lines and smaller planes keep FFTW's plan for the whole grid.

Results: the test programs write the same bytes as with the branch before, at 1 and 4 threads (their grids are below 2^16 points). Elsewhere results change by roundoff where FFTW's threaded plans gave other bits.

How to check: `ctest -R CrackProfileFFT`: the same bits on 1 to 16 threads, agreement with FFTW's plan for the whole grid within 1e-14.

Size: library +251 -21 lines, tests +129 -24, in 2 commits.
Needs: 08 in the stack. Can be taken after 04.
