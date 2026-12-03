# FFTs of the interface fields

Every time step transforms the displacements of the top and bottom surfaces to
the spectral domain and the tractions back: four 2D FFTs (one 1D FFT in 2D
models), each of the three interleaved components of a `CrackProfile`. This
page explains how `CrackProfile` computes them (`src/crack_profile.cc`) and
gives the measurements behind the choices.

## Two methods

The real values are interleaved, `{x, y, z}` for each point; the spectrum has
one block per component, `nez` rows of `nex/2+1` modes.

- Whole grid: one FFTW plan transforms all the components of the whole grid,
  on one thread. This is upstream's plan. It is used on lines (2D models) and
  on grids of fewer than 2^16 points.
- Rows then columns: on planes of at least 2^16 points, the 2D transform is
  computed as 1D transforms, first along x on every row (real to complex),
  then along z on every column of modes (complex to complex); the backward
  transform runs the same steps in reverse order. The rows are cut into blocks
  of 4 rows (8 when `nex` is odd), the columns into blocks of 8 columns, and
  each block goes through a serial FFTW plan made for it. The threads of an
  OpenMP loop share out whole blocks.

The blocks depend on the grid size only, so every value goes through the same
operations whatever the number of threads and the OpenMP schedule: results
cannot depend on them. FFTW's own multi-threaded plans, used before on large
grids whose sides are powers of two, give other bits on 16 threads than on one
on grids such as 300x100, 640x160 and 1000x1000 (FFTW 3.3.10), and scale less
well.

Which method a profile uses depends on its grid size only.

## Buffers

A profile owns two buffers, and its plans are made on them. With
`n_modes = nez * (nex/2+1)` modes per component:

| buffer | size | layout | owner |
|---|---|---|---|
| values, `getValues()` | `nex * nez * dim` Reals | `{x, y, z}` for each point, rows of `nex` points | the profile |
| spectrum, `getSpectrum()` | `3 * n_modes` complex values | `[component][mode][re, im]`, each component starting with its mean (mode 0) | the profile, from `initFFT` to `finalizeFFT` or its destructor |
| output of `stridedFFT(output, dim)` | `dim * (n_modes - 1)` complex values | as the spectrum, without the means | the caller |
| input of `backwardFFT(input, dim)` | `3 * n_modes` complex values | as the spectrum, with the means set by the caller | the caller |

`initFFT` allocates the spectrum for three components whatever `dim`, and
the plans transform the first `dim` of them only. `backwardFFT(input, dim)`
always copies three components; it does not use `dim`. After `stridedFFT`,
`getSpectrum()` holds the spectrum of the `dim` components given to
`initFFT`, means included; the forward transform never writes the other
components of the buffer.

`SpectralModel` uses both directions. The forward transform of the
displacements goes through `stridedFFT` into the model's own arrays, which
hold the modes from 1 on, the ones the convolutions use. For the backward
transform the model writes the traction spectra straight into
`getSpectrum()` of the stress profiles, sets the mean of each component to
zero and calls `backwardFFT()`. Upstream filled a buffer of its own, set the
means to zero there and passed it to `backwardFFT(input, dim)`.

The plan for the whole grid keeps the addresses of both buffers, and the
plans for blocks run on other blocks of the same buffers (see the next
section). Values written in place keep the plans valid. Resizing the values
through `getValues()` or `SetGridSize` may move them to new storage, and
then the profile needs new plans: call `initFFT` again.

A copy of a profile gets the values and the shape, without an FFT set-up.
Moving a profile moves the storage of its values with it, so the plans move
too and stay valid; the moved-from profile has no set-up left. Assigning to
a profile releases its own set-up first, and the destructor releases what
is left.

## Alignment

A plan made on one block runs on the other blocks of its component through
`fftw_execute_dft_r2c`, `fftw_execute_dft_c2r` and `fftw_execute_dft`. FFTW
allows this only on arrays with the same alignment as the arrays the plan was
made on (the same `fftw_alignment_of`) and with the same in-place or
out-of-place status. Row plans are made and run out of place, column plans in
place. Each component has its own plans, made on its first block, and every
other block of that component starts a multiple of 64 bytes further, which
covers every alignment FFTW checks (64 bytes with AVX-512):

- rows of values: a block starts `first_row * nex * dim * 8` bytes after the
  first, a multiple of 64 when `first_row` is a multiple of 8, or of 4 with an
  even `nex`, for any number of components `dim`;
- rows of modes: `first_row * (nex/2+1) * 16` bytes, a multiple of 64 since
  `first_row` is a multiple of 4;
- columns: `first_column * 16` bytes, a multiple of 64 since `first_column` is
  a multiple of 8.

The review of PR #18 intercepted 546,000 execute calls with deliberately
misaligned storage and found the same alignment and in-place status as the
plan every time.

## Results against upstream's plan

FFTW's plan for the whole grid also works row by row and then column by
column, so both methods give the same bits on most grids. With FFTW 3.3.10 on
x86-64, relative to the largest value of the field:

| grid | forward | backward |
|---|---|---|
| 256x256, 256x512, 128x512, 300x300, 512x256, 512x512, 640x160, 640x640, 720x360, 999x333, 1000x100, 1000x1000, 1021x1031, 1023x257, 1024x1024, 1536x1536, 2048x32, 2048x2048, 2187x729, 4096x16, 16x4096 | identical | identical |
| 512x128 | 494 of 197376 values differ, at most 1.8e-16 | 7887 of 196608, at most 2.2e-16 |
| 768x128 | 513 of 295680, at most 1.9e-16 | 9782 of 294912, at most 3.0e-16 |
| 1024x64 | 209 of 196992, at most 1.2e-16 | 3905 of 196608, at most 2.2e-16 |
| 4096x64 | 221 of 786816, at most 2.3e-16 | 9396 of 786432, at most 2.2e-16 |

## Speed

Time per step of the four transforms, measured inside `SpectralModel` time
steps of the 3D asperity case (the laws and the convolution run between the
transforms), median over the steps. 16-core AMD EPYC Milan, FFTW 3.3.10,
GCC 13. Main is the code before PR #18: FFTW's plan for the whole grid, and
FFTW's multi-threaded plans on grids of at least 2^18 points whose sides are
powers of two (1024x1024, 2048x2048). The rows 128x32 and 256x64 run the same
code on both sides; their spread shows the noise between runs.

Default OpenMP wait policy, main / rows then columns:

| grid | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|---|
| 128x32 | 132 / 130 µs | 124 / 122 µs | 148 / 147 µs | 155 / 158 µs | 165 / 167 µs |
| 256x64 | 476 / 482 µs | 471 / 477 µs | 560 / 565 µs | 575 / 600 µs | 600 / 655 µs |
| 512x128 | 2.38 / 2.43 ms | 2.09 / 1.82 ms | 2.11 / 1.07 ms | 2.47 / 0.68 ms | 2.51 / 0.52 ms |
| 640x160 | 5.40 / 5.43 ms | 4.64 / 3.89 ms | 5.22 / 2.24 ms | 4.70 / 1.29 ms | 5.46 / 0.94 ms |
| 512x512 | 12.6 / 12.7 ms | 7.98 / 7.13 ms | 4.65 / 4.14 ms | 3.04 / 2.52 ms | 2.29 / 1.82 ms |
| 1000x1000 | 74.4 / 74.6 ms | 73.3 / 39.4 ms | 74.2 / 21.5 ms | 72.5 / 14.8 ms | 72.9 / 10.2 ms |
| 1024x1024 | 70.4 / 72.6 ms | 43.2 / 38.8 ms | 23.0 / 21.2 ms | 17.4 / 17.3 ms | 10.6 / 9.7 ms |
| 2048x2048 | 369 / 368 ms | 221 / 197 ms | 121 / 104 ms | 94.5 / 81.4 ms | 57.3 / 50.3 ms |

`OMP_WAIT_POLICY=passive` (idle threads sleep), main / rows then columns:

| grid | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|---|
| 128x32 | 128 / 128 µs | 124 / 124 µs | 140 / 160 µs | 156 / 160 µs | 161 / 166 µs |
| 256x64 | 480 / 475 µs | 472 / 487 µs | 586 / 538 µs | 605 / 606 µs | 668 / 658 µs |
| 512x128 | 2.39 / 2.43 ms | 2.12 / 1.96 ms | 2.08 / 2.08 ms | 2.17 / 1.74 ms | 2.52 / 1.96 ms |
| 640x160 | 5.28 / 5.41 ms | 4.73 / 4.09 ms | 4.65 / 3.98 ms | 5.29 / 3.90 ms | 5.34 / 3.07 ms |
| 512x512 | 12.7 / 12.7 ms | 8.45 / 9.85 ms * | 9.38 / 7.94 ms | 6.81 / 4.92 ms | 9.12 / 4.83 ms |
| 1000x1000 | 71.1 / 73.1 ms | 73.3 / 54.0 ms | 73.7 / 36.1 ms | 73.9 / 21.4 ms | 71.9 / 17.7 ms |
| 1024x1024 | 72.1 / 71.6 ms | 48.6 / 38.9 ms | 38.1 / 31.0 ms | 24.2 / 20.6 ms | 28.7 / 18.6 ms |
| 2048x2048 | 370 / 369 ms | 224 / 199 ms | 166 / 147 ms | 111 / 81.7 ms | 75.8 / 59.5 ms |

\* Four repeats of this cell, alternating the order: main 7.83, 8.54, 8.49 and
8.44 ms, rows then columns 7.34, 7.62, 7.04 and 7.35 ms.

On 4096x4096 at 16 threads (once, default policy): 254 ms against 324 ms.
Peak memory is unchanged: the method uses no buffer beyond the spectrum.

### Why 2^16 points

Forced on smaller grids, rows then columns is 6 to 10% slower on one thread
(256x64: 0.52 ms against 0.48 ms per step), and loses badly when idle threads
sleep (256x64 on 16 threads with `OMP_WAIT_POLICY=passive`: 1.75 ms against
0.61 ms). With the default wait policy it would win there (0.24 ms against
0.62 ms on 16 threads). Since #23 the library reads the wait policy from the
environment, but only to decide which thread computes which interface point
(see [threading.md](threading.md#idle-threads-that-sleep)). The FFT method is another matter: on some grids
the two methods give different bits, so a method that followed the wait
policy would make results depend on the environment. Those grids keep the
plan for the whole grid.
From 512x128 on, rows then columns wins at every thread count from 2 under both
policies.

### The cost on one thread

On one thread, rows then columns costs a little more than the plan for the
whole grid. The review of PR #18 measured the FFTs alone 2.5% slower on
512x128, 1.3% on 1000x1000 and 0.9% on 1024x1024, which is 0.1 to 0.3% of the
run time. This was accepted: using the plan for the whole grid when only one
thread is available would make results depend on the thread count on the wide
grids where the two methods differ in bits.

### Lines

Lines (2D models, `nez = 1`) keep the plan for the whole grid: a single row
cannot be cut into blocks, and splitting the 1D transform itself would change
the arithmetic. Their FFTs are small (65536 points: 2.8 ms per step).

## Threads and the two sides

`CrackProfile::getFFTThreads()` is the number of threads one transform runs
on: all available threads for rows then columns (at most one per 2^12
points), 1 for the plan for the whole grid. A transform started inside a
parallel region runs on the calling thread and gives the same bits, so
transforming the top and bottom fields side by side pays only for profiles
whose `getFFTThreads()` is 1. When the two sides run side by side, and how the other
stages of the time step use threads, is in [threading.md](threading.md).

The number is fixed when `initFFT` runs, from `omp_get_max_threads()` at that
moment, and `SpectralModel::initModel` calls `initFFT`. A program that raises
the number of threads after building the model, with `omp_set_num_threads`,
keeps the old number for the transforms of planes of 2^16 points or more:
if it had one thread at `initModel`, each of these transforms runs on one
thread, and the two sides can then run side by side on two threads. A lower
number takes effect, since each transform runs in a parallel region of the
current team. The results are the same in every case. To use all the threads
for the FFTs, set their number before `initModel`.
