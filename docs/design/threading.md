# Threads in the time step

This page explains which parts of a time step run on OpenMP threads, the rule that decides it for the loops over the interface points, and why the results never depend on the number of threads. It is written for a maintainer who wants to understand that rule or retune it. The explanation comes first; the measurements behind every threshold are collected in [Measurements](#measurements) at the end.

The convolution engine and the FFTs decide their threads by rules of their own, described on their pages: [convolution-engine.md](convolution-engine.md#threads) and [fft.md](fft.md#threads-and-the-two-sides).

## Contents

1. [Stages of a time step](#stages-of-a-time-step)
2. [One rule for the point loops](#one-rule-for-the-point-loops)
3. [The same block of points in every loop](#the-same-block-of-points-in-every-loop)
4. [Thresholds](#thresholds)
5. [Idle threads that sleep](#idle-threads-that-sleep)
6. [Results do not depend on the thread count](#results-do-not-depend-on-the-thread-count)
7. [Full teams](#full-teams)
8. [Retuning a threshold](#retuning-a-threshold)
9. [Measurements](#measurements)

## Stages of a time step

A driver advances the model by one step with five calls, in this order in the examples (some drivers call `computeInterfaceFields` first):

```cpp
model.updateDisplacements();
model.fftOnDisplacements();
model.computeStress();
model.computeInterfaceFields();
model.increaseTimeStep();
```

Each call runs its stages one after the other. A stage that uses threads opens its own parallel region, shares out its work and ends at the barrier at the end of the region. Nothing stays on threads from one call to the next.

| Call | Stage | Works on | On threads when |
|---|---|---|---|
| `updateDisplacements` | displacement update and displacement jumps | points | point rule |
| `fftOnDisplacements` | forward FFT of both sides | grid | transform rule (see below) |
| | convolution push, and the block sweep every 16 steps | modes | engine rule |
| `computeStress` | traction spectra | modes | with the transforms side by side, always; otherwise engine rule |
| | inverse FFT of both sides | grid | transform rule |
| | normalisation of the inverse FFT and the load | points | point rule |
| `computeInterfaceFields` | interface law | points | the law's own rule |
| | velocity jumps | points | point rule |
| `increaseTimeStep` | displacement and velocity jumps | points | point rule |
| | energy integrators | points | never |

The point rule is the subject of this page. The load setters (`incrementLoad`, `updateLoads`, `setLoadingFromVector`, `perturbLoadingFromVector`) and the jump fields computed at initialisation and after a restart follow it too.

The transform rule: on planes of 2^16 points or more each transform runs on all the threads, over fixed blocks of rows and of columns ([fft.md](fft.md)). Smaller planes and lines use FFTW's plan for the whole grid, on one thread (`CrackProfile::getFFTThreads()` is 1), and then the transforms of the two sides run side by side, one on each of two threads, from 4096 points (`transforms_threshold` in `src/spectral_model.cc`). With the transforms side by side, `computeStress` is one parallel region: the threads share the modes of the traction spectra, two of them run the inverse transforms, and the threads then share the points if the point rule allows.

The engine rule: a phase of the convolution engine runs on threads when it has at least `ModalConvolutionEngine::parallel_work_threshold` (200000) multiply-adds of work, about 0.1 ms on one thread, with the modes split into contiguous ranges of equal work ([convolution-engine.md](convolution-engine.md#threads)). Outside the side-by-side region, the traction spectra use the same threshold, counting about 50 operations per mode.

The diagram shows who computes what with a team of four threads on a model above every threshold.

![Which thread computes which point in one time step: every point loop gives each thread the same quarter of the points, the spectral stages share out modes and FFT blocks in their own way, the energy integrators run on one thread](../diagrams/threading.svg)

[HTML version](../diagrams/threading.html).

## One rule for the point loops

Every loop over the interface points asks one function whether to open a parallel region, `cRacklet::internal::useThreads(n_points, threshold)` in `src/point_threads_internal.hh`, and gives each thread its points with `pointBlockOfThisThread`. These are shared by `SpectralModel`, `CohesiveLaw`, `CohesiveLawViscoelastic` and `RateAndStateLaw`. The header is not installed.

A `cRacklet::ThreadThreshold` (`src/point_threads.hh`, installed because `CohesiveLaw::pointLoopThreshold()` returns one) holds three numbers:

- `points_for_small_teams`: the smallest number of points on a team of two or three threads;
- `points`: the smallest number of points on a team of four threads or more;
- `points_per_thread_when_threads_sleep`: on a team of four threads or more, when idle threads sleep, the smallest number of points per thread as well.

`useThreads` takes the team size from `omp_get_max_threads()`, the size of the team the next parallel region will get. It returns false without OpenMP, on one thread, and inside a parallel region, where a new region would get a single thread. It asks whether idle threads sleep only on teams of four threads or more and from `points` points on.

`pointBlockOfThisThread(n, begin, end)` gives thread t of a team of T threads the points from n t / T up to n (t + 1) / T: contiguous blocks of nearly equal size, in thread order. The products are computed in 64 bits. Outside a parallel region it returns all the points. It uses the size of the team the region really got, so a smaller team (with `OMP_DYNAMIC=true`, say) still covers every point exactly once.

A law that involves code written by users never updates its points on threads, whatever the size: `CohesiveLaw::canUpdatePointsConcurrently()` is true only for an object that is exactly a `CohesiveLaw` with a built-in formulation and no contact law or a built-in one, and `CohesiveLawViscoelastic` overrides it the same way. User code may share state between points, so it runs on one thread. `RateAndStateLaw` needs no such check: its formulation and state evolution are private members that only its built-in `init*` methods set.

## The same block of points in every loop

The time step goes through the interface points several times: the displacement update and the jumps, the stress, the interface law, the velocity jumps, the jumps at the end of the step. Each of these loops reads fields that the loop before it wrote. When every loop gives a thread the same block of points, a thread mostly reads what it wrote itself, from its own core's cache.

A serial loop after a threaded one loses this: the thread that runs it has to fetch every field from the caches of the other cores. On 16 threads that made the serial loops of the time step 3 to 6 times slower than on one thread, and a law left serial between threaded loops got 2.5 times slower on two threads. Starting the threads costs too, so small loops are faster serial. The rule therefore depends only on the team size and the interface size, the same for every loop: with `CohesiveLaw`, whose threshold is that of the loops of `SpectralModel` (`point_loop_threshold`), either every point loop of the step runs on threads or none does.

The stages in between do not keep the blocks and do not need to. The FFTs and the convolutions work on modes; each mode depends on every point, so they read the whole field whatever the split.

Two laws, and the transforms, have thresholds of their own, and with them the property above holds only above the threshold of the loops of `SpectralModel`:

- `CohesiveLawViscoelastic` uses threads from 512 points, and `RateAndStateLaw` from 256 elements on four threads or more and 1024 on two or three. Below the threshold of the loops of `SpectralModel` (4096 points, 8192 on two or three threads) their law runs on threads while the loops around it stay serial, which costs the cache transfers described above. Their points cost about 20 and 10 times a point of `CohesiveLaw`, so threads win anyway ([viscoelastic](#measured-viscoelastic-law), [rate and state](#measured-rate-and-state-law)).
- The transforms of the two sides run side by side from 4096 points on two or three threads, where the point loops wait for 8192 ([transforms and serial loops](#measured-transforms-and-serial-loops)).

## Thresholds

| Loops | Constant | 2 or 3 threads | 4 threads or more | per thread, when idle threads sleep |
|---|---|---|---|---|
| point loops of `SpectralModel` and `CohesiveLaw` | `cRacklet::point_loop_threshold`, `src/point_threads.hh` | 8192 points | 4096 points | 512 points |
| transforms of the two sides side by side | `transforms_threshold`, `src/spectral_model.cc` | 4096 points | 4096 points | 512 points |
| `CohesiveLawViscoelastic` | `viscoelastic_point_threshold`, `src/cohesive_law_viscoelastic.cc` | 512 points | 512 points | none |
| `RateAndStateLaw` | `element_loop_threshold`, `src/rate_and_state_law.cc` | 1024 elements | 256 elements | 64 elements |

The reasons, with the evidence in [Measurements](#measurements):

- Point loops. `point_loop_threshold` was chosen on the whole time step of the 3D asperity case at several sizes and team sizes. On four threads or more, threads win from 4096 points. On two or three threads the loops and the law on threads lost at 4096 points with sleeping threads and won from 8192 on ([point loops](#measured-point-loops)).
- Transforms side by side. On two threads at 4096 points, with the rest of the step serial, they took a little time off the step under both wait policies ([transforms and serial loops](#measured-transforms-and-serial-loops)).
- Viscoelastic law. A point costs about 220 ns (Newton iterations of the viscoelastic strength), 20 times a point of `CohesiveLaw`. At 512 points, the smallest interface measured, threads won on every team from two to 16 threads under both wait policies when a point cost about 270 ns, and still won on every team at 220 ns. Smaller interfaces were not measured and stay serial ([viscoelastic law](#measured-viscoelastic-law)).
- Rate and state law. An element costs about 100 ns (Newton iterations), ten times a point of a cohesive law. Threads won at every size measured, from 256 elements. A team of two or three threads waits for 1024 elements, four times the smallest interface where it won, to stay clear of a loss: with a small team, how much threads gain depends on where the operating system puts them, and a cohesive law measured the same way lost up to 50% in some runs. With sleeping threads, 64 elements per thread ([rate and state law](#measured-rate-and-state-law)).
- Per-thread minimum. With sleeping threads, a region costs about 10 microseconds per thread to wake the team, so a large team needs more points ([per-thread minimum](#measured-per-thread-minimum)).

The per-thread minimum is a product, so it binds only on large teams. With sleeping threads, the point loops and the transforms need 512 points per thread, which exceeds the 4096 points of the base threshold from nine threads on (8192 points on 16 threads); the rate and state law needs 64 elements per thread, which exceeds its 256 from five threads on (1024 elements on 16 threads).

## Idle threads that sleep

An OpenMP thread that has finished its part of a region either spins, checking in a loop for the next region, or sleeps until the runtime wakes it. Waking sleeping threads costs about 10 microseconds per thread at the start of each parallel region, against a few microseconds in all while they spin, so small loops only pay off on threads that spin. The per-thread minimum of a `ThreadThreshold` applies only when idle threads sleep.

`idleThreadsSleep()` in `src/point_threads_internal.hh` decides whether they do. It reads the environment once, at its first call, the way the OpenMP runtimes read it when they start, with case and surrounding blanks ignored. Idle threads sleep when:

- `OMP_WAIT_POLICY=passive`;
- `GOMP_SPINCOUNT=0` (GCC's runtime);
- `KMP_BLOCKTIME=0`, also written `0ms`, `0us` or `0s` (LLVM's runtime).

Anything else, or nothing, gives the rule for spinning threads. Since `useThreads` asks only on teams of four threads or more and from the base threshold on, the first call happens at the first point loop of that kind. That can be before the first time step (the jump fields at initialisation, a load setter), or never for a small model.

Not detected: a program that calls `kmp_set_blocktime()`, a variable changed after the first call, the shorter spinning of GCC's runtime when there are more threads than CPUs, and threads that fall asleep after spinning for a while (between time steps that leave long gaps between parallel regions). Such runs get the rule for spinning threads, which costs speed only. To get the rule for sleeping threads on purpose, set `OMP_WAIT_POLICY=passive` before the program starts; the variable changes the runtime's behaviour as well, which is what the rule follows.

What it changes: on teams of four threads or more, whether a point loop of a given size runs on threads or serially. It never changes which value a point gets, so it changes the speed and never the results. [compatibility.md](../compatibility.md#environment-variables-and-run-time-settings) lists it with the other environment variables the library reads.

## Results do not depend on the thread count

Each value is computed by one thread, with the same operations whatever the number of threads; the split only decides which thread computes it. Results, restart files and output files are bitwise those of one thread at every thread count.

- Point loops. A point's new values depend only on that point's fields (and, for the built-in contact laws, on that point's own history), so the points can be updated in any order. No threaded point loop sums over points.
- `RateAndStateLaw`. `computeNextAverageVelocity` solves the elements on threads without printing, then sums the average in element order on one thread, and solves again, in order, every element that has to refine its time step or fails, so that warnings and errors come out as with a serial loop. In `updateInterfaceConditions` new state variables go to a scratch array that is copied into the state only after a pass succeeded for every element. What happens after a failed pass is decided by the failed element of lowest index, the one where a serial loop would have stopped, and that element is updated again on one thread to print the same warning or error.
- `CohesiveLawViscoelastic`. When its Newton solver fails, the thread prints its diagnostics and stops the program, one thread at a time. If several threads fail in the same step, the lines printed before the error can belong to another failing point than with the serial loop.
- Convolutions and traction spectra. Each mode is processed by one thread, always in the same order, and no sum crosses modes ([convolution-engine.md](convolution-engine.md#threads)).
- FFTs. The blocks and their plans depend on the grid size only; the threads share out whole blocks ([fft.md](fft.md)).
- Energy integrators. They sum over the points and stay on one thread.

The tests check this bitwise. `tests/unit/test_interface_law_threads.cc` and `tests/unit/test_spectral_model_threads.cc` compare runs on one thread with runs on several, at interface sizes taken from the thresholds so that the threaded paths run; `tests/unit/test_large_teams.cc` does the same for the engine, the blocked FFT and the kernel table with up to 100 threads. CI runs every test program at one and at four threads.

## Full teams

Every parallel region of the library takes the whole team, also when only some threads have work: the transforms of the two sides run in a region of the full team in which two threads work, and the blocked FFT takes the full team on a plane of fewer than 4096 points per thread. No region has a `num_threads` clause.

The reason is GCC's OpenMP runtime: it ends the threads that a smaller team leaves out and starts new ones for the next full team. With `num_threads(2)` on the forward transforms, the convolution push after them was 0.6 ms slower per step on 16 threads ([full team](#measured-full-team)). A thread without work waits at the barrier at the end of the region, which costs less.

New code that runs on threads should do the same: open the region without `num_threads` and let the threads without work skip it.

## Retuning a threshold

The constants are in the table under [Thresholds](#thresholds). To change one:

1. Measure the whole time step, not the loop alone. Whether one loop runs on threads changes the cost of the loops around it (see [The same block of points in every loop](#the-same-block-of-points-in-every-loop)). The measurements below used the 3D asperity case, the benchmark cases of `benchmarks/` ([benchmarks/README.md](../../benchmarks/README.md)) and per-stage timers.
2. Measure on two, three, four and 16 threads, or the team sizes of the target machine, with interface sizes on both sides of the threshold, and under both wait policies (`OMP_WAIT_POLICY` unset and `passive`). Repeat runs: differences of a few percent are within the noise of a shared machine.
3. Check that the results stay bitwise: run the tests at one and at several threads. The thread tests of the cohesive laws take their sizes from `point_loop_threshold` and fail if their model is below the threshold; the viscoelastic and rate and state tests use sizes well above their own thresholds, which are private to their `.cc` files: raise those sizes if a threshold goes above them.

A threshold changes only the speed, never the results, so a change needs measurements and no new reference files.

## Measurements

These are the measurements behind the thresholds, kept here as they were taken when each threshold was set. They come from a 16-core AMD EPYC Milan cloud machine with GCC 13.3 and Release builds unless stated otherwise. They age with compilers and machines: before relying on one for a new decision, measure again.

### Measured: point loops

`point_loop_threshold`, for the loops of `SpectralModel` and of the cohesive laws, was measured on the whole time step of the 3D asperity case (nez = nex/4, and 128x64), 16-core AMD EPYC Milan, GCC 13.3. Median time per step over four runs, in ms, with the rule of the previous version (cohesive law on threads from 4096 points on four threads or more only, the other loops from 4096 points and 512 per thread) / this rule:

| points | team | default | `OMP_WAIT_POLICY=passive` |
|---:|---:|---|---|
| 4096 | 2 | 0.54 / 0.52 | 0.58 / 0.58 |
| 8192 | 2 | 1.14 / 1.01 | 1.21 / 1.15 |
| 8192 | 3 | 1.07 / 0.92 | 1.21 / 1.05 |
| 16384 | 2 | 2.30 / 2.07 | 2.32 / 2.24 |
| 16384 | 3 | 2.16 / 1.87 | 2.29 / 2.07 |
| 4096 | 16 | 0.62 / 0.31 | 0.92 / 0.79 |
| 8192 | 16 | 0.53 / 0.54 | 1.29 / 1.26 |
| 16384 | 16 | 0.93 / 0.95 | 1.84 / 1.68 |

Elsewhere the two rules run the same code and differed by less than the spread between runs. On two or three threads, the law and the loops on threads lost at 4096 points with passive waiting (0.62 against 0.66 ms per step) and won from 8192 on.

On the benchmark cases of the harness, `main` before this rule against `main` with it (the same change put the viscoelastic law on threads), in the same session: `viscoelastic_2d` 1.06 to 0.75 s at 16 threads and 1.41 to 1.22 s at 4; `rough_surface_3d` 256x256 8.52 to 6.01 s at 16 threads and 19.04 to 17.21 s at 4; `rate_state_3d` and `bimaterial_3d` 128x128 at 2 threads 2.26 to 1.92 s and 1.49 to 1.31 s. Point loops and laws on threads below these sizes were tried and were slower under both wait policies.

### Measured: transforms and serial loops

Measured when the rest of the time step moved to threads (16-core AMD EPYC Milan, GCC 13.3, 3D asperity case): with the cohesive law on threads, the serial displacement update took 0.20 ms per step at 256x64 points on 16 threads instead of 0.07 ms on one thread, and the four serial transforms 1.1 ms instead of 0.45 ms. The transforms side by side took the step at 256x64 from 1.42 to 0.92 ms on 16 threads and from 1.99 to 1.48 ms on 4. On two threads at 4096 points, with the rest of the step serial, the step took 0.54 ms instead of 0.57 by default and 0.53 ms instead of 0.56 with passive waiting.

### Measured: per-thread minimum

On 16 threads, 16-core AMD EPYC Milan, GCC 13.3. The author's measurement, 3D asperity case at 128x32 (4096 points), median of five runs, per-step median and whole time loop, with the minimum / without it: with sleeping threads 0.76 / 1.04 ms per step over 400 steps and 0.85 / 1.04 ms over 2000 steps, whole loop 2.09 / 2.36 s over 2000 steps; with spinning threads the minimum does not apply and both give 0.29 ms per step. The reviewer's spot check, solve time in s, the rule as it is / the other choice: `asperity_3d` 128x32 with spinning threads 1.20 against 1.76 with the minimum forced, with sleeping threads 3.13 against 3.32 with the minimum skipped; `rate_state_2d` 1.35 against 1.62 with spinning threads, 2.62 against 5.21 with sleeping threads.

The two measurements agree once the run length is taken into account. Skipping the minimum adds 0.2 to 0.3 ms to every step: all the threads are woken in four more regions (stage timers: +0.08 ms in the displacement update, +0.13 ms in the law with the velocity jumps, +0.09 ms in the end-of-step jump fields). The block sweep of the convolution engine every 16 steps grows with the histories and makes longer runs slower per step on average, so the same extra cost weighs less: the median step of a short run goes from 0.76 to 1.04 ms (+37%), a 2000-step loop from 2.09 to 2.36 s (+13%), and the reviewer's longer solve from 3.13 to 3.32 s (+6%). An earlier figure, 1.13 against 0.77 ms per step, came from an intermediate build that also ran the energy integrators in the jump-field region and should not be used.

With `OMP_WAIT_POLICY=passive`, `rate_state_2d` at 16 threads went from 6.23 to 2.67 s and at 8 threads from 4.11 to 2.74 s when the rule with the per-thread minimum replaced the earlier thresholds.

### Measured: viscoelastic law

Solve time of the `viscoelastic_2d` benchmark case (512 points, 5000 steps), median of three runs on a 16-core AMD EPYC Milan, law serial / on threads, in s:

| threads | default | `OMP_WAIT_POLICY=passive` |
|---:|---|---|
| 2 | 1.81 / 1.73 | 1.81 / 1.76 |
| 3 | 1.55 / 1.43 | 2.26 / 1.57 |
| 4 | 1.39 / 1.22 | 2.13 / 1.38 |
| 8 | 1.16 / 0.88 | 1.64 / 1.11 |
| 16 | 1.09 / 0.75 | 1.52 / 1.32 |

Smaller interfaces were not measured and stay serial.

### Measured: rate and state law

Measured on a 16-core x86-64 machine (EPYC Milan, GCC 13.3, default `OMP_WAIT_POLICY`), 3D rate and state interface, median over 200 time steps of `computeInterfaceFields` inside the steps, serial against threaded at the same team size, in ms:

| elements | 2 threads | 3 threads | 4 threads | 16 threads |
|---:|---|---|---|---|
| 256 | 0.036 / 0.035 | 0.035 / 0.028 | 0.037 / 0.023 | 0.040 / 0.020 |
| 1024 | 0.125 / 0.104 | 0.132 / 0.078 | 0.118 / 0.065 | 0.134 / 0.045 |
| 4096 | 0.411 / 0.282 | 0.413 / 0.226 | 0.422 / 0.191 | 0.424 / 0.121 |
| 16384 | 1.590 / 0.986 | 1.606 / 0.758 | 1.594 / 0.757 | 1.594 / 0.445 |

Threads won at every size; a team of two or three threads waits for 1024 elements, four times the smallest interface where it won, to stay clear of a loss: with a small team, how much threads gain depends on where the operating system puts them, and a cohesive law measured the same way lost up to 50% in some runs.

When idle threads sleep (`OMP_WAIT_POLICY=passive`) a team of four threads or more also needs 64 elements per thread. Solve time of the `rate_state_2d` benchmark case (256 elements, 20001 steps, median of three runs) with the elements serial / on threads, in s: 4 threads 3.58 / 3.18, 8 threads 2.75 / 3.55, 16 threads 2.75 / 5.32.

### Measured: full team

With `num_threads(2)` on the region of the forward transforms of the two sides, the convolution push after it was 0.6 ms slower per step on 16 threads: GCC's OpenMP runtime ends the threads that a smaller team leaves out and starts new ones for the next full team.

### Measured: energy integrators

The energy integrators stay serial. Run one per thread at the end of the region of the end-of-step jump fields, they saved 0.04 ms per step at 256x64 on 16 threads but cost 0.05 ms when idle threads sleep (`OMP_WAIT_POLICY=passive`), the price of one more barrier.
