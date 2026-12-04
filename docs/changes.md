# What changes for a user

For people who run cRacklet or write programs against it, compared with upstream at commit `64520a3`. Details are in the [appendix](appendix/compatibility-details.md).

## Your programs

The C++ API and the Python module are upstream's, with a few methods added. Output and restart files keep their formats, and restart files load in both directions, also from 2D into 3D. Recompile your programs: some classes changed size.

## Results

- Results differ from upstream's at roundoff level, about 1e-12 of a field's largest value: the convolutions add the same terms in another order. Crack states and the printed output of upstream's tests are the same.
- Results do not depend on the number of threads.
- On x86-64 the last digits depend on whether the CPU has AVX2, so a run paused on one kind of machine and continued on the other gives other bits.

## Build

- Without `CMAKE_BUILD_TYPE` a new build directory builds Release, where upstream's had no optimisation.
- In a multi-threaded build, everything that links cRacklet is compiled with OpenMP, your programs included: code under `#ifdef _OPENMP` is now compiled and OpenMP pragmas take effect. Upstream's `single_asp_3d.cc` example stops compiling because of this; the copy here is fixed.
- `Simulation_Summary.cra` names the current commit and no longer holds credentials from the remote URL.

| Option | Default | Effect |
|---|---|---|
| `CRACKLET_SINGLE_PRECISION_HISTORY` | `OFF` | Stores the convolution history as `float`: about 0.58 of the memory, results within about 1e-6 of the default build. Not for slip-weakening runs with identical materials that read the crack tip, unless the normal load is exactly zero. [Details](appendix/compatibility-details.md#single-precision-history) |
| `CRACKLET_HAVE_TARGET_CLONES` | configure check | `OFF`: the main loop for baseline x86-64 only, so the same bits on every x86-64 machine, slower with AVX2. Needed for ThreadSanitizer. |

## Run-time settings

On Linux the library asks for large memory pages, and `CRACKLET_HUGE_PAGES=0` turns that off for short runs on machines with fragmented memory. Results never depend on it.

On a many-core node, set `OMP_NUM_THREADS` to the cores of the job and bind the threads with `OMP_PROC_BIND=close OMP_PLACES=cores`. Time `numactl --interleave=all` once with and once without; it has not been measured on two sockets.

## Inputs that now stop with an error

Upstream accepted these and crashed or gave wrong results. As upstream does, an error ends the process ([question 28](appendix/upstream-bugs-and-questions.md#28-every-error-ends-the-process)).

- `DataDumper::dump` with a name no dumper writes to.
- A kernel cut-off that leaves no history or an unbounded one, or that reaches beyond the kernel file.
- A restart file of the wrong size, or one that cannot be written.
- `setV0` with fewer than two values; setters given too short a vector.
- A `CrackProfile` transform before `initFFT`.

## Upstream bugs you may notice

Each fix changes behaviour only where the bug was ([all of them](appendix/upstream-bugs-and-questions.md#fixed-in-the-fork)).

- `preventSurfaceOverlapping(nullptr)` gives frictionless contact, as the maintainers intended; upstream read an uninitialised value.
- `setV0` sets both components on every element; a 2D-to-3D restart keeps `V_0`.
- A points dumper writes the values upstream dropped on some grid sizes.
- Python `CrackProfile.__call__` raises `IndexError` outside the profile.
- A bimaterial model whose bottom Poisson ratio has fewer digits finds its kernel files.
- A model destroyed before `initModel` no longer crashes; destroying one model no longer breaks another's FFTs.

## Your own laws

The built-in laws update their points on threads on large interfaces, with the results of the serial loop. A law, formulation or contact law of your own type, a subclass of a built-in one included, runs upstream's code on one thread in upstream's order.

With the viscoelastic law, the diagnostic lines printed before a failed Newton solve stops the program can interleave when points fail on two threads at once.

## Memory and one engine

The fork needs less memory than upstream. A model with the same material on both sides keeps one convolution engine while the bottom side mirrors the top side, which saves about half of the memory; the rate and state law keeps the mirror for the whole run. When the sides stop mirroring, the bottom side gets its own engine and the memory grows at that step. With a cohesive law that is usually the first time step.

Size a job for two engines unless your program keeps the mirror: `initModel(beta, true)` prints what the convolutions need with two engines, without running. A one-engine bottom restart file can differ in the signs of a few exact zeros.

## Programs that use FFTW

- `fftw_cleanup` runs when the last cRacklet profile with FFTs is destroyed (upstream: when a model was), which invalidates your own FFTW plans.
- The library needs FFTW without its OpenMP library and no longer calls `fftw_init_threads`: a program with its own multi-threaded plans calls it.
