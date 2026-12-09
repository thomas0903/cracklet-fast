# What changes for a user

For users, compared with upstream at commit `64520a3`; details in the [appendix](appendix/compatibility-details.md).

## Your programs

The C++ API and the Python module are upstream's, plus a few methods; output and restart files keep their formats and load in both directions, also from 2D into 3D. Recompile your programs: some classes changed size.

## Results

- Results differ from upstream's by at most about 4e-12 of a field's largest value, since the convolutions add the same terms in another order; crack states and upstream's test output are the same.
- Results do not depend on the number of threads.
- On x86-64 the last digits depend on AVX2: a run paused on a machine with it and continued on one without gives other bits.

## Build

- C++17, as upstream. CI builds with GCC 13 and clang 18 on Linux x86-64, and with Apple clang and GCC on macOS ARM.
- The convolutions' main loop has an AVX2 version only on x86-64 ELF systems such as Linux, with GCC 12 or newer or clang; other builds run the baseline version, which on an AVX2 machine takes about 22% longer on one thread and 7 to 8% on 16. `-DCRACKLET_HAVE_TARGET_CLONES=OFF` forces it (the same bits on every x86-64 machine; needed by ThreadSanitizer).
- Without `CMAKE_BUILD_TYPE` a new build directory builds Release; upstream's had no optimisation.
- In a multi-threaded build, code that links cRacklet in CMake is compiled with OpenMP. Your compiler must then support OpenMP (Apple clang needs Homebrew's libomp), and the `#ifdef _OPENMP` blocks and OpenMP pragmas of your code take effect: upstream's example `single_asp_3d.cc` has an undeclared variable in such a block and stops compiling (the copy here is fixed).
- It is public so that code built from the headers gets the library's OpenMP setting; no installed header contains OpenMP code, and with a private link upstream's tests also build and pass with Apple clang and libomp ([question 10](appendix/upstream-bugs-and-questions.md#10-openmp-reaches-the-library-sources-only)).
- `Simulation_Summary.cra` names the current commit and no longer holds credentials from the remote URL.
- `-DCRACKLET_SINGLE_PRECISION_HISTORY=ON` stores the convolution history as `float`: about 0.58 of the default build's memory, results within about 1e-6 of it. With identical materials and a cohesive law, broken points can then be flagged in contact (state 3) instead of open (state 2), which moves the crack tip, the broken counts and `launchCrack` and arrests the crack of upstream's 2D slip-weakening example, unless the normal load is exactly zero ([details](appendix/compatibility-details.md#single-precision-history)).

## Run-time settings

On Linux the library asks for large memory pages; `CRACKLET_HUGE_PAGES=0` turns that off for short runs on machines with fragmented memory. On a many-core node, set `OMP_NUM_THREADS` to the job's cores and `OMP_PROC_BIND=close OMP_PLACES=cores`. On a node with several NUMA domains, `numactl --interleave=all` in front of the program is worth a try: on a two-socket node of the maintainers' cluster it made 1024x1024 runs 1.2x to 1.4x faster at 16 to 64 threads. That was one run per point, on a node the job had to itself, and is not yet confirmed.

## Inputs that now stop with an error

Inputs that upstream crashed on or got wrong now stop with a message, among them an unknown dumper name, a kernel cut-off outside the kernel files, a restart file of the wrong size and a short vector given to a setter. As in upstream, an error ends the process ([question 28](appendix/upstream-bugs-and-questions.md#28-every-error-ends-the-process)).

## Upstream bugs you may notice

A user may notice frictionless contact with `preventSurfaceOverlapping(nullptr)`, which the maintainers confirmed is the intended behaviour; a correct `V_0` after `setV0` and after a 2D-to-3D restart; `IndexError` from Python `CrackProfile.__call__` outside the profile; and that replacing a model by another, as a Python script may, no longer breaks the new one's FFTs ([all fixes](appendix/upstream-bugs-and-questions.md#fixed-in-the-fork)).

## Your own laws

The built-in laws update their points on threads on large interfaces, with the serial loop's results. Laws, formulations and contact laws of your own types, subclasses included, run upstream's code on one thread in upstream's order.

## Memory and one engine

A model with the same material on both sides keeps one convolution engine, about half the memory of two, while the bottom side mirrors the top: the rate and state law throughout, a cohesive law usually until the first step, when the bottom side gets its own engine.

A run that keeps one engine and later needs two is killed if its job was sized for one; there is no way today to reserve the second engine or to fail early. So size a job for two engines unless your program is known to keep the mirror; `initModel(beta, true)`, upstream's blank run, prints what the convolutions need with two.

## Programs that use FFTW

- The library links FFTW's serial library only and no longer calls `fftw_init_threads`; a program with its own multi-threaded plans calls it.
- cRacklet calls `fftw_cleanup`, which discards every plan in the process, when its last profile with FFTs is destroyed, where upstream did whenever a model was: no more often, and your own plans need the same care.
