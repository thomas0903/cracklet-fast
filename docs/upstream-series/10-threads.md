## Threads in the time step and the cohesive laws

From 4096 points, the point loops of `SpectralModel` run on all the threads, each thread on the same block of points in every loop, the traction spectra are assembled with an equal share of the modes per thread, and the FFTs of the two sides run side by side when neither is blocked. `CohesiveLaw` and `CohesiveLawViscoelastic` update strength and velocities on the threads when the law, its formulation and its contact law are built-in types; user types keep the serial loops.

Why: once the convolution is fast, these serial loops dominate a step on many threads. The point loops and the viscoelastic law on threads took `rough_surface_3d` 256x256 from 8.52 to 6.01 s at 16 threads, and the two sides side by side a 256x64 step from 1.42 to 0.92 ms ([thresholds](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/measurements.md#thresholds)).

What a user sees: nothing but the speed. A contact law of a user type is still called on one thread, point after point (comment in `contact_law.hh`).

Results: bitwise identical to the branch before at 1 and 4 threads. Each value is computed by one thread with the same operations, so results do not depend on the number of threads.
Speed and memory: as above; memory unchanged.

How to review:
- `src/point_threads.hh`, then `forEachPointBlock` and `computeStress` in `src/spectral_model.cc`.
- `CohesiveLaw::updateInterfaceConditions` and its comment, `canUpdatePointsConcurrently`.
- The rules: [threads](https://github.com/thomas0903/cracklet-fast/blob/main/docs/design.md#threads).

How to check: `ctest -R 'SpectralModelThreads|InterfaceLawThreads|CrackProfileFFT.TwoProfiles'`: every registered field bitwise the same on 1 and on 2 to 5 threads.
Size: 11 files, 827 lines added, 42 removed; 256 added in the library.
Tests: `tests/unit/test_spectral_model_threads.cc`, `test_interface_law_threads.cc`, and `model_test_children.hh`, which runs a check in a child process (one model per process, and GCC's OpenMP runtime does not survive a fork).
Depends on: 09.
Brings on its own: the gain on many threads.
