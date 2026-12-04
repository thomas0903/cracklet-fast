## Test driver and build fixes

Tests now fail when their program fails, the build works with current CMake and compilers, and a plain `cmake ..` builds Release. Six small commits, each fixing one thing a maintainer can check alone.

Why: fixes upstream bugs 9, 10, 12, 15, 16, 17, 18, 34j, 34k and 50 ([list](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/upstream-bugs-and-questions.md#fixed-in-the-fork)). The most important: `cmake/diff.sh` returned the status of `diff` alone, so a test that printed the right output and then crashed passed, and `test_rate_and_state_refinement` never ran.

What a user sees:
- A configure without `CMAKE_BUILD_TYPE` builds Release (`-O3`) instead of without optimisation; flags given with `-D` are kept.
- With `CRACKLET_MULTI_THREADED`, programs built on cRacklet are compiled with OpenMP (`OpenMP::OpenMP_CXX` is linked publicly), so Apple clang with libomp builds.
- The unit tests use an installed GoogleTest or download its release archive once, with a clear message offline. Release information no longer contains credentials of a remote URL and follows every build.

Results: bitwise identical to upstream `64520a3`: every test program writes the same bytes at 1 and 4 threads.
Speed and memory: unchanged.

How to review:
- `cmake/diff.sh` and `cmake/cRackletTests.cmake` first: the exit status.
- Then `CMakeLists.txt` and `cmake/cRackletExtraCompilationProfiles.cmake`, one commit per fix.

How to check: `ctest` passes with GCC and OpenMP and with clang without it; make a test program return 1 and see its test fail.
Size: 14 files, 164 lines added, 36 removed.
Tests: the upstream test programs and Python tests, which now report failures.
Depends on: upstream `64520a3`.
Brings on its own: tests that can fail, and a build that works on current systems. The other branches assume it.
