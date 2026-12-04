## Tests that fail, and build fixes

The test driver now fails a test when its program exits with an error, and runs the C++ tests that have no `.verified` file (`test_rate_and_state_refinement` never ran). The other commits fix the build, one change each except the first CMake commit, which carries three small fixes.

Why: a test that printed the right output and then crashed passed, and the Python test scripts always exited with 0.

Speed (production cases, 256x256, 16 cores, against the branch below): No measurable change (not timed alone; it changes no code of the time step).

What a user sees:
- A configure without `CMAKE_BUILD_TYPE` builds Release; given flags are kept.
- In a multi-threaded build, programs built on cRacklet get OpenMP (`OpenMP::OpenMP_CXX` is linked publicly).
- The library needs CMake 3.11; the unit tests need 3.18, and use an installed GoogleTest or download its archive once.
- The release information keeps no credentials of the remote URL and follows every build.

Results: the test programs write the same bytes as with the current code, at 1 and 4 threads.

How to check: make a test program return 1 after its output: its test fails.

Size: library +86 -22 lines, tests +78 -14, in 8 commits.
Needs: nothing.
