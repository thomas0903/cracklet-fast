## Small library bug fixes

Ten fixes of the library, one commit each, none of which changes the output of a test program. Each commit can be taken or left alone.

Why: fixes upstream bugs 1, 25, 26, 31, 34d, 34e, 34f, 34g, 34h, 34i, 36 and 40 ([list](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/upstream-bugs-and-questions.md#fixed-in-the-fork)): reads and writes past the end of arrays (tip searches, `setV0`, a 2D-to-3D restart of `V_0`, the Python `CrackProfile` index, setters given short vectors), unchecked restart files, a points dumper that loses values on some grid sizes, a segmentation fault for an unknown dumper name, the wrong kernel file name for some bimaterial models, an uninitialised contact strength, a missing include guard.

What a user sees:
- Errors with a message where the code read or wrote out of bounds or crashed: a short vector given to a setter, a short or unwritable restart file, an unknown dumper name; `IndexError` in Python.
- A points dumper writes every value on every grid size; a bimaterial model reads the kernel files of its own Poisson ratios.

Results: bitwise identical to the branch before at 1 and 4 threads: no test program reaches these bugs.
Speed and memory: unchanged.

How to review: one commit at a time; each has its own short test.

How to check: `ctest -R 'TipPosition|RestartFiles|SetterVectorSizes|RateAndStateV0|SpectralModelKernelFiles|PointsDumper|DataDumper'`, and `test_pybind_2d.py`.
Size: 20 files, 896 lines added, 13 removed; 103 lines added in the library, the rest tests.
Tests: `tests/unit/test_tip_position.cc`, `test_restart_file_errors.cc`, `test_setter_vector_sizes.cc`, `test_rate_and_state_v0.cc`, `test_spectral_model_kernel_files.cc`, `test_data_dumper.cc`, and a Python test.
Depends on: 01, for tests that can fail. The fixes apply to upstream alone.
Brings on its own: the fixes.
