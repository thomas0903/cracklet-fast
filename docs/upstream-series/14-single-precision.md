## Option CRACKLET_SINGLE_PRECISION_HISTORY

With this CMake option, off by default, the engines store the displacement history as `float`: each sample is rounded once, when pushed or read from a restart file; kernels, sums and every other field stay double.

Why: the history is most of a large run's memory; a run needs 0.58 of the memory of the default build, which brings any 4096x4096 run under a 32-core request on the maintainers' cluster ([single precision](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/measurements.md#single-precision)).

What a user sees:
- An option. With it, results differ from the default build by about the rounding of `float` (1e-11 to 1e-9 of a field's largest value with rate and state, 1e-8 to 1e-6 with the cohesive laws), five test programs print another last digit, and with identical materials and a cohesive law crack states can differ unless the normal load is exactly zero ([question 54](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/upstream-bugs-and-questions.md#54-is-a-single-precision-history-acceptable-for-your-science)).
- `Simulation_Summary.cra` says when a run used it. Restart files keep their format.

Results: with the option off, bitwise identical to the branch before at 1 and 4 threads.
Speed and memory: within 1% at 1 and 4 threads, 10 to 20% faster at 16; 0.58 of the memory.

How to review: `HistoryValue` in `src/modal_convolution_engine.hh` and where `pushMode` and `readRestart` round.

How to check: build with `-DCRACKLET_SINGLE_PRECISION_HISTORY=ON` and run `ctest -R ModalConvolutionEngine`.
Size: 8 files, 180 lines added, 40 removed; 66 added and 34 removed in the library.
Tests: three tests in `tests/unit/test_modal_convolution_engine.cc`; the unit tests get the definition of the option.
Depends on: 13 (12 for the code it touches).
Brings on its own: the option.
