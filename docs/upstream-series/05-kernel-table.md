## A table of pre-integrated kernels shared by the modes

`PreintegratedKernels` holds one row of pre-integrated kernels per distinct pair of modal number and history length, filled lazily on the threads as the history grows. Each entry is bit for bit what `ConvolutionManager::preintegrateKernel` computes. At set-up it checks that each kernel file covers the largest time its rows evaluate.

Why: `SpectralConvolutionManager` keeps the kernels of every mode and side for the whole history. In 3D the modes `(k, m)` and `(k, nz-m)` share a wavenumber, and both sides of a model with one material share every row. At 4096x4096 the shared table holds 13.4 GB after 20 000 steps ([memory](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/design-details.md#memory)). It also fixes upstream bug 34c: a cut-off time beyond the kernel files read past their samples.

What a user sees: nothing yet; nothing calls the table until branch 06.

Results: bitwise identical to the branch before (no caller).
Speed and memory: comes with branch 06.

How to review:
- `src/modal_convolution_engine.hh`: the class comment of `PreintegratedKernels`.
- `layOutRows` (grouping), `fillRow` (upstream's expression), `checkFileCoversRows`.
- The one new idea: [the shared kernel table](https://github.com/thomas0903/cracklet-fast/blob/main/docs/design.md#the-shared-kernel-table).

How to check: `ctest -R 'PreintegratedKernels|KernelFileCutOff'`: every entry equal to the legacy manager's `K`, the same bits on 1 to 16 threads, a cut-off past the file rejected.
Size: 7 files, 798 lines added; 406 in the library.
Tests: `tests/unit/test_preintegrated_kernels.cc`, `test_kernel_file_cut_off.cc`.
Depends on: 04.
Brings on its own: nothing a run uses; can be reviewed as the first half of the engine.
