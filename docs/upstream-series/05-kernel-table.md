## A table of pre-integrated kernels shared by the modes

`PreintegratedKernels` holds one row of pre-integrated kernels per distinct pair of modal number and history length, filled lazily, on the threads, as the history grows. Every entry is bit for bit what `ConvolutionManager::preintegrateKernel` computes. At set-up it checks that each kernel file covers the largest time its rows evaluate.

Why: the managers keep the kernels of every mode and side, while in 3D the modes (k, m) and (k, nz-m) share a wavenumber and both sides of one material share every row. A cut-off beyond the kernel files, which were read past their end, now stops.

Speed (production cases, 256x256, 16 cores, against the branch below): No measurable change; nothing uses the table before 06.

What a user sees: nothing yet: no caller until 06. Review and merge it with 06.

Results: no change (no caller).

How to check: `ctest -R 'PreintegratedKernels|KernelFileCutOff'`: entries equal to those of `SpectralConvolutionManager`, the same bits on 1 to 16 threads, a cut-off past the file rejected.

Size: library +406 lines, tests +392, in 1 commit.
Needs: 04 in the stack; it applies on 02.
