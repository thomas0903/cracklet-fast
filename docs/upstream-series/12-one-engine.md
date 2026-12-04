## One convolution engine for identical materials

When both sides have the same kernels and history lengths (same material), the bottom side often moves as the mirror image of the top side: u1 and u3 negated, u2 the same. The bottom side then has no engine and takes the mirror image of the top convolutions. At the first push where the bottom spectrum is not the mirror image, it gets an engine holding the mirror image of the top history.

Speed (production cases, 256x256, 16 cores, against the branch below): Rate and state with 0.55 of the peak memory, 1.37 times faster on one thread and 1.21 times on 16; no measurable change for the other two.

What a user sees: a run that treats the sides differently gets the second engine without a message, so size a job for two engines unless it is known to keep one. A bottom restart file written with one engine may differ in the sign of exact zeros.

Results: the bits of two engines from the start, given kernel entries between 2^-300 and 2^300, as the shipped kernels are (the samples are checked, user kernels are not). The test programs write the same bytes as with the branch before, at 1 and 4 threads.

How to check: `ctest -R 'SpectralModelMirror|ModalConvolutionEngine.MirrorImage'`.

Size: library +209 -21 lines, tests +437, in 2 commits.
Needs: 11 in the stack. Can be taken after 10.
