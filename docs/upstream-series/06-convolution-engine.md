## The block convolution engine

`ModalConvolutionEngine` replaces `SpectralConvolutionManager` in `SpectralModel`. It takes the in-plane displacement along and across each mode's wavevector, so the traction needs five convolutions instead of eight, and it sums in blocks of 16 steps.

Take a block of two, pushes 9 and 10, whose outputs are lanes 0 and 1. At push 9, one pass over the history adds the past samples to both lanes: U8 with lag 1 to lane 0 and lag 2 to lane 1, U7 with lags 2 and 3, and so on. Then each push adds the samples of its block from a small buffer: lane 0 adds U9 with lag 0; at push 10, lane 1 adds U9 with lag 1 and U10 with lag 0. The history is read once per block instead of eight times per step.

Restart files keep the layout of the managers, `[component][mode][real, imaginary][ring slot]` in doubles followed by the number of pushes, in both directions. A restart replays the pass for the lanes still to come, so the run continues bitwise.

Speed (production cases, 256x256, 16 cores, against the branch below): On one thread 9.0 times faster for slip weakening and the rough surface and 7.2 times for rate and state, on 16 threads 3.4 to 6.1 times, with 0.75 of the peak memory.

What a user sees: the same API, output and restart files; a cut-off that keeps no history or an unbounded one stops with a message. The managers stay, unused by the model.

Results: the summation order changes: 27 restart files of the test programs change by at most 3.8e-13 of their largest value; no printed output changes.

How to check: `ctest -R 'ModalConvolutionEngine|SpectralModelConvolutions|KernelFileCutOff'`. Read the class comment, `push`, `pushMode`, `sweepPastSamples`, `completeLane`, then the restart commit, then `assembleTractionSpectrum` against the removed `computeConvolutions`.

Size: library +1160 -267 lines, tests +801, in 3 commits.
Needs: 05.
