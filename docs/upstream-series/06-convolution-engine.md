## The block convolution engine

`ModalConvolutionEngine` replaces `SpectralConvolutionManager` in `SpectralModel`. It computes the same sums with five convolutions per mode instead of eight, taking the in-plane displacement along and across the wavevector, and in blocks of 16 steps: one pass over the history every 16 steps adds the past samples to all 16 outputs of the block, and each step adds only the samples of the current block. Restart files keep the format of the old managers, in both directions, and a restarted run continues bitwise.

Why: the convolution is most of upstream's run time; this branch carries most of the fork's gain on the production cases (11.7x to 27.5x for the whole series, [results](https://github.com/thomas0903/cracklet-fast/blob/main/docs/results.md)).

What a user sees:
- The same API, output and restart files; a cut-off that keeps no history, or an unbounded one, stops with a message (bugs 23 and 34b) instead of dividing by zero.
- `ConvolutionManager`, `SpectralConvolutionManager` and `RingBuffer` stay, unused by the model.

Results: differ from the branch before at roundoff level, since the terms are summed in another order. Of the files the test programs write, only 27 restart files change, by at most 3.8e-13 of their largest value; every printed output, and so every `.verified` comparison, is the same.
Speed and memory: the main gain; memory below upstream's from the shared table.

How to review, in the order of its three commits:
- The class comment in `src/modal_convolution_engine.hh`, then `push`, `pushMode`, `sweepPastSamples`, `modalConvolutionSweep`, `completeLane`.
- Then the restart commit: `writeRestart`, `readRestart`, `rebuildPendingSums`.
- Then `SpectralModel::assembleTractionSpectrum` against upstream's `computeConvolutions`.
- The ideas: [five convolutions and blocks of sixteen steps](https://github.com/thomas0903/cracklet-fast/blob/main/docs/design.md#the-convolution-engine); the proofs are in [design details](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/design-details.md).

How to check: `ctest -R 'ModalConvolutionEngine|SpectralModelConvolutions'`; `tools/compare_test_outputs.sh` against branch 05 shows differences of roundoff size only.
Size: 10 files, 2031 lines added, 265 removed; 1159 added and 265 removed in the library.
Tests: `tests/unit/test_modal_convolution_engine.cc` (against the legacy manager, thread counts, restart in both directions and from 2D into 3D), `test_spectral_model_convolutions.cc` (the traction against a copy of upstream's formula).
Depends on: 05.
Brings on its own: the main speed-up.
