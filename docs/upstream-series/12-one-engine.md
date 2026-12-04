## One convolution engine for identical materials

With the same material on both sides, the bottom side often moves as the mirror image of the top one, and the rate and state law always does. The bottom side then has no engine: its convolutions are the mirror image of the top ones, exactly. At the first step where the bottom spectrum is not the mirror image, it gets an engine holding the mirror image of the top history, and the run goes on as with two engines.

Why: a rate and state run needs about 0.40 of upstream's memory instead of 0.74, 153 GB instead of 283 GB at 4096x4096 ([memory](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/measurements.md#memory-and-the-core-requests)).

What a user sees:
- Less memory with rate and state. A program that treats the two sides differently gets the second engine at that step, without a message: size such jobs for two engines.
- The bottom restart file written with one engine may differ from one written with two in the sign of exact zeros, which read back the same.

Results: bitwise identical to the branch before at 1 and 4 threads, restart files included (on these programs no exact zero has the other sign).
Speed and memory: as above.

How to review:
- The comment on the mirror image in `src/modal_convolution_engine.hh`, then `isMirrorImage` and `setToMirrorImageOf`.
- `SpectralModel::fftOnDisplacements`, the `mirror_of_top` parameter of `assembleTractionSpectrum`, `restartModel` and `pauseModel`.
- The idea: [one engine](https://github.com/thomas0903/cracklet-fast/blob/main/docs/design.md#one-engine-for-identical-materials).

How to check: `ctest -R 'SpectralModelMirror|ModalConvolutionEngine.MirrorImage'`: every field bitwise that of the same model with two engines from the start, after every step, also across restarts in every direction.
Size: 6 files, 854 lines added, 22 removed; 209 added in the library.
Tests: `tests/unit/test_spectral_model_mirror.cc` (it uses the friend `SpectralModelTestAccess` declared in `spectral_model.hh`) and two tests in `test_modal_convolution_engine.cc`.
Depends on: 11.
Brings on its own: half the memory for rate and state.
