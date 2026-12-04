## FFT set-up owned by each profile, safe model destruction

Each `CrackProfile` now owns its FFTW plan and spectrum buffer: a copy gets no set-up, a move takes it, the destructor releases it, a second `initFFT` replaces it. FFTW is cleaned up when the last profile with plans goes, no longer when any model is destroyed. A model can be destroyed before `initModel`.

Why: fixes upstream bugs 19, 38 and 34a ([list](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/upstream-bugs-and-questions.md#fixed-in-the-fork)). Destroying one model called `fftw_cleanup`, which invalidates the plans of every other model in the process, as when a Python script replaces a model.

What a user sees:
- A Python script can replace a model, or delete one never initialised, without a crash.
- A transform before `initFFT` stops with a message.

Results: bitwise identical to the branch before at 1 and 4 threads.
Speed and memory: unchanged.

How to review:
- `src/crack_profile.hh`: the copy and move operations, then `initFFT`, `finalizeFFT` and `releaseFFTSetUp` in `src/crack_profile.cc`.
- `DataRegister` keeps setting FFTW up for threads when a model is built; branch 09 removes that.

How to check: `ctest -R 'CrackProfileFFT|SpectralModelDestruction'` and `test_pybind_3d.py`.
Size: 8 files, 481 lines added, 22 removed; 114 added in the library.
Tests: `tests/unit/test_crack_profile_fft.cc` (lifetime of the set-up, FFTW clean-up probed through its wisdom), `test_spectral_model_destruction.cc`, a Python test.
Depends on: 02.
Brings on its own: safe multi-model scripts. Branch 09 (blocked FFTs) can be taken on top of this one.
