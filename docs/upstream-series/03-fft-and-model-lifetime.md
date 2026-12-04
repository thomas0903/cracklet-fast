## FFT set-up owned by each profile

Each `CrackProfile` owns its FFTW plan and spectrum buffer: a copy gets no set-up, a move takes it, the destructor releases it, a second `initFFT` replaces it, and a transform without set-up stops with a message. A `SpectralModel` can be destroyed before `initModel`.

Why: destroying any model called `fftw_cleanup`, which invalidated the plans of every other profile in the process, as when a Python script replaces a model.

Speed (production cases, 256x256, 16 cores, against the branch below): No measurable change (timed on 16 threads, where the machine drifts by about 10%).

What a user sees:
- Scripts that replace a model, or delete one never initialised, no longer crash.
- FFTW's state for the whole process is cleaned up when the last profile with a set-up goes (`fftw_cleanup_threads` with OpenMP). A program that uses FFTW itself must not keep plans of its own across that moment, as it could not across the destruction of a model.

Results: the test programs write the same bytes as with the branch before, at 1 and 4 threads.

How to check: `ctest -R 'CrackProfileFFT|SpectralModelDestruction'` and `test_pybind_3d.py`.

Size: library +114 -22 lines, tests +367, in 2 commits.
Needs: 02 in the stack. Can be taken after 01.
