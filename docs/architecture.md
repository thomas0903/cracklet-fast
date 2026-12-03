# How the code is organised

One page for a maintainer who knows the spectral boundary integral method and has to find their way in the code: which object owns what, what one time step calls, which object writes which restart file, how threads are used, and which files this fork wrote. The design notes in [design/](design/) go deeper into each part.

## The objects and who owns what

```text
SpectralModel                      the model; derives from DataRegister
├── CrackProfile ×2 each           displacements, velocities, dynamic stresses, loads
│   │                              of the top and bottom side, plus the interface tractions
│   └── FFT set-up                 displacements: forward transform; stresses: backward
├── InterfaceFields ×2             displacement and velocity jumps across the interface
├── U_top, U_bot                   spectrum of the current displacements of each side
├── ModalConvolutionEngine ×2      history convolutions of the top and the bottom side;
│                                  one only, while the bottom mirrors the top (same material)
│   └── PreintegratedKernels       kernel table, shared_ptr; one table for both sides
│                                  when the two materials are the same
└── InterfaceLaw (shared_ptr)      CohesiveLaw, CohesiveLawViscoelastic or RateAndStateLaw
    ├── formulation                cohesive, viscoelastic or rate and state formulation
    └── ContactLaw (shared_ptr)    CoulombLaw or RegularizedCoulombLaw, cohesive laws only

DataRegister (static members)      registered fields, parameters, computers, output files
```

`SpectralModel` (`src/spectral_model.{hh,cc}`) holds the fields of both half-spaces as `CrackProfile`s and creates everything else in `initModel`. It owns the convolution engines through raw pointers and deletes them in its destructor. Each engine holds a `shared_ptr` to its kernel table, so a homogeneous model, as in the production runs, has one table for both sides. Such a model starts with the top engine only: while the bottom spectrum is the mirror image of the top one (displacements along the interface with the opposite sign, the normal one the same), the bottom side takes the mirror image of the top convolutions, and `convolutions_bot` is null. The first push where it is not creates the bottom engine, filled with the mirror image of the top history, and the model has two engines from then on. Rate-and-state models keep one engine; cohesive models get the second at the first push. [design/convolution-engine.md](design/convolution-engine.md#one-engine-for-identical-materials) explains why this is exact.

`ModalConvolutionEngine` (`src/modal_convolution_engine.{hh,cc}`) computes, for every Fourier mode of one side, the five convolutions of the displacement history with the kernels, in blocks of 16 time steps. It keeps the history of every mode in a ring, in upstream's values, and writes and reads upstream's restart file. [design/convolution-engine.md](design/convolution-engine.md) explains it. `PreintegratedKernels` (`src/preintegrated_kernels.{hh,cc}`) is the table of pre-integrated kernel values it reads: one row per kernel and distinct (modal number, history length), filled block by block as the histories grow, from the kernel functors that `SpectralModel` loads from the kernel files (`ConvolutionManager::KernelFunctor` and `H_33`, upstream classes).

`CrackProfile` (`src/crack_profile.{hh,cc}`) is a field on the interface, three components per point. `initFFT` sets up its transform: FFTW's plan for the whole grid on small grids and lines, fixed blocks of rows and columns on all threads on planes of 2^16 points or more. The profile owns its spectrum buffer and plans; copies get no set-up, and the destructor releases it. [design/fft.md](design/fft.md) gives the methods, the buffers and their owners.

The interface law (`src/interface_law.hh` and its subclasses) turns stresses into velocities at every point. A cohesive law updates the strength of each point through its formulation, then computes the velocities, calling its contact law where the interface is closed. The contract for a new formulation or contact law, which types take the threaded path and what each hook may read, is in the comment above `CohesiveLaw::updateInterfaceConditions` in `src/cohesive_law.cc`. `Interfacer<FractureLawType>` (`src/interfacer.hh`) is a helper that creates a law, gives it to the model and sets up common strength distributions.

`DataRegister` (`src/data_register.{hh,cc}`) is a registry with only static members: the map from field names to registered fields, the parameters, the computers (energy integrators), the time step counter `it`, the grid size and the output and restart directories. `SpectralModel`, `InterfaceLaw` and `ContactLaw` derive from it, and the laws read the model's fields through it. What follows from it being static:

- One model per process at a time. The model constructor opens the summary files and resets the restart directory; the destructor clears the registered fields, parameters and computers and closes the files, also those of another model that is still alive. A program that pauses and restarts in one process destroys the first model before it builds the second (bug 20 in [upstream-bugs.md](upstream-bugs.md#20-two-models-cannot-exist-at-the-same-time), question 20 in [questions-for-maintainers.md](questions-for-maintainers.md#20-two-models-cannot-exist-at-the-same-time)).
- A test that builds several models builds them one after the other, or each in a child process, as most of the fork's model tests do.

`DataDumper` (`src/data_dumper.{hh,cc}`) writes registered fields to text or binary files; `SimulationDriver` (`src/simulation_driver.{hh,cc}`) runs common loading and stepping sequences. Both are upstream's, `DataDumper` with a faster writer of the same bytes.

## One time step

A driver advances the model with five calls. The examples call them in this order:

1. `updateDisplacements()`: adds velocity times time step to the displacements of both sides and computes the displacement jumps.
2. `fftOnDisplacements()`: forward FFT of the displacements of both sides into `U_top` and `U_bot`, then `ModalConvolutionEngine::push` stores the new sample of every mode in both engines (in a model with one engine, the bottom spectrum is first compared with the mirror image of the top one, and the bottom engine created if it is not one). Every 16th push starts a block: the engine sweeps the history once for the 16 steps of the block.
3. `computeStress()`: `assembleTractionSpectrum` writes the traction spectrum of each side from the five convolutions and the current displacement spectrum, into the spectrum buffer of that side's stress profile; the backward FFT of each side follows, then the normalisation and the load are added in one pass over the points.
4. `computeInterfaceFields()`: the interface law's `updateInterfaceConditions`, then the velocity jumps.
5. `increaseTimeStep()`: the displacement and velocity jumps, the energy integrators (`computeAll`), and `it` is incremented.

![One time step before and after: which stages exist, which run on threads, and where the time went](diagrams/time-step.svg)

[HTML version](diagrams/time-step.html). The table in [design/threading.md](design/threading.md#stages-of-a-time-step) lists every stage with what it works on (points, modes or the grid) and when it runs on threads.

## Restart

`pauseModel()` creates the restart directory (`restart_files/` under the output directory) and writes, in this order:

| Object | Files |
|---|---|
| `DataRegister::restart` | `restart_computers.cra` (energy integrators), `restart_{top,bottom}_{displacements,velocities,loading}.cra` |
| `CohesiveLaw::restart` (also `CohesiveLawViscoelastic`) | `restart_normal_strength.cra`, `restart_shear_strength.cra`, and through its contact law, for `RegularizedCoulombLaw`, `restart_sigma_np1.cra` and `restart_contact_history.cra` |
| `RateAndStateLaw::restart` | `restart_state.cra`, `restart_V0.cra` |
| `ModalConvolutionEngine::writeRestart`, one per side | `restart_U_0.cra`, `restart_U_1.cra`: the convolution history in upstream's layout, then the number of pushes. With one engine, the top engine writes both, the second as the mirror image of its history; the bytes are those a bottom engine would write, up to the signs of some exact zeros |

`restartModel(from_2dto3d)` reads the same files in the same order with the same objects, sets `it` to one more than the number of pushes in the history files (as upstream does; question 27 in [questions-for-maintainers.md](questions-for-maintainers.md#27-the-step-counter-after-a-restart-is-one-ahead) asks whether that is intended, and [upstream-bugs.md](upstream-bugs.md#27-the-step-counter-after-a-restart-is-one-ahead) describes what it shifts), and recomputes the jump fields. A model with one engine keeps it if the bottom history file is the mirror image of the top one, value by value, and creates the bottom engine otherwise. The files are upstream's, byte for byte in format, and load in both directions ([compatibility.md](compatibility.md#restart-and-output-files)). Nothing about blocks is written: after reading, the engine rebuilds the partial sums of the current block by replaying the same code the uninterrupted run executed, so a continued run gives the bits of an uninterrupted one ([design/convolution-engine.md](design/convolution-engine.md#restart-replay)).

## Threads

Every stage that uses threads opens its own OpenMP parallel region and ends at its barrier; nothing stays on threads between calls. Each value is computed by one thread with the same operations whatever the thread count, so results, restart files and output files never depend on the number of threads. The loops over interface points share one rule (`src/point_threads.hh`, `src/point_threads_internal.hh`) that gives each thread the same block of points in every loop; the convolution engine splits modes by their work, and the FFTs split fixed blocks of rows and columns. A law, formulation or contact law of a user's type always runs on one thread. [design/threading.md](design/threading.md) has the rule, the thresholds and the measurements behind them.

## File map

Written by this fork:

| File | What |
|---|---|
| `src/modal_convolution_engine.{hh,cc}` | The convolution engine: `modalConvolutionSweep` (the hot loop, compiled for baseline x86-64 and for AVX2 with FMA), `pushMode`, `moveBlockToHistory`, `sweepPastSamples`, `completeLane`, `rebuildPendingSums`, `forEachMode`, restart I/O |
| `src/preintegrated_kernels.{hh,cc}` | The shared kernel table |
| `src/point_threads.hh` (installed), `src/point_threads_internal.hh` (not installed) | The threading rule of the point loops |
| `cmake/cRackletSweepVersions.cmake` | Which versions of the sweep the compiler can build (`CRACKLET_SWEEP_VERSIONS`) |
| `tests/unit/` | The unit tests (GoogleTest), except `test_linear_slip_weakening_nucleation.cc` and `test_rate_and_state_evolutions.cc`, which are upstream's |
| `tests/compat/`, `tools/compat/` | Compatibility guards and tools ([tests/compat/README.md](../tests/compat/README.md)) |
| `tools/compare_test_outputs.sh`, `tools/check_instruction_sets.sh` | Bitwise comparison of two builds; the instruction-set check under Intel SDE ([tools/README.md](../tools/README.md)) |
| `benchmarks/` | Benchmark cases, harness, upstream baseline, cluster script ([benchmarks/README.md](../benchmarks/README.md)) |
| `.github/workflows/ci.yml`, `docs/` | CI and this documentation |

Upstream files this fork changed, with what changed:

| File | What |
|---|---|
| `src/spectral_model.{hh,cc}` | Engine set-up (`initConvolutionEngines`), `fftOnDisplacements` (the push), `assembleTractionSpectrum` (traction in a rotated basis), `computeStress`, the point loops on threads, `pauseModel` and `restartModel`; the destructor moved here from `spectral_model_inline_impl.hh` |
| `src/crack_profile.{hh,cc}` | FFT set-up, the two transform methods, ownership of the FFT buffers |
| `src/cohesive_law*`, `src/cohesive_law_formulations.hh`, `src/contact_law.hh` | Point loops in one pass and on threads; the extension contract |
| `src/rate_and_state_law.{hh,cc}` | Element loops on threads, one Newton solver for both callers, `setV0` and its restart |
| `src/data_dumper*`, `src/data_register.cc` | Buffered dumpers with the same bytes; FFTW set-up moved to `CrackProfile`; checked restart file I/O; tip search |
| `src/convolution_manager.{hh,cc}`, `src/spectral_convolution_manager.hh`, `src/interfacer_inline_impl.hh` | `KernelFunctor` says how far its file reaches (for the bound check of the kernel table), an include guard, one `inline` |
| `CMakeLists.txt`, `src/CMakeLists.txt`, `cmake/*.cmake`, `cmake/diff.sh`, `get_release_info.sh` | Build: default build type, flags, OpenMP linked publicly, release information, a test driver that can fail |
| `examples/003_3d_asperity/single_asp_3d.cc` | Declares a variable its OpenMP blocks use |

Every other file is upstream's as of `64520a3`: the Python bindings in `python/`, the other headers and sources of `src/` (`ConvolutionManager`, `SpectralConvolutionManager` and `RingBuffer`, no longer used by `SpectralModel`, stay as the reference the unit tests compare the engine with), the upstream tests and examples. `git diff 64520a3 main -- src` shows every change to the library. `doc/` is upstream's Sphinx and Doxygen tree; it does not describe the classes this fork added.
