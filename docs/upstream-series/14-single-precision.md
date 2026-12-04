## Option CRACKLET_SINGLE_PRECISION_HISTORY

With this CMake option, off by default, the engines store the displacement history as `float`: each sample is rounded once, when pushed or read from a restart file. Kernels, sums and every other field stay double, and restart files keep their format.

Why: the history is most of a large run's memory.

Speed (production cases, 256x256, 16 cores, against the branch below): With the option off, no measurable change; with it on, 0.58 of the peak memory for slip weakening and the rough surface and 0.62 for rate and state, and no measurable change in time.

What a user sees: an option that changes results. Fields differ from the default build by 1e-11 to 1e-9 of their largest value with rate and state and 1e-8 to 1e-6 with the cohesive laws, crack states can differ with identical materials and a cohesive law, and five regression programs (`test_bima_fract`, `test_bima_fract_restart`, `test_rate_and_state_PMMA`, `test_convergence_high_vlim`, `test_cohesive_viscoelastic`) fail on their last printed digit, by design. `Simulation_Summary.cra` says when a run used it.

Results: option off: the bytes of the branch before, at 1 and 4 threads.

How to check: build with the option and run `ctest -R ModalConvolutionEngine`.

Size: library +66 -34 lines, tests +96 -6, in 1 commit.
Needs: 13 in the stack. Can be taken after 12.
