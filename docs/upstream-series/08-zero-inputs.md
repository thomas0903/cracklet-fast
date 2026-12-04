## Skip inputs that are exactly zero

The engine notes, at each push, which of its three inputs (along the wavevector, across it, normal) are still exactly zero in every sample of every mode, and the sweep skips their passes. With the rate and state law the normal displacement stays zero; a 2D in-plane run has no transverse displacement. After a restart the flags are set again from the history.

Why: {{speed-08}}

What a user sees: nothing. `ModalConvolutionEngine::skip_zero_inputs` turns the skipping off, for tests.

Results: the test programs write the same bytes as with the branch before, at 1 and 4 threads. What counts as zero allows for multiply-add contraction, so skipping gives the bits of summing, given finite kernels.

How to check: `ctest -R ModalConvolutionEngine.ZeroInputs`: runs with and without skipping, with an input that turns nonzero inside a block and restarts around it, give the same bits.

Size: library +112 -8 lines, tests +133, in 1 commit.
Needs: 07 as cut (its lines touch 07's); nothing of 07 in substance.
