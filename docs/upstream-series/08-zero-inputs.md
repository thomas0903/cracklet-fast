## Skip inputs that are exactly zero

The engine notes, at each step, which of its three inputs (along and across the wavevector, and normal) are still exactly zero in every sample, and the sweep skips their passes. With the rate and state law the normal displacement stays zero, so two of the five products are skipped; an in-plane 2D run skips the transverse one.

Why: those passes add only zeros. The fork has no separate number for this branch on the slimmed code ([how it works](https://github.com/thomas0903/cracklet-fast/blob/main/docs/design.md#inputs-that-are-exactly-zero)).

What a user sees: nothing. `ModalConvolutionEngine::skip_zero_inputs` turns it off, for tests.

Results: bitwise identical to the branch before at 1 and 4 threads. The test of what counts as zero respects multiply-add contraction, so skipping gives the bits of summing ([why](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/design-details.md#inputs-that-are-exactly-zero)).
Speed and memory: less work for rate and state and 2D runs; memory unchanged.

How to review: `noteNonzeroInputs` and `termIsZero`, the three `if (!input_zero[...])` in the sweep, `updateZeroInputsFromHistory` after a restart.

How to check: `ctest -R 'ModalConvolutionEngine.ZeroInputs'`: runs with and without skipping, with an input that turns nonzero at every phase of a block and restarts around it, give the same bits.
Size: 3 files, 245 lines added, 8 removed; 112 added in the library.
Tests: two tests in `tests/unit/test_modal_convolution_engine.cc`.
Depends on: 07.
Brings on its own: the skipped work.
