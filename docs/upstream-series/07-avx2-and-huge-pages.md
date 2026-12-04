## AVX2 version of the sweep, huge pages for the engine

Two small switches on the engine of branch 06. Where compiler and linker accept `target_clones` (x86-64 ELF), the sweep is compiled for baseline x86-64 and for x86-64-v3 (AVX2 with FMA), and the loader picks one. On Linux the engine asks for transparent huge pages for its large arrays, unless `CRACKLET_HUGE_PAGES=0`.

Why: a build for baseline x86-64 uses 128-bit vectors; the baseline sweep is 22% slower at one thread and 7 to 8% at 16 ([dropped pieces](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/design-details.md#dropped-in-the-reduction)). Without huge pages a run took 4 to 22% longer on the benchmark machine ([huge pages](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/measurements.md#huge-pages)).

What a user sees:
- `-DCRACKLET_HAVE_TARGET_CLONES=OFF` builds the baseline only (needed for ThreadSanitizer builds).
- `CRACKLET_HUGE_PAGES=0` turns the hint off, for machines with fragmented memory, where finding huge pages costs set-up time.

Results: huge pages change no result. The AVX2 version gives the same bits on every AVX2 machine. Against the baseline version, on an AVX2 machine with GCC 13, 27 restart files of the test programs change by at most 3.2e-13 of their largest value (multiply-adds); every printed output is the same. Built with `-DCRACKLET_HAVE_TARGET_CLONES=OFF`, the branch gives the bits of the branch before.
Speed and memory: as above; memory unchanged.

How to review: `src/CMakeLists.txt` (the probe), the attribute on `modalConvolutionSweep`, `adviseHugePages`.

How to check: the fork's `tools/check_instruction_sets.sh` runs a build under Intel SDE as AVX2 and AVX-512 CPUs and requires the same bits; `tools/compare_test_outputs.sh` against branch 06.
Size: 3 files, 78 lines added, 5 removed.
Tests: no unit test; the fork's CI runs the SDE check.
Depends on: 06.
Brings on its own: the speed above.
