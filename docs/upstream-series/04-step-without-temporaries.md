## One pass over the fields per stage of the time step

The jump fields, the displacement update, the loads and the addition of the load to the stress each walk the points once, in memory order, into fields allocated once, instead of building temporary `CrackProfile` objects. The traction spectrum is written straight into the input of the backward FFT (`CrackProfile::getSpectrum`). The cohesive laws compute a point's velocities in one pass without allocating per point; a contact law of a user type keeps the two passes. Release builds add `-fno-math-errno`.

Speed (production cases, 256x256, 16 cores, against the branch below): About 2% faster on one thread for slip weakening and the rough surface, counting 01 to 03, which change no step code; no measurable change for rate and state or on 16 threads.

What a user sees: nothing. The loops are written for a block of points, through a helper that runs them as one block: a maintainer who takes this branch without 10 keeps that one-block indirection.

Results: the test programs write the same bytes as with the branch before, at 1 and 4 threads; each value keeps its operations, in separate statements where clang would fuse them.

How to check: the test programs; the fork compared the bytes with [`tools/compare_test_outputs.sh`](https://github.com/thomas0903/cracklet-fast/blob/main/tools/compare_test_outputs.sh).

Size: library +238 -58 lines, tests none, in 4 commits.
Needs: 03 (the checks in `CrackProfile`).
