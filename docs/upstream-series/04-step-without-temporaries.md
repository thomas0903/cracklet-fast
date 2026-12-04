## One pass over the fields per stage of the time step

The jump fields, the displacement update, the loads and the addition of the load to the stress each walk the points once, in memory order, writing into fields allocated once, instead of building temporary `CrackProfile` objects with operators. The traction spectrum is written straight into the input of the backward FFT. The cohesive laws compute the velocities of a point in one pass, without allocating small vectors per point. Release builds add `-fno-math-errno`.

Why: these loops were a large share of a step once the convolution is fast; each temporary profile is an allocation and a pass over every point. The fork has no separate number for this branch.

What a user sees: nothing. The loops are written for a block of points `[begin, end)` (here all the points), so that branch 10 can share them between threads.

Results: bitwise identical to the branch before at 1 and 4 threads. Each value is computed with the same operations, in separate statements where clang would otherwise fuse a product into a sum.
Speed and memory: fewer passes and no temporaries; no measurement of this piece alone.

How to review:
- `src/spectral_model.cc`: `computeJumpFieldsOfPoints`, `updateDisplacements`, `computeStress`.
- `src/cohesive_law.cc`: `velocityLoop` against upstream's two passes of `computeVelocities`; a contact law of a user type keeps the two passes.

How to check: `tools/compare_test_outputs.sh` of the fork between this branch and the one before, at 1 and 4 threads: `IDENTICAL`.
Size: 12 files, 238 lines added, 58 removed.
Tests: the upstream test programs; no new test, since nothing a user can see changes.
Depends on: 03 (the FFT buffer accessor).
Brings on its own: a little speed; mainly the shape the threaded loops of branch 10 need.
