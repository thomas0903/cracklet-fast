## Small library bug fixes

Thirteen fixes in eleven commits (two commits carry two related fixes: the two header problems, and `setV0` with its restart), each with a regression test where one can be written:
- the tip searches read one point past the end of a row;
- field restart files were neither checked when written nor when read;
- a points dumper lost values on some grid sizes (49 elements, for one);
- a dump to a name without dumper crashed;
- `CrackProfile` in Python accepted indices outside the profile;
- setters read short vectors past their end;
- `setV0` wrote past `V_0`, and a 2D-to-3D restart gave every row half of `V_0`;
- a bimaterial model could ask for the kernel file of another Poisson ratio;
- a closed crack without a contact law used an uninitialised strength;
- a missing include guard and a non-inline specialisation; a `memcpy` onto itself.

Speed (production cases, 256x256, 16 cores, against the branch below): No measurable change (not timed alone; it changes no code of the time step).

What a user sees: an error with a message instead of a crash or a silent read out of bounds.

Results: the test programs write the same bytes as with the branch before, at 1 and 4 threads.

How to check: `ctest -R 'TipPosition|RestartFiles|PointsDumper|DataDumper|SetterVectorSizes|RateAndStateV0|SpectralModelKernelFiles'` and `test_pybind_2d.py`.

Size: library +103 -13 lines, tests +550, in 11 commits.
Needs: 01, for tests that fail; the fixes alone apply to the current code.
