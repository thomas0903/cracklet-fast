## Rate and state law on threads

`RateAndStateLaw::updateInterfaceConditions` updates the elements of a pass on the threads, from 256 elements. A failing element gives up silently on the threads; after the pass, the failed element of lowest index, the one a serial loop stops at, is solved again alone, which prints the same warning, refines the internal time step or raises the same error. The state of a pass is committed only when every element succeeded, which replaces the three copies of the fields each pass made.

Why: the law was the largest serial part of a rate and state step; at 256 elements on 16 threads it took 0.020 ms against 0.040 ms serial ([thresholds](https://github.com/thomas0903/cracklet-fast/blob/main/docs/appendix/measurements.md#thresholds)).

What a user sees: nothing but the speed; warnings and errors are those of the serial loop.

Results: bitwise identical to the branch before at 1 and 4 threads.
Speed and memory: as above; memory unchanged.

How to review: the comment at the top of `updateInterfaceConditions`, the `updateElement` lambda (its `report` argument), then the parallel region below it.

How to check: `ctest -R InterfaceLawThreads.RateAndState`: fields bitwise the same and the same warnings on 1, 3 and 4 threads, with both kinds of time-step refinement.
Size: 3 files, 193 lines added, 25 removed; 93 added in the library.
Tests: one test in `tests/unit/test_interface_law_threads.cc`.
Depends on: 10.
Brings on its own: rate and state runs on many threads.
