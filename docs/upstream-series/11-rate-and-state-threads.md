## Rate and state law on threads

`RateAndStateLaw::updateInterfaceConditions` updates the elements of a pass on the threads, from 256 elements. A failing element gives up silently on the threads; after the pass, the failed element of lowest index, the one at which a serial loop stops, is solved again alone, which prints the same warning, refines the internal time step or raises the same error. The new state is committed only when every element succeeded, which replaces the three copies of the fields each pass made.

Speed (production cases, 256x256, 16 cores, against the branch below): Rate and state 5.2 times faster on 16 threads and 1.16 times on one thread; no measurable change for the other two.

What a user sees: warnings and errors as before.

Results: the test programs write the same bytes as with the branch before, at 1 and 4 threads.

How to check: `ctest -R InterfaceLawThreads.RateAndState`: fields and warnings the same on 1, 3 and 4 threads, with both kinds of time-step refinement.

Size: library +94 -21 lines, tests +83 -5, in 1 commit.
Needs: 10.
