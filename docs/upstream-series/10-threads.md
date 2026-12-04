## Threads in the time step and the cohesive laws

Two commits. From 4096 points, the point loops of `SpectralModel` run on all the threads, each thread on the same block of points in every loop; the traction spectra are assembled with an equal share of the modes per thread; the FFTs of the two sides run side by side when neither is blocked. Then `CohesiveLaw` and `CohesiveLawViscoelastic` (from 512 points) update strength and velocities on the threads when the law, its formulation and its contact law are built-in types; other types keep the serial loops.

Speed (production cases, 256x256, 16 cores, against the branch below): On 16 threads 2.2 times faster for slip weakening and 2.5 times for the rough surface, while rate and state waits for 11; no measurable change on one thread.

What a user sees: a contact law of a user type is still called on one thread, point after point.

Results: the test programs write the same bytes as with the branch before, at 1 and 4 threads. Each value is computed by one thread with the same operations.

How to check: `ctest -R 'SpectralModelThreads|InterfaceLawThreads'`: every registered field the same on 1, 3 and 4 threads, and a user contact law called in the same order.

Size: library +247 -41 lines, tests +369, in 2 commits.
Needs: 09.
