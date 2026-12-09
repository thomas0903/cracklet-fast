## Modes shared between threads in ranges of equal work

At the start of each block of 16 steps the engine sweeps the history of every mode, and the work of a mode grows with its history length, which differs by orders of magnitude between modes. 06 hands the modes to the threads in chunks under a dynamic schedule. This branch gives each thread one contiguous range of modes of equal total work. The threads find the ranges themselves: each adds up the work of an equal share of the modes, then places the range boundaries that fall in its share, so no serial pass over all modes is needed. The constructor zeroes the modes in ranges of equal history length, about the same ranges once the histories are full.

Why: Linux places a memory page in the NUMA domain of the thread that first writes it. Under the dynamic schedule a mode's history can sit in another domain than the thread that sweeps it; with fixed ranges, in a run with one engine (12), a thread sweeps the history it first wrote.

Speed (production cases, 1024x1024, 1000 steps, against the branch below, on a node with two Intel Xeon Platinum 8360Y, 72 cores in four NUMA domains, one thread per core, medians of five repetitions): the same time at 16 and 32 threads; at 64 threads 1.08 times faster with rate and state and 1.11 times with slip weakening; the same peak memory. Not measured on one socket since; there, an earlier version of the same split was up to 4% slower than the dynamic schedule on the production cases and up to about 4% faster on 2D cases at 4 threads.

What a user sees: nothing. The split only decides which thread computes a mode.

Results: every mode is still computed by one thread with the same operations, so the results are the same bits. The test programs write the same bytes as with the branch before, at 1 and 4 threads.

How to check: `ctest -R ModalConvolutionEngine` at several thread counts, for example with `OMP_NUM_THREADS` set to 1, 4 and 16. `ModalConvolutionEngine.ThreadCountInvariance` forces the threaded path and compares the bits on 1, 2, 3, 4 and 7 threads for 200 modes of 1 to 700 history entries, so the ranges come out uneven; the restart and mirror tests go through the new split of the constructor and of `setToMirrorImageOf`. Read `forEachMode`, then the constructor.

Size: library +117 -55 lines, no test changes, in 1 commit.
Needs: 14 in the stack (its lines touch 12's). Review with 06, whose schedule it replaces.
