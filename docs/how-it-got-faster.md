# How cracklet-fast got faster

This page explains where the speed of cracklet-fast comes from, for readers new to this code and to high-performance computing. The original cRacklet is "upstream", this repository "the fork". On a node of the maintainers' cluster the fork runs the two 3D production laws at 1024x1024 17 to 21 times faster than upstream on 16 threads and 29 to 39 times on 64; a 4096x4096 run, the maintainers' usual size, was timed for the fork only. On a 16-core machine the 3D production cases are 12 to 27 times faster at 256x256 on 1 to 16 threads. Two gains multiply: each step needs far less work, and many threads stay busy.

## What does the program compute?

Picture two blocks of rock pressed together along a flat fault. cRacklet follows a rupture spreading along it, in small time steps. The rock remembers: when the fault moves, waves travel into the rock and keep pulling on the fault afterwards.

It describes the fault's motion as a sum of waves (modes, in the technical pages). For every wave it keeps a history, its value at each earlier step, and a kernel, weights that say how much an echo from 0, 1, 2, ... steps ago still counts. The echo now is the newest value times the first weight, plus the one before times the second, and so on: a history sum.

## Where did the time go?

Upstream spent 85% of a one-thread 3D step in the history sums. On several threads (workers, one per processor core), upstream shared only the history sums and the Fourier transforms; the friction law and the other point loops ran on one thread while the others waited.

A processor computes faster than it fetches from memory. Think of memory as a warehouse down the road and of the cache as a small workbench: a program is fast when it brings each number to the workbench once and does all it can with it.

## How can eight history sums become five?

A point of the fault moves along it, east or north, and across it, opening. A wave travelling north-east only cares about directions relative to itself: along the wave, sideways, and opening, and the rock does not mix sideways motion with the other two. Upstream works in east and north and needs 8 sums per wave.

The fork turns east and north into along and sideways as it reads the history; then 5 sums are enough, and the result is turned back. A wave's angle never changes, so turning then adding gives what adding then turning gives, as 3 × (a + b) = 3a + 3b. Only the last digits can differ, from rounding in another order.

![One wave: upstream's eight sums and the fork's five](diagrams/rotated-basis.svg)

Histories stay in east and north, so restart files are upstream's ([details](design.md#five-convolutions-instead-of-eight)).

## Why walk through the history once for sixteen steps?

At every step upstream goes to the warehouse once per sum and uses each number for one multiply-add. The fork, once every 16 steps, walks through the history once and keeps sixteen buckets per sum, one per coming step: each old value is multiplied by the right weight for each of them. Each step then only adds the few new values, kept on a small shelf until the block ends.

![Upstream walks the history eight times per step; the fork once per 16 steps](diagrams/warehouse.svg)

Every bucket gets the products of upstream's sum in another order, and for sixteen steps the fork walks the warehouse once where upstream walks it 128 times. Longer blocks need more buckets, which crowd the processor's registers; of 8, 16 and 32, sixteen was the fastest or close to it everywhere ([details](design.md#blocks-of-sixteen-steps)).

## What do vector instructions add?

Vector instructions do one operation on several numbers at once (four with AVX2). The fork multiplies one history value by four weights into four buckets at once.

![One running total against four buckets filled by one instruction](diagrams/vector-lanes.svg)

Upstream's sum is one running total; splitting it would change the rounding, which compilers do only with `-ffast-math`, ruled out here. The fork's buckets are separate, so each gets the same additions in the same order. The library picks a plain or AVX2 version at start-up, which can change the last digits; an AVX-512 version ran slower on an Ice Lake machine and was removed ([known limits](appendix/design-details.md#known-limits)).

## Why skip sums of zeros?

The rate-and-state law never lets the fault open, so two of the five sums add only zeros. The fork skips the sums of each direction whose values have all been exactly zero, which is exact: a sum of zeros is zero ([details](design.md#inputs-that-are-exactly-zero)).

## Why share one table of kernel weights?

The weights of a wave depend only on its wavelength and history length, which many waves share, as do the two sides when the rock is the same. Upstream kept a copy per wave and side; the fork keeps one row per distinct set, like one price list on the wall for all cashiers. With an engine per side the fork needs about three quarters of upstream's memory ([details](design.md#the-shared-kernel-table)).

## Why can one engine serve both sides?

The convolution engine keeps the histories and computes the sums, one per side in upstream. With the same rock on both sides, the bottom face often moves as the mirror image of the top: it slides as far the other way and follows the top across the fault. Its history is then the top one with the sliding parts' signs flipped, so one engine serves both, and flipping a sign is exact.

The fork checks the mirror at every step; when it fails, the bottom gets its own engine, a mirror copy of the top one, and results do not change. The rate-and-state law keeps the mirror throughout: about half the memory of two engines, and 3D steps up to about a quarter shorter. Runs with a cohesive law, slip weakening among them, get the second engine, [usually at the first step](README.md#what-needs-your-decision), because the load puts a tiny part across the fault ([details](design.md#one-engine-for-identical-materials)).

## Why does the speedup grow with threads on 3D models?

Upstream left stretches on one thread and sent many threads down one hallway to the warehouse. In the fork:

- the walk once per block makes far fewer trips;
- on interfaces of a few thousand points or more, the whole step but the energy totals runs on threads;
- each thread keeps the same slice of the fault from one loop to the next;
- on large grids the Fourier transforms are cut into fixed blocks of rows, then columns, shared by all threads.

Each number is computed by one thread with the same operations, so results do not depend on the thread count ([threads](design.md#threads), [FFTs](design.md#the-ffts)). On small 2D models the speedup falls with threads instead, though the fork still gains from more threads.

## What are the smaller gains?

Output files are written from a large buffer, with the same bytes; no throwaway arrays are built in a step; on Linux the big arrays use large memory pages.

## How do the gains multiply?

On the slip-weakening production case at 256x256, the gain on one thread times the fork's gain from threads, divided by upstream's, gives the gain at 16 threads:

![How the gain on one thread and the gains from threads multiply](diagrams/gains-multiply.svg)

## What did not change?

- Results agree with upstream's within about 4e-12 of a field's largest value, cracks break at the same points, and the thread count changes nothing.
- The C++ functions, Python module, output and restart files are upstream's; programs need recompiling ([changes](changes.md#your-programs)).

## Where do the gains run out?

- 2D models on four threads or more: a 2D step is too short to share.
- Larger grids: the speedup falls from 256x256 to 1024x1024, and upstream was never timed at 4096x4096 ([results](results.md#larger-grids)).
- Memory placement on a node with several memory domains: on the maintainers' node, spreading the memory over all domains with `numactl --interleave=all` made the fork up to 1.4 times faster again, in single runs ([results](results.md#the-maintainers-cluster-node)).
