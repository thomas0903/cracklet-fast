# How cracklet-fast got faster

This page explains where the speed of cracklet-fast comes from, for readers who know nothing about this code or about high-performance computing. It takes about ten minutes. It calls the original cRacklet "upstream" and this repository "the fork".

On the maintainers' production cases the fork is 10 to 22 times faster than upstream and gives the same results. On the largest grid that was run, a run that took upstream almost seven minutes on 16 threads takes the fork 24 seconds. Two gains multiply to give that factor: each step needs far less work on one thread, and the fork keeps many threads busy much better than upstream. [benchmarks.md](benchmarks.md) has the measurements.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-production-3d-dark.svg">
  <img alt="Speedup over upstream against OpenMP threads for the three production 3D cases at 256x256: every point lies above the 10x target line, from about 11x at one thread to about 22x at 16" src="figures/speedup-production-3d-light.svg">
</picture>

## What does the program compute?

Picture two large blocks of rock pressed together along a flat fault. An earthquake is a rupture that spreads along that fault. cRacklet follows the rupture in small time steps, and at each step it works out how hard the rock pushes back at every point of the fault.

The rock remembers. When part of the fault moves, waves travel into the rock and keep pulling on the fault for a while afterwards. So at every step the program has to add up the echoes of the fault's own past motion.

To do that, it describes the motion of the fault as a sum of ripples, each with its own direction and wavelength. The technical pages call them modes; this page calls them waves. Each wave can be handled on its own, and on the grid the maintainers run there are more than eight million of them on each side of the fault. For every wave the program keeps two lists:

- the history: the wave's value at each earlier step, going back tens to tens of thousands of steps;
- the kernel: a list of weights that says how much an echo from 0, 1, 2, ... steps ago still counts.

The echo of a wave at one step is its newest value times the first weight, plus the value before that times the second weight, and so on down the history. This weighted sum is called a convolution. This page calls it a history sum.

At the grid size the maintainers run, the histories of all the waves together take hundreds of gigabytes.

The technical page: [the convolution](design/convolution-engine.md#the-convolution).

## Where did the time go?

In a profile of a 3D test case on one thread, upstream spent 85% of its time in the history sums. Everything else in a step (the Fourier transforms, the friction law, the loops over the points of the fault) was small next to them.

A thread is one worker. The benchmark machine has 16 processor cores, and a program can split its work into 16 threads, one per core. Upstream split the history sums among the threads and ran most of the rest of the step on one thread while the others waited. On 16 threads, more than half of the processor time was threads waiting.

![One time step of upstream and of the fork: which stages run on threads and which share of a one-thread run each stage took](diagrams/time-step.svg)

Top, one step of upstream; bottom, one step of the fork. Grey boxes run on threads, white boxes on one thread.

So the fork had two jobs: make the history sums much cheaper, and keep all the threads busy.

A processor can do arithmetic much faster than it can fetch numbers from main memory. Think of main memory as a warehouse down the road: it holds everything, but every trip takes time. Close to the processor is a small, fast workbench, the cache. A program runs fast when it brings each number to the workbench once and does as much work with it as it can while it is there.

The technical page: [what a time step costs upstream](design/convolution-engine.md#what-a-time-step-costs-upstream).

## How can eight history sums become five?

The motion of a point on the fault has three parts: two along the fault, call them east and north, and one across it, where the two faces move apart or press together. Call that last one opening.

Upstream describes every wave in the fixed east and north directions. A wave that travels north-east, though, only cares about three directions relative to itself: along the wave, sideways to it, and opening. The physics of the rock does not mix sideways motion with the other two. Because a north-east wave is a mix of east and north, upstream needs 8 history sums for each wave.

The fork tilts its head to face each wave. While it reads the history, it turns east and north into along and sideways, which takes a couple of multiplications per value. Then 5 history sums are enough: two for along, two for opening and one for sideways. At the end it turns the result back to east and north.

The answer is the same because the angle of a wave never changes. Turning by a fixed angle and then adding up gives what adding up and then turning gives, just as 3 × (a + b) = 3a + 3b. Written out, the fork's formula gives back upstream's eight products term by term. Only the last few digits can differ, because the computer rounds its additions in a different order.

![One wave in the rotated basis: the along and sideways directions of the wave, upstream's eight sums, the fork's five, and the turn back](diagrams/rotated-basis.svg)

The history itself is still stored in east and north, so restart files stay as upstream writes them.

In a 2D model every wave travels in the same direction, so there is nothing to turn, and upstream already needed only 5 sums there. The 2D speedups come from the tricks below.

The technical page: [the rotated basis](design/convolution-engine.md#idea-1-the-rotated-basis).

## Why walk through the history once for sixteen steps?

At every step upstream goes to the warehouse once for every history sum, eight times per step, each time for the part of the history that sum reads. It uses each number it brings back for a single multiply-add, drops it, and at the next step goes back for nearly the same numbers.

At the start of step 161 the fork cannot know what the fault will do during steps 161 to 176. It already has every older value, from step 160 back, and those are most of what the sixteen sums of these steps will need.

So once every 16 steps the fork walks through the history once, and for every sum of every wave it keeps sixteen buckets, one for each coming step. Each time it picks up an old value, it multiplies it by the right weight for each of the sixteen coming steps and adds the results into the sixteen buckets. The value from step 160, for example, goes into the bucket of step 161 with the second weight and into the bucket of step 176 with the seventeenth.

After that, each step only catches up with what is new: step 161 adds its own value to its bucket, step 162 adds the values of steps 161 and 162, and step 176 adds those of all sixteen steps. In a 3D model these few recent values sit on a small shelf of their own, next to each other in memory. After step 176 they move into the history, and the next walk starts at step 177.

![Upstream walks through the history eight times at every step; the fork walks through it once per block of 16 steps and fills 16 buckets, then catches up at each step from a small shelf](diagrams/warehouse.svg)

The answer is the same because every bucket receives exactly the products that upstream's sum has, the old part during the walk and the recent part during the catch-up. Only the order of the additions changes, and with it the last few digits.

It is faster for two reasons. For sixteen steps the fork walks through the warehouse once, where upstream walks through it 128 times. And each step of a wave's history that the walk brings to the workbench (six numbers) feeds 160 multiply-adds, ten running sums for each of the sixteen buckets, where upstream fetched a number for every single multiply-add. The sixteen buckets are also independent of each other, which opens the door to the next trick.

The technical pages call a group of sixteen steps a block and the buckets lanes. They are in [blocks in time](design/convolution-engine.md#idea-2-blocks-in-time), with a [diagram of the block scheme](diagrams/block-scheme.svg).

## What do vector instructions add?

Picture a cashier who scans four items per beep instead of one. Vector instructions do the same operation on several numbers at once, and the AVX2 instructions of current Intel and AMD processors handle four numbers per instruction. With FMA (fused multiply-add), one instruction multiplies and adds.

In the walk the fork takes one history value and copies it into the four slots of a vector; then a single instruction multiplies it by four kernel weights and adds the results into four buckets. Four instructions cover the sixteen buckets of a sum.

![Upstream's sum is one running total in which every addition waits for the one before; the fork takes one history value times four weights into four buckets with one instruction](diagrams/vector-lanes.svg)

Upstream could not do this. Its history sum is one running total, and every addition needs the result of the one before. Splitting it into four partial totals would change the order of the additions and so the last digits; compilers only do that when told that results may change (the `-ffast-math` option), which the project ruled out. The fork's sixteen buckets are separate from the start, so each bucket gets the same additions in the same order whether they are done one at a time or four at a time.

The library contains two versions of the walk, a plain one for any x86-64 processor and an AVX2 one, and picks the AVX2 version at start-up when the processor has it. A fused multiply-add rounds once where a separate multiply and add round twice, so on an x86 processor without AVX2 the last digits differ slightly.

### Why not the widest vector instructions?

Newer server processors, including the Intel Ice Lake processors of the maintainers' nodes, also have AVX-512, which handles eight numbers per instruction. The fork had an AVX-512 version of the walk. On a rented Ice Lake machine it gave the same results as the AVX2 version and ran 7 to 10% slower. Part of the reason is the clock: that processor ran more slowly right after 512-bit multiply-adds than after 256-bit ones. Picture a cashier who can scan eight items per beep but beeps more slowly while doing it. The same AVX-512 code limited to four numbers per instruction was as fast as the AVX2 version. So the AVX-512 version was removed, and AVX-512 machines run the AVX2 version.

The technical pages: [vectorisation](design/convolution-engine.md#vectorisation-without-intrinsics) and the [Ice Lake measurements](benchmark-tables.md#intel-ice-lake).

## Why sixteen?

The block length is a tug-of-war. With shorter blocks the walk happens more often: blocks of 8 walk through the history twice as often as blocks of 16. With longer blocks every wave keeps more buckets, which take memory, and the buckets and weights that the walk is working with crowd the workbench (the processor's registers and its cache). The catch-up also gets longer: the last step of a block of 32 adds 32 values.

The project measured blocks of 8, 16 and 32 on two test cases, on one thread and on 16. Sixteen was the fastest on one thread in both cases. On 16 threads it was the fastest on the larger case and about 2% behind 32 on the smaller one. On the larger case, blocks of 32 took three quarters longer on one thread and needed more memory. The pull toward longer blocks comes from many threads, where the walk waits for memory; on one thread the crowded workbench costs more than longer blocks save.

The technical page: [tried and rejected](design/convolution-engine.md#tried-and-rejected).

## Why skip sums of zeros?

The production runs use one of two friction laws. The rate-and-state law sets only the sliding velocities of the fault and leaves the opening velocity at zero, so the two faces never move apart or press together, and the opening part of every wave stays exactly zero for the whole run. Two of the five history sums, the two that use the opening part, are then sums of zeros.

Picture an aisle of the warehouse that has held nothing but empty boxes since the first day. The fork keeps a flag for each of the three parts that the sums read, up while every value of that part has been exactly zero, and the walk skips the sums whose part is flagged.

The answer is the same because a sum of zeros is exactly zero, in any order. (This needs the kernel weights to be ordinary finite numbers, which they are; an infinite weight times zero would not give zero.) The tests compare runs with and without skipping bit for bit.

With the rate-and-state law this took the production case on one thread from just under 10 times faster than upstream to about 11. With the slip-weakening law, the other production law, the faces do move across the fault and nothing is skipped. A 2D model that moves only in its own plane skips its sideways sum.

The technical page: [inputs that are exactly zero](design/convolution-engine.md#inputs-that-are-exactly-zero).

## Why share one table of kernel weights?

The kernel weights of a wave depend on only two numbers: its wavelength relative to the speed of the waves in the rock, and the length of its history. Many waves share both. A wave and its mirror image always do, and when the rock on both sides of the fault is the same material, as in the production runs, the two sides need the same weights.

Upstream kept a separate copy of the weights for every wave on every side. The fork keeps one table with one row for each distinct set of weights, and the waves that share it read the same row, like cashiers reading one price list on the wall instead of each carrying a copy. On one test case this took the memory for the weights from 120 MB to 44 MB. The histories are as large as upstream's, so the whole program needs about a quarter less memory than upstream on the production cases. With the rate-and-state law it needs about 45% less, because the two sides of the fault never move toward or away from each other there, and the fork keeps the history of that movement only for the waves that have any.

A smaller table is also faster. During the walk the weights come from memory too, and on 16 threads the walk is limited by how fast memory can deliver numbers, so a smaller table helps there. The table is also cheaper to fill: each weight is computed once instead of twice, by all threads together.

The technical pages: [the shared kernel table](design/convolution-engine.md#idea-3-the-shared-kernel-table) and [memory](design/convolution-engine.md#memory).

## Why does the speedup grow with the number of threads?

On one production case, upstream runs 4.6 times faster on 16 threads than on one. The fork runs 8 times faster. Three things held upstream back.

- Stretches on one thread between the parallel ones. Each of upstream's sixteen history sums per step (eight per side) was its own parallel stretch, and after them the traction, the friction law and the point loops ran on one thread while the others waited.
- Threads fetching each other's data. Each core has its own workbench, and a loop on one thread right after a loop on all threads must first fetch what the other cores just wrote. In an intermediate version of the fork, the loops still left on one thread ran several times slower on 16 threads than on one.
- A shared hallway to memory. All cores reach the warehouse through the same hallway: on the benchmark machine, 16 threads together read only about three times as much per second as one thread alone. Work that keeps going back to the warehouse, as upstream's sums did eight times per step, gains less from more threads than work that stays on the workbench.

What the fork changed:

- The walk once per block (above) sends far fewer trips down the hallway.
- On models large enough to share out, nearly the whole step runs on threads; only the energy totals at the end of a step stay on one thread. The history sums of both sides form one parallel stretch, with the waves split into ranges of equal work, since a long history costs more than a short one.
- Each thread keeps the same slice of the fault from one loop to the next, like cooks who each keep their own station: what you chopped is still on your board.
- The Fourier transforms turn the motion of the fault into waves and back, four times per step. Upstream's FFT library split each transform only by the three directions of motion, so at most three threads worked on it. On large grids the fork cuts each transform into fixed blocks of rows and then of columns, and every thread takes whole blocks.

![Which thread computes which point in one time step: every point loop gives each thread the same quarter of the points, the spectral stages share out modes and FFT blocks in their own way, the energy integrators run on one thread](diagrams/threading.svg)

With four threads, each thread takes the same quarter of the points in every loop over the fault (the highlighted row).

The results do not depend on the number of threads. Each number is computed by one thread with the same operations whatever the number of threads, and the blocks of the transforms depend only on the grid size. Upstream's results did depend slightly on the thread count on some grids.

The technical pages: [threads in the time step](design/threading.md), [the FFTs](design/fft.md) and [threads in the engine](design/convolution-engine.md#threads).

## What are the smaller gains?

- Output files. Upstream sent every number to the file through the C++ stream machinery, one at a time. The fork formats the numbers into a large buffer with a faster routine and writes the buffer in big pieces. The files are byte for byte the same, and one output-heavy program went from 30 seconds to 8.
- No throwaway arrays. Upstream built about eight temporary arrays, four times per step, to compute the jumps across the fault, like buying new bowls for every meal. The fork does it in one loop, with arrays made once.
- Less bookkeeping per point in the friction and fracture laws.
- Large memory pages. Memory is handed out in pages, and the processor keeps a small directory of the pages it has used recently. The fork asks Linux for large pages for its big arrays, so the same directory covers more memory. On the benchmark machine, switching this off made runs 4 to 22% slower. On a machine whose memory is fragmented, large pages can make the start of a run slow, and `CRACKLET_HUGE_PAGES=0` turns them off.

The technical page: [the changes in order](optimisations.md), sections #6, #7, #9, #17 and #30.

## How do the gains multiply?

On the production case with the slip-weakening law, the fork is 12.5 times faster than upstream on one thread. On 16 threads upstream gets 4.6 times faster and the fork 8 times, so on 16 threads the fork is 12.5 × 8 ÷ 4.6, about 22 times faster.

![On one thread the fork is 12.5 times faster than upstream; upstream gets 4.6 times faster from 16 threads and the fork 8 times, so at 16 threads the fork is 22 times faster](diagrams/gains-multiply.svg)

On the largest grid that was run, on 16 threads:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/wall-time-1024-dark.svg">
  <img alt="Wall time at 1024x1024 on 16 threads, upstream against fork: 404 against 24 s for mode2_slip_weakening_3d, 442 against 29 s for mode2_rate_state_3d, 938 against 65 s for rough_surface_3d" src="figures/wall-time-1024-light.svg">
</picture>

The technical page: [the results](benchmarks.md#results-in-brief).

## What did not change?

- The results. The fork adds up the same terms as upstream in another order, so the results agree up to the last few digits: the largest difference in the final benchmark run was a few parts in a million million of the largest value of a field, against an allowed one part in a billion. Where the fault is broken and where it is not is identical. The results are the same at every thread count. On x86 machines with and without AVX2 the last digits differ, where upstream's did not.
- The interface. The C++ functions, the Python module, the output files and the restart files are upstream's, and each code reads the other's restart files. Programs written for upstream need to be recompiled.

The technical page: [compatibility.md](compatibility.md).

## Where do the gains run out?

- 2D models on four threads or more. A 2D step is so short that starting and stopping the threads costs about as much as the work they share. Most of these cases end below 10 times faster, though every case is faster than upstream at every thread count.
- Larger grids. On 16 threads the speedup of the slip-weakening production case falls from about 22 at 256x256 to about 17 at 512x512 and stays there at 1024x1024, because the work that touches every wave at every step, such as the catch-up, takes a growing share.
- What was never measured: the 4096x4096 grid the maintainers run, 2048x2048, and nodes with two processor sockets. The speedup at 4096x4096 may be lower than at 1024x1024.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-grid-size-dark.svg">
  <img alt="Speedup of the production 3D cases against grid size at 16 and at 4 threads: lower at 512x512 than at 256x256, level from 512x512 to 1024x1024, with 2048x2048 and 4096x4096 marked as not measured" src="figures/speedup-grid-size-light.svg">
</picture>

The technical pages: [benchmarks.md](benchmarks.md), with every case and limit, and [benchmark-tables.md](benchmark-tables.md), with every number.
