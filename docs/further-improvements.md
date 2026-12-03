# What could still be gained

This page lists what could still make cracklet-fast faster or lighter on memory, what each idea would cost, and whether it is worth doing. It is written for the owner and the upstream maintainers, and it is about the maintainers' production runs: the same material on both sides of the interface, 3D, grids up to 4096x4096, tens of thousands of steps, on one two-socket node.

Nothing on this page was run for it. Every gain is an estimate, from counting the bytes and operations of the code and from public hardware figures, unless it says "measured". Five desk studies made the estimates independently; this page compares them, checks their claims against the code where that took minutes, and gives the range it can defend. [What the estimates rest on](#what-the-estimates-rest-on) has the numbers and the sources. What was already measured and rejected is in the [Tried and rejected](design/convolution-engine.md#tried-and-rejected) table of the engine's design page and is not repeated here.

Every effort figure is the time of one competent person working without AI assistance, which is how the studies estimated it. With AI coding agents the same work can go much faster. This repository is one example: the first phase, which took the fork from upstream's speed to 10 to 22 times faster, ran from the morning of 1 December to the evening of 2 December 2026 with one orchestrating agent and about twenty implementation agents ([how it was built](process/how-this-was-built.md)), and the second phase, on 2 and 3 December, merged thirty more pull requests of bug fixes, clean-ups, CI and documentation ([optimisations.md](optimisations.md#second-phase-2-and-3-december)). The page does not claim a speed-up for any single idea. Agents do not shorten the wait for cluster time or hardware, the maintainers' scientific checks of anything that changes results, or the review by the person who will maintain the code.

What to take away:

- One convolution engine for both sides when the two materials are the same is built ([#67](https://github.com/thomas0903/cracklet-fast/pull/67)). It serves the rate and state law, whose two sides always move as mirror images: about half the memory, so that a 4096x4096 run needs about 152 GB and fits the 32-core request, and 0.72 to 0.89 of the time per step in 3D, measured on 16 cores. It does not serve the slip-weakening law as the programs set its load today, which still needs the 64-core request (question 8 of [questions-for-maintainers.md](questions-for-maintainers.md#8-the-small-load-component-from-cosm_pi2) says what would change that).
- Before any more code, the fork should be measured on the maintainers' node (question 6 of [questions-for-maintainers.md](questions-for-maintainers.md#6-would-you-run-bench_nodesh-on-one-node)). Thread binding and memory placement on two sockets cost nothing to set and may matter as much as a code change, and nothing has been measured on such a node.
- After the one-engine change the exact ideas left are small: each saves between nothing and about a third of the run time on 32 to 64 threads, depending on the node, and some help only on two sockets. The project's rule is to push past 10x only for free wins that keep the code readable, so these are worth building only where the measurements on the node show the gain.
- The large factors need other hardware (GPUs, for months of work and a second time step to maintain) or approximations that change the results (single precision, a shorter cut-off, a larger time step, fitted kernels), which only the maintainers can accept.

## Contents

1. [Overview](#overview)
2. Ready or in progress: [one engine for identical materials](#one-engine-for-identical-materials), [normal history only where it is not zero](#normal-history-only-where-it-is-not-zero), [history in single precision](#history-in-single-precision)
3. Small exact changes: [sweep in the order of shared kernel rows](#sweep-in-the-order-of-shared-kernel-rows), [memory on the socket that uses it](#memory-on-the-socket-that-uses-it), [two copies outside the engine](#two-copies-outside-the-engine), [the rate-and-state Newton solver](#the-rate-and-state-newton-solver), [energy totals and restart files on threads](#energy-totals-and-restart-files-on-threads)
4. Settings that cost no code: [binding and placement](#thread-binding-and-memory-placement), [build for the node](#a-build-for-the-node), [several runs per node](#several-runs-per-node)
5. Approximations: [a shorter cut-off](#a-shorter-cut-off), [a larger time step](#a-larger-time-step), [the old history approximated](#the-old-history-approximated)
6. Other hardware: [GPUs](#gpus), [several nodes with MPI](#several-nodes-with-mpi), [a node with more memory bandwidth](#a-node-with-more-memory-bandwidth)
7. [Not worth it](#not-worth-it)
8. [What we would do, in order](#what-we-would-do-in-order)
9. [What the estimates rest on](#what-the-estimates-rest-on)

## Overview

Speed is for a production run at 4096x4096 on 32 to 64 threads, against the fork on the same node, unless the cell says otherwise. Memory is the change of the peak at 4096x4096, about 283 GB today. "Same results" means the same results as the fork today up to roundoff.

| Idea | Speed | Memory at 4096x4096 | Results | Effort, one person, no AI | Verdict |
|---|---|---|---|---|---|
| *Ready or in progress* | | | | | |
| [One engine for identical materials](#one-engine-for-identical-materials) ([#67](https://github.com/thomas0903/cracklet-fast/pull/67)) | rate and state: 1.2x to 1.4x (measured on 16 cores); slip weakening: none | −131 GB, rate and state only | bit for bit (measured) | built | merge after review |
| [Normal history only where it is not zero](#normal-history-only-where-it-is-not-zero) (draft #62) | rate and state: same to 8% faster; others: about 3 to 4% slower at 1 to 16 threads (measured on 16 cores) | −75 GB, rate and state only | bit for bit (measured) | ready | the maintainers' choice after the cluster run |
| [History in single precision](#history-in-single-precision) (option, #66) | measured on 16 cores: same at 1 and 4 threads, 10 to 20% faster at 16; 1.1x to 1.4x expected at 32 to 64 | −119 GB (measured, extrapolated) | change: 1e-11 to 1e-6 of the field scale (measured); crack state 3 in homogeneous slip weakening | ready | an option for memory, for the maintainers to accept |
| *Small exact changes* | | | | | |
| [Sweep in the order of shared kernel rows](#sweep-in-the-order-of-shared-kernel-rows) | 1.0x to 1.25x | none | bit for bit | 3 to 5 days | measure first |
| [Memory on the socket that uses it](#memory-on-the-socket-that-uses-it) | 1.0x to 1.4x, two sockets only | none | bit for bit | 2 to 4 days | only if the cluster run shows a two-socket loss |
| [Two copies outside the engine](#two-copies-outside-the-engine) | 1.0x to 1.1x | −0.8 GB | bit for bit | 3 to 7 days | only if a profile shows them |
| [The rate-and-state Newton solver](#the-rate-and-state-newton-solver) | 1.0x to 1.2x, rate and state only | none | same (solver tolerance) | 3 to 7 days | count iterations first |
| [Energy totals on threads](#energy-totals-and-restart-files-on-threads) | none, or 1.0x to 1.2x for programs that sum energies every step | none | same | 3 to 7 days | only for such programs |
| [Restart files written by all threads](#energy-totals-and-restart-files-on-threads) | a pause or restart in about 1 minute instead of 2 to 5 | none | bit for bit | 2 to 3 days | only for frequent checkpoints |
| *Settings that cost no code* | | | | | |
| [Thread binding and memory placement](#thread-binding-and-memory-placement) | avoids losses of 0 to 30% (far more on a shared node) | none | bit for bit | hours | do now, in the cluster run |
| [A build for the node](#a-build-for-the-node) | 1.0x to 1.1x | none | same | hours | measure in the cluster run |
| [Several runs per node](#several-runs-per-node) | 1.3x to 2.5x more runs per node for 3D studies, 3x to 8x for 2D | none | bit for bit | none | advice, now |
| *Approximations the maintainers would have to accept* | | | | | |
| [A shorter cut-off](#a-shorter-cut-off) (50 instead of 100) | 1.3x to 1.6x | −120 GB | change, percent level | a parameter, plus a convergence study | only after that study |
| [A larger time step](#a-larger-time-step) (0.33 instead of 0.2) | 1.7x to 2.8x per simulated time | −90 GB | change | a parameter, plus a convergence study | only after that study |
| [The old history as sums of exponentials](#the-old-history-approximated) | 1.0x to 2x | −200 GB | change, model too | 4 to 8 weeks, research | not now |
| [The old history sampled more coarsely](#the-old-history-approximated) | 1.15x to 1.4x | −45 to −150 GB | change, size unknown | 2 to 3 weeks | not now |
| *Other hardware* | | | | | |
| [The whole step on one GPU](#gpus) (up to 2048x2048) | 6x to 16x against a full CPU node | does not fit 4096x4096 | same | 2 to 3 months | only with GPU nodes and many such runs |
| [The whole step on the GPUs of one node](#gpus) | 15x to 50x against a full CPU node | needs 2 to 4 large cards | same | 3 to 5 months | only if 4096x4096 runs become routine |
| [Only the engine on GPUs](#gpus) | 1.2x to 3x | moves to the GPUs | same | 1 to 2 months | no |
| [MPI, modes split between nodes](#several-nodes-with-mpi) | 1.4x to 4.4x on 2 to 16 nodes | divided by the number of nodes | bit for bit | 4 to 6 weeks | only for 8192x8192 in double precision |
| [MPI, everything split into slabs](#several-nodes-with-mpi) | 1.3x to 13x on 2 to 16 nodes | divided by the number of nodes | same | 3 to 4 months, changes the API | no |
| [A node with more memory bandwidth](#a-node-with-more-memory-bandwidth) | 1.25x to 2x | none | same | days, to try | try if such nodes exist |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/improvements-effort-dark.svg">
  <img alt="Estimated speedup of a 4096x4096 production run for each idea, as a range with a marker at its middle, grouped by the effort of one person without AI. Hours: thread binding and placement up to 1.3x, a build for the node up to 1.1x. Days: a node with more bandwidth 1.25x to 2x, memory on the right socket up to 1.4x, the shared-row sweep order up to 1.25x, the Newton solver up to 1.2x, the two copies up to 1.1x. Weeks: a time step of 0.33 1.7x to 2.8x (results change), a cut-off of 50 1.3x to 1.6x, one engine 1.2x to 1.4x for rate and state (measured on 16 cores), coarser old history 1.15x to 1.4x and single precision 1.1x to 1.4x (results change). One to five months: the GPUs of one node 15x to 50x, one GPU 6x to 16x, MPI with slabs 1.3x to 13x, MPI with the modes split 1.4x to 4.4x, the engine only on GPUs 1.2x to 3x, sums of exponentials up to 2x (results change)" src="figures/improvements-effort-light.svg">
</picture>

Read the figure from top to bottom, from cheap to expensive, and look at how far each bar reaches (only the one-engine bar is measured); the two GPU rows also carry their range as text, because the axis is narrow there. Ideas that change no run time, or matter only for some programs (the normal history, energy totals, checkpoints, parameter studies), are left out. The speedup axis is spaced by the share of the run time saved, so that 2x sits halfway along it; a plain log axis would squeeze most bars into its first fifth.

A request on the maintainers' cluster gives 7000 MiB of memory per core, so 16, 32 and 64 cores give about 117, 235 and 470 GB in the decimal gigabytes this page uses (109, 219 and 437 GiB).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/memory-options-4096-dark.svg">
  <img alt="Estimated peak memory at 4096x4096 against the 117, 235 and 470 GB of a 16, 32 or 64-core request: about 283 GB today; about 208 GB with the normal history stored only where needed (rate and state); about 164 GB in single precision (measured at 1024x1024, extrapolated); about 152 GB with one engine (rate and state, projected from measured runs); about 115 GB with one engine and the normal history (rate and state), at the edge of the 16-core limit; 95 to 100 GB with one engine and single precision (rate and state); about 160 GB with a cut-off of 50; 190 to 195 GB with a time step of 0.33; 65 to 80 GB with sums of exponentials" src="figures/memory-options-4096-light.svg">
</picture>

## Ready or in progress

### One engine for identical materials

What it is. When both half-spaces are the same material, the bottom face often moves as the mirror image of the top face: the two sliding parts with the opposite sign, the opening part with the same sign. The bottom history is then the top history with some signs flipped, so one engine can serve both sides. [#67](https://github.com/thomas0903/cracklet-fast/pull/67) builds it: the model compares the bottom spectrum with the mirror image of the top one at every step, bit for bit; while it is one, the bottom side takes the mirror image of the top convolutions, and at the first step where it is not, the bottom side gets an engine filled with the mirror image of the top history and the run continues with two. [design/convolution-engine.md](design/convolution-engine.md#one-engine-for-identical-materials) explains why this is exact.

What it gains (measured on a 16-core machine). The rate and state law always moves the two sides as mirror images, so its runs keep one engine to the end. They use about 0.54 of the memory at 256x256, 512x512 and 1024x1024, which projects a 4096x4096 run to about 152 GB (142 GiB), inside the 32-core request. A step takes 0.72 to 0.89 of the time in 3D at 1 to 16 threads (0.73 to 0.75 at 512x512 at every thread count, 0.77 to 0.85 at 256x256 and 0.87 to 0.89 for rate_state_3d on 16 threads, over two batches), and 0.67 to 0.79 in 2D. On 32 to 64 threads the share of the step that halves is not measured.

The slip-weakening law does not keep it. Where the interface opens, the two sides move apart, a mode I part that is no mirror image. The programs load with `setLoadingCase` at 90 degrees, whose normal component is `load*cos(M_PI/2)`, 6.1e-17 times the load, and that is enough to open the broken points. With a load given as a vector whose normal component is exactly zero, slip-weakening runs keep one engine too (tested in 2D and 3D); whether that is the intended load is question 8.

Pros:

- Same results, test outputs, field dumps and restart files, bit for bit, in every case tested.
- Automatic: nothing to set, and a run that stops being a mirror image switches to two engines at that step, with no effect on its results.
- Restart files keep upstream's format and bytes.

Cons:

- A second path through `SpectralModel` and four functions in the engine to maintain, with an argument about signs of zeros that the code has to keep true.
- Slip weakening gains nothing unless its normal load is exactly zero.
- On two sockets it changes the placement question: with one engine there is no natural split of the work between the sockets (see [memory on the socket that uses it](#memory-on-the-socket-that-uses-it)).

What is uncertain. Whether the FFTW build on the maintainers' node gives a mirrored field a mirrored spectrum as here (results stay the same either way; without it the run switches at the first step and saves nothing), and the gain at 32 to 64 threads. Question 57 asks for the memory of one short run, which settles the first.

Verdict: merge after review. It is the one exact idea left with a large gain in memory and speed, for the rate-and-state runs.

### Normal history only where it is not zero

What it is. With the rate-and-state law the opening part of the motion stays exactly zero for the whole run, yet every mode stores its history, a third of all the history memory. Draft pull request [#62](https://github.com/thomas0903/cracklet-fast/pull/62) gives that part a ring of its own, which a mode creates only when a value other than +0 arrives.

What it gains (measured on a 16-core machine). The rate-and-state case fits the 32-core request at 4096x4096 instead of the 64-core one, at the same speed or faster. The slip-weakening case gains no memory and is a few percent slower at every thread count measured: a first series found no cost at 16 threads, a second one found about the same cost there as at 1 to 4.

Pros:

- Results and restart files are byte-identical, signs of zero included.
- Ready: rebased on `main`, with tests and all checks passing.
- Together with one engine it would bring the rate-and-state case to about 115 GB, at the edge of the 16-core request (117 GB), too close to count on with a projection.

Cons:

- A slower step where the opening part is not zero, which the rules of this work forbid.
- Two rings per mode instead of one.
- On two sockets, a slip-weakening run restarted from a file would have all its normal rings on one socket.
- The saving relies on memory pages that are never written costing nothing. With the rate and state law the rings that do exist sit together, so this held in our runs; where they are scattered between modes, huge pages can commit the gaps, so another FFTW build or huge-page setting would have to be measured.

What is uncertain. The cost on 32 and 64 threads and two sockets. The pull request describes how to time it on the maintainers' node.

Verdict: the maintainers' choice (question 35), after the cluster run. With one engine the rate-and-state case fits the 32-core request without it; together the two would bring that case to about 115 GB, against 117 GB for 16 cores, too close to count on from a projection.

### History in single precision

What it is. The history is stored in 32-bit floats and widened to double when the sweep reads it; sums, kernels and everything else stay in double. This halves the history memory and the bytes the sweep reads from memory. It is the build option `CRACKLET_SINGLE_PRECISION_HISTORY` of [#66](https://github.com/thomas0903/cracklet-fast/pull/66), off by default ([design/convolution-engine.md](design/convolution-engine.md#single-precision-history)).

What it gains, measured. A 3D run needs 0.58 of the memory; extrapolated from 1024x1024, a 4096x4096 run needs about 164 GB instead of about 283 GB, which fits the 235 GB of a 32-core request for both laws. On the 16-core benchmark machine it is as fast as the default build at 1 and 4 threads and 10 to 20% faster at 16 threads, where the sweep waits for memory; on 32 to 64 threads the gain may be larger. Together with one engine a rate-and-state run would fit the 16-core request (estimated). The kernel table stays in double: it is about 5% of the memory and keeps upstream's values.

Pros:

- A contained change in the engine, chosen by the user at build time; with the option off nothing is compiled differently.
- Restart files keep upstream's format and load in all directions.
- With one engine, even an 8192x8192 rate-and-state run would fit one node.

Cons:

- Results change. Slip, slip rate and stresses differ from the default build by 1e-11 to 1e-9 of the field scale with rate and state and 1e-8 to 1e-6 with the cohesive laws, against about 1e-12 between the default build and upstream.
- It moves a crack-tip decision. In homogeneous slip weakening, broken points can read crack state 3 (in contact) instead of 2, because the contact test compares an opening that is zero in exact arithmetic with a threshold in the wrong units ([bug 55](upstream-bugs.md#55-the-contact-test-compares-an-opening-in-metres-with-machine-epsilon)). The crack tip, the broken-node count and `launchCrack` see it, and the 2D slip-weakening example arrests. With an exactly zero normal load the flags stay those of the default build.

What was measured on the open question. Rate-and-state nucleation: the difference peaks at about 3e-9 while the instability grows and falls to about 1e-10 once the interface slides. A propagating slip-weakening crack: it stays near 1e-7. It grows only where the field's maximum shrinks, as on a crack that arrests (the review of #66 measured 2.7e-5 after 20 000 steps there), or under a load ramped every step (`viscoelastic_2d`, 1e-6 after 5000 steps). The rupture step of every point is the same in both builds in every case but the 2D slip-weakening launch.

Verdict: an option for runs that need the memory, for the maintainers to accept (question 54); for homogeneous slip weakening that uses the crack state, only with an exactly zero normal load or after bug 55 is settled.

## Small exact changes

### Sweep in the order of shared kernel rows

What it is. Modes that have the same kernel weights share one row of the kernel table: a mode and its mirror twin always, and on a square grid also the mode with its two indices swapped. In the sweep these modes are far apart, so each of them reads the row from memory again. Sweeping the modes of a row together would read it once, and every mode would still get the same sums in the same order, so the results stay bit for bit.

Checked in the code: within the range of modes a thread sweeps, the modes go in index order (`forEachMode`); a mode and its twin lie in different halves of that order, so different threads read their shared row at different times. The top and bottom copies of a mode are swept at about the same moment by two threads, which share the processor's last cache only when both are on the same socket.

What it could gain. Kernel reads in a sweep would drop to about a tenth, and the sweep's memory traffic by about a third. Where the sweep waits for memory, on 32 to 64 threads, a run could be up to a quarter faster; on a few threads, nothing. The studies disagree on the upper end because nobody knows how much of today's kernel traffic already comes from the cache, so the page takes the wider range.

Pros:

- Bit for bit, no extra memory, a change inside the engine.
- It adds to one engine: with one side, each row is still read several times.

Cons:

- A new mode order interacts with the split of work between threads and with where the memory is placed.
- More index bookkeeping around the hottest loop.

What would settle it: the memory-controller counters of the sweep on 64 threads, with and without the new order, on a prototype of a few days.

Verdict: measure after the one-engine change; build it only if the counters show the rows coming from memory.

### Memory on the socket that uses it

What it is. Linux places a memory page on the socket of the thread that first writes it. Each engine zeroes its arrays with a split of its own modes over all threads, while the push splits the modes of both engines together, so half of each engine's memory sits on the socket that does not use it (measured with an instrumented build, [Known limits](design/convolution-engine.md#known-limits)). Zeroing both engines together, split as the push splits them, would put each side's memory on the socket that sweeps it.

What it could gain. Nothing on one socket. On two sockets at 64 threads, anything from nothing to a large gain, depending on how much the link between the sockets limits the run. On one socket of the 96-core EPYC the same change measured a gain of a few percent, but that machine's memory nodes are closer to each other than two Ice Lake sockets. The three studies spread widely here, and the page takes the widest range.

Pros:

- Bit for bit (checked for the same change in [#28](https://github.com/thomas0903/cracklet-fast/pull/28)).
- Tens of lines, no change of the API or of the files.

Cons:

- No gain unless the node is limited by the link between its sockets.
- With one engine, each side no longer maps onto one socket; the placement would then follow the work split, and making the in-block pushes use that split was slower when tried on one socket.

What would settle it: the `bound` and `interleave` rows on 64 threads in the cluster run, and `numastat` or the remote-memory counters of `perf` during a run.

Verdict: build it if the cluster run shows the two placements more than about 5% apart on 64 threads.

### Two copies outside the engine

What it is. Two passes over memory that the step could avoid. After the forward FFT, the spectrum of each side is copied into a separate array that the engine then reads (checked: about 0.8 GB per step at 4096x4096, in `CrackProfile::stridedFFT`); the engine and the traction could read the FFT's own buffer. And `increaseTimeStep` computes the displacement and velocity jumps again, after the step already computed them (checked).

What it could gain. A few percent on 32 to 64 threads, and the memory of the copy.

Pros:

- Bit for bit, and small.

Cons:

- The jumps are computed again because a program may change the fields between the public calls of a step; skipping the second pass needs a flag or a combined step call, which changes how those calls behave.
- Reading the FFT buffer directly ties the engine to that buffer's layout.

Verdict: only if a profile on the node shows them.

### The rate-and-state Newton solver

What it is. The solver for the slip rate limits each Newton step to a tenth of the current slip rate (`NEWTON_STEP_FRACTION`), so a slip rate that jumps by orders of magnitude at a rupture front takes dozens of iterations. Newton's method on the logarithm of the slip rate needs no such limit and converges in a handful; a better starting value saves one or two more. Removing the virtual calls inside the loop is a further small gain.

What it could gain. The law could run several times faster where fronts move. For a whole rate-and-state step that is anywhere from nothing to a fifth, because nobody knows how much of a step the law takes on 64 threads. Slip weakening gains nothing.

Pros:

- Contained in one file, and it converges to the same root within the solver's tolerance.

Cons:

- Results are no longer bit for bit those of today, though they differ only at the level of the solver's tolerance.
- Replacing the `long double` of the law, which would also allow vectorising it, is the maintainers' decision (question 11).

What would settle it: a count of the Newton iterations per point and step over a production rate-and-state run.

Verdict: count first; change the solver only if long runs of iterations show up.

### Energy totals and restart files on threads

Two stages still run on one thread. The energy totals are summed on one thread at the end of each step; a program that registers them for the whole 4096x4096 grid could spend up to a tenth of each step there, and a sum over fixed blocks on threads would remove most of it, with energies that differ from today's at roundoff. The maintainers' production programs register none. The restart files are gathered and written by one thread, so a pause or a restart at 4096x4096 takes a few minutes; with all threads gathering it would take about a minute, in the same file format. Since the maintainers' cluster allows one-node jobs of 7 days, a 4096x4096 run need not pause at all.

Verdict: neither, unless the maintainers' programs sum energies every step or checkpoint often (insurance against node failures, or the much larger checkpoints of 8192x8192 runs).

## Settings that cost no code

### Thread binding and memory placement

What it is. Environment settings for the job: one bound thread per core (`OMP_PROC_BIND`, `OMP_PLACES=cores`), half of the threads on each socket at 64 threads (`OMP_PROC_BIND=spread` instead of `close`), one run with memory interleaved over the sockets to compare, and a look at the huge-page settings of the node. The cluster script of question 6 runs most of these variants.

What it could gain. On a shared machine unbound threads were many times slower, and on quiet cores binding and interleaving each gained about a tenth on one socket of the 96-core EPYC (measured). On two sockets interleaving could help or hurt; the right layout avoids the loss either way.

Pros: no code, results bit for bit, an answer within one job.

Cons: none, apart from the cluster time.

Verdict: do now, as part of the cluster run; add a `spread` variant if a second run is possible.

### A build for the node

Only the sweep is compiled for AVX2 today. Compiling the whole library for the node's processor (`CRACKLET_OPTIMIZE_FOR_HOST_CPU=ON`), using the newest GCC the cluster offers, or linking an FFT library tuned for the node could each give 0 to 10%. Results change at roundoff, and a binary built for one node type may not run on older ones. Pinning the alignment of the sweep's loops with a compiler flag gains about nothing, but makes the timings of two builds compare more cleanly. Verdict: add a build variant to the cluster run and keep what measures faster.

### Several runs per node

For parameter studies, several independent runs per node, each on its own cores, use a node better than one run on all of them, because the fork's time loop gains much less from its last 48 threads than from its first 16. Four 3D runs on 16 cores each would do more work than one run on 64 cores, and 2D runs, which gain little from threads, far more. The one-model-per-process rule is no obstacle for separate processes. Verdict: advice, now; no code.

## Approximations the maintainers would have to accept

### A shorter cut-off

What it is. The cut-off (`tcut`) says how far back each mode's history reaches. History memory and sweep work are proportional to it, so halving it, to 50, would halve both.

Pros: a parameter users have today; no code.

Cons: results change. A 3D study of the same method found that a window of 100 gave the same results as no truncation, within 5% in peak slip velocity, while much shorter windows gave much slower ruptures ([JGR 2009](https://www.its.caltech.edu/~lapusta/Lapusta_Liu_JGR2009.pdf), section 4.2). So 100 is about the smallest value the literature supports in 3D.

What would make it safer. Adding the part of the kernel beyond the cut-off to its last kept entry would give slow phases the exact static stiffness. It is a small change in the kernel table, but it also changes results, slightly, where the displacements vary slowly, so it too would be an option.

Verdict: only after a convergence test by the maintainers: a production case on a smaller grid with shorter and longer cut-offs (longer ones need new kernel files).

### A larger time step

What it is. The time step factor `beta`, 0.2 in production. Per simulated time the number of steps and every history length both go as 1/beta, so the sweep work goes as its square.

What it could gain. Going to 0.33 would make the same simulated time about twice as cheap and shorten every history.

Pros: a parameter; no code.

Cons: results change, and at 0.33 the highest modes sample the fastest oscillation of the in-plane kernels only about twice per period, where the integration of the kernel over a step starts to alias. Nobody has analysed the stability of this exact scheme. A second-order time step could allow larger steps at today's accuracy, but it is a new scheme that needs its own study.

Verdict: only after a convergence test by the maintainers, at equal simulated times, with values of `beta` below and above 0.2.

### The old history approximated

What it is. Two ways to stop storing every past sample. The first fits each kernel as a sum of a few dozen decaying oscillations; then each mode keeps a few dozen running sums instead of its history, updated once per block of 16 steps as the history is swept today (such fits are described in [On approximation of functions by exponential sums](https://amath.colorado.edu/faculty/beylkin/papers/BEY-MON-2005.pdf); the closest use is fast nonreflecting boundary conditions for the wave equation, [Rapid evaluation of nonreflecting boundary kernels](https://www.nist.gov/publications/rapid-evaluation-nonreflecting-boundary-kernels-time-domain-wave-propagation)). The second keeps the recent samples and stores older ones at a coarser time step.

What it could gain. Sums of exponentials could shrink the engine to about a quarter and make a run up to twice as fast; coarser old samples save less of both. One study expected the sums of exponentials to be slower than today, because the running sums would be read and written at every step. They can be updated once per block, like the history, so the page drops that objection, but keeps "no gain" as the low end, for the case where many terms are needed.

Pros:

- The only ideas that remove most of the history memory.
- Sums of exponentials barely grow with the cut-off, so longer cut-offs would become cheap.

Cons:

- Results change in two ways. The fit replaces upstream's linearly interpolated kernel tables, which differ from the true kernels by about 1e-4 of their maximum. And a sum of decaying terms has no sharp cut-off, so the model changes; by the study cited above that moves peak values by a few percent.
- A second engine, a fitting script per Poisson ratio, and a new restart format.
- How many terms the in-plane kernels need over long windows is extrapolated, and the shipped kernel files are too noisy to fit to high accuracy (see [upstream bug 51](upstream-bugs.md#51-wrong-samples-in-the-k12-kernel-files)).

Verdict: not now. Worth a study only if the maintainers want much larger grids or untruncated kernels and accept results that differ from upstream's.

## Other hardware

### GPUs

What it is. Three ways. The whole time step on one GPU: fields, spectra and the engine stay on the card, and FFTs, engine, traction and the built-in laws run as GPU code. The whole step on the GPUs of one node, with the modes split between the cards and the FFTs distributed. Or only the engine on GPUs, with the rest on the CPU.

What it could gain. Every stage of a step is limited by memory traffic, on the CPU node and on every data-centre GPU, so the speed follows the ratio of memory bandwidths. One card of the H100 class reads memory about eight times as fast as the whole CPU node, so a careful port could make a run several times to more than ten times faster than the full node; but one card holds at most 2048x2048. At 4096x4096, a node with four large cards and fast links between them would turn hours into minutes. The engine alone on GPUs gains much less, because the copies to and from the card at every step and the remaining CPU part limit it. One study's much lower estimate for a full port kept part of the step at CPU speed, which describes the engine-only variant, so the page counts it there.

Pros:

- The largest factors on this page, with the same results up to roundoff (another FFT library and other maths functions on the card).
- With one engine and single precision, 4096x4096 would fit on fewer cards.
- GPU codes exist in the same field: SeisSol runs dynamic rupture on GPUs ([documentation](https://seissol.readthedocs.io/en/latest/gpus.html)), and TBSBIEM, a 3D spectral boundary integral code, uses OpenACC and cuFFT ([TBSBIEM](https://ranjkunn.github.io/TBSBIEM/)). No published GPU code keeps the full modal history the way cRacklet does.

Cons:

- A second time step to maintain, in CUDA or HIP, and every new law written twice. Kokkos, which could keep one source for CPU and GPU, needs C++20 in its current release. A user's own law or formulation cannot run on the card, and Python access to the fields needs copies.
- Months of work, and access to GPU nodes, which the maintainers may not have; whole nodes of large cards often wait long in the queue.
- Results differ from the CPU's at roundoff, and a roundoff difference can move a crack-tip decision by a step; the rate-and-state law's `long double` has no GPU equivalent.
- The engine-only variant has most of the cost of a port and a small part of its gain.

What would settle the biggest unknown: a standalone program, about a week of work, that times the sweep with the real history lengths of a production grid on one GPU against the CPU node. Every factor above rests on an assumed share of the card's peak bandwidth.

Verdict: only if the maintainers have GPU nodes and run many grids of 2048x2048 or less, or make 4096x4096 runs routine; then the benchmark program first.

### Several nodes with MPI

What it is. Two designs. In the simpler one every node keeps the full interface fields and runs the law, and only the Fourier modes, with their histories, are split between nodes; uguca, a related spectral boundary integral code, uses MPI for its convolutions in this spirit ([uguca](https://gitlab.com/uguca/uguca)). In the full design the fields are split into slabs too, with a transpose inside every FFT.

What it could gain. The simpler design could make a run up to about twice as fast on Ethernet and a few times faster on InfiniBand, with the memory per node divided by the number of nodes, and it can give bit for bit the results of one process. The full design goes further on many nodes, at a much higher cost. The public documentation of the maintainers' cluster does not state the network of its standard nodes; it lists a partition named `infiniband`, with ConnectX-7 adapters ([QOS and partitions](https://scitas-doc.epfl.ch/user-guide/using-clusters/slurm-qos-partitions/)), so both cases are possible.

Pros:

- The only way past the memory of one node in double precision.
- The simpler design keeps the public API and the restart format.

Cons:

- One node already runs 4096x4096, and a production run takes hours, inside the 7 days a one-node job may run. With one engine and single precision even an 8192x8192 rate-and-state run fits one node, and the cluster also has nodes with about 1 TB of memory ([Jed](https://scitas-doc.epfl.ch/supercomputers/jed/)).
- Weeks to months of work, an MPI path through the time step and the files, and the full design changes every field accessor of the API.
- Two nodes cost twice the core-hours for well under twice the speed.

Verdict: not now. The simpler design is worth it only if the maintainers need 8192x8192 or larger in double precision, or a much shorter turnaround.

### A node with more memory bandwidth

A two-socket node with twelve channels of DDR5 per socket ([AMD EPYC 9654](https://www.amd.com/en/products/processors/server/epyc/4th-generation-9004-and-8004-series/amd-epyc-9654.html)) has more than twice the peak memory bandwidth of the maintainers' Ice Lake node ([Intel Xeon Platinum 8360Y](https://www.intel.com/content/www/us/en/products/sku/212459/intel-xeon-platinum-8360y-processor-54m-cache-2-40-ghz/specifications.html)). Since the step is limited by memory traffic, the same binary would run up to about twice as fast there. Verdict: try it if such nodes are available; it is also the baseline any GPU plan should be compared with.

## Not worth it

What was measured and rejected during the first phase (other block lengths, AVX-512, zero-padded kernel rows, FFT convolution of the long tails, and more) is in the [Tried and rejected](design/convolution-engine.md#tried-and-rejected) table. The studies also ruled out:

- Lossless compression of the history: double-precision samples of this kind compress poorly, and the sweep would need decompression an order of magnitude faster than the best compressors reach ([FCBench](https://arxiv.org/abs/2312.10301) benchmarks such compressors). The one perfectly compressible part, the zero normal history, is what #62 removes.
- The history on the node's local disk: the sweep reads all of it every 16 steps, several times faster than a disk delivers.
- Link-time and profile-guided optimisation, and Intel's compiler: a few percent at most on loops that wait for memory, with risks to the results (Intel's compiler defaults to a fast floating-point model).
- 1 GB huge pages: they need the administrators to reserve them, and transparent huge pages already cover the case.
- CPUs with on-package memory: not enough of it per node for 4096x4096.
- FPGAs, accelerators without fast double precision (most AI accelerators, consumer GPUs, the newest NVIDIA parts that dropped it), and processing in memory.
- One MPI rank per socket inside a node: it gains at most what [memory on the socket that uses it](#memory-on-the-socket-that-uses-it) gains without MPI.
- A persistent thread team, or one parallel region per step, for the 2D cases: it would help only the 2D cases at many threads, which are not production runs and already finish in seconds, at a clear cost in readability.
- A register per model instead of the static one: weeks of work and an API change, for what separate processes already give.
- Quasi-dynamic stepping and adaptive time steps: they make earthquake-cycle simulations possible, but change the physics of the dynamic ruptures the maintainers study (the [3D study cited above](https://www.its.caltech.edu/~lapusta/Lapusta_Liu_JGR2009.pdf) finds that the quasi-dynamic approach changes long-term slip patterns).
- A traction-based formulation such as TBSBIEM's: a different solver to validate from scratch, and one engine already removes most of the duplicated work.
- Visiting only the growing rows of the kernel table: filling the table is a few percent of a run at most.

## What we would do, in order

For the maintainers' production runs: identical materials, 3D, up to 4096x4096, tens of thousands of steps, one two-socket node.

First, measure on that node, because several gains depend on it and nothing has been measured there:

1. The cluster job of question 6 as it stands: both production laws at 16, 32 and 64 threads, with and without bound threads, interleaved memory and huge pages. It gives the fork's real speed on the node and says whether the two sockets cost anything.
2. If a second job is possible: a `spread` binding variant and a build for the node's processor, and `perf` or `numastat` during the 64-thread run to see how much memory traffic crosses between the sockets.
3. One 4096x4096 run of each law at 64 threads, for the real memory and time per step.

Then the changes, in this order:

1. The settings that measured best, written into the job scripts and the documentation. They cost nothing.
2. One engine for identical materials ([#67](https://github.com/thomas0903/cracklet-fast/pull/67)), for the rate-and-state runs. It is the largest exact gain, it halves the engine's work in those runs, and it changes the placement question, so the ideas after it should be measured on top of it. For slip weakening it needs an exactly zero normal load (question 8).
3. Memory on the socket that uses it, if the cluster run showed a loss on two sockets.
4. The sweep in the order of shared rows, if the memory counters show the kernel rows coming from memory.
5. The two copies outside the engine and the Newton solver, if a profile shows them.
6. As options, chosen by the maintainers: the normal history only where it is not zero, if one engine cannot be used for some rate-and-state runs; single precision, if a run must fit 16 cores or 8192x8192 must fit one node.

The project's rule is to keep pushing past 10x only for free wins that keep the code readable. After the settings and the one engine, stop unless a measurement shows one of the later ideas giving a clear gain for little code.

What we would not do, and why:

- A GPU port, unless the maintainers have GPU nodes and the runs to fill them: months of work and a second time step to maintain, for runs that take hours on one node.
- MPI: one node holds 4096x4096, and with one engine and single precision also an 8192x8192 rate-and-state run, inside the 7-day job limit.
- Fitted kernels or a coarser old history: they change the model and need research first.
- More threading work for the 2D cases: it costs readability for runs that are not production.

## What the estimates rest on

The numbers behind the estimates, for 4096x4096 with the production settings (cut-off 100, beta 0.2), from the engine's code and the [memory accounting](design/convolution-engine.md#memory):

- About 2.35e9 history entries of 48 bytes per side, 225 GB for both. The sweep reads them once per block of 16 steps, about 14 GB per step, plus up to about 9 GB per step of kernel rows if every mode reads its rows from memory. The work inside a block and the traction move about 1 KB per mode and step, about 17 to 23 GB, and the rest of the step (FFTs, law, point loops) another 13 to 23 GB: 45 to 75 GB per step in all.
- About 5e10 multiply-adds per step with slip weakening, 3e10 with rate and state: 2 to 4 per byte moved. The node needs about 10 per byte before arithmetic limits it, so every stage is limited by memory traffic, on the CPU node and on data-centre GPUs alike.
- The convolution engine takes half to three quarters of a step: about three quarters of a one-thread step, and about half of the samples at 1024x1024 on 16 threads ([where the time goes](optimisations.md#where-the-time-goes-in-one-step)).
- The node: two Xeon Platinum 8360Y with eight channels of DDR4-3200 each, 409.6 GB/s of peak memory bandwidth, of which the studies assumed 150 to 320 GB/s sustained.
- The fork's time per step at 4096x4096 on 64 threads: about 0.3 to 1.2 s, so 2 to 7 hours for 20 000 steps.

Where the studies disagreed, and what the page took:

| Question | Studies | Taken | Why |
|---|---|---|---|
| Time per step at 4096x4096, 64 threads | 0.18 to 0.65 s; 0.5 to 0.75 s; 0.5 to 1.2 s | 0.3 to 1.2 s | One study scaled a 64-thread measurement at 512x512, another a 16-thread one at 1024x1024 with the growth of the cost per point; neither can be checked without the cluster run |
| One engine | 1.35x to 1.7x; 1.55x to 1.95x; about 2x on the engine | measured instead: 1.2x to 1.4x for rate and state on 16 cores, nothing for slip weakening | The law, the FFTs and the point loops do not halve, and slip weakening leaves the mirror at the first step |
| Sweep in the order of shared rows | 0 to 15%; 12 to 25% | 0 to 25% | How much kernel traffic already hits the cache is unknown |
| Memory on the right socket | 3 to 30%; 10 to 25%; 15 to 40% | 0 to 40% | Depends on the link between the sockets, never measured |
| Sums of exponentials | 0.7x to 1.1x; 1.3x to 2x | 1x to 2x | The running sums can be updated once per block, which removes the reason for a loss; the term count is uncertain |
| Full GPU port | 1.6x to 3.3x; 15x to 30x; 25x to 50x on four cards | 15x to 50x | The lowest estimate kept part of the step on the CPU, which is the engine-only variant |
| MPI on the maintainers' network | Ethernet only; Ethernet and InfiniBand | both columns | The public documentation does not state the network of the standard nodes |

Public sources the estimates use, each checked on 3 December 2026:

- [Intel Xeon Platinum 8360Y specifications](https://www.intel.com/content/www/us/en/products/sku/212459/intel-xeon-platinum-8360y-processor-54m-cache-2-40-ghz/specifications.html): 36 cores, eight channels of DDR4-3200, three UPI links at 11.2 GT/s.
- [AMD EPYC 9654](https://www.amd.com/en/products/processors/server/epyc/4th-generation-9004-and-8004-series/amd-epyc-9654.html): twelve channels of DDR5-4800, 460.8 GB/s per socket.
- [NVIDIA H100](https://www.nvidia.com/en-us/data-center/h100/) (SXM: 80 GB, 3.35 TB/s, 34 TFLOP/s in double precision), [NVIDIA H200](https://www.nvidia.com/en-us/data-center/h200/) (141 GB, 4.8 TB/s) and the [AMD Instinct MI300X data sheet](https://www.amd.com/content/dam/amd/en/documents/instinct-tech-docs/data-sheets/amd-instinct-mi300x-data-sheet.pdf) (192 GB, 5.3 TB/s, 81.7 TFLOP/s): the GPU figures.
- SCITAS documentation of the maintainers' cluster: [Jed](https://scitas-doc.epfl.ch/supercomputers/jed/) (standard nodes of 492 GB, large-memory nodes of 984 GB) and [QOS and partitions](https://scitas-doc.epfl.ch/user-guide/using-clusters/slurm-qos-partitions/) (7 days for one-node jobs, the `infiniband` partition).
- [Three-dimensional boundary integral modeling of spontaneous earthquake sequences and aseismic slip](https://www.its.caltech.edu/~lapusta/Lapusta_Liu_JGR2009.pdf), Journal of Geophysical Research 114 (2009): kernel windows in 3D, and the quasi-dynamic approach.
- [On approximation of functions by exponential sums](https://amath.colorado.edu/faculty/beylkin/papers/BEY-MON-2005.pdf) (Applied and Computational Harmonic Analysis, 2005); [Rapid evaluation of nonreflecting boundary kernels for time-domain wave propagation](https://www.nist.gov/publications/rapid-evaluation-nonreflecting-boundary-kernels-time-domain-wave-propagation) (SIAM Journal on Numerical Analysis); [Fast and oblivious convolution quadrature](https://arxiv.org/abs/math/0504461) (2006) (logarithmic memory for convolutions, for kernels with a sectorial Laplace transform, which by one study's reading these kernels do not have): the background of the fitted-kernel idea.
- [FCBench](https://arxiv.org/abs/2312.10301): a benchmark of lossless compressors for floating-point data on 33 data sets.
- [uguca](https://gitlab.com/uguca/uguca): a spectral boundary integral code for fracture and friction that uses MPI for its convolutions; [Tamaas](https://tamaas.readthedocs.io/en/stable/mpi.html): a boundary integral contact code with MPI.
- [SeisSol on GPUs](https://seissol.readthedocs.io/en/latest/gpus.html) and [TBSBIEM](https://ranjkunn.github.io/TBSBIEM/): GPU codes for dynamic rupture; [Kokkos](https://github.com/kokkos/kokkos/), whose current release needs C++20, which rules it out under the project's C++17 rule.
