# What could still be gained

What could still make cracklet-fast faster or lighter on memory, at what cost, and whether it is worth doing, for the maintainers' production runs: the same material on both sides, 3D, grids up to 4096x4096, tens of thousands of steps, one two-socket node.

Gains are estimates from the code's bytes and operations and public hardware figures, by several independent desk studies, unless marked "measured". Every effort is the time of one person, without AI. Agents can make the work much faster ([history](history.md)), but not the wait for cluster time or the maintainers' checks and review. The derivations are at the tag [`pre-slim`](https://github.com/thomas0903/cracklet-fast/blob/pre-slim/docs/further-improvements.md).

## Done since

Three ideas of the first list are built. One engine for identical materials serves both sides while the bottom moves as the mirror image of the top; rate-and-state runs keep it throughout and measured about 0.54 of the memory and 0.72 to 0.89 of the time per 3D step on 16 cores, bit for bit, so a 4096x4096 run fits a 32-core request (slip weakening only with a zero normal load, [question 8](upstream-bugs-and-questions.md#8-the-small-load-component-from-cosm_pi2)). The opt-in single-precision history measured about 0.58 of the memory, results within about 1e-6 ([question 54](upstream-bugs-and-questions.md#54-is-a-single-precision-history-acceptable-for-your-science)).

Memory on the socket that uses it: at a block start each thread again gets one range of modes of equal work, and the constructor zeroes the modes in ranges of equal history length, so in a one-engine run a thread sweeps the history it first wrote, which the system placed near it. Against the dynamic schedule it replaced, on the maintainers' two-socket node: the same time at 16 and 32 threads, 1.08x faster with rate and state and 1.11x with slip weakening at 64 threads, bit for bit ([measurements](measurements.md#job-a-the-split-of-modes-between-threads)). It cost 117 lines added and 55 removed in the engine.

## Overview

Speed is at 4096x4096 on 32 to 64 threads against the fork on the same node; memory is the change of the peak at 4096x4096, about 283 GB with two engines. "Same" means the same results up to roundoff.

| Idea | Speed | Memory | Results | Effort | Verdict |
|---|---|---|---|---|---|
| [Sweep in shared-row order](#sweep-in-the-order-of-shared-kernel-rows) | 1.0x to 1.25x | none | bit for bit | 3 to 5 days | measure first |
| [Two copies outside the engine](#two-copies-outside-the-engine) | 1.0x to 1.1x | −0.8 GB | bit for bit | 3 to 7 days | if a profile shows them |
| [Newton solver](#the-rate-and-state-newton-solver) | 1.0x to 1.2x, rate and state | none | same | 3 to 7 days | count iterations first |
| [Energy totals, restart files on threads](#energy-totals-and-restart-files-on-threads) | none for production | none | same | 2 to 7 days | for such programs only |
| [Binding and placement](#settings-that-cost-no-code) | 1.2x to 1.4x from interleaving, measured once | none | bit for bit | hours | check, then use |
| [A build for the node](#settings-that-cost-no-code) | 1.0x to 1.1x | none | same | hours | measure |
| [Several runs per node](#settings-that-cost-no-code) | 1.3x to 2.5x more 3D runs | none | bit for bit | none | advice |
| [Cut-off 50](#approximations) | 1.3x to 1.6x | −120 GB | change | a study | after a convergence study |
| [Beta 0.33](#approximations) | 1.7x to 2.8x | −90 GB | change | a study | after a convergence study |
| [Sums of exponentials](#approximations) | 1.0x to 2x | −200 GB | change | 4 to 8 weeks | not now |
| [Coarser old history](#approximations) | 1.15x to 1.4x | −45 to −150 GB | change | 2 to 3 weeks | not now |
| [Whole step on GPUs](#gpus) | 6x to 16x on one card, 15x to 50x on a node's cards | must fit | same | 2 to 5 months | only with GPU nodes |
| [Engine only on GPUs](#gpus) | 1.2x to 3x | on the cards | same | 1 to 2 months | no |
| [MPI, modes split](#several-nodes-and-other-nodes) | 1.4x to 4.4x on 2 to 16 nodes | divided | bit for bit | 4 to 6 weeks | only for 8192x8192 |
| [MPI, slabs](#several-nodes-and-other-nodes) | 1.3x to 13x on 2 to 16 nodes | divided | same | 3 to 4 months | no |
| [More memory bandwidth](#several-nodes-and-other-nodes) | 1.25x to 2x | none | same | days | try if available |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/improvements-effort-dark.svg">
  <img alt="Estimated speedup of a 4096x4096 run for each idea, as a range, grouped by effort from hours (thread binding) to months (GPUs, up to 15x to 50x; MPI)" src="../figures/improvements-effort-light.svg">
</picture>

A 16, 32 or 64-core request on the maintainers' cluster gives 117, 235 or 470 GB (7000 MiB per core). The figures still show the two ideas now built, and the second one a variant that was closed ([not worth it](#not-worth-it)).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/memory-options-4096-dark.svg">
  <img alt="Estimated peak memory at 4096x4096 against 117, 235 and 470 GB: about 283 GB with two engines, 163 GB in single precision, 153 GB with one engine, 95 to 100 GB with both, 160 GB with a cut-off of 50, 65 to 80 GB with sums of exponentials, and other options between" src="../figures/memory-options-4096-light.svg">
</picture>

## Where the time goes

Upstream spends 85% of a one-thread step in the history convolutions (3D asperity case, 256x64). The final state of the fork was not profiled stage by stage; the nearest is a profile of the code before the slimming at 1024x1024 ([measurements](measurements.md#large-and-xlarge-tiers)). A profile of the production cases on the cluster node comes before any idea below.

## Sweep in the order of shared kernel rows

Modes with the same kernel weights share a row of the kernel table, but the sweep visits them far apart, so each reads the row again. Sweeping them together keeps the same sums and could cut the sweep's memory traffic by a third: up to a quarter of a run on 64 threads. Cost: bookkeeping in the hottest loop. Verdict: measure the sweep's memory counters on 64 threads first.

## Two copies outside the engine

Each side's spectrum is copied after the forward FFT (about 0.8 GB per step at 4096x4096, `CrackProfile::stridedFFT`), and `increaseTimeStep` computes the jump fields again. Gain: a few percent. Cost: the engine would depend on the FFT buffer's layout, and skipping the second jump pass needs a flag, since a program may change fields between the calls of a step. Verdict: only if a profile shows them.

## The rate-and-state Newton solver

Each step is limited to a tenth of the slip rate (`NEWTON_STEP_FRACTION`), so a jump of orders of magnitude takes dozens of iterations; Newton on the logarithm of the rate needs a handful. Gain: nothing to a fifth of a step. Cost: results move within the solver's tolerance; the `long double` is the maintainers' decision ([question 11](upstream-bugs-and-questions.md#11-long-double-in-the-rate-and-state-law)). Verdict: count iterations over a production run first.

## Energy totals and restart files on threads

Energy totals are summed on one thread; the production programs register none. Restart files are written by one thread, a few minutes at 4096x4096 instead of about one. Verdict: only for programs that need them.

## Settings that cost no code

- Binding and placement: one bound thread per core (`OMP_PROC_BIND`, `OMP_PLACES=cores`), `spread` against `close` at 64 threads, memory interleaved or not. On the maintainers' node binding gained nothing (threads left unbound, as the cluster sets them, were as fast or up to 10% faster), and `numactl --interleave=all` made the fork 1.2x to 1.4x faster at 16, 32 and 64 threads, also at 16 threads on one NUMA domain, since the pages then reach the memory controllers of all four domains (one run per point, a node the job had to itself, the dynamic schedule; [measurements](measurements.md#default-job)). On a shared node those controllers also serve other jobs, so the gain there is open. The huge page hint gives nothing on that cluster, which gives huge pages to every allocation.
- A build for the node: only the sweep has an AVX2 version. Everything built for the node (`-march=native` in `CMAKE_CXX_FLAGS`), a newer GCC or a tuned FFT library could each give 0 to 10%, with roundoff changes.
- Several runs per node: the last 48 threads gain far less than the first 16 (on the maintainers' node 64 threads ran 1.8x to 1.9x faster than 16), so four 3D runs on 16 cores do more work than one on 64.

## Approximations

These change results, so only the maintainers can accept them. A shorter cut-off: memory and sweep work are proportional to `tcut`, and a 3D study found 100 about the smallest window that matches untruncated runs. A larger time step: work per simulated time goes as 1/beta squared, but at 0.33 the highest modes sample the fastest kernel oscillation about twice per period. Both need a convergence study. The old history as sums of decaying exponentials, or sampled more coarsely, would remove most of the history memory but change the model, need a second engine and restart format, and the kernel files are too noisy to fit well ([bug 51](upstream-bugs-and-questions.md#51-wrong-samples-in-the-k12-kernel-files)). Not now.

## GPUs

Every stage is limited by memory traffic: one H100-class card reads memory about eight times as fast as the CPU node but holds at most 2048x2048; four large cards would turn hours into minutes at 4096x4096. The engine alone gains much less, because of the copies each step. Cost: a second time step in CUDA or HIP, every law written twice, months of work, GPU nodes. Verdict: only with GPU nodes and many runs; first a one-week program that times the sweep on one card.

## Several nodes and other nodes

Splitting the modes between nodes with MPI keeps the API and can stay bit for bit; slabs go further and change every field accessor. One node already holds 4096x4096, and with one engine and single precision an 8192x8192 rate-and-state run, inside the 7-day job limit. A node with twelve DDR5 channels per socket has more than twice the Ice Lake node's bandwidth and could run the same binary up to twice as fast.

## Not worth it

Measured and rejected ideas (other block lengths, AVX-512, padded kernel rows, FFT convolution of the tails) are in [tried and rejected](design-details.md#tried-and-rejected). Built and closed: the normal-displacement history stored only where it is not zero. With one engine it would bring a 4096x4096 rate-and-state run to about 115 GB instead of about 152 GB, at the edge of a 16-core request, for slip-weakening runs 3 to 4% slower and about 110 lines in the engine, while one engine already gives the 32-core request without a slowdown; the branch `memory-sparse-normal-history` keeps it. Also ruled out: compressing the history or keeping it on disk, link-time and profile-guided optimisation, Intel's compiler, 1 GB huge pages, accelerators without fast double precision, a persistent thread team for 2D, quasi-dynamic or adaptive time steps.

## What we would do, in order

The first step, the cluster job of [question 6](upstream-bugs-and-questions.md#6-would-you-run-bench_nodesh-on-one-node), ran on 8 December 2026: the speedup on the maintainers' node, the balanced split taken back, interleaving worth trying. Next, on the same node:

1. Check interleaving with the current code and repetitions, on a whole node at 1024x1024 and on a 32-core request at 4096x4096: jobs C and D of the [cluster recipe](../../benchmarks/cluster/README.md#two-optional-jobs-interleaved-memory).
2. A profile of both laws at 64 threads, with `numastat`, to see where the time and the remote memory traffic go.
3. If the maintainers want a measured speedup at their size, the 4096x4096 jobs against upstream, one per law.

Then: interleaving in the job scripts if it holds; the shared-row order if kernel rows come from memory; the copies and the solver if a profile shows them. The rule is to push past 10x only for free wins that keep the code readable, so stop there unless a measurement shows a clear gain for little code.

## Sources

Checked on 3 December 2026: [Intel Xeon Platinum 8360Y](https://www.intel.com/content/www/us/en/products/sku/212459/intel-xeon-platinum-8360y-processor-54m-cache-2-40-ghz/specifications.html); [AMD EPYC 9654](https://www.amd.com/en/products/processors/server/epyc/4th-generation-9004-and-8004-series/amd-epyc-9654.html); [NVIDIA H100](https://www.nvidia.com/en-us/data-center/h100/), [H200](https://www.nvidia.com/en-us/data-center/h200/), [AMD MI300X](https://www.amd.com/content/dam/amd/en/documents/instinct-tech-docs/data-sheets/amd-instinct-mi300x-data-sheet.pdf); the cluster's [nodes](https://scitas-doc.epfl.ch/supercomputers/jed/) and [partitions](https://scitas-doc.epfl.ch/user-guide/using-clusters/slurm-qos-partitions/); [Lapusta and Liu 2009](https://www.its.caltech.edu/~lapusta/Lapusta_Liu_JGR2009.pdf) (kernel windows in 3D); [Beylkin and Monzón 2005](https://amath.colorado.edu/faculty/beylkin/papers/BEY-MON-2005.pdf), [nonreflecting boundary kernels](https://www.nist.gov/publications/rapid-evaluation-nonreflecting-boundary-kernels-time-domain-wave-propagation), [oblivious convolution quadrature](https://arxiv.org/abs/math/0504461); [FCBench](https://arxiv.org/abs/2312.10301); [uguca](https://gitlab.com/uguca/uguca), [SeisSol on GPUs](https://seissol.readthedocs.io/en/latest/gpus.html), [TBSBIEM](https://ranjkunn.github.io/TBSBIEM/).
