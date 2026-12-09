# History of the work

How cracklet-fast was made, in three short phases and a run on the maintainers' cluster, and where the full record is kept.

The work was done by AI coding agents under the direction of the repository's owner, who set the goals, the rules and every trade-off. One orchestrating agent planned the work and handed each change to an implementation agent, which delivered it as a pull request with its tests. Independent agents, some on other models, reviewed the larger changes before they were merged. Every change that touched the time step was compared with the code before it on a Linux machine, for identical results wherever it was meant to give them, and timed there.

## 1 and 2 December: speed

Upstream at `64520a3` was imported with its history, built, timed and profiled: most of a step went into the history convolutions. A benchmark harness compared every case with upstream, field by field. The speed then came from a few pieces, in this order: the shared kernel table, the block convolution engine, FFTs in fixed blocks of rows and columns, threads for the interface laws and the rest of the step, and the skipping of inputs that are exactly zero. On 2 December the maintainers described their production runs, and the benchmarks turned to those cases. The figure shows the three official benchmark runs of this phase.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../figures/speedup-progress-dark.svg">
  <img alt="Speedup over upstream of nine cases in three benchmark runs of the first phase, at 1 and at 16 threads: after the block engine most points lie below 10x; after the rest of the step was threaded most 3D cases pass 10x at 16 threads; in the final run every point lies above 10x except two restart cases and two of the three 2D cases at 16 threads, and viscoelastic_2d at one thread" src="../figures/speedup-progress-light.svg">
</picture>

## 3 December: fixes, clean-up and one engine

The second phase looked for bugs, made the code easier to read, made CI faster and the documentation shorter, under the rules of the first: the same bits for a refactor, no slower step, no extra memory, the same API and files. About half of the upstream bug fixes on [the list](upstream-bugs-and-questions.md#fixed-in-the-fork) come from this day, each in a commit of its own. The opt-in single-precision history was added, and the phase ended with one convolution engine for identical materials, which about halves the memory of rate-and-state runs.

## 4 December: the reduction

The owner then asked for the smallest difference from upstream that keeps every gain, so that the maintainers can review each change. Every piece was weighed against what it gives on the production cases: a piece that gave less than about 2% there and cost real code was dropped, and each drop was reported with its cost. The library's difference from upstream (`git diff --shortstat 64520a3 -- src`) went from 31 files, 5270 lines added and 1053 removed, to 26 files, 3104 added and 416 removed (3097 and 417 after the leftovers the review of the upstream series removed). Each step was shown to give the same bits as before on Linux x86-64 (test outputs, field dumps and restart files), and three independent reviews read the reduced diff as a maintainer would. The documentation was condensed into the pages it has now.

## 8 and 9 December: the cluster run

A maintainer ran the three jobs of the [cluster recipe](../../benchmarks/cluster/README.md) on one of their Jed nodes, two Intel Xeon sockets with 72 cores: the default job, the split of modes between threads (A) and rate and state at 4096x4096 on 32 cores (B). All three completed with no failure. At 1024x1024 the fork was 17x to 39x faster than upstream at 16 to 64 threads, with the same fields, and the 4096x4096 run fit its request ([measurements](measurements.md#the-maintainers-cluster-node)). Job A showed the work-balanced split, dropped in the reduction, 8 to 11% faster at 64 threads, above the threshold the recipe had set before the run, so on 9 December `main` took it back and the upstream series got a fifteenth branch. The library's difference from upstream is now 3159 lines added and 417 removed. Interleaving the memory made the fork faster again, in single runs; two optional jobs in the recipe would check it.

## The full record

The tag [`pre-slim`](https://github.com/thomas0903/cracklet-fast/tree/pre-slim) keeps the code and every page as they were before the reduction: the [history change by change](https://github.com/thomas0903/cracklet-fast/blob/pre-slim/docs/optimisations.md), with what each pull request measured, the [account of how the work was organised](https://github.com/thomas0903/cracklet-fast/blob/pre-slim/docs/process/how-this-was-built.md), and the longer versions of the pages of this documentation.
