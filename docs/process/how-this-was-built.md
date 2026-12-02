# How cracklet-fast was built

Status: 2 December 2026, 10:00 UTC. 22 pull requests are merged, one was closed without merging (#20) and one is open (#24, a draft). The final benchmark run on a quiet machine has not been done yet, so the results in this document are interim and marked for replacement.

This document describes the process: who did what, in what order, with which checks, what went wrong and what it cost. It is written for three readers: the owner of the fork, the upstream cRacklet maintainers who want to judge how far to trust the result, and anyone who wants to run a project like this. The technical documentation is separate: the convolution engine in [../design/convolution-engine.md](../design/convolution-engine.md), the FFTs in [../design/fft.md](../design/fft.md), every merged change with its effect in [../optimisations.md](../optimisations.md), the benchmark method and results in [../benchmarks.md](../benchmarks.md), compatibility in [../compatibility.md](../compatibility.md) and the open questions in [../questions-for-maintainers.md](../questions-for-maintainers.md). This document links to them instead of repeating their numbers.

All times are UTC. The work ran from 10:50 on 1 December 2026 to the time of writing on 2 December; times after midnight are on 2 December. Merge and pull request times come from GitHub. The orchestrator's working journal is the source for everything else; its entries between about 12:05 and 13:35 on 1 December were written with clock times that ran up to about 1.5 hours ahead, so times in that window are given as approximate, and where a commit or pull request gives the real time, that time is used.

## What was asked

The owner asked an AI orchestrator to make cRacklet at least ten times faster, to use several models and agents for it, and to document the work with diagrams, including the agent architecture. Before any code was written, the orchestrator asked the owner 15 questions. The answers became the acceptance criteria:

- Speed: at least 10x faster end-to-end wall time than upstream, at every thread count from 1 to 16, without tuning for one thread count. 3D is the focus; 2D and everything else must also get faster and never slower.
- Correctness: bitwise identity with upstream is not required, but differences must stay at roundoff level and must not change the physics. All upstream tests must pass against their unchanged `.verified` files.
- Compatibility: everything, meaning the public C++ API, the Python bindings, output file formats and restart files, which must load in both directions between upstream and the fork.
- Readability: the upstream maintainers know about the fork and asked that it stay readable so they can build on it. No intrinsics, no `-ffast-math`, no new mandatory dependencies, C++17.
- Memory: at or below upstream where possible. Speed wins a conflict, within reason.
- Numerics: double precision with the same mathematics by default. Anything approximate (float32 history, changed quadrature, fitted kernels) only as an option, and only with measurements.
- Stop rule: stop at 10x, and go further only for changes that cost no readability.

Later in the morning, while the council was reviewing the engine design, the owner added that the long runs they rent a cluster for matter most. The closest case in the repository is `examples/007_rough_surfaces/onset_of_sliding.cc`: homogeneous material, unbounded run length, run at 4096x4096 points for the JOSS paper. The orchestrator estimated that upstream needs about 5.9 GB of memory at 512x512, 23.5 GB at 1024x1024 and about 376 GB at 4096x4096, so memory footprint and scaling on many-core, two-socket nodes matter as much as single-node speed.

The measured baseline (upstream, 256x64 grid, 600 steps) turned the 10x goal into concrete numbers: 37.6 s at 1 thread must become 3.76 s, and 9.33 s at 16 threads must become 0.93 s.

## Who did what

| Role | Model | What it did |
|---|---|---|
| Owner | human | Set the goals and answered the questions, set a cloud budget of $175, corrected the choice of council model, decided to make the repository public and which address new commits carry, relayed the maintainers' answers |
| Orchestrator | Claude Fable 5.2 in the T3 Code harness | Asked the questions, measured the baseline, ran the ideation and council rounds, wrote prototypes and the engine design, wrote every brief, managed the cloud machines, merged pull requests, fixed small review findings itself, checked that agents were still working, started the official benchmark runs, kept the journal |
| Ideation | Fable 5.2, GPT-6.2 Astra, Gemini 4 Neon | One independent optimisation report each, from the same brief |
| Design council | GPT-6.2 Astra and Gemini 4 Neon, both at high effort | Reviewed the engine design before implementation |
| Implementation council | GPT-6.2 Sol and Gemini 4 Neon, both at high effort | Reviewed the engine pull request (#16) before merge |
| Implementation and documentation agents | Claude Opus 5.5, at high effort where the journal records it (one at medium) | 22 branches or tasks, each in its own git worktree, by about 18 to 20 agents |
| Reviewers | Claude Opus 5.5 | 16 independent reviews of agent pull requests, each by a fresh agent |
| CI | GitHub Actions | Four Linux jobs on every pull request; three macOS jobs on every pull request since 01:56 on 2 December, weekly and on demand before that |
| Machines | Two OVHcloud virtual machines | A 4-core dev machine for builds and correctness runs, a 16-core benchmark machine for timing and, through a shared lock, for builds and correctness runs too |

After the design council the owner said that councils should use GPT-6.2 Sol rather than GPT-6.2 Astra. The second council, on the engine implementation, therefore had Sol and Neon.

The agents, by branch or task: `ci-github-actions`, `benchmarks-harness`, `perf-spatial-fields`, `perf-interface-laws`, `perf-dumpers`, `perf-kernel-table`, `perf-convolution-engine`, `test-harness-hardening`, `perf-laws-threads`, `perf-fft-and-flags`, `test-dumpers` (the one at medium effort), `docs-process` and `compat-guards` by 16:15 on 1 December; then `perf-fft-rows-columns`, `perf-engine-block-buffer`, `perf-step-threads`, `docs-technical`, `perf-step-threads-2`, `perf-engine-2d` and `docs-process-2` (this update); and at 09:36 on 2 December `bench-production-cases` and `test-avx512-many-threads` (section 14). The author of the engine also wrote `perf-engine-block-buffer` and `perf-engine-2d`. The journal records `perf-step-threads`, `docs-technical`, `docs-process-2` and the last two as new agents; it does not say whether `perf-fft-rows-columns` and `perf-step-threads-2` went to new agents or to the authors of the FFT and step-thread branches before them, hence the range of 18 to 20 agents. The engine agent stopped once and was restarted (see section 8). The orchestrator wrote five pull requests itself: the import of upstream (#1), the release-info quoting fix (#3), the follow-ups from the review of #5 (#8), fewer CI runs (#20, closed unmerged) and macOS jobs on every pull request (#21).

```mermaid
flowchart LR
  owner([Owner]) -- goals, answers --> orch[Orchestrator<br/>Fable 5.2]
  orch -- brief --> idea[Ideation<br/>Fable 5.2, GPT-6.2 Astra, Gemini 4 Neon]
  idea -. reports .-> orch
  orch -- design, PR 16 --> council[Councils, two rounds<br/>design: GPT-6.2 Astra, Gemini 4 Neon<br/>engine PR 16: GPT-6.2 Sol, Gemini 4 Neon]
  council -. reviews .-> orch
  orch -- briefs --> impl[Implementation agents<br/>Opus 5.5, one worktree each]
  orch -- liveness check --> impl
  impl -- build, compare --> dev[(Dev machine<br/>4 vCPU)]
  impl -- timing, builds --> bench[(Benchmark machine<br/>16 vCPU)]
  impl -- pull request --> gh[GitHub<br/>pull requests and CI]
  gh -- diff and brief --> rev[Reviewers<br/>Opus 5.5, fresh context]
  rev -. findings .-> orch
  orch -- merge --> gh
```

The same architecture as a drawn diagram ([HTML version](../diagrams/agent-architecture.html)):

![Agent architecture: the owner, the orchestrator, the ideation models, the two council rounds, implementation agents with the liveness check, reviewers, GitHub and the two cloud machines](../diagrams/agent-architecture.svg)

## The phases in order

![Timeline of the phases from 1 December 10:50 to 2 December, in UTC](../diagrams/process-timeline.svg)

Solid bars use times from GitHub or from journal entries with a real clock; dashed bars are approximate. The [HTML version](../diagrams/process-timeline.html) is easier to read at full size.

### 1. Questions to the owner (10:50 to 11:09)

The orchestrator read the upstream code and asked 15 questions about the target, the benchmark, correctness, numerics, memory, compatibility, toolchain, platforms, the maintainers and the workflow. The answers are summarised above. The owner also approved the repository workflow: import upstream with its full history, feature branches with pull requests into `main`, pushes without asking, GitHub Actions CI.

### 2. Baseline and profiling (from 11:09)

The benchmark machine was created at 11:09 and pull request #1 imported upstream `64520a3` with its history (merged at 11:14 with a merge commit, so upstream authorship is kept). Upstream's 28 ctest tests passed in 54 s. The 3D asperity test, with grid size and step count taken from the command line, gave the baseline (GCC 13.3, `-O3`, OpenMP, AMD EPYC Milan):

| Grid | Steps | 1 thread | 4 threads | 16 threads | Peak RSS |
|---|---|---|---|---|---|
| 128x32 | 600 | 8.73 s | 3.69 s | 2.65 s | 85 MB |
| 256x64 | 600 | 37.63 s | 14.44 s | 9.33 s | 316 MB |

Output was identical across thread counts. A `perf` profile at 1 thread (256x64, 300 steps) put 85.1% of the time in `SpectralConvolutionManager::computeConvolution`, 3.9% in the GSL Bessel function used for one kernel, 2.0% in `storeFields` and 1.2% in `sincos`; FFTW was negligible. At 16 threads, 56% of the samples were OpenMP threads spin-waiting, because the work outside the convolution is serial and each step opens 16 parallel regions. The conclusion written in the journal: the non-convolution work is about 15% of the 1-thread time and caps the 16-thread speedup, so the serial parts of the step have to get faster too.

### 3. Three-model ideation

Three models received the same brief and wrote their reports without seeing each other's: Fable 5.2, GPT-6.2 Astra and Gemini 4 Neon. Fable measured its main ideas in a micro-benchmark on an Apple M4 Pro. Astra wrote that all its speedups were hypotheses and that it had not built or timed a modified solver. Neon gave computed estimates without a build.

All three independently proposed the same core:

1. In 3D, rotate the in-plane displacement into components along and across the wavevector, which needs five convolutions per side instead of eight.
2. Fuse all convolutions of one Fourier mode into one vectorisable pass, with one balanced parallel region per step.
3. Block the convolution in time, so the history is read from memory once per block of steps instead of many times per step.
4. Share pre-integrated kernel rows between modes with an identical wavenumber, reuse the trapezoid endpoint, and fill the table in parallel.
5. Remove per-point allocations from the interface laws and the jump-field computation.
6. Run single-threaded FFT plans concurrently and avoid the copies around them.
7. Buffer the output dumpers and use only safe compiler flags.

The three reports also computed the same memory breakdown for the benchmark: about 180 MB of history and 120 MB of kernels, which matches the measured 316 MB peak.

Where they disagreed:

- Neon proposed dirty flags to skip recomputing jump fields. Fable and Astra rejected this because Python code holds mutable views of those arrays, and the orchestrator rejected it.
- Neon proposed a Chebyshev table for the Bessel kernel (error about 1e-15, not bitwise). The orchestrator kept it out of the default path.
- Block length: Fable measured 4 to 8 as best on its machine (16 was slower), Neon proposed 16 with vectorisation across the block index.
- Long history tails: Neon proposed a hybrid overlap-save FFT for modes with long cut-offs. Astra computed that only 47% of the benchmark's work sits in modes with a cut-off of 256 or more, so even free processing of those modes would give less than 1.91x. The orchestrator's later estimate for the production case (about a quarter of the work in modes longer than 512) led to the same decision: no FFT tail.
- The estimated end result differed widely. Fable's roadmap reached 11 to 15x at 1 thread and 14 to 18x at 16 threads. Astra's last gate was 4 to 11x and 4 to 12x. Neon's roadmap reached 25x at 1 thread and 35x at 16 threads. None of these was a measurement of a full solver.
- Astra added points the others did not make: cache results so that calling `computeStress` twice is harmless, keep history offsets separate from pooled kernel offsets, and give the two sides separate output buffers because upstream reuses one.

Ideas that all three listed as optional and none recommended by default: float32 history, kernels fitted by sums of exponentials, FFT-based convolution for very long cut-offs, and skipping history that is exactly zero.

### 4. The orchestrator's prototypes

Before writing the design, the orchestrator measured Fable's convolution variants on the x86 benchmark machine with the 256x64 history sizes (steady state, milliseconds per step, maximum difference against a scalar reference 1e-15 on values of 0.5):

| Threads | Upstream style, 8 convolutions | Fused SIMD, 5 convolutions | Blocked, B=4 | Blocked, B=8 |
|---|---|---|---|---|
| 1 | 71.8 | 18.0 | 10.9 | 7.9 |
| 4 | 21.1 | 6.9 | 3.95 | 2.6 |
| 16 | 9.4 | 3.0 to 3.5 | 1.40 | 0.98 |

Memory read bandwidth on the same machine was 33 GB/s at 1 thread, 94 GB/s at 4 and 110 GB/s at 16.

A second prototype vectorised the blocked sweep across the block index, in plain C++ with `target_clones` for AVX2 and AVX-512 (both sides, no kernel sharing yet). With 4 history entries per accumulator update and the clones, it ran at 3.44 ms per step at 1 thread, 0.98 ms at 4 and 0.55 ms at 16 for B=8, and 2.71, 0.71 and 0.30 ms for B=16. At 16 threads the sweep was limited by memory bandwidth whatever the block length, so a larger block and kernel sharing both help there. These prototypes used synthetic data and are not committed.

### 5. Design and council review

The orchestrator then wrote a design for the new convolution engine:

- Keep `ConvolutionManager`, `SpectralConvolutionManager` and `RingBuffer` untouched as the reference implementation that tests compare against, and give `SpectralModel` a new private engine and kernel table.
- Keep the history in Cartesian components, as upstream stores it, so restart files keep their exact content; apply the rotation to five convolutions on the fly during the sweep.
- Block the convolution in time with a fixed block length of 8 to start with, vectorised across the block index, with nothing about blocks written to restart files.
- Share kernel rows between modes whose modal number is bitwise equal, with every entry bitwise equal to upstream's.
- Use one static, work-balanced parallel loop per phase, so each mode is summed by one thread in a fixed order and results do not depend on the thread count.

Two council members reviewed it independently: GPT-6.2 Astra and Gemini 4 Neon. Both returned "approve with changes", and both found the same error in the first version. Upstream's convolution includes lag 0: the newest displacement sample is multiplied by the first kernel entry (the loop bound is `buffer.current()+1`). The design had excluded that term, so the engine as first specified would have dropped one physical term from every convolution. Astra showed it from the loop code and the first row of the `test_multimodal_convolution` reference output; Neon showed it from the ring-buffer code and the first line of `test_discrete_convolution.verified`, where the first output is nonzero. The journal records Astra's review arriving first; Neon's review text cites the first version of the recurrence, so it found the error on its own.

Other points from the council that went into version 2 of the design or into the rulings sent to the engine agent:

- Restarting in the middle of a block must not read history slots that have already been overwritten; both reviewers worked out which samples are still needed and how to rebuild the current block bit for bit.
- After a restart, upstream does not restore the instantaneous spectral displacements, and a `computeStress` call before the next FFT must behave exactly as upstream's does.
- The two sides need separate output buffers if they are assembled at the same time.
- Upstream keeps per-mode offsets in 32-bit `UInt`, which overflows past 4 G entries; the design switched to 64-bit sizes.
- Neon: store history per mode (`[mode][slot][6]`) and tile the sweep over the lag index, keep upstream's exact stdout lines and the `blank` initialisation that allocates nothing, and partition threads by active history length while histories are still growing.
- Neon: put `target_clones` on a free function, with a CMake probe.
- Astra: budget the whole solver now. At 16 threads the entire 10x allowance is 1.555 ms per step; if the prototype's 0.98 ms sweep carried over, only 0.575 ms would remain for everything else.

After the owner's clarification about long runs, the orchestrator added a section on the production regime: tile the sweep so long modes stream from memory once per block, share one kernel table between the two sides of a homogeneous model, use 64-bit index arithmetic, first-touch memory with the same partition that later processes it (for two-socket nodes), and no FFT tail.

### 6. First wave: bitwise-identical cleanups (about 12:05 to 14:32)

While the council worked, three agents started on changes outside the convolution, each required to produce results bitwise identical to upstream on x86-64: `perf-spatial-fields` (#6), `perf-interface-laws` (#7) and `perf-dumpers` (#9). Two agents started before them: `ci-github-actions` (#2) and `benchmarks-harness`. After the review of the CI pull request, `test-harness-hardening` (#5) followed.

| PR | Change | Measured effect |
|---|---|---|
| #2 | GitHub Actions: GCC with 1 and 4 threads, clang without OpenMP with warnings, ASan and UBSan, macOS | Four Linux jobs of 2 to 8 minutes each |
| #3 | Escape double quotes in the release-info string | Commit messages with quotes no longer break the build |
| #5 | Make the test harness able to fail; link OpenMP publicly | Four injected failures that upstream's harness passed now fail |
| #6 | Remove per-step temporaries and copies from the spatial-field and FFT code | Code touched went from about 0.59 s to 0.29 s per 256x64 run |
| #7 | Remove per-point overhead from the interface laws | Law functions from about 0.39 s to 0.19 s per 256x64 run |
| #8 | Follow-ups from the review of #5 | |
| #9 | Buffered dumpers with byte-identical files | Text dumps 3.6x faster, binary 3.4 to 3.7x, crack ids 6x |

End to end these changes are within noise, because the convolution still takes about 90% of a step. They matter once the convolution is fast. At 15:19 the orchestrator built the merged `main` and compared it with upstream: identical bytes in all 256 output files of 20 test programs at 1 and 4 threads, and an asperity run (256x64, 600 steps) of 37.53 s at 1 thread, 14.28 s at 4 and 8.59 s at 16, with 314 MB peak RSS and the same stdout checksum as upstream. The 16-thread difference from the baseline (9.33 s) is inside the spread between repeated runs: in the measurements for #7, upstream itself ranged from 9.30 s to 10.19 s at 16 threads.

### 7. The kernel table (#4, merged at 13:38)

The `perf-kernel-table` agent wrote `PreintegratedKernels`, the shared kernel table from the design. At 256x64 it keeps 2871 rows on the top side and 2836 on the bottom side out of 8255 modes, and every entry is bitwise equal to upstream's. Filling it for the whole run took 0.195 s at 1 thread and 0.037 s at 16, against 1.25 s for upstream's pre-integration inside `storeFields`; kernel memory for both sides went from 119.7 MB to 43.8 MB. The engine (#16) became its first user.

### 8. The convolution engine and the stalled agent (12:32 to 22:34)

The `perf-convolution-engine` agent started from version 2 of the design and the council's rulings; its first commit is from 12:32, and its branch on GitHub reached `afdc155` at 13:38. The compatibility audit of #13 checked that commit at 17:28: public API and Python module unchanged, restart files loading in both directions, history files with the same layout, values within 5e-16 relative in the state and 4e-14 in the fields. At 17:57 it passed the cross-version restart check with a tolerance of 1e-12 in all seven cases.

At about 18:46 the agent's turn ended while it was waiting on a monitor for a measurement. An agent whose turn has ended waits for a new message. Nothing woke this one when the monitor ran out, and the harness showed its task as completed. At 19:29 the orchestrator read the branch's measurement files on the benchmark machine to give the owner a status (256x64 asperity case: 4.63 s at 1 thread and 2.09 s at 16, or 8.1x and 4.5x), and did not notice that the agent had stopped. It noticed shortly before 22:25: the branch was still at `afdc155` and there was no pull request. About 3.5 hours were lost on the critical path. The orchestrator restarted the agent at about 22:25 with instructions to push, open the pull request at once and finish the measurements in the foreground, and #16 was opened at 22:34.

Two rules followed. The handbook gained a no-stall rule: an agent that waits for a background job or a monitor keeps its turn open and polls in the foreground, with a timeout of at most 10 minutes per command; it pushes early and opens its pull request as soon as the code builds and the tests pass, before the long measurements, so that review and CI run while it measures. The orchestrator also started to check at intervals that every running agent was still working; the journal records such checks at 23:10, 04:28 and 08:32.

The pull request reported, from timings made before #12 and #15 were merged into it, 4.63 s to 2.09 s for the 256x64 asperity case from 1 to 16 threads (8.1x to 4.5x) with 256 MB of peak memory against 316 MB, and for a production-like 512x512 rough-surface case 16.8 s against 101.2 s at 16 threads, with 4.14 GB against 5.80 GB. All test outputs were byte-identical to upstream's except 27 restart files, which differed by at most 4.1e-13 of the field scale. The author departed from the design in four places: a gather instead of a scatter for the in-block step (same output bits, faster), no zero padding, `omp simd` on the lane loop because GCC had left it scalar, and `target_clones` for x86-64-v3 and v4. The reviews are in section 10.

### 9. Second wave (14:33 to 23:57)

Five branches ran next to the engine. Each passed CI and, except #10, an Opus review before merge; the findings are in the review table further down.

- `perf-laws-threads` (#12, merged at 22:27) runs the interface laws on threads, with results bitwise identical to `main` at every thread count. After the review, threads start only above a team size and a point count that depend on the law. The law update at 16 threads went from 0.338 to 0.131 ms per step for the 16384 points of the asperity case, and from 1.56 to 0.47 ms for 16384 rate-and-state elements. Its author found that `main`, like upstream, wrote different restart files at 1 and at 16 threads in `test_asperity_restart` (nine files).
- `perf-fft-and-flags` (#15, merged at 22:51) chooses the FFT threads by grid size. Upstream planned every FFT with all threads, but FFTW split its interleaved three-component plans over the components only, so at most three threads worked, and threaded plans were slower on small grids. After the review, threads are used only on power-of-two 3D grids of 512x512 or more. Results no longer depend on the thread count at any size, which removed the nine differing restart files. The branch also adds `-fno-math-errno` (identical outputs), an option to compile for the host CPU (off by default), and a fix for an upstream bug: destroying a `SpectralModel` called `fftw_cleanup` and invalidated the plans of every other live model.
- `test-dumpers` (#10, merged at 16:10) committed the byte-for-byte tests of the dumper rewrite; the hang it ran into is in the review table.
- `compat-guards` (#13, merged at 17:57) audited `main` against upstream: of 524 C++ API entries none was removed or changed and 33 were added, the 282 Python entries were identical, the binary interface differed (four class sizes and one new virtual function, so user code has to be recompiled), and 1445 comparisons of restart and output files across upstream and the fork were bitwise equal. It added snapshot tests that fail when something upstream offered disappears or changes, and the cross-version restart check `tools/compat/cross_restart.py`. It found one source incompatibility: since #5, user code is compiled with OpenMP, so dormant `#ifdef _OPENMP` code now compiles, and upstream's own `single_asp_3d.cc` has an undeclared variable there. The orchestrator kept the public OpenMP link and put the question to the maintainers. Details are in [../compatibility.md](../compatibility.md).
- `benchmarks-harness` (#14, merged at 23:57), running since before the first wave, built the benchmark suite: eight cases including the production-like rough-surface case, tiers from smoke to xlarge, `run.py` to time runs and dump fields, `compare.py` to give a verdict, and the upstream baseline measured on the benchmark machine. Along the way it found several upstream oddities, listed in [../questions-for-maintainers.md](../questions-for-maintainers.md). From then on every speed and correctness claim had to come from the harness. The cases and the method are in [../benchmarks.md](../benchmarks.md).

At 16:08 the orchestrator also started the first version of this document (#11, merged at 16:34).

### 10. Reviews of the engine and the implementation council (22:57 to 02:22)

Four reviews of #16 started once it was open: two Opus reviewers with different briefs (A: correctness, with its own differential tests; B: threading, performance, memory and code) and the implementation council, GPT-6.2 Sol and Gemini 4 Neon, both at high effort. All four found the engine correct.

Sol (23:03) re-derived the convolution, the traction and the restart format and checked them against upstream by enumerating 11 history lengths. It found one real bug: the request that fills the kernel entries for a block adds the block length to the push count in 32-bit `UInt`, which wraps near 4.29e9 pushes. Its reproducer was a restart file with a push count of 4294967281 and a history length of 1, which made the engine read an uninitialised `K[0]`. It also asked to document that importing a 2D restart file into a 3D model needs matching history lengths (the same limitation as upstream), to re-time the current head, and to keep the gather. Its performance priorities, in order: put the remaining grid work of the step on threads, stage the samples of a block in a buffer, and share the longitudinal projection between the H11 and H12 passes. It also listed three readability fixes.

Neon (23:07) found no correctness bug. It asked for stricter reading of restart files (bounds on imported 2D modes, a check for trailing bytes, stream state checks) and clearer code (keep the word "lag" for kernel indices, document the replay invariant, rename `computeConvolutions`, no orphaned `omp for`). It agreed with Sol and with the author on what to do next and estimated each step: threading the remaining serial work of the step would save 0.95 to 1.05 s at 16 threads on the 256x64 case, a block-local sample buffer with the partial sums laid out as `[lane][mode][10]` 0.8 to 0.9 s at 1 thread, and a sweep in three passes instead of five 0.4 to 0.55 s at 1 thread.

The orchestrator sent the council's required items to the engine author as fixes for #16 and turned the performance ideas into two follow-up branches, started at once and stacked on the engine branch: `perf-engine-block-buffer` (#17) for the engine author and `perf-step-threads` (#19) for a new agent. The two Opus reviews came in at 23:21 and 01:32; their findings are in the review table. The author pushed all fixes by 02:09, timed the fixed head against the previous one (no regression) and measured the production-like 512x512 case at 16 threads at 12.6 s against 101.2 s for upstream. #16 was merged at 02:22 with seven green checks, three of them on macOS.

### 11. The repository goes public (about 01:30 to 01:56)

By about 01:30 the private repository had used $11.54 of the $18 of GitHub Actions included in the owner's plan, about two thirds after one day of work. The orchestrator opened #20 to cut the number of CI runs and audited every branch, the whole history, the text of all pull requests and the repository secrets for anything private. At 01:40 the owner decided to make the repository public. Older commits keep the author address they were made with; commits from 2 December on use the owner's current address. Public repositories run on GitHub's standard hosted runners at no cost, so #20 was closed unmerged and #21 (merged at 01:56) runs the three macOS jobs on every pull request. Their first run on `main`'s content passed all seven checks, so `main` built and passed its tests on macOS ARM.

### 12. Third wave (23:06 to 06:48)

- `perf-fft-rows-columns` (#18, opened at 23:35, merged at 03:05) computes the FFTs of planes of 2^16 points or more as blocked one-dimensional transforms, rows then columns, with serial FFTW plans shared out over the threads. The result does not depend on the thread count by construction; smaller grids keep upstream's plan. FFT time per step at 16 threads went from 2.51 to 0.52 ms at 512x128 and from 72.9 to 10.2 ms at 1000x1000. On one thread the transforms got slightly slower, which is the first case in the section on decisions below. The method is described in [../design/fft.md](../design/fft.md).
- `perf-step-threads` (#19, opened at 00:48, merged at 04:49) put the remaining serial parts of the step on threads: jump fields, displacement update, normalisation, and concurrent top and bottom transforms. Results stayed bitwise identical to `main` at 1, 4 and 16 threads, and the whole step at 256x64 on 16 threads went from 2.1 to 0.95 ms.
- `perf-engine-block-buffer` (#17, opened as a draft at 23:06, merged at 06:48) buffers the samples of the current block mode after mode, lays out the partial sums by lane and reads each tile in three passes instead of five; a block length of 16 was best by measurement. Results stayed bitwise identical to `main`. Against `main`'s first official run, the 256x64 asperity case at 1 thread went from 4.26 to 3.44 s. Its memory cost is the second case in the section on decisions.
- `docs-technical` (#22, opened at 04:53, merged at 04:59) wrote the technical documents listed at the top. The orchestrator read the opening of the engine document and looked at two diagrams before merging; there was no separate review.

### 13. The two official harness verdicts (03:46 and 07:51)

Right after the engine merge, at 02:24, the orchestrator started the first official harness run of `main` at `de76b0e` (engine, law threads, FFT planning; without #17, #18 and #19), standard tier, compared at 03:46 with the committed upstream baseline (same machine, different session). The medians gave 8.5x to 10.3x at 1 thread and 4.5x to 9.8x at 16 threads. Every compared field and observable was within tolerance, the worst being 1.31e-12 in the velocities of `rate_state_2d` against a tolerance of 1e-9. The summary still printed "correctness: FAIL". The upstream baseline has field dumps at 2, 4 and 8 threads as well, the run of `main` dumped only at 1 and 16 threads, and `compare.py` counts every comparison it cannot make as a failure, as the review of #14 had asked. The line was an artefact of the run settings, and the next official run dumped fields at every thread count. Some repetitions of this first run were also disturbed by an agent (see "What went wrong" below), which made a few 16-thread numbers pessimistic.

The second official run, compared at 07:51, timed `main` at `1381ccb`, which adds #18, #19 and #17, with field dumps at every thread count. Correctness passed for every case at every thread count. Its speedups are the interim results below.

### 14. The shared threading rule (#23, merged at 09:45)

`perf-step-threads-2` (#23, opened at 05:00) took up the follow-ups from the review of #19. It gives the law and the model one rule for when a point loop goes to threads, puts the copy of the spectrum after the blocked FFT on threads, and threads the viscoelastic law from 512 points; with sleeping threads it also asks for a minimum number of points per thread. Results stayed bitwise identical to `main`. Its author measured the 2D cases at 16 threads and found that 10x there would need the step restructured (the last case in the section on decisions). The review at 09:20 found no bug. After the fixes the installed header `src/point_threads.hh` keeps only the threshold type, the helpers moved to an internal header, the dead law helpers are gone, and the thresholds and the environment variables they read are documented. #23 was merged at 09:45 with seven green checks, identical to `main` at 1 and 4 threads with spinning threads and at 4 with sleeping threads.

### 15. The maintainers' answers

The maintainers answered the owner's questions on the morning of 2 December; the answers go into [../questions-for-maintainers.md](../questions-for-maintainers.md) in the final pass. Frictionless contact when overlap is prevented without a contact law is the intended behaviour, which closes the question from #7. Differences of about 1e-12 relative with identical verification outputs are accepted. Production runs are 3D, on power-of-two grids of 4096x4096 (larger if they could), with at least 20000 steps, and use the rate-and-state and slip-weakening laws. Their cluster's nodes have two Intel Ice Lake sockets with AVX-512; a job takes one node with 16, 32 or 64 threads and at most 7 GB of memory per core.

This changed the plan in three ways. The production code path on their cluster is the AVX-512 clone of the sweep, which had never run, because the benchmark machine has one socket and AVX2. Thread counts above 16 and placement on two sockets had never been measured. And memory decides how many cores a job must request: by the orchestrator's estimate upstream needs about 375 GB at 4096x4096 and therefore 64 cores, and the fork's estimated 273 GB still needs more than 40, so 64 in practice; fitting in 32 cores (224 GB) would take another 18%. At 09:36 the orchestrator started two agents: `bench-production-cases` adds the programs the maintainers named as representative to the harness as 2D cases and 3D analogues, with a job script for their cluster and a memory projection to 4096x4096, and `test-avx512-many-threads` runs the AVX-512 clone under an emulator, compares it with the AVX2 clone and tests 24 to 72 threads. No machine in the project's cloud quota has AVX-512 or two sockets, so the orchestrator asked the owner how to test on such hardware.

### 16. Still open at the time of writing

- #24 (`perf-engine-2d`, a draft opened at 08:05) skips the convolutions of an input that has been exactly zero for the whole run, such as u3 in `bimaterial_2d` and u2 in `rate_state_2d`. Its description explains why the skipped sums are bitwise the same as the computed ones. Its measurements are still running.
- The final official run on a quiet benchmark machine, standard and large tiers, after #24 if it merges. A preliminary large-tier run of `1381ccb`, the first of the fork on that tier, started on the morning of 2 December while agents still shared the machine, so its timings will be indicative only.
- The two agents started from the maintainers' answers (section 15).

## How decisions were made when numbers and goals conflicted

The owner's goals put correctness, compatibility and readability next to speed, and the stop rule said to go past 10x only with changes that cost no readability. Four times a measurement set two goals against each other.

- Results independent of the thread count, for a little one-thread time (#18). The review measured the blocked transforms on one thread, in pairs of runs, at 2.5% (plus or minus 0.7%) slower than FFTW's 2D plan at 512x128, 0.9% at 1024x1024 and 1.3% at 1000x1000: 0.1 to 0.3% of the wall time. The goal said never slower. The orchestrator accepted the loss and had it documented, because results that do not depend on the thread count came first and the change won or tied at 2 to 16 threads everywhere (at 1000x1000 on 16 sleeping threads, 77% less FFT time and 28% less wall time).
- Memory for speed (#17). The block buffer adds a flat 4.7% to the engine's memory: 4.32 against 4.11 GB at 512x512, and by estimate 273 against 260 GB at 4096x4096, where upstream needs about 375 GB. The goal allowed speed to win within reason, the fork stays far below upstream, and the buffer took the 256x64 asperity case at one thread from 4.26 to 3.44 s, so it stayed. The review then found `viscoelastic_2d` about 3% slower than `main` at 4 and 16 threads, because with few modes copying the buffer costs more than it saves. The rule since then: an engine with fewer than 4097 modes keeps no block buffer. In five interleaved runs the 2D cases then ran at 1.00 to 1.11 times the speed of `main`, except `rate_state_2d` at 16 threads, at 0.98.
- Reproducible results over faster transforms (#15). FFTW's measured planning would have made the transforms 15 to 40% faster, but its plans vary from run to run, and so would the results; it is not the default. The same pull request made a non-power-of-two grid slower than `main` (640x160 at 16 threads: 4.7 against 3.3 ms per step for the FFTs) so that results would not depend on the thread count; #18 later brought that grid's FFT time from 5.46 to 0.94 ms.
- Stopping the 2D cases at 16 threads (#23). A 2D step takes 70 to 230 µs over a few hundred modes, so the few microseconds of each parallel region and the serial in-block pushes of the engine weigh as much as the work, and 72 to 80% of the CPU samples at 16 threads were idle threads. The author of #23 and its reviewer, working separately, both concluded that 10x there needs the whole step restructured into about one parallel region (a new entry point; the reviewer estimated a gain of 20 to 30%). The 2D goal was to get faster and never slower, which the 2D cases meet, and the stop rule allows going further only at no cost in readability. The orchestrator stopped there; [../benchmarks.md](../benchmarks.md#the-2d-cases-at-16-threads) explains the finding. #24 still works on the 2D cases at one thread, with a change that keeps the code structure.

## Results

<!-- FINAL-RESULTS:process -->
Interim, 2 December 2026. The full results are in [../benchmarks.md](../benchmarks.md). At the time of writing the latest verdict was the second official harness run (`main` at `1381ccb`, standard tier, compared with the committed upstream baseline from the same machine in a different session). Both headline 3D cases, the 256x64 asperity case and the 256x256 rough-surface case, were at or above 10x at every thread count measured. The other 3D cases were between 9.35x and 16.8x, and the 2D cases between 4.6x and 9.7x, below 10x at every thread count. Correctness passed for every case at every thread count; the largest field difference was 1.31e-12 of the field maximum (velocities of `rate_state_2d`), against a tolerance of 1e-9. These numbers will be replaced by those of the final run on a quiet machine.
<!-- /FINAL-RESULTS:process -->

## Safeguards

The life of one change, from brief to merge ([HTML version](../diagrams/life-of-a-change.html)):

![Life of one change: brief, implementation in a worktree, byte comparison and timing, pull request, CI, independent review, fixes, merge](../diagrams/life-of-a-change.svg)

- One worktree per agent. Every implementation agent worked in its own git worktree on its own branch, with a file scope named in its brief. Agents that had to touch a file outside their scope had to keep the edit minimal and say so in the pull request (#5 did this for four lines of an example).
- One handbook for all agents. Every agent read the same rules before starting: do not change `.verified` files, test sources or the meaning of a public method; keep diffs reviewable; run what you changed; report numbers with the command that produced them and say what you did not verify. The handbook grew during the project, each time after something went wrong: machine rules after the overload, the fork hazard and `timeout` in front of locked jobs after the hang of #10, the no-stall rule after the engine agent stopped, the harness rule once the harness was merged, and the public-repository rule.
- Byte-for-byte comparison with upstream. A script on the Linux machines runs every C++ test program of an upstream reference build and of the branch, and compares stdout and every written file, restart files included. For the first wave the rule was that it must print `IDENTICAL`. For the engine, roundoff-level differences are expected; the council's rule is that all `.verified` tests must still pass unchanged, and if one ever fails at the sixth digit, the cause has to be traced to a threshold crossing and the decision goes to the maintainers. The changes after the engine (#17, #18, #19, #23) were again bitwise identical to `main` on every test program; #18 changes the bits of the transform itself on four wide grids, by at most 3e-16.
- The benchmark harness. From 23:57 on 1 December every speed and correctness claim had to come from `benchmarks/run.py` and `benchmarks/compare.py`, which compare full-precision field dumps with upstream's (at most 1e-9 of the field maximum and 1e-10 in relative L2) and refuse to compare runs from different machines or builds.
- Timing on a dedicated machine. Timing runs went through an exclusive lock on the 16-core machine, so no two runs overlapped, as long as every agent used the lock (it did not always; see below). Correctness verdicts come from x86 Linux, because results on ARM differ at roundoff level.
- Independent review. Each agent pull request was reviewed by a fresh Opus agent that got the pull request and the brief and was not given the author's reasoning or conversation. Reviewers wrote their own differential drivers and fuzzers in addition to running the author's tests (see below). The engine also had a second council. The journal records no separate review for the orchestrator's own pull requests #1, #3, #8, #20 and #21, for the documentation pull requests #11 and #22 (the orchestrator read them before merging), or for #10 (tests only, 24 mutations caught).
- Liveness checks. After the engine agent stopped unnoticed, the orchestrator checked at intervals that every running agent was still working.
- CI on every pull request: GCC with OpenMP at 1 and 4 threads with the Python tests, clang without OpenMP with `-Wall -Wextra`, and ASan with UBSan; since 2 December also Apple clang without OpenMP, Apple clang with Homebrew libomp and Homebrew GCC with OpenMP, all on macOS ARM.
- Mutation checks. Authors and reviewers broke the code on purpose to show that a test can fail: #4 changed the kernel expression and both bitwise tests failed at the first entry; #5 injected four failures that upstream's harness passed; #10 ran 24 mutations of the dumper code and each was caught; the review of #4 repeated the mutation check; the first reviewer of #16 made 9 mutations of the engine and all were caught; #13 added a pure virtual function to `Dumper` and to `ContactLaw` and checked that the guards fail.
- Findings are fixed before merge. A finding went back to the author, or the orchestrator fixed it on the branch when it was small. Follow-ups that did not block a merge became their own pull requests (#8 from the review of #5, #10 from the review of #9, #23 from the review of #19).

## What the reviews found

Almost every review found something concrete. "Orchestrator" in the last column means the orchestrator pushed the fix to the author's branch.

| Pull request | Finding | What happened |
|---|---|---|
| Engine design | Lag 0 missing from the convolution; restart replay would read overwritten history; 32-bit offset overflow; shared output buffer between sides | Fixed in design version 2 before any engine code was written |
| #2 CI | Upstream's test harness could not fail in several ways: `diff.sh` ignored the program's exit status, a test without a reference file never ran, the Python test scripts always exited 0. OpenMP flags reached only `src/`. The CI concurrency group would cancel runs on `main`, the sanitizer report directory was created too late, macOS runs were costly | Orchestrator fixed the workflow; the harness problems became #5 |
| #4 kernel table | No wrong value, race or memory error, and the bitwise tests were confirmed by mutation. But the table committed all its memory up front, a cut-off of `UINT_MAX` (produced by an unsigned wrap upstream) would wrap a 32-bit size, `getFunctor` allowed mutation after filling, the header was installed as public, and the row layout used a `std::map` | Author: pages are now committed when first written (an 8 GB table went from 4.19 s and 7.6 GB to 0.024 s and 21 MB to construct), the `UINT_MAX` cut-off is rejected, `getFunctor` is const, the header is private, the layout for 4096x4096 went from 2.61 s to 0.78 s |
| #5 harness | Nothing blocking; follow-ups: `find_dependency(OpenMP COMPONENTS CXX)`, remove duplicated pytest steps, add an Apple clang with libomp CI entry | #8 |
| #6 spatial fields | Fine to merge; the reviewer's differential test of the staged API was bit-identical on 4 grids at 2 thread counts | Orchestrator added two guards: the new FFT accessor errors out before initialisation, and the jump-field storage checks all three arrays before reuse |
| #7 interface laws | The reviewer's 51-case differential driver found one path where results differed: with overlap prevention and no contact law, upstream reads an uninitialised strength (about 1e-323 in upstream, about 5e-310 in the pull request). Upstream's examples take this path: `single_asp_3d.cc` and six of the `005_friction` examples call `preventSurfaceOverlapping(nullptr)` | Orchestrator set the strength to 0 there (frictionless contact, documented) and added the same null check to the viscoelastic law, where upstream would crash. Whether frictionless contact is the intended behaviour is a question for the maintainers. The CI agent's clang warnings in #2 had already flagged the same line |
| #9 dumpers | Fine to merge; the reviewer fuzzed the new formatter against `ostringstream` with 300 million values on GCC 13, 50 million on GCC 15 and 10 million on Apple clang, with 0 differences | Orchestrator added a guard against a single entry larger than the buffer and a `static_assert`; the missing committed tests became #10 |
| #10 dumper tests | The orchestrator ran the whole `unit_tests` binary in one process and it hung: the tests fork a child per test, and GCC's OpenMP runtime deadlocks in a child forked after the parent has run a parallel region | Author: the children now re-execute the test binary instead of forking it. The handbook gained a rule about forking after OpenMP and about putting `timeout` in front of locked jobs |
| #12 law threads | No race; the reviewer's 12-case driver matched `main` at 1, 2, 4 and 16 threads. But the rate-and-state law was 2.4 to 4.5% slower on one thread (an out-of-line template instantiation), and the cohesive law 45 to 50% slower on two threads for 8000 to 16000 points (the cost of waking threads). The test could pass without OpenMP without testing anything, a `critical` section guarded the Newton diagnostics, and lines in `compatibility.md` were missing | Author: helpers inline (one thread back to `main`'s time); threads only from 4 threads and 4096 points for the cohesive and viscoelastic laws, and for rate and state from 256 elements (1024 on 2 or 3 threads); never slower than `main` within about 2% noise |
| #13 compatibility guards | The snapshots regenerate byte-identical from upstream and the guards catch the intended breaks. But a new pure virtual function in a class users subclass slipped through, the default-argument test silently disappeared without libclang, and removing a private override gave a false alarm | Author fixed all 10 items and repeated the reviewer's experiments: a new pure virtual function on `Dumper` or `ContactLaw` now fails, removing the private `initK` passes |
| #14 benchmark harness | The measurement chain was sound (a rerun came within 1 to 2% of the committed baseline). But `compare.py` passed when the candidate lacked rows of the baseline and when both runs were NaN, its default tolerances were 2 to 4 orders of magnitude above roundoff, and it did not check that two result sets were comparable | Author fixed all 10 items: failure on missing rows, NaN and mismatched sessions; tolerances 1e-9 of the field maximum, 1e-10 in relative L2 and 1e-9 for observables; a CPU check; 5 repetitions at 16 threads; a cached upstream build in CI; a case with output |
| #15 FFT threads and flags | The small-grid rule was good: it removed `main`'s difference between 1 and 16 threads in `test_asperity_restart` (9 files on `main`, 0 on the branch). But threaded plans changed bits (up to 1.5e-15) and were slower on large non-power-of-two grids (1000x1000 at 16 threads: 125 ms against 62 ms on `main` and 86 ms with serial plans); calling `initFFT` twice corrupted the heap; a copied profile shared the FFT state | Author: threads only on power-of-two 3D grids of 512x512 or more; a test that results do not depend on the thread count at 300x100, 640x160, 1000x1000 and 96000x1; `initFFT` twice fixed; copies get no FFT state |
| #16 engine, Opus A | No defect. Engine against the legacy manager and a `long double` sum over 3000 pushes and more than 100 history lengths: 5.7e-16 (legacy 3.9e-16). End to end on the harness cases the largest field difference was 1.3e-12 (`rate_state_2d`), crack ids identical, no threshold flip; restart bitwise equal in all upstream and fork combinations; 9 mutations caught. Must fix: an entry in `compatibility.md`. Note: results depend on the x86 instruction set level at roundoff level | Author added the entry; the instruction-set dependence is documented as a known limit |
| #16 engine, Opus B | No race (ThreadSanitizer with Archer), bitwise identical at 1, 2, 3, 4, 7, 8 and 16 threads. Must fix: a serial per-push partition array that would cost 82 ms per push at 4096x4096, and lines in `compatibility.md`. Later: clang 18 vectorised the sweep badly (19% slower than GCC), the baseline clone without AVX2 was 22% slower, the sweep symbol was visible, a macro sat in an installed header | Author: per-push split removed, sweep symbol internal, macro out of the installed header; clang's slower sweep is documented as a known limit |
| #16 engine, council | Sol: kernel-fill request wraps 32-bit `UInt` near 4.29e9 pushes (reproducer: restart file with count 4294967281 and history length 1 reads uninitialised `K[0]`); document the 2D-to-3D precondition; three readability fixes. Neon: no bug; harden restart reading, clearer names and comments. Both: thread the rest of the step, buffer the samples of a block, fewer sweep passes | Author: 64-bit kernel-fill request with a regression test, restart reading hardened, precondition documented, a multi-tile replay test, renames. The performance items became #17 and #19 |
| #17 block buffer | Bitwise identical to `main` everywhere tested: test outputs at 1, 4 and 16 threads, clang, a build without clones, 164 harness dump files, a side-by-side driver with 108 history lengths, 3000 pushes and 329 restart points in both directions. Must fix: `viscoelastic_2d` about 3% slower than `main` at 4 and 16 threads; a stale header. The reviewer also reported a regression on `main` (below) | Author: engines with fewer than 4097 modes keep no block buffer; header updated |
| #18 row and column FFTs | Correct against FFTW's 2D transform on 23 sizes (bitwise except 4 wide grids, at most 3.0e-16); alignment rules held on 546000 intercepted transform calls with misaligned storage; independent of the thread count; ThreadSanitizer clean; all plans released. One thread: FFT 2.5% (plus or minus 0.7%) slower at 512x128 | Orchestrator accepted the one-thread cost (see the decisions above). Author: merge of `main` (conflict in `compatibility.md`), a README entry, moved-from state, `libfftw3_omp` no longer linked, readability |
| #19 step threads | Fine to merge: identical to `main` at 1, 2, 3, 4, 7 and 16 threads, ThreadSanitizer clean, no slower point (a 2.3% gap for `rate_state_2d` at 4 threads was judged placement noise: same code path, equal instruction counts). Follow-ups: the serial spectrum copy after the blocked FFT (15 to 26% of the main thread at 16 threads), one threshold rule for law and model, one point-split helper, a dead `omp single` branch, the ThreadSanitizer crash with `target_clones` | Merged; the follow-ups became #23 |
| #23 shared threading rule | No bug: identical to `main` at 1, 2, 3, 4, 7 and 16 threads with spinning threads and at 4 and 16 with sleeping threads, ThreadSanitizer clean under both, no slower cell. The benchmark machine's shared-job wrapper sets the sleeping policy, so the author's own runs had tested only half of the rule; the reviewer ran the other half (`rate_state_2d` at 16 threads: 1.35 against 1.62 s spinning, 2.62 against 5.21 s sleeping, rule against the other choice). Must fix: document the thresholds and the environment variables read. Also: internal namespace for the helpers, two dead methods, tolerant parsing of the environment, a broader ThreadSanitizer check | Author: thresholds and environment variables documented, helpers in an internal header, dead methods removed; merged at 09:45 |

Three times the orchestrator's own account was wrong and had to be corrected, and in the last two it had already told the owner.

- Lag 0. The first version of the engine design left out the newest sample of every convolution; both members of the design council found it (section 5).
- Jump-field addresses. The orchestrator took over the statement of #6 that upstream moved the jump-field arrays to new memory every step and that #6 kept them in place, which would have made NumPy views of those fields safe for the first time. The audit for #13 found that upstream already kept them in place: `CrackProfile` has no implicit move assignment, so the assignment copies into the existing storage. #6 changed only internal temporaries. The correction is in [../compatibility.md](../compatibility.md). The same audit corrected a smaller claim about #9: `dump()` with an unknown name still stops the program, now with an error message instead of a segmentation fault.
- A restart regression on `main` that was not one. The reviewer of #17 found that the cross-version restart check failed for the case `cohesive_2d_to_3d` on `main` since #16, and the orchestrator reported it as a regression of the engine. It was a bug in the compatibility driver: its rule that a case name ending in `_3d` means a 3D model made the paused run a 3D model, so a 3D restart file was fed to the 2D import. Upstream silently accepted that wrong file; the fork's new size check, added after the council's review, rejected it. After the driver was fixed, upstream against the fork passed all 63 checks at a tolerance of 1e-12.

Two sources disagree on one number. The review of #4 estimated the temporary memory of the `std::map` row layout at about 0.5 GB for a 4096x4096 grid; the author then measured 160 MB of peak growth both before and after the change. Another estimate was also corrected by measurement: the full-run profile suggested about 2.25 s of kernel pre-integration at 1 thread, and the isolated measurement in #4 found 1.25 s.

## What went wrong and how it was handled

- The dev machine was oversubscribed. Several agents ran multi-threaded tests on the 4-core dev machine at once, the load reached 40, and 4-thread test runs took about an hour. The project's quota left only 4 GB of RAM, so a bigger dev machine was not possible. The orchestrator set `OMP_WAIT_POLICY=passive` on the dev machine, opened the benchmark machine to builds and correctness runs through a shared lock, gave timing runs priority through an exclusive lock, and limited each job on the dev machine to two cores. Around 16:08 the opposite problem appeared: shared jobs waited about 15 minutes behind timing runs while the dev machine sat idle, so builds moved back to the dev machine whenever its load was below 3.
- The comparison script could never print `IDENTICAL`. Every test writes a `Simulation_Summary.cra` that records the git commit of the build, so a branch always differed from upstream there. The author of #5 noticed; the orchestrator changed the script on both machines to ignore that block and the date line, and asked agents with earlier runs to rerun.
- A git remote typo. When the orchestrator added the dev machine as a git remote, zsh read the `:c` after the address variable as a modifier, and the remote URL came out malformed. It was fixed with `git remote set-url`, and the handbook's addendum restated the remote.
- A hung run held the machine lock. The orchestrator's own check of #10 hung (the fork problem above) while holding the shared lock on the benchmark machine for about 5 minutes, blocking other agents until it was killed. Since then every locked job has a `timeout` in front.
- The pull request tools mistook the host. The T3 Code pull request tools detected the repository as GitLab because of the `upstream` remote pointing at gitlab.com. Removing that remote did not fix them, so all pull request work used the `gh` command line.
- A commit message broke the build. Upstream's `get_release_info.sh` pastes the commit message into a C++ string without escaping, so the CI agent's commit message with double quotes produced code that did not compile. #3 escapes the quotes; until it was merged, agents were told not to use quotes in commit messages.
- The engine agent stopped for about 3.5 hours. Its turn ended at about 18:46 while it waited on a monitor, and nobody noticed until shortly before 22:25, although the orchestrator had read the branch's measurement files at 19:29. The restart, the no-stall rule and the liveness checks are described in section 8.
- Programs ran outside the lock wrappers. Twice on 1 December, at about 19:51 and 20:10, reviewers ran jobs on the benchmark machine without the wrappers, which may have disturbed repetitions of the harness agent's upstream runs of the 512x128 asperity case at 1 thread; the orchestrator told the harness agent. Between about 02:50 and 02:54 on 2 December the author of #19 ran two programs outside the wrappers during the first official run and spoiled some of its repetitions: one run of `rough_surface_3d` at 16 threads took 56.7 s, and the first repetitions of `bimaterial_2d` at 8 and 16 threads were disturbed. The official 16-thread time of `rough_surface_3d`, 23.0 s, is therefore pessimistic; the same agent measured 15.8 s for the same `main` in its own session. The orchestrator decided that the final official run has to be done on a quiet machine.
- The first official verdict printed "correctness: FAIL" although every comparison passed, because the run of `main` dumped fields at fewer thread counts than the upstream baseline (section 13).
- Merging the engine closed two pull requests. #17 and #19 were drafts stacked on the engine branch. When #16 was merged at 02:22 and its branch deleted, GitHub closed both. The orchestrator restored the branch, reopened both pull requests, changed their base to `main`, deleted the branch again and told both agents to merge `main`.
- ThreadSanitizer builds crashed at load. Since the engine's sweep became an internal symbol, the instrumented ifunc resolver of `target_clones` runs before ThreadSanitizer is set up. The author of #19 found it. Until #23 such builds needed `-DCRACKLET_HAVE_TARGET_CLONES=OFF`; since #23 they turn the clones off by themselves.
- GitHub Actions minutes ran low. The private repository had used about two thirds of the included Actions allowance after one day. The owner made the repository public on 2 December (section 11), after which hosted runners cost nothing and the macOS jobs run on every pull request.

## What it cost so far

<!-- FINAL-COST -->
Machine time: two virtual machines in OVHcloud's GRA11 region, created at 11:09 and 11:39 on 1 December and still running at the time of writing. At the hourly list prices recorded in the journal they had cost about $12.25 at 10:00 UTC on 2 December, against a budget of $175, and they add about $0.54 per hour while both run. The journal recorded about $4 at 19:29 on 1 December.

GitHub Actions: while the repository was private, CI used $11.54 of the $18 of Actions included in the owner's plan (reading at about 01:30 on 2 December), so nothing was billed. Since the repository became public at 01:40 on 2 December, runs on standard hosted runners are free.

Model usage was recorded only as the subscription's weekly readout, as a share of the weekly limit for all models: 44% at about 11:10 on 1 December (34% for Fable), 49% at 16:09 (39% for Fable), 51% at 19:29, 62% at 04:28 on 2 December and 66% at 05:48. The week ended at about 70% when the limit reset at 08:00 UTC on 2 December, and the readout showed 0% at 08:32. GPT-6.2 and Gemini 4 were used for one ideation report each from Astra and Neon, one design council review each from Astra and Neon, and one implementation council review each from Sol and Neon. Details are in [ledger.md](ledger.md).
<!-- /FINAL-COST -->

The final cost, the machine hours when both machines are deleted and the final usage reading will replace the block above.
