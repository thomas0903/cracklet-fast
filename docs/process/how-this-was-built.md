# How cracklet-fast was built

Status: 1 December 2026, 16:15 UTC. Ten pull requests are merged. The convolution engine, the benchmark harness, the threading and FFT work and the compatibility checks are still running, so this document has no speedup results yet. Sections that will change are marked "pending".

This document describes the process: who did what, in what order, with which checks, what went wrong and what it cost. It is written for three readers: the owner of the fork, the upstream cRacklet maintainers who want to judge how far to trust the result, and anyone who wants to run a project like this. The technical documentation (the convolution engine and the benchmark results) will be separate documents, listed in [../README.md](../README.md).

All times are UTC on 1 December 2026. Merge times come from GitHub. The orchestrator's working journal is the source for everything else; its entries between about 12:05 and 13:35 UTC were written with clock times that ran up to about 1.5 hours ahead, so times in that window are given as approximate, and where a commit or pull request gives the real time, that time is used.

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
| Owner | human | Set the goals and answered the questions, set a cloud budget of $175, corrected the choice of council model |
| Orchestrator | Claude Fable 5.2 in the T3 Code harness | Asked the questions, measured the baseline, ran the ideation and council rounds, wrote prototypes and the engine design, wrote every brief, managed the cloud machines, merged pull requests, fixed small review findings itself, kept the journal |
| Ideation | Fable 5.2, GPT-6.2 Astra, Gemini 4 Neon | One independent optimisation report each, from the same brief |
| Design council | GPT-6.2 Astra and Gemini 4 Neon, both at high effort | Reviewed the engine design before implementation |
| Implementation agents | Claude Opus 5.5 at high effort (one at medium) | 13 agents so far, each in its own git worktree on its own branch |
| Reviewers | Claude Opus 5.5 | Six independent reviews of agent pull requests, each by a fresh agent |
| CI | GitHub Actions | Four Linux jobs on every pull request, macOS weekly and on demand |
| Machines | Two OVHcloud virtual machines | A 4-core dev machine for builds and correctness runs, a 16-core benchmark machine for timing |

After the council round the owner said the council should use GPT-6.2 Sol rather than GPT-6.2 Astra. That applies to later councils; the review described below was done by Astra and Neon.

The 13 implementation agents, by branch: `ci-github-actions`, `benchmarks-harness`, `perf-spatial-fields`, `perf-interface-laws`, `perf-dumpers`, `perf-kernel-table`, `perf-convolution-engine`, `test-harness-hardening`, `perf-laws-threads`, `perf-fft-and-flags`, `test-dumpers` (the one at medium effort), `docs-process` (this documentation) and `compat-guards`. The orchestrator wrote three pull requests itself: the import of upstream (#1), the release-info quoting fix (#3) and the follow-ups from the review of #5 (#8).

```mermaid
flowchart LR
  owner([Owner]) -- goals, answers --> orch[Orchestrator<br/>Fable 5.2]
  orch -- brief --> idea[Ideation<br/>Fable 5.2, GPT-6.2 Astra, Gemini 4 Neon]
  idea -. reports .-> orch
  orch -- design --> council[Design council<br/>GPT-6.2 Astra, Gemini 4 Neon]
  council -. reviews .-> orch
  orch -- briefs --> impl[Implementation agents<br/>Opus 5.5, one worktree each]
  impl -- build, compare --> dev[(Dev machine<br/>4 vCPU)]
  impl -- timing --> bench[(Benchmark machine<br/>16 vCPU)]
  impl -- pull request --> gh[GitHub<br/>pull requests and CI]
  gh -- diff and brief --> rev[Reviewers<br/>Opus 5.5, fresh context]
  rev -. findings .-> orch
  orch -- merge --> gh
```

The same architecture as a drawn diagram ([HTML version](../diagrams/agent-architecture.html)):

![Agent architecture: the owner, the orchestrator, the ideation and council models, implementation agents, reviewers, GitHub and the two cloud machines](../diagrams/agent-architecture.svg)

## The phases in order

![Timeline of the phases on 1 December 2026, in UTC](../diagrams/process-timeline.svg)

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

The `perf-kernel-table` agent wrote `PreintegratedKernels`, the shared kernel table from the design. At 256x64 it keeps 2871 rows on the top side and 2836 on the bottom side out of 8255 modes, and every entry is bitwise equal to upstream's. Filling it for the whole run took 0.195 s at 1 thread and 0.037 s at 16, against 1.25 s for upstream's pre-integration inside `storeFields`; kernel memory for both sides went from 119.7 MB to 43.8 MB. Nothing uses the table until the engine is merged.

### 8. The convolution engine (pending)

The `perf-convolution-engine` agent started from version 2 of the design and the council's rulings; its first commit is from 12:32. At 16:08 the journal records it in its final measurements, waiting for slots on the benchmark machine. Its results, and whether it meets the 10x target, will be in `design/convolution-engine.md` and `benchmarks.md`.

### 9. Second wave (from 14:33, pending)

At 14:33 three more agents started: `perf-laws-threads` (parallel interface laws), `perf-fft-and-flags` (FFT threading and compiler flags) and `test-dumpers` (committed byte-for-byte tests for the dumper rewrite, #10, merged at 16:10). At 16:08 and 16:09 the orchestrator started this documentation and `compat-guards`, which audits the C++ and Python surface, adds snapshot tests and a cross-version restart check, and lists behaviour differences. The `benchmarks-harness` agent, running since before the first wave, is building the benchmark suite, including the production rough-surface case as a headline benchmark.

## Safeguards

The life of one change, from brief to merge ([HTML version](../diagrams/life-of-a-change.html)):

![Life of one change: brief, implementation in a worktree, byte comparison and timing, pull request, CI, independent review, fixes, merge](../diagrams/life-of-a-change.svg)

- One worktree per agent. Every implementation agent worked in its own git worktree on its own branch, with a file scope named in its brief. Agents that had to touch a file outside their scope had to keep the edit minimal and say so in the pull request (#5 did this for four lines of an example).
- One handbook for all agents. Every agent read the same rules before starting: do not change `.verified` files, test sources or the meaning of a public method; keep diffs reviewable; run what you changed; report numbers with the command that produced them and say what you did not verify.
- Byte-for-byte comparison with upstream. A script on the Linux machines runs every C++ test program of an upstream reference build and of the branch, and compares stdout and every written file, restart files included. For the first wave the rule was that it must print `IDENTICAL`. For the engine, roundoff-level differences are expected; the council's rule is that all `.verified` tests must still pass unchanged, and if one ever fails at the sixth digit, the cause has to be traced to a threshold crossing and the decision goes to the maintainers.
- Timing on a dedicated machine. Timing runs went through an exclusive lock on the 16-core machine, so no two runs overlapped. Correctness verdicts come from x86 Linux, because results on ARM differ at roundoff level.
- Independent review. Each agent pull request was reviewed by a fresh Opus agent that got the pull request and the brief and was not given the author's reasoning or conversation. Reviewers wrote their own differential drivers and fuzzers in addition to running the author's tests (see below). The journal records no separate review for the orchestrator's own pull requests #1, #3 and #8.
- CI on every pull request: GCC with OpenMP at 1 and 4 threads with the Python tests, clang without OpenMP with `-Wall -Wextra`, and ASan with UBSan. macOS runs weekly and on demand.
- Mutation checks. Authors and reviewers broke the code on purpose to show that a test can fail: #4 changed the kernel expression and both bitwise tests failed at the first entry; #5 injected four failures that upstream's harness passed; #10 ran 24 mutations of the dumper code and each was caught; the review of #4 repeated the mutation check.
- Findings are fixed before merge. A finding went back to the author, or the orchestrator fixed it on the branch when it was small. Follow-ups that did not block a merge became their own pull requests (#8 from the review of #5, #10 from the review of #9).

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

Two sources disagree on one number. The review of #4 estimated the temporary memory of the `std::map` row layout at about 0.5 GB for a 4096x4096 grid; the author then measured 160 MB of peak growth both before and after the change. Another estimate was also corrected by measurement: the full-run profile suggested about 2.25 s of kernel pre-integration at 1 thread, and the isolated measurement in #4 found 1.25 s.

## What went wrong and how it was handled

- The dev machine was oversubscribed. Several agents ran multi-threaded tests on the 4-core dev machine at once, the load reached 40, and 4-thread test runs took about an hour. The project's quota left only 4 GB of RAM, so a bigger dev machine was not possible. The orchestrator set `OMP_WAIT_POLICY=passive` on the dev machine, opened the benchmark machine to builds and correctness runs through a shared lock, gave timing runs priority through an exclusive lock, and limited each job on the dev machine to two cores. Around 16:08 the opposite problem appeared: shared jobs waited about 15 minutes behind timing runs while the dev machine sat idle, so builds moved back to the dev machine whenever its load was below 3.
- The comparison script could never print `IDENTICAL`. Every test writes a `Simulation_Summary.cra` that records the git commit of the build, so a branch always differed from upstream there. The author of #5 noticed; the orchestrator changed the script on both machines to ignore that block and the date line, and asked agents with earlier runs to rerun.
- A git remote typo. When the orchestrator added the dev machine as a git remote, zsh read the `:c` after the address variable as a modifier, and the remote URL came out malformed. It was fixed with `git remote set-url`, and the handbook's addendum restated the remote.
- A hung run held the machine lock. The orchestrator's own check of #10 hung (the fork problem above) while holding the shared lock on the benchmark machine for about 5 minutes, blocking other agents until it was killed. Since then every locked job has a `timeout` in front.
- The pull request tools mistook the host. The T3 Code pull request tools detected the repository as GitLab because of the `upstream` remote pointing at gitlab.com. Removing that remote did not fix them, so all pull request work used the `gh` command line.
- A commit message broke the build. Upstream's `get_release_info.sh` pastes the commit message into a C++ string without escaping, so the CI agent's commit message with double quotes produced code that did not compile. #3 escapes the quotes; until it was merged, agents were told not to use quotes in commit messages.

## What it cost so far

Machine time: two virtual machines in OVHcloud's GRA11 region, running since 11:09 and 11:39. At the hourly prices recorded in the journal they had cost about $2.69 at 16:15 UTC, against a budget of $175. CI ran on GitHub's hosted runners; the minutes used were not recorded. Model usage was recorded only as the weekly subscription reading: 44% of the weekly limit for all models and 34% for Fable at about 11:10, and 49% and 39% at 16:09. The calls to GPT-6.2 Astra and Gemini 4 Neon were one ideation report and one council review each. Details are in [ledger.md](ledger.md).

Pending: the final cost, the machine hours when both machines are deleted, and the final model usage.

## Still to come

- Engine results, benchmark results at every thread count and the comparison against the 10x target.
- The correctness evidence for the engine: full-field comparison with upstream over complete runs, thread-count invariance, restart in both directions between upstream and the fork.
- The final timeline and the questions for the maintainers (the first one is the frictionless-contact question from #7).
