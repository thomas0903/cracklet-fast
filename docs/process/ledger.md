# Ledger: machines and model usage

Status: 2 December 2026, 10:00 UTC. Both machines are still running, so the totals below are running totals at that time. The final totals will replace the blocks marked `FINAL-COST` when the machines are deleted.

## Cloud machines

The budget the owner set for cloud machines is $175; the orchestrator has to ask before exceeding it. Prices are the hourly list prices recorded in the orchestrator's journal when each machine was created. The invoice may differ slightly because of billing granularity.

<!-- FINAL-COST -->
| Machine | Purpose | Flavour | Region | Price per hour | Created (UTC) | Deleted | Hours at status | Cost at status |
|---|---|---|---|---|---|---|---|---|
| cracklet-bench | Timing runs under an exclusive lock; from about 13:45 on 1 December also builds and correctness runs under a shared lock | c3-32: 16 vCPU (AMD EPYC Milan), 32 GB (30 GB reported by the OS) | GRA11 | $0.4307 | 2026-12-01 11:09 | running | 22.85 | $9.84 |
| cracklet-dev | Builds and correctness runs, the byte-for-byte comparison with upstream; at most 2 cores per job after the overload at 13:35 on 1 December | c3-8: 4 vCPU, 8 GB | GRA11 | $0.1078 | 2026-12-01 11:39 | running | 22.34 | $2.41 |
| Total | | | | $0.5385 | | | | $12.25 |

Earlier readings of the total: $2.69 at 16:15 and about $4 at 19:29 on 1 December.
<!-- /FINAL-COST -->

To update: hours = time since creation (or until deletion), cost = hours times price per hour. While both run, the total grows by about $0.54 per hour, or $12.92 per day.

No larger dev machine was possible: when the dev machine was overloaded, the project's quota left only 4 GB of RAM.

## GitHub Actions

CI runs on GitHub's hosted runners. Each pull request runs four Linux jobs; their times, measured when CI was set up in #2, are 5.1, 6.1 and 4.7 minutes with a warm cache (7.2, 8.2 and 8.2 cold) for the GCC 1-thread, GCC 4-thread and clang jobs, and 2.2 minutes for the sanitizer job. Pushes to `main` run the full sanitizer job (14.6 minutes). Until 2 December the macOS jobs ran weekly and on demand only, because macOS minutes cost more on a private repository.

<!-- FINAL-COST -->
While the repository was private, CI used $11.54 of the $18 of Actions included in the owner's plan (reading at about 01:30 UTC on 2 December, about two thirds after one day of work), so nothing was billed. The repository has been public since about 01:40 UTC on 2 December. From then on runs on standard hosted runners cost nothing, and since #21 (merged at 01:56) the three macOS jobs run on every pull request and on pushes to `main`, seven jobs in all. The total minutes used were not recorded.
<!-- /FINAL-COST -->

## Model usage

The orchestrator recorded the subscription's weekly usage readout, as a share of the weekly limit. Token counts were not recorded.

<!-- FINAL-COST -->
| Time (UTC) | Weekly limit used, all models | Weekly limit used, Fable |
|---|---|---|
| 1 December, about 11:10 | 44% | 34% |
| 1 December, 16:09 | 49% | 39% |
| 1 December, 19:29 | 51% | not recorded |
| 2 December, 04:28 | 62% | not recorded |
| 2 December, 05:48 | 66% | not recorded |
| 2 December, before 08:00 | about 70% (end of the week) | not recorded |
| 2 December, 08:32 | 0% (after the reset) | not recorded |

The weekly limit reset on 2 December 2026 at 19:00 Sydney time (08:00 UTC), with about 70% of it used.

| Model | Role | Runs so far |
|---|---|---|
| Claude Fable 5.2 | Orchestrator (one session for the whole project), one of the three ideation reports | 1 orchestrator session, 1 ideation report |
| GPT-6.2 Astra | Ideation, design council | 1 ideation report, 1 council review |
| GPT-6.2 Sol | Implementation council | 1 council review (#16) |
| Gemini 4 Neon | Ideation, design council, implementation council | 1 ideation report, 2 council reviews |
| Claude Opus 5.5, high effort where recorded | Implementation and documentation agents | 21 branches or tasks by about 17 to 19 agents; the engine agent was restarted once |
| Claude Opus 5.5, medium effort | Implementation agent (`test-dumpers`) | 1 |
| Claude Opus 5.5 | Independent reviewers | 16 reviews (#2, #4, #5, #6, #7, #9, #12, #13, #14, #15, #16 twice, #17, #18, #19, #23) |
<!-- /FINAL-COST -->

The owner asked to keep GPT and Gemini to ideation and a few council calls, because their subscriptions are much smaller than the Claude one.
