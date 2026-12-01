# Ledger: machines and model usage

Status: 1 December 2026, 16:15 UTC. Both machines are still running, so the totals below are running totals at that time. The final totals will be added when the machines are deleted.

## Cloud machines

The budget the owner set for cloud machines is $175; the orchestrator has to ask before exceeding it. Prices are the hourly list prices recorded in the orchestrator's journal when each machine was created. The invoice may differ slightly because of billing granularity.

| Machine | Purpose | Flavour | Region | Price per hour | Created (UTC) | Deleted | Hours at status | Cost at status |
|---|---|---|---|---|---|---|---|---|
| cracklet-bench | Timing runs under an exclusive lock; from about 13:45 also builds and correctness runs under a shared lock | c3-32: 16 vCPU (AMD EPYC Milan), 32 GB (30 GB reported by the OS) | GRA11 | $0.4307 | 2026-12-01 11:09 | running | 5.10 | $2.20 |
| cracklet-dev | Builds and correctness runs, the byte-for-byte comparison with upstream; at most 2 cores per job after the overload at 13:35 | c3-8: 4 vCPU, 8 GB | GRA11 | $0.1078 | 2026-12-01 11:39 | running | 4.59 | $0.49 |
| Total | | | | $0.5385 | | | | $2.69 |

To update: hours = time since creation (or until deletion), cost = hours times price per hour. While both run, the total grows by about $0.54 per hour, or $12.92 per day.

No larger dev machine was possible: when the dev machine was overloaded, the project's quota left only 4 GB of RAM.

## GitHub Actions

CI runs on GitHub's hosted runners (2 CPUs per job on this private repository). Each pull request runs four Linux jobs; their times, measured when CI was set up in #2, are 5.1, 6.1 and 4.7 minutes with a warm cache (7.2, 8.2 and 8.2 cold) for the GCC 1-thread, GCC 4-thread and clang jobs, and 2.2 minutes for the sanitizer job. Pushes to `main` run the full sanitizer job (14.6 minutes). The macOS jobs run weekly and on demand only, because macOS minutes cost more. The total minutes used were not recorded.

## Model usage

The orchestrator recorded the subscription's weekly usage readout twice. Token counts were not recorded.

| Time (UTC) | Weekly limit used, all models | Weekly limit used, Fable |
|---|---|---|
| about 11:10 | 44% | 34% |
| 16:09 | 49% | 39% |

The weekly limit resets on 2 December 2026 at 19:00 Sydney time (08:00 UTC).

| Model | Role | Runs so far |
|---|---|---|
| Claude Fable 5.2 | Orchestrator (one session for the whole project), one of the three ideation reports | 1 orchestrator session, 1 ideation report |
| GPT-6.2 Astra | Ideation, design council | 1 ideation report, 1 council review |
| Gemini 4 Neon | Ideation, design council | 1 ideation report, 1 council review |
| Claude Opus 5.5, high effort | Implementation agents | 12 |
| Claude Opus 5.5, medium effort | Implementation agent (`test-dumpers`) | 1 |
| Claude Opus 5.5 | Independent reviewers | 6 reviews (#2, #4, #5, #6, #7, #9) |

The owner asked to keep GPT and Gemini to ideation and a few council calls, because their subscriptions are much smaller than the Claude one.

Pending: final usage readings, and the number of agents and reviews at the end of the project.
