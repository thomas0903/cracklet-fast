# The upstream series

The library changes of this fork are being prepared as small branches in this repository, one topic each, the first on upstream `64520a3` and each on the one before; stacked, they give the library of `main`. Nothing has been opened on the upstream project. The branches are cut after this documentation, so the table is a plan.

## The series

Planned; sizes are estimated lines added in `src/`. The stack follows the table's order; "Needs" names what a branch really requires.

| | Topic | Gives | Size | Needs |
|---:|---|---|---:|---|
| 1 | Test driver and build | Build and test-driver bug fixes, Release default | 100 | upstream |
| 2 | Small bug fixes | Library bug fixes, one commit each | 135 | 1 |
| 3 | Model and FFT lifetime | Safe destruction, profiles own their FFTs | 100 | 1 |
| 4 | No temporaries in the time step | Fewer passes over the fields | 145 | 3 |
| 5 | [Shared kernel table](design.md#the-shared-kernel-table) | Less memory | 310 | 4 |
| 6 | [Block convolution engine](design.md#the-convolution-engine) | The main gain | 950 | 5 |
| 7 | AVX2 sweep, large memory pages | Machine tuning | 60 | 6 |
| 8 | [Exactly-zero inputs](design.md#inputs-that-are-exactly-zero) | Rate and state, 2D | 100 | 7 |
| 9 | [Blocked FFTs](design.md#the-ffts) | Large grids on threads | 170 | 3 |
| 10 | [Threads](design.md#threads) in the step and the cohesive laws | Many threads | 250 | 8, 9 |
| 11 | Rate and state on threads, with its invariants | Many threads | 275 | 10 |
| 12 | [One engine](design.md#one-engine-for-identical-materials) | Half the memory with rate and state | 225 | 11 |
| 13 | Buffered dumpers | Faster output | 120 | 1 |
| 14 | [Single-precision history](design.md#single-precision-history) | An option | 35 | 12 |

So 2, 3 and 13 can be taken on upstream with branch 1 alone, and 9 with 3. The description of branch 6, the largest, gives a reading order: the class comment, `push`, `pushMode`, `sweepPastSamples`, `completeLane`, then restart.

Checks keep the series honest. The stack is linear. Its top equals the library of `main` (`git diff <last branch> main -- src cmake CMakeLists.txt python` is empty but for a short allowlist of fork-only lines), which a script in `tools/` will check. And `tools/compare_test_outputs.sh` between consecutive branches says `IDENTICAL`, except for the bug fixes, the engine (roundoff) and one engine (signs of exact zeros in a restart file); each branch passes the fork's CI.

## Description template

One screen per pull request:

```markdown
## <Topic in a few words>

<Two to four plain sentences: what the change does.>

Why: <the gain on the production cases, one number, or "fixes upstream bug N: <one line>">.

What a user sees: <one to three bullets, or "nothing">.

Results: <bitwise identical to the branch before | differ at roundoff level, at most X of a field's largest value | change only where the bug was: ...>.
Speed and memory: <one line; link to the fork's measurements>.

How to review:
- <file 1>: <what to look at first>
- The one new idea: <name>, explained in <link to the design.md section in the fork>.

Tests: <the tests that guard it and where they live>.
Depends on: <previous branch>.
Not in this pull request: <what a reviewer might expect and will find elsewhere>.
```

No fork pull request numbers and no tables in the text.

## What travels

With its branch: the library code and its comments, which stand on their own; README lines where behaviour or an option changes; the unit tests that prove the topic, trimmed to their core.

Stays in the fork: the benchmark harness, its results and the cluster script; the compatibility guards; CI; most unit tests; these pages and `CONTRIBUTING.md`.
