# The upstream series

The library changes of this fork are planned as about fourteen pull requests, one topic each (the largest, the convolution engine, is about 950 lines), prepared as branches in this repository, stacked on upstream `64520a3` to give the library of `main`. Nothing has been opened on the upstream project.

## The series

Sizes are estimated lines added in `src/`; the stack follows the table's order, and "Needs" names what a branch really requires. "On its own": what a branch brings with the ones it needs ([measurements](appendix/measurements.md)).

| | Topic | On its own | Size | Needs |
|---:|---|---|---:|---|
| 1 | Test driver and build | Bugs 9, 10, 12, 15 to 18, 34j, 34k, 50; Release default | 100 | upstream |
| 2 | Small bug fixes | Bugs 1, 25, 26, 31, 34d to 34i, 36, 40 | 135 | 1 |
| 3 | Model and FFT lifetime | Bugs 19, 34a, 38 | 100 | 1 |
| 4 | No temporaries in the time step | Fewer passes over the fields, little gain alone | 145 | 3 |
| 5 | [Shared kernel table](design.md#the-shared-kernel-table) | Bug 34c; with 6, the memory saving | 310 | 4 |
| 6 | [Block convolution engine](design.md#the-convolution-engine) | Most of the one-thread gain; bugs 23, 34b, 37 | 950 | 5 |
| 7 | AVX2 sweep, large memory pages | AVX2: 22% at one thread, 7 to 8% at 16; pages: 4 to 22% | 60 | 6 |
| 8 | [Exactly-zero inputs](design.md#inputs-that-are-exactly-zero) | Rate and state: two of five sums skipped | 100 | 7 |
| 9 | [Blocked FFTs](design.md#the-ffts) | Bug 21; 4096x4096 transforms 324 to 254 ms on 16 threads | 170 | 3 |
| 10 | [Threads](design.md#threads) in the step and the cohesive laws | Most of the gain from threads | 250 | 8, 9 |
| 11 | Rate and state on threads | Rate and state on many threads | 275 | 10 |
| 12 | [One engine](design.md#one-engine-for-identical-materials) | Rate and state: 0.54 of the memory, 0.72 to 0.89 of the step time | 225 | 11 |
| 13 | Buffered dumpers | Faster output, same bytes | 120 | 1 |
| 14 | [Single-precision history](design.md#single-precision-history) | An option: 0.58 of the memory | 35 | 12 |

So 2, 3 and 13 can be taken on upstream with branch 1 alone, and 9 with 3. These rounded estimates, made before the branches exist, add up to about 2980 of the 3104 lines the library adds.

Checks: the top of the stack equals the library of `main` (`git diff <last branch> main -- src cmake CMakeLists.txt python` is empty but for a short allowlist), `tools/compare_test_outputs.sh` between consecutive branches says `IDENTICAL` except after the bug fixes, the engine (roundoff) and one engine (zero signs in a restart file), and each branch passes the fork's CI. What upstream's own CI would need: [overview](README.md#what-maintaining-it-costs).

## Description template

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


## What travels

Each pull request carries the library code and its comments, which stand on their own, README lines where behaviour or an option changes, and the unit tests that prove its topic. The benchmark harness, the compatibility guards, the fork's CI and the remaining tests stay in the fork, with these pages and `CONTRIBUTING.md`.
