# Changing cracklet-fast safely

How to build, test, compare and time a change to this fork, and the rules that keep its results and speed. Contributions to upstream cRacklet go through its GitLab project ([README](README.md#contributing)).

## Build

```sh
cmake -S . -B ../build -DCRACKLET_TESTS=ON -DCRACKLET_MULTI_THREADED=ON
cmake --build ../build -j4
```

A new build directory without `CMAKE_BUILD_TYPE` builds Release (`-O3 -DNDEBUG -DAKANTU_NDEBUG`, and `-fno-math-errno` with GCC and Clang). Apple clang needs `-DOpenMP_ROOT=$(brew --prefix libomp)` for OpenMP.

| Option | Default | What it does |
|---|---|---|
| `CRACKLET_MULTI_THREADED` | `OFF` | OpenMP. Turn it on for simulations |
| `CRACKLET_TESTS` | `OFF` | Upstream test programs, unit tests (`ENABLE_UNIT_TESTS`: CMake 3.18, GoogleTest installed or downloaded once), compatibility guards (`CRACKLET_COMPATIBILITY_GUARDS`) |
| `CRACKLET_PYTHON_INTERFACE` | `OFF` | Python module and tests (numpy, pytest) |
| `CRACKLET_EXAMPLES` | `ON` | Examples, each directory behind its own switch, off by default |
| `CRACKLET_BENCHMARKS` | `OFF` | Benchmark cases of `benchmarks/cases/` |
| `CRACKLET_SINGLE_PRECISION_HISTORY` | `OFF` | Convolution history stored as `float`. Five upstream test programs then fail: they print six digits and the last one changes |
| `CRACKLET_HAVE_TARGET_CLONES` | probed | Sweep built for baseline x86-64 and for AVX2 with FMA; `OFF` builds the baseline only |

For users: [docs/changes.md](docs/changes.md#build). CI's configurations: the header of [`.github/workflows/ci.yml`](.github/workflows/ci.yml).

## Run the tests

From the build directory:

```sh
ctest -j4 --output-on-failure
```

Upstream's test programs, `test_*`, compare their output with a `.verified` file through `cmake/diff.sh`, which also fails on a non-zero exit status. Unit tests are `Suite.Test` (`ctest -R '^ModalConvolutionEngine\.'`), compatibility guards `compat_*` ([tests/compat/README.md](tests/compat/README.md)); their snapshots describe upstream, so never regenerate them here. Run them with `OMP_NUM_THREADS=1` and `4`: threaded paths run only above size thresholds.

With the Python interface the bindings run in ctest too. By hand on a desktop, skip the test that aborts a child Python on purpose (on macOS it opens a crash report window):

```sh
cd tests/python_interface && . ../../cRacklet_environement.sh
python3 -m pytest test_rate_and_state_bindings.py -k "not nonfinite_state_guard"
```

CI runs eleven checks on a pull request that touches code: GCC with OpenMP and Python at one and at four threads, with a smoke benchmark compared with upstream; clang with `-Wall -Wextra`; four shards of GCC with AddressSanitizer and UBSan; three macOS ARM builds; and GCC under Intel SDE as an AVX2 and an AVX-512 CPU, which must give the same bits. Changes to Markdown and `docs/` outside `docs/figures/` alone run no job.

A ThreadSanitizer build needs `-DCRACKLET_HAVE_TARGET_CLONES=OFF` (the resolver that picks the sweep's version crashes under it), and gives no verdict unless the OpenMP runtime is built for it: with GCC's libgomp or Homebrew's libomp every fork, join and barrier shows as a race. The bitwise thread-count tests are the evidence of thread safety.

## Show that a change gives the same bits

A refactor, a cleanup or a speed-up that keeps the order of operations gives the same bytes as `main`. Build both with the same compiler and flags on the same machine, then:

1. Every C++ test program at one and at four threads ([tools/README.md](tools/README.md)); the last line must be `IDENTICAL`:

   ```sh
   tools/compare_test_outputs.sh ../build-main ../build-branch 1
   tools/compare_test_outputs.sh ../build-main ../build-branch 4
   ```

2. For anything in the time step, the field dumps of the benchmark standard tier, byte for byte (builds with `-DCRACKLET_BENCHMARKS=ON`); `diff` prints nothing:

   ```sh
   python3 benchmarks/run.py --build ../build-main --out ../res-main --tier standard --threads 1,16 --dump-threads minmax --reps 1 --reps-top 1
   python3 benchmarks/run.py --build ../build-branch --out ../res-branch --tier standard --threads 1,16 --dump-threads minmax --reps 1 --reps-top 1
   diff -rq ../res-main/dumps ../res-branch/dumps
   ```

3. For a hot function (the sweep, `pushMode`, `completeLane`, a point loop), diff the disassembly of both trees without addresses (`objdump -d --no-show-raw-insn`, `otool -tV` on macOS), on x86-64 for both versions of `modalConvolutionSweep`. Identical instructions need no timing. A new loop bound can stop the compiler pairing real and imaginary parts, so look even after a harmless edit.

Results differ at roundoff level between compilers, processors and sweep versions, so compare bit for bit only builds of one machine and compiler.

## Time a change

[benchmarks/README.md](benchmarks/README.md) describes the cases and scripts. On a machine with nothing else running, alternate the two builds round by round so that drift hits both (`--resume` with a higher `--reps` adds a repetition):

```sh
for r in 1 2 3 4 5; do
  resume=; [ "$r" -gt 1 ] && resume=--resume
  for b in main branch; do
    python3 benchmarks/run.py --build ../build-$b --out ../t-$b --tier standard --cases asperity_3d,rough_surface_3d \
      --threads 1,16 --reps $r --reps-top $r --dump-threads none --session s1 $resume
  done
done
python3 benchmarks/compare.py ../t-main ../t-branch --timing-only
```

On the project's 16-core cloud machine runs vary by about 2%. Wall time on a shared machine cannot settle 1%; instruction counts can. Count user-space instructions of one case at full and half the steps; the difference is the second half without set-up:

```sh
cd ../build-branch/benchmarks/cases
OMP_NUM_THREADS=1 perf stat -e instructions:u -x, ./bench_asperity_3d --nx 128 --nz 32 --steps 400 --out ../run400
OMP_NUM_THREADS=1 perf stat -e instructions:u -x, ./bench_asperity_3d --nx 128 --nz 32 --steps 200 --out ../run200
```

Do the same for `main` (needs `kernel.perf_event_paranoid` at 2 or less). Half a percent of time with unchanged instruction counts comes from the layout of the binary.

## Rules that protect the results and the speed

- C++17, no intrinsics, no `-ffast-math`, no new mandatory dependency.
- A refactor gives the same bits as `main`; a bug fix changes results only where the bug was, and says where.
- No step gets slower and no run uses more memory; if cleaner hot code costs time, it stays and gets a better comment.
- The C++ API, Python module, output formats and restart files stay as they are; a difference a user can observe goes into [docs/changes.md](docs/changes.md).
- Results never depend on the thread count: each value is computed by one thread with the same operations. New parallel regions take the full team ([docs/design.md](docs/design.md#threads)).
- `.verified` reference files do not change.

## Comments in the library

The library goes upstream, so its comments stand on their own.

- A comment says what a class, function or block does (one to three sentences) and the invariant a caller or later editor must keep.
- It may say why an unusual choice was made, in one or two sentences with at most one number, give the contract of an extension point, or name a function or file.
- It does not link to `docs/` or name the fork's bug and question numbers, and carries no measurements, timings or machine names.
- No history (pull request numbers, "before", "since") and no "upstream" as a reference point: name the function, format or condition.
- No derivation over about ten lines, no restatement of the code; class comments of new classes stay under about 30 lines, and installed headers describe use.

## Conventions

The convention of the surrounding file wins.

- Names follow upstream: camelCase methods, snake_case members and locals, `nb_` for counts.
- Helpers go into an anonymous namespace, or `cRacklet::internal` in a header outside `CRACKLET_LIBRARY_PUBLIC_HDRS` (as `src/point_threads.hh`).
- No reformatting of untouched lines, no renames across files: the maintainers read the diff against upstream. Upstream code changes only for a real bug or hazard, in its own commit.
- One GoogleTest file per component in `tests/unit/`; do not rename tests, `tools/check_instruction_sets.sh` filters on their names.
- A new built-in formulation or contact law runs on threads only once added to the `typeid` list of `CohesiveLaw::canUpdatePointsConcurrently` or `hasBuiltInContactLaw` (contract: the comment above `CohesiveLaw::updateInterfaceConditions`); extend `tests/unit/test_interface_law_threads.cc` for it.

## Reference state and pages

The tag `pre-slim` is the fork before its library and pages were cut down: compare against it to see what a dropped piece did, or read the old pages there. Start at [docs/README.md](docs/README.md); a change of behaviour or design updates its page in the same pull request.
