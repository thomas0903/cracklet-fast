# Changing cracklet-fast safely

How to build, test, compare and time a change to this fork, and the rules that keep its results and its speed. It links to the pages that hold the details instead of repeating them. [docs/architecture.md](docs/architecture.md) says where things are in the code. Contributions to upstream cRacklet go through its GitLab project, as the [README](README.md#contributing) says.

## Build

```sh
cmake -S . -B ../build -DCRACKLET_TESTS=ON -DCRACKLET_MULTI_THREADED=ON
cmake --build ../build -j4
```

A new build directory configured without `CMAKE_BUILD_TYPE` builds Release (`-O3 -DNDEBUG -DAKANTU_NDEBUG`, plus `-fno-math-errno` with GCC and Clang). With Apple clang, OpenMP needs Homebrew's libomp: add `-DOpenMP_ROOT=$(brew --prefix libomp)`.

| Option | Default | What it does |
|---|---|---|
| `CRACKLET_TESTS` | `OFF` | The upstream test programs, the unit tests (`ENABLE_UNIT_TESTS`, needs CMake 3.18 and GoogleTest, installed or downloaded once) and the compatibility guards (`CRACKLET_COMPATIBILITY_GUARDS`) |
| `CRACKLET_MULTI_THREADED` | `OFF` | OpenMP. Turn it on for simulations |
| `CRACKLET_PYTHON_INTERFACE` | `OFF` | The Python module and its tests (they need numpy and pytest) |
| `CRACKLET_BENCHMARKS` | `OFF` | The benchmark cases of `benchmarks/cases/` |
| `CRACKLET_OPTIMIZE_FOR_HOST_CPU` | `OFF` | `-march=native` (x86-64) or `-mcpu=native` (ARM). The binaries may not run on another CPU, and results differ at roundoff level from the default build |
| `CRACKLET_SWEEP_VERSIONS` | `ON` | The convolution sweep is built for baseline x86-64 and for AVX2 with FMA, and the library picks one at load time. `OFF` builds the baseline version only, which gives the same bits on every x86-64 machine and is slower on AVX2 machines |
| `CRACKLET_SINGLE_PRECISION_HISTORY` | `OFF` | The convolution history (rings and block buffer) is stored as `float`, which needs about 0.58 of the memory of a 3D run. Results differ from the default build by up to about 1e-6 of the field scale, and homogeneous slip-weakening runs may flag broken points as in contact (crack state 3); restart files keep their format. With the option off nothing is compiled differently. With it on, `ctest` reports five upstream test programs as failed (seven with `CRACKLET_SWEEP_VERSIONS=OFF`): they print six digits, the last one changes, and their `.verified` files stay as they are. Its unit tests run in both builds; CI builds it once per pull request ([docs/design/convolution-engine.md](docs/design/convolution-engine.md#single-precision-history)) |

The README's sections on building describe the flags and these options in more detail. CI's configurations are in the header of [`.github/workflows/ci.yml`](.github/workflows/ci.yml).

## Run the tests

From the build directory:

```sh
ctest -j4 --output-on-failure
```

The tests have no ctest labels; select them by name. The upstream test programs are called `test_*` (they compare their output with a `.verified` file through `cmake/diff.sh`, which also fails on a non-zero exit status), the unit tests `Suite.Test` (for example `ctest -R '^ModalConvolutionEngine\.'`), and the compatibility guards `compat_*` (`ctest -R '^compat_'`). [tests/compat/README.md](tests/compat/README.md) says what each guard checks and what to do when one fails; never regenerate their snapshots from this tree, since they describe upstream. Run the tests at one and at several threads (`OMP_NUM_THREADS=1`, then `4`): the threaded paths only run above size thresholds that the thread tests are built around.

The Python tests run in ctest as `test_pybind_2d`, `test_pybind_3d` and `test_rate_and_state_bindings` (`ctest -R 'pybind|bindings'`). By hand, from the build directory:

```sh
cd tests/python_interface
. ../../cRacklet_environement.sh
python3 -m pytest test_rate_and_state_bindings.py -k "not nonfinite_state_guard"
```

`test_nonfinite_state_guard_aborts` aborts a child Python on purpose. On macOS that opens a crash report window, hence the `-k` above on a desktop machine.

CI runs twelve checks on every pull request that touches code: GCC Release with OpenMP and Python at one and at four threads (the whole suite, a smoke benchmark with a correctness comparison against upstream, and once the installed package); clang without OpenMP with `-Wall -Wextra`; four shards of GCC with AddressSanitizer, UBSan and the standard library's assertions (`-D_GLIBCXX_ASSERTIONS`); Apple clang without and with OpenMP and Homebrew GCC on macOS ARM; and builds with the runner's GCC and with GCC 11 run under Intel SDE as a Haswell and as an Ice Lake server CPU, which must give the same bits (`tools/check_instruction_sets.sh`). A pull request that changes only Markdown files and files under `docs/` (outside `docs/figures/`) runs no job and shows no checks.

## Show that a change gives the same bits

A refactor, a cleanup or a speed-up that keeps the order of operations must give the same bytes as `main`. Build `main` and the branch with the same compiler and flags on the same machine, then:

1. Every C++ test program, at one and at four threads ([tools/README.md](tools/README.md)):

   ```sh
   tools/compare_test_outputs.sh ../build-main ../build-branch 1
   tools/compare_test_outputs.sh ../build-main ../build-branch 4
   ```

   The last line must be `IDENTICAL`.
2. A change to anything in the time step: the field dumps of the benchmark standard tier, at the lowest and highest thread count, byte for byte (both builds configured with `-DCRACKLET_BENCHMARKS=ON`):

   ```sh
   python3 benchmarks/run.py --build ../build-main --out ../res-main --tier standard --threads 1,16 --dump-threads minmax --reps 1 --reps-top 1
   python3 benchmarks/run.py --build ../build-branch --out ../res-branch --tier standard --threads 1,16 --dump-threads minmax --reps 1 --reps-top 1
   diff -rq ../res-main/dumps ../res-branch/dumps
   ```

   `diff` must print nothing.
3. A change to a hot function (the sweep, `pushMode`, `completeLane`, the traction assembly, a point loop): compare its machine code. Compile the translation unit from both trees with the same command and diff the disassembly of the named functions, with addresses stripped (`objdump -d --no-show-raw-insn` on Linux, `otool -tV` on macOS). On x86-64 compare both versions of `modalConvolutionSweep`. Identical instructions need no timing; different ones do.

Results differ at roundoff level between compilers, between x86-64 and ARM, and between the two versions of the sweep, so only builds from the same machine and compiler can be compared bit for bit.

## Time a change

[benchmarks/README.md](benchmarks/README.md) describes the cases, the tiers, `run.py` and `compare.py`. To time a branch against `main`: build both the same way, on a machine with nothing else running, and alternate the two builds round by round so that drift of the machine hits both alike. `--resume` with a higher `--reps` adds a repetition to an existing result directory:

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

On the benchmark machine of this project (a 16-core cloud VM), whole runs vary by about 2% between repetitions, so a difference below that is noise; repeat before concluding. On a shared machine wall time cannot settle a question of 1%. Instruction counts can: count user-space instructions of one case at the full and at half the number of steps, and the difference is the cost of the second half of the steps without the set-up:

```sh
cd ../build-branch/benchmarks/cases
OMP_NUM_THREADS=1 perf stat -e instructions:u -x, ./bench_asperity_3d --nx 128 --nz 32 --steps 400 --out /tmp/run400
OMP_NUM_THREADS=1 perf stat -e instructions:u -x, ./bench_asperity_3d --nx 128 --nz 32 --steps 200 --out /tmp/run200
```

Do the same for `main` and compare the two differences. Counting needs `kernel.perf_event_paranoid` at 2 or less (or root). Fewer instructions is not the same as less time, since memory traffic decides much of a step, but the count does not move with the load of the machine.

## Rules that protect the results and the speed

- C++17, no intrinsics, no `-ffast-math`, no new mandatory dependency. The sweep vectorises through `#pragma omp simd` and plain loops ([docs/design/convolution-engine.md](docs/design/convolution-engine.md#vectorisation-without-intrinsics)).
- A refactor gives the same bits as `main` (see above). A bug fix changes results only where the bug did, and its pull request says where.
- No time step gets slower and no run uses more memory. If a cleaner version of hot code costs time, the hot code stays and gets a better comment.
- The public C++ API, the Python module, the output file formats and the restart files stay as they are, in both directions. Do not remove or change a public method; the `compat_*` guards fail when one goes. Every difference from upstream that a user can observe goes into [docs/compatibility.md](docs/compatibility.md).
- Results never depend on the number of threads: each value is computed by one thread with the same operations whatever the team. New threaded code opens its region without `num_threads` and follows [docs/design/threading.md](docs/design/threading.md).
- Do not change the `.verified` reference files of the tests.

## Conventions

The convention of the surrounding file wins over anything below.

- Comments say why, in plain present-tense sentences, and are true for the code as it is. No pull request numbers and no tables of measurements in code: one sentence with the number that decides, and a pointer to the design note that holds the rest (for example `docs/design/threading.md#measured-point-loops`).
- Names follow upstream: methods in camelCase, members and locals in snake_case, counts with `nb_` in new code, enumerators inside classes with a leading underscore (`_h11`, `_top_displacements`).
- Helpers of the library go into an anonymous namespace in the `.cc`, or into `cRacklet::internal` in a header named `*_internal.hh` that is not in `CRACKLET_LIBRARY_PUBLIC_HDRS`. Nothing new goes into an installed header unless a public signature needs it.
- No reformatting of lines a change does not otherwise touch, and no renames across files: the maintainers read the diff against upstream. Upstream files keep their tabs and spacing, and upstream code is changed only for a real bug or a clear hazard, in a small commit of its own.
- Tests: one GoogleTest file per component in `tests/unit/`, `TEST` names that read as sentences. Do not rename existing tests: `tools/check_instruction_sets.sh` filters on their names.

## A new built-in formulation or contact law

A law, formulation or contact law of a user's type always runs on one thread, in upstream's order. A built-in one can take the threaded path, where each thread updates its own block of points. The contract is the comment above `CohesiveLaw::updateInterfaceConditions` in `src/cohesive_law.cc`: what a formulation implements (`updateStrengthAndIdCrack`, and `updateInterfaceStrength` through `updateCohesivePoints` to avoid a virtual call per point), what code on the threaded path may read and write (only the fields of its own point), and what each hook sees on the serial path. To put a new built-in type on the threaded path, add it to the `typeid` list of `CohesiveLaw::canUpdatePointsConcurrently` (formulations) or `CohesiveLaw::hasBuiltInContactLaw` (contact laws); otherwise every law that uses it runs on one thread, silently. Then extend `tests/unit/test_interface_law_threads.cc` so that the new type runs on threads and is compared bit for bit with one thread. `src/contact_law.hh` documents what a contact law sees and when it is called.

## Where the documentation lives

| What | Where |
|---|---|
| Usage, build options, upstream's documentation | [README.md](README.md); `doc/` is upstream's Sphinx and Doxygen tree, which does not describe the classes this fork added |
| The fork's documentation, in reading order | [docs/README.md](docs/README.md) |
| How the code is organised | [docs/architecture.md](docs/architecture.md) |
| Why a part is built the way it is, with the measurements | [docs/design/](docs/design/) |
| Every difference from upstream a user can observe | [docs/compatibility.md](docs/compatibility.md) |
| What each merged pull request changed | [docs/optimisations.md](docs/optimisations.md) |
| Upstream bugs, fixed or not | [docs/upstream-bugs.md](docs/upstream-bugs.md) |
| Open questions for the maintainers | [docs/questions-for-maintainers.md](docs/questions-for-maintainers.md) |
| What could still be improved, with estimates and verdicts | [docs/further-improvements.md](docs/further-improvements.md) |
| Benchmarks: results and method; mechanics | [docs/benchmarks.md](docs/benchmarks.md); [benchmarks/README.md](benchmarks/README.md) |
| The tools and the compatibility guards | [tools/README.md](tools/README.md), [tests/compat/README.md](tests/compat/README.md) |

A change that adds a user-visible difference updates `docs/compatibility.md` in the same pull request; a change of design updates its design note.
