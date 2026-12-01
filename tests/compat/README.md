# Compatibility guards

These tests fail when a change breaks compatibility with upstream cRacklet at
commit 64520a3cec59c8c3db0bd5d5636395d969005c71. They run with the rest of the
test suite (`ctest -R compat`) and take a few seconds. `docs/compatibility.md`
describes what is compatible today and what differs.

| test | checks |
|---|---|
| `compat_api_surface` | Compiles `api_surface_probe.cc`. It names every public and protected member, free function, enumerator, typedef and macro of the upstream headers with its exact upstream signature, overrides every virtual function with `override`, calls every constructor and calls every function with its defaulted arguments left out. |
| `compat_api_defaults` | Dumps the current headers with libclang and compares the dump with `upstream_cpp_api.txt`. This also catches what the probe cannot see: changed default values, a virtual function made non-virtual, a changed access level, a changed macro value. Registered only when Python can `import clang.cindex` (`pip install libclang`, or the `python3-clang` package). |
| `compat_downstream_user_compiles` | Builds `downstream_user.cc`, a program written against the upstream API: a user `ContactLaw`, formulations that override the per-point method `updateStrengthAndIdCrack`, a user `KernelFunctor`, a user `Computer`, a `Dumper` and an `InterfaceLaw` subclass. |
| `compat_downstream_user_runs` | Runs it and checks that cRacklet calls each overridden method. |
| `compat_python_surface` | Imports the built Python module and compares every class, method signature (argument names, types and defaults as pybind11 prints them), property and enum value with `upstream_python_api.txt`. Registered with `CRACKLET_PYTHON_INTERFACE=ON`. |
| `compat_known_break_single_asp_3d` | Upstream's `examples/003_3d_asperity/single_asp_3d.cc`, unchanged, no longer compiles in an OpenMP build (see `docs/compatibility.md`). The test passes while the compiler reports that error and fails once the file compiles again, so the entry in the documentation gets updated. Registered with `CRACKLET_MULTI_THREADED=ON`. |

Additions to the API never fail these tests. Spelling differences do not
either: the probe compares types as the compiler sees them, the dump compares
canonical types without standard library details, and the Python check
normalizes the differences between pybind11 2.11 and 3.

## When a test fails

Read the failing entry: each check in `api_surface_probe.cc` carries the
upstream declaration in a comment, and the other tests print the upstream
entry next to what the current tree offers. Then either restore the upstream
signature (add an overload or keep a forwarding function), or, if the break is
intended and agreed with the upstream maintainers, record it in
`docs/compatibility.md`. Do not regenerate the snapshots from the current tree:
they describe upstream.

## How the snapshots were made

The snapshots are generated from upstream, never from this tree:

```sh
git worktree add /tmp/upstream 64520a3cec59c8c3db0bd5d5636395d969005c71
pip install libclang
python3 tools/compat/cpp_api.py dump /tmp/upstream \
    --source-label "upstream cRacklet 64520a3cec59c8c3db0bd5d5636395d969005c71" \
    -o tests/compat/upstream_cpp_api.txt
python3 tools/compat/cpp_api.py probe tests/compat/upstream_cpp_api.txt \
    -o tests/compat/api_surface_probe.cc

# upstream build with -DCRACKLET_PYTHON_INTERFACE=ON (pybind11 2.11.1)
PYTHONPATH=<upstream build>/python/cracklet \
    python3 tools/compat/python_api.py dump -o tests/compat/upstream_python_api.txt
```

`upstream_cpp_api.txt` was made on Linux (libclang 18, libstdc++); a dump made
on macOS (Apple libclang, libc++) is identical. `upstream_single_asp_3d.cc` is
a byte-for-byte copy of the upstream file.

## Tools that need an upstream build

These are not part of ctest because they need a build of upstream next to
the build under test. They live in `tools/compat/`:

- `cross_restart.py --upstream A --fork B --work DIR`: pauses small 2D and 3D
  simulations (cohesive with contact, 2D into 3D, viscoelastic, rate and
  state) with each build, continues each set of restart files with each build,
  and compares restart files, fields and every dumper output file. Bitwise by
  default; `--tolerance` and `--history-tolerance` allow roundoff differences.
- `run_examples.sh A B SECONDS DIR [python]`: runs every example of two builds
  and compares the outputs of the runs that finish.
- `check_installed_package.sh BUILD DIR`: installs a build and builds a
  downstream `find_package(cRacklet)` project against the install tree and
  the build tree. CI runs it on every pull request.
- `cpp_api.py diff OLD NEW` and `python_api.py diff OLD NEW`: compare two dumps,
  additions included.
- `cpp_api.py sizes SNAPSHOT`: a program that prints the size of every class,
  to compare the ABI of two builds.
- `python_buffers.py`: how NumPy views of registered fields behave across time
  steps.
