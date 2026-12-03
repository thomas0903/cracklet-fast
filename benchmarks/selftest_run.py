#!/usr/bin/env python3
"""Check run.py: CPU affinity of the cases, failed runs across a resume, the
record of the compiler flags and of the libcRacklet the cases load.

usage: selftest_run.py BUILD_DIR

Affinity: runs one multi-threaded case through run.py with
OMP_PROC_BIND=close and OMP_PLACES=cores in run.py's own environment, as a
job script that exports the binding before calling run.py does. Loading an
OpenMP runtime into the run.py process in that environment pins it to one
CPU, and every case it starts afterwards inherits the mask: the threads then
share one core and the case uses about one CPU second per second of wall
time. The check fails when the case used less than 1.5 CPU seconds per wall
second with up to 4 threads. It is skipped on machines with fewer than 2
usable CPUs and where the CPU affinity cannot be read (macOS).

Resume: runs a fake case that fails its field dump and its second
repetition, then resumes the result directory. The resume must run the
failed dump and repetition again and keep the failed runs on record: the
summary row counts the failure, and run.py exits 1 after the resume too.
Then a resume of the same directory with another tier must be refused
before any run. These checks need no build and run everywhere.

Flags: writes CMake caches of a cRacklet build (whose
CMAKE_CXX_FLAGS_RELEASE keeps CMake's default while CRACKLET_CXX_FLAGS_RELEASE
records the flags its targets use), of an upstream build (which has only the
former) and of the cases built standalone against the cRacklet build, and
checks the flags run.py records for each. Needs no build.

Library: asks run.py which libcRacklet the case binaries of BUILD_DIR load,
with the environment pointing at a byte-identical copy of the build's
library (which counts as the same) and at a copy with one byte more (which
must be reported as overridden) through LD_LIBRARY_PATH, LD_PRELOAD and an
empty LD_LIBRARY_PATH entry, which the loader reads as the working directory.
Linux only; skipped when the cases link cRacklet statically.
"""

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

RUN_PY = Path(__file__).resolve().parent / "run.py"
sys.path.insert(0, str(RUN_PY.parent))
import run  # noqa: E402

# Stands in for bench_asperity_3d. Counts its calls in $FAKE_CASE_CALLS and
# exits 3 on the calls listed in $FAKE_CASE_FAIL.
FAKE_CASE = """#!{python}
import os, sys
path = os.environ["FAKE_CASE_CALLS"]
calls = (int(open(path).read()) if os.path.exists(path) else 0) + 1
open(path, "w").write(str(calls))
sys.exit(3 if str(calls) in os.environ["FAKE_CASE_FAIL"].split(",") else 0)
"""


def check_affinity(build):
    """None when the case got all its CPUs (or the check does not apply here), else what is wrong."""
    if not hasattr(os, "sched_getaffinity"):
        print("selftest_run: affinity skipped, no CPU affinity on this platform")
        return None
    cpus = len(os.sched_getaffinity(0))
    if cpus < 2:
        print("selftest_run: affinity skipped, fewer than 2 usable CPUs")
        return None
    threads = min(4, cpus)
    # Idle threads that sleep lower the CPU seconds per wall second this check
    # measures, the more so on a loaded machine, so the case gets threads that
    # spin. libgomp ignores OMP_WAIT_POLICY=active while GOMP_SPINCOUNT=0 is set.
    env = dict(os.environ, OMP_PROC_BIND="close", OMP_PLACES="cores", OMP_WAIT_POLICY="active")
    env.pop("GOMP_SPINCOUNT", None)
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "res"
        cmd = [sys.executable, str(RUN_PY), "--build", build, "--out", str(out),
               "--cases", "mode2_slip_weakening_3d", "--grid", "128,128,300", "--threads", str(threads),
               "--reps", "1", "--reps-top", "1", "--dump-threads", "none", "--label", "selftest"]
        status = subprocess.run(cmd, env=env).returncode
        if status != 0:
            return f"run.py exited with {status}"
        run = json.loads((out / "results.json").read_text())["runs"][0]
    cpu_s = run["user_s"] + run["sys_s"]
    ratio = cpu_s / run["wall_s"]
    print(f"selftest_run: affinity, {threads} threads with OMP_PROC_BIND=close in run.py's environment: "
          f"{cpu_s:.2f} CPU s in {run['wall_s']:.2f} s wall, {ratio:.2f} CPU s per wall s (needs at least 1.5)")
    return None if ratio >= 1.5 else f"{ratio:.2f} CPU s per wall s"


def check_resume(tmp):
    """None when a resume reruns failed runs and keeps them on record, and refuses
    another tier, else what is wrong."""
    build, out, calls = tmp / "build", tmp / "res", tmp / "calls"
    build.mkdir()
    case = build / "bench_asperity_3d"
    case.write_text(FAKE_CASE.format(python=sys.executable))
    case.chmod(0o755)
    # Call 1 is the dump run, calls 2 to 4 are repetitions 0 to 2.
    env = dict(os.environ, FAKE_CASE_CALLS=str(calls), FAKE_CASE_FAIL="1,3")
    common = ["--build", str(build), "--out", str(out), "--cases", "asperity_3d", "--threads", "1"]
    custom = ["--grid", "8,8,10", "--reps", "3", "--reps-top", "3", "--dump-threads", "1"]

    def run(*options):
        return subprocess.run([sys.executable, str(RUN_PY), *common, *options], env=env,
                              stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)

    if run(*custom).returncode != 1:
        return "the first session did not exit 1 with two failed runs"
    status = run(*custom, "--resume").returncode
    results = json.loads((out / "results.json").read_text())
    nb_calls = int(calls.read_text())
    other_tier = run("--tier", "smoke", "--resume")
    failed_runs = sum(r["returncode"] != 0 for r in results["runs"])
    failed_dumps = sum(d["returncode"] != 0 for d in results["dumps"])
    summary = results["summary"][0]
    problems = []
    if nb_calls != 6:
        problems.append(f"{nb_calls} case calls, expected 6 (the resume runs the failed dump and repetition once)")
    if (len(results["runs"]), failed_runs, len(results["dumps"]), failed_dumps) != (4, 1, 2, 1):
        problems.append(f"{len(results['runs'])} runs with {failed_runs} failed and {len(results['dumps'])} "
                        f"dumps with {failed_dumps} failed on record, expected 4 with 1 and 2 with 1")
    if summary["failed"] != 1:
        problems.append(f"summary says failed {summary['failed']}, expected 1")
    if status != 1:
        problems.append(f"the resume exited {status}, expected 1 (failures stay on record)")
    if other_tier.returncode == 0 or "refusing to resume" not in other_tier.stderr or int(calls.read_text()) != 6:
        problems.append(f"a resume with another tier was not refused before any run: {other_tier.stderr.strip()}")
    print(f"selftest_run: resume, {nb_calls} case calls, {len(results['runs'])} runs ({failed_runs} failed), "
          f"{len(results['dumps'])} dumps ({failed_dumps} failed), summary failed {summary['failed']}, "
          f"exit {status} after the resume; another tier: exit {other_tier.returncode}")
    return "; ".join(problems) or None


def check_flags(tmp):
    """None when run.py records the flags the library and the cases were compiled with, else what is wrong."""
    def cache(directory, entries):
        directory.mkdir(parents=True)
        (directory / "CMakeCache.txt").write_text("".join(f"{k}:STRING={v}\n" for k, v in entries.items()))
        (directory / "cases").mkdir()
        return directory / "cases"
    fork_flags = "-O3 -DNDEBUG -DAKANTU_NDEBUG -fno-math-errno"
    fork = {"CMAKE_BUILD_TYPE": "Release", "CMAKE_CXX_FLAGS": "-Wall",
            "CMAKE_CXX_FLAGS_RELEASE": "-O3 -DNDEBUG", "CRACKLET_CXX_FLAGS_RELEASE": fork_flags}
    upstream = {"CMAKE_BUILD_TYPE": "Release", "CMAKE_CXX_FLAGS_RELEASE": "-O3 -DNDEBUG -DAKANTU_NDEBUG"}
    standalone = {"CMAKE_BUILD_TYPE": "Release", "CMAKE_CXX_FLAGS_RELEASE": "-O3 -DNDEBUG",
                  "cRacklet_DIR": str(tmp / "fork")}
    expected = {
        "fork, cases in the tree": (cache(tmp / "fork", fork), "-Wall " + fork_flags, "-Wall " + fork_flags),
        "upstream": (cache(tmp / "upstream", upstream), upstream["CMAKE_CXX_FLAGS_RELEASE"],
                     upstream["CMAKE_CXX_FLAGS_RELEASE"]),
        "cases standalone against the fork": (cache(tmp / "standalone", standalone), "-Wall " + fork_flags,
                                              "-O3 -DNDEBUG"),
    }
    problems = []
    for name, (case_dir, library, cases) in expected.items():
        info = run.build_info(case_dir)
        if (info["cxx_flags"], info["benchmark_cxx_flags"]) != (library, cases):
            problems.append(f"{name}: library '{info['cxx_flags']}', cases '{info['benchmark_cxx_flags']}'")
    print(f"selftest_run: flags, {len(expected)} builds, {len(problems)} wrong")
    return "; ".join(problems) or None


def check_flags_in_scratch():
    with tempfile.TemporaryDirectory() as tmp:
        return check_flags(Path(tmp))


def check_library(build):
    """None when run.py tells a library from the environment from the build's own, else what is wrong."""
    if not sys.platform.startswith("linux"):
        print("selftest_run: library skipped, ldd is Linux only")
        return None
    case_dir = run.locate_cases(Path(build).resolve())
    executable = case_dir / "bench_asperity_3d"
    clean = {k: v for k, v in os.environ.items() if k not in ("LD_LIBRARY_PATH", "LD_PRELOAD")}
    m = re.search(r"libcRacklet\S*\s+=>\s+(/\S+)", run.command_output(["ldd", str(executable)], env=clean) or "")
    if m is None:
        print("selftest_run: library skipped, the cases do not load a shared libcRacklet")
        return None
    own = Path(os.path.realpath(m.group(1)))
    expected_sha256 = run.cracklet_library(executable, case_dir, clean)["sha256"]
    problems = []
    with tempfile.TemporaryDirectory() as tmp:
        same, other = Path(tmp) / "same", Path(tmp) / "other"
        for d in (same, other):
            d.mkdir()
            shutil.copy(own, d / own.name)
        with open(other / own.name, "ab") as f:
            f.write(b"\0")
        checks = [
            ("own run path", clean, case_dir, False, True),
            ("identical copy in LD_LIBRARY_PATH", dict(clean, LD_LIBRARY_PATH=str(same)), case_dir, False, True),
            ("identical copy in LD_PRELOAD", dict(clean, LD_PRELOAD=str(same / own.name)), case_dir, False, True),
            ("other library in LD_LIBRARY_PATH", dict(clean, LD_LIBRARY_PATH=str(other)), case_dir, True, False),
            ("other library in LD_PRELOAD", dict(clean, LD_PRELOAD=str(other / own.name)), case_dir, True, False),
            ("other library in the working directory, empty LD_LIBRARY_PATH entry",
             dict(clean, LD_LIBRARY_PATH=":"), other, True, False),
        ]
        for name, env, cwd, overridden, same_contents in checks:
            record = run.cracklet_library(executable, cwd, env)
            if (record is None or record["overridden_by_environment"] != overridden
                    or (record["sha256"] == expected_sha256) != same_contents):
                problems.append(f"{name}: {record}")
    print(f"selftest_run: library, {len(checks)} environments, {len(problems)} wrong")
    return "; ".join(problems) or None


def check_resume_in_scratch():
    with tempfile.TemporaryDirectory() as tmp:
        return check_resume(Path(tmp))


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    failures = 0
    for name, check in (("affinity", lambda: check_affinity(sys.argv[1])),
                        ("resume", check_resume_in_scratch),
                        ("flags", check_flags_in_scratch),
                        ("library", lambda: check_library(sys.argv[1]))):
        problem = check()
        failures += problem is not None
        print(f"selftest_run: {name} {'ok' if problem is None else 'FAIL, ' + problem}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
