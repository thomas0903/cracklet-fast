#!/usr/bin/env python3
"""Check run.py: CPU affinity of the cases, and failed runs across a resume.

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
"""

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

RUN_PY = Path(__file__).resolve().parent / "run.py"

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
    env = dict(os.environ, OMP_PROC_BIND="close", OMP_PLACES="cores")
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


def check_resume_in_scratch():
    with tempfile.TemporaryDirectory() as tmp:
        return check_resume(Path(tmp))


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    failures = 0
    for name, check in (("affinity", lambda: check_affinity(sys.argv[1])),
                        ("resume", check_resume_in_scratch)):
        problem = check()
        failures += problem is not None
        print(f"selftest_run: {name} {'ok' if problem is None else 'FAIL, ' + problem}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
