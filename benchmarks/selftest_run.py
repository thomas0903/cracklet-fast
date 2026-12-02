#!/usr/bin/env python3
"""Check that run.py starts the cases with all the CPUs it was given.

usage: selftest_run.py BUILD_DIR

Runs one multi-threaded case through run.py with OMP_PROC_BIND=close and
OMP_PLACES=cores in run.py's own environment, as a job script that exports
the binding before calling run.py does. Loading an OpenMP runtime into the
run.py process in that environment pins it to one CPU, and every case it
starts afterwards inherits the mask: the threads then share one core and the
case uses about one CPU second per second of wall time. The test fails when
the case used less than 1.5 CPU seconds per wall second with up to 4 threads.
It is skipped on machines with fewer than 2 usable CPUs and where the CPU
affinity cannot be read (macOS).
"""

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    if not hasattr(os, "sched_getaffinity"):
        print("selftest_run: skipped, no CPU affinity on this platform")
        return 0
    cpus = len(os.sched_getaffinity(0))
    if cpus < 2:
        print("selftest_run: skipped, fewer than 2 usable CPUs")
        return 0
    threads = min(4, cpus)
    run_py = Path(__file__).resolve().parent / "run.py"
    env = dict(os.environ, OMP_PROC_BIND="close", OMP_PLACES="cores")
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "res"
        cmd = [sys.executable, str(run_py), "--build", sys.argv[1], "--out", str(out),
               "--cases", "mode2_slip_weakening_3d", "--grid", "128,128,300", "--threads", str(threads),
               "--reps", "1", "--reps-top", "1", "--dump-threads", "none", "--label", "selftest"]
        status = subprocess.run(cmd, env=env).returncode
        if status != 0:
            print(f"selftest_run: FAIL, run.py exited with {status}")
            return 1
        run = json.loads((out / "results.json").read_text())["runs"][0]
    ratio = (run["user_s"] + run["sys_s"]) / run["wall_s"]
    verdict = "ok" if ratio >= 1.5 else "FAIL"
    print(f"selftest_run: {verdict}, {threads} threads with OMP_PROC_BIND=close in run.py's environment: "
          f"{run['user_s'] + run['sys_s']:.2f} CPU s in {run['wall_s']:.2f} s wall, "
          f"{ratio:.2f} CPU s per wall s (needs at least 1.5)")
    return 0 if ratio >= 1.5 else 1


if __name__ == "__main__":
    sys.exit(main())
