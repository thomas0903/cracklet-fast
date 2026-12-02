#!/usr/bin/env python3
"""Cross-version restart and output check between two cRacklet builds.

Given a build tree of upstream cRacklet (A) and one of the fork (B), this
script builds tools/compat/restart/restart_driver.cc against each, then for
every case:

  1. pauses the case with A and with B (pause-A, pause-B) and compares
     - the restart files written by A and B, file by file,
     - every file the dumpers wrote during the run,
     - every registered field at the pause;
  2. continues each set of restart files with each build (restart-A-A,
     restart-A-B, restart-B-A, restart-B-B: restart-X-Y continues the files
     of X with Y) and compares, against restart-A-A, every registered field
     after the extra steps and every file the dumpers wrote.

Without --tolerance every comparison is bitwise (byte for byte for files).
With --tolerance REL, numbers may differ by up to REL relative to the largest
magnitude of their field or file (max_rel of benchmarks/compare.py);
restart files of the convolution history (restart_U_<side>.cra) must stay
byte-identical unless --history-tolerance is given as well.

Ignored: the date and the "Sources information" block of
Simulation_Summary.cra (they differ between any two builds), as in
compare_test_outputs.sh.

Usage:
  tools/compat/cross_restart.py --upstream BUILD_A --fork BUILD_B --work DIR
        [--cases c1,c2,...] [--steps N] [--tolerance REL] [--history-tolerance REL]
        [--threads N] [--upstream-launcher CMD] [--fork-launcher CMD]

--upstream-launcher and --fork-launcher put a command in front of every run of
A or of B, for example an emulator: with the same build as A and B and
--fork-launcher "sde64 -icx --", the check compares the native instruction set
with the emulated one, restart files included, in both directions.

Exit status 0 if every comparison passed, 1 otherwise. The run directories
stay in DIR for inspection.
"""

import argparse
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
CASES = ["cohesive_contact_2d", "cohesive_contact_3d", "cohesive_2d_to_3d",
         "viscoelastic_2d", "viscoelastic_3d", "rate_state_2d", "rate_state_3d"]

# Field comparison of the benchmark harness when it is in the tree, the same
# function copied here otherwise (keep the two in step).
try:
    sys.path.insert(0, str(ROOT / "benchmarks"))
    from compare import difference  # noqa: E402
except ImportError:
    def difference(a, b):
        """max_abs, max_rel and rel_l2 of b against a, non-finite values handled."""
        fin_a, fin_b = np.isfinite(a), np.isfinite(b)
        same_nonfinite = ~fin_a & ~fin_b & ((a == b) | (np.isnan(a) & np.isnan(b)))
        if np.any((~fin_a | ~fin_b) & ~same_nonfinite):
            return math.inf, math.inf, math.inf
        a, b = a[fin_a & fin_b], b[fin_a & fin_b]
        if a.size == 0:
            return 0.0, 0.0, 0.0
        max_abs = float(np.abs(a - b).max())
        scale = float(np.abs(a).max())
        norm = float(np.linalg.norm(a))
        max_rel = max_abs / scale if scale > 0 else (0.0 if max_abs == 0 else math.inf)
        rel_l2 = float(np.linalg.norm(a - b)) / norm if norm > 0 else (0.0 if max_abs == 0 else math.inf)
        return max_abs, max_rel, rel_l2
finally:
    sys.path.pop(0)


# --------------------------------------------------------------------------
def run(cmd, cwd=None, env=None, log=None):
    res = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
    if log is not None:
        Path(log).write_text(res.stdout + res.stderr)
    if res.returncode != 0:
        sys.stderr.write(res.stdout[-3000:] + res.stderr[-3000:])
        raise RuntimeError("command failed (%d): %s" % (res.returncode, " ".join(map(str, cmd))))
    return res


def source_dir(build):
    for line in (Path(build) / "CMakeCache.txt").read_text().splitlines():
        if line.startswith("CMAKE_HOME_DIRECTORY"):
            return Path(line.split("=", 1)[1])
    raise RuntimeError("no CMAKE_HOME_DIRECTORY in %s/CMakeCache.txt" % build)


def build_driver(build, out):
    run(["cmake", "-S", str(HERE / "restart"), "-B", str(out), "-DCMAKE_BUILD_TYPE=Release",
         "-DcRacklet_DIR=%s" % Path(build).resolve()], log=str(out) + ".configure.log")
    run(["cmake", "--build", str(out), "--parallel", "2"], log=str(out) + ".build.log")
    return Path(out) / "restart_driver"


def copy_kernels(build, dest):
    """Kernel files for the cases, as copy_kernel_files() would copy them."""
    kernels = source_dir(build) / "pre-computed-kernels"
    dest.mkdir(parents=True, exist_ok=True)
    for nu in ("33", "35"):
        for ext in ("h11", "h22", "k12"):
            src = kernels / ("nu_.%s_%s.dat" % (nu, ext))
            shutil.copy(src, dest / src.name)
            shutil.copy(src, dest / ("nu_.%s_%sb.dat" % (nu, ext)))


# --------------------------------------------------------------------------
# Comparison of two directories
# --------------------------------------------------------------------------
def normalized_text(path):
    text = path.read_text(errors="replace")
    if path.name == "Simulation_Summary.cra":
        text = re.sub(r"Sources information:.*?More details about the version[^\n]*\n", "", text, flags=re.S)
        text = re.sub(r"[^\n]*Date and Time:[^\n]*\n", "", text)
    return text


def numbers_of(path, binary):
    if binary:
        data = path.read_bytes()
        n = len(data) // 8
        return np.frombuffer(data[:8 * n], dtype="<f8"), data[8 * n:], None
    tokens = normalized_text(path).split()
    values, units, rest = [], [], []
    for t in tokens:
        try:
            values.append(float(t))
            units.append(last_digit_unit(t))
        except ValueError:
            rest.append(t)
    return np.array(values), " ".join(rest), np.array(units)


def last_digit_unit(token):
    """Value of one unit in the last digit printed in a number token:
    1e-9 for 1.234567890e+00, 1e-6 for 2.345678901e+03, 1 for 42."""
    mantissa, _, exponent = token.lower().partition("e")
    decimals = len(mantissa.split(".")[1]) if "." in mantissa else 0
    return 10.0 ** ((int(exponent) if exponent else 0) - decimals)


def is_text(path):
    """Dumper files are text or raw doubles whatever their name says (some
    initPointsDumper overloads ignore the format argument)."""
    data = path.read_bytes()[:4096]
    try:
        text = data.decode("ascii")
    except UnicodeDecodeError:
        return False
    return all(c.isprintable() or c in "\n\r\t" for c in text)


def compare_file(a, b, tolerance):
    """Return (ok, detail) for two files."""
    binary = not (is_text(a) and is_text(b))
    if binary:
        if a.read_bytes() == b.read_bytes():
            return True, "identical"
    elif normalized_text(a) == normalized_text(b):
        return True, "identical"
    va, ra, ua = numbers_of(a, binary)
    vb, rb, ub = numbers_of(b, binary)
    if va.shape != vb.shape or ra != rb:
        return False, "different layout (%d vs %d numbers)" % (va.size, vb.size)
    max_abs, max_rel, _ = difference(va, vb)
    if tolerance <= 0:
        return False, "max_abs %.3g max_rel %.3g" % (max_abs, max_rel)
    if binary:
        return max_rel <= tolerance, "max_abs %.3g max_rel %.3g" % (max_abs, max_rel)
    # Text files print 10 significant digits: a roundoff difference that
    # changes the last printed digit is allowed, on top of the tolerance.
    with np.errstate(invalid="ignore"):
        scale = float(np.abs(va[np.isfinite(va)]).max()) if np.isfinite(va).any() else 0.0
        # (1 + 1e-6): the unit itself is not exact in binary
        allowed = tolerance * scale + np.maximum(ua, ub) * (1 + 1e-6)
        same = (va == vb) | (np.isnan(va) & np.isnan(vb))
        ok = bool(np.all(same | (np.abs(va - vb) <= allowed)))
    return ok, "max_abs %.3g max_rel %.3g (text: plus one unit in the last digit)" % (max_abs, max_rel)


def compare_dirs(da, db, tolerance, history_tolerance, skip=("fields",)):
    """Compare every file of da with the same file in db. Returns a list of
    (relative path, ok, detail)."""
    rows = []
    files_a = sorted(p.relative_to(da) for p in da.rglob("*") if p.is_file())
    files_b = {p.relative_to(db) for p in db.rglob("*") if p.is_file()}
    for rel in files_a:
        if rel.parts[0] in skip:
            continue
        if rel not in files_b:
            rows.append((str(rel), False, "missing in second run"))
            continue
        tol = tolerance
        if rel.name.startswith("restart_U_"):
            tol = history_tolerance
        ok, detail = compare_file(da / rel, db / rel, tol)
        rows.append((str(rel), ok, detail))
    for rel in sorted(files_b - set(files_a)):
        if rel.parts[0] not in skip:
            rows.append((str(rel), False, "only in second run"))
    return rows


def compare_fields(da, db, tolerance):
    rows = []
    for fa in sorted((da / "fields").glob("*.f64")):
        fb = db / "fields" / fa.name
        if not fb.exists():
            rows.append(("fields/" + fa.name, False, "missing in second run"))
            continue
        a = np.fromfile(fa, dtype="<f8")
        b = np.fromfile(fb, dtype="<f8")
        if a.shape != b.shape:
            rows.append(("fields/" + fa.name, False, "%d vs %d values" % (a.size, b.size)))
            continue
        if a.tobytes() == b.tobytes():
            rows.append(("fields/" + fa.name, True, "identical"))
            continue
        max_abs, max_rel, _ = difference(a, b)
        rows.append(("fields/" + fa.name, tolerance > 0 and max_rel <= tolerance,
                     "max_abs %.3g max_rel %.3g" % (max_abs, max_rel)))
    names_a = {f.name for f in (da / "fields").glob("*.f64")}
    for fb in sorted((db / "fields").glob("*.f64")):
        if fb.name not in names_a:
            rows.append(("fields/" + fb.name, False, "only in second run"))
    return rows


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--upstream", required=True, help="build directory of upstream cRacklet (A)")
    ap.add_argument("--fork", required=True, help="build directory of the fork (B)")
    ap.add_argument("--work", required=True, help="directory for drivers and runs (created)")
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--steps", type=int, default=60, help="steps before the pause and after the restart")
    ap.add_argument("--tolerance", type=float, default=0.0,
                    help="max relative difference allowed for fields and output files (default 0: bitwise)")
    ap.add_argument("--history-tolerance", type=float, default=0.0,
                    help="the same for restart_U_<side>.cra (default 0: byte-identical)")
    ap.add_argument("--threads", type=int, default=1, help="OMP_NUM_THREADS of the runs")
    ap.add_argument("--upstream-launcher", default="",
                    help="command put in front of every run of A (split like a shell command line)")
    ap.add_argument("--fork-launcher", default="",
                    help="command put in front of every run of B")
    ap.add_argument("--verbose", action="store_true", help="list identical files too")
    args = ap.parse_args()

    work = Path(args.work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    builds = {"A": Path(args.upstream).resolve(), "B": Path(args.fork).resolve()}
    drivers = {k: build_driver(v, work / ("driver-" + k)) for k, v in builds.items()}
    launchers = {"A": shlex.split(args.upstream_launcher), "B": shlex.split(args.fork_launcher)}
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads))

    failures = 0
    summary = []

    def report(title, rows):
        nonlocal failures
        if not rows:
            rows = [("(no files)", False, "nothing to compare: the run wrote no files")]
        bad = [r for r in rows if not r[1]]
        failures += len(bad)
        summary.append((title, len(rows), len(bad)))
        print("%s: %d compared, %d differ" % (title, len(rows), len(bad)))
        for path, ok, detail in rows:
            if not ok or args.verbose or detail != "identical":
                print("    %-4s %-48s %s" % ("ok" if ok else "FAIL", path, detail))

    for case in args.cases.split(","):
        cdir = work / case
        if cdir.exists():
            shutil.rmtree(cdir)
        copy_kernels(builds["A"], cdir)
        print("\n== %s" % case)
        try:
            for x in "AB":
                run(launchers[x] + [str(drivers[x]), case, "pause", "pause-" + x, str(args.steps)], cwd=cdir, env=env,
                    log=cdir / ("pause-%s.log" % x))
            for x in "AB":
                for y in "AB":
                    out = "restart-%s-%s" % (x, y)
                    rel = os.path.relpath(cdir / ("pause-" + x) / "restart_files", cdir / out)
                    (cdir / out).mkdir()
                    run(launchers[y] + [str(drivers[y]), case, "restart", out, rel, str(args.steps)], cwd=cdir,
                        env=env, log=cdir / (out + ".log"))
        except RuntimeError as error:
            # A crashed run fails this case; the other cases still run.
            report("%s: runs" % case, [("(run)", False, str(error))])
            continue

        pa, pb = cdir / "pause-A", cdir / "pause-B"
        report("%s: restart files written by A and B" % case,
               compare_dirs(pa / "restart_files", pb / "restart_files", args.tolerance,
                            args.history_tolerance, skip=()))
        report("%s: dumper output of the pause run, A vs B" % case,
               compare_dirs(pa, pb, args.tolerance, args.history_tolerance, skip=("fields", "restart_files")))
        report("%s: fields at the pause, A vs B" % case, compare_fields(pa, pb, args.tolerance))
        ref = cdir / "restart-A-A"
        for x, y in (("A", "B"), ("B", "A"), ("B", "B")):
            other = cdir / ("restart-%s-%s" % (x, y))
            report("%s: fields after the restart, A-A vs %s-%s" % (case, x, y),
                   compare_fields(ref, other, args.tolerance))
            report("%s: dumper output after the restart, A-A vs %s-%s" % (case, x, y),
                   compare_dirs(ref, other, args.tolerance, args.history_tolerance))

    print("\nSummary (A = %s, B = %s, %s)" % (builds["A"], builds["B"],
          "bitwise" if args.tolerance == 0 else "tolerance %g" % args.tolerance))
    for title, n, bad in summary:
        print("  %-75s %s" % (title, "OK" if bad == 0 else "%d of %d differ" % (bad, n)))
    print("PASS" if failures == 0 else "FAIL: %d differences" % failures)
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
