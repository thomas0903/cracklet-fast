#!/usr/bin/env python3
"""Check that compare.py catches what it must catch, for the right reason.

usage: selftest_compare.py RESULT_DIR

RESULT_DIR is a run.py result directory with dumps (the smoke tier is
enough). The test copies it, alters the copy and runs compare.py on the
original and the copy:

  identical copy                                  must pass
  every float64 field and output scaled by 1+1e-13  must pass
  every float64 field and output scaled by 1+1e-8   must fail: fields over tolerance
  one NaN in a field of both sets                 must fail: non-finite field
  one field file truncated in the candidate       must fail: field size
  one output file removed from the candidate      must fail: output missing
  a failed dump run, then a successful one, in the candidate (as a resumed
  run.py leaves them)                             must fail: failed dump run
  the same for a timing repetition                must fail: failed repetition
  one case removed from the candidate             must fail: missing in candidate,
                                                  once for the dumps and once
                                                  for the timing rows
  results.json missing in the candidate           must be a usage error (exit 2)
  a different tier in the candidate               must be refused (exit 2)
  the candidate's cases loaded libcRacklet from LD_LIBRARY_PATH
                                                  must be refused (exit 2)
  both sets loaded the same libcRacklet           must pass, saying so
  OMP_PROC_BIND set in the candidate's runs       must be refused (exit 2)
  CRACKLET_HUGE_PAGES=0 in the candidate's runs   must pass, with a note
  timing of an identical copy (--min-speedup 0.5) must pass
  last fifth of the steps (tail_s) three times slower in the candidate
                                                  must fail: last-fifth speedup,
                                                  although the whole-run
                                                  speedup passes
  tail_s removed from both sets                   must pass, without a
                                                  last-fifth speedup in any row

A check that expects a failure passes only when every reason compare.py
gives (in its --json report, or on standard error for exit 2) is the one the
check provokes. Otherwise a check could pass because compare.py fails for an
unrelated reason, for example the CPU time check of short multi-threaded
smoke runs, while the logic the check guards is broken.

The timing checks use --allow-cpu-flags: smoke runs are too short for the
CPU time check of run.py. The last-fifth check is skipped when no case of
RESULT_DIR reports tail_s, the output file check when no dump has outputs.

Exits 0 when compare.py behaves as expected, 1 otherwise.
"""

import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

COMPARE = Path(__file__).resolve().parent / "compare.py"
TIMING = ["--timing-only", "--min-speedup", "0.5", "--allow-cpu-flags"]


def read_results(root):
    return json.loads((root / "results.json").read_text())


def write_results(root, results):
    (root / "results.json").write_text(json.dumps(results))


# --------------------------------------------------------------------------
# Alterations of a copied result directory
# --------------------------------------------------------------------------
def scale_dumps(root, factor):
    """Multiply every float64 field and binary output file under root/dumps."""
    for path in root.glob("dumps/**/fields/*.f64"):
        (np.fromfile(path, "<f8") * factor).astype("<f8").tofile(path)
    for dtypes_file in root.glob("dumps/**/outputs/dtypes.json"):
        for name, dtype in json.loads(dtypes_file.read_text()).items():
            if dtype == "<f8":
                path = dtypes_file.parent / name
                (np.fromfile(path, "<f8") * factor).astype("<f8").tofile(path)


def put_nan(root):
    path = sorted(root.glob("dumps/**/fields/*.f64"))[0]
    values = np.fromfile(path, "<f8")
    values[0] = np.nan
    values.tofile(path)


def truncate_field(root):
    path = sorted(root.glob("dumps/**/fields/*.f64"))[0]
    path.write_bytes(path.read_bytes()[:-8])


def first_output(root):
    return next(iter(sorted(root.glob("dumps/**/outputs/*.cra"))), None)


def drop_output(root):
    first_output(root).unlink()


def drop_case(root):
    results = read_results(root)
    case = results["summary"][0]["case"]
    for key in ("runs", "summary", "dumps"):
        results[key] = [r for r in results[key] if r["case"] != case]
    write_results(root, results)


def fail_before_rerun(root, key):
    """Put a failed copy of the first dump or run before it, as a resumed run.py leaves it."""
    results = read_results(root)
    failed = dict(results[key][0], returncode=-11)
    results[key].insert(0, failed)
    write_results(root, results)


def fail_dump_before_rerun(root):
    fail_before_rerun(root, "dumps")


def fail_run_before_rerun(root):
    fail_before_rerun(root, "runs")


def set_library(root, overridden):
    """Record a libcRacklet, the same in every set this is applied to."""
    results = read_results(root)
    results["build"]["cracklet_library"] = {"file": "libcRacklet.so", "sha256": "0" * 64,
                                            "overridden_by_environment": overridden}
    write_results(root, results)


def library_from_environment(root):
    set_library(root, True)


def same_library(root):
    set_library(root, False)


def set_run_env(root, name, value):
    results = read_results(root)
    for record in results["runs"] + results["dumps"]:
        record.setdefault("env", {})[name] = value
    write_results(root, results)


def no_huge_pages(root):
    set_run_env(root, "CRACKLET_HUGE_PAGES", "0")


def bind_threads(root):
    set_run_env(root, "OMP_PROC_BIND", "close")


def drop_results(root):
    (root / "results.json").unlink()


def change_tier(root):
    results = read_results(root)
    results["tier"] = "another-tier"
    write_results(root, results)


def slow_tail(root, factor=3.0):
    """Make the last fifth of the steps slower in every row that reports it."""
    results = read_results(root)
    for row in results["summary"]:
        if "tail_s_median" in row:
            row["tail_s_median"] *= factor
    write_results(root, results)


def strip_tail(root):
    """Remove tail_s, as in result sets of cases that do not report it."""
    results = read_results(root)
    for row in results["summary"]:
        row.pop("tail_s_median", None)
    for run in results["runs"]:
        run.get("phases", {}).pop("tail_s", None)
    write_results(root, results)


def has_tail(root):
    return any("tail_s_median" in row for row in read_results(root)["summary"])


# --------------------------------------------------------------------------
# What compare.py said
# --------------------------------------------------------------------------
def failure_reasons(report):
    """Every reason for a failure in a compare.py --json report, one string each."""
    reasons = []
    if report["timing"] == []:
        reasons.append("no timing rows to compare")
    if report["correctness"] == []:
        reasons.append("no dumps to compare")
    for row in report["timing"] or []:
        if not row["pass"]:
            reasons += row["problems"] or ["timing row failed without a stated problem"]
    for entry in report["correctness"] or []:
        reasons += entry["problems"]
        for field in entry["fields"]:
            if not field["pass"]:
                kind = "non-finite" if field.get("nonfinite") else "over tolerance"
                reasons.append(f"field {field['field']}: {kind}")
        for column in entry["observables"]:
            if not column["pass"]:
                reasons.append(f"observable {column['column']}: over tolerance")
    return reasons


def says_same_library(report):
    return None if report.get("same_cracklet_library") else "the report does not say the library is the same"


def notes_huge_pages(report):
    notes = report["comparability"]["notes"]
    return None if any("CRACKLET_HUGE_PAGES" in n for n in notes) else f"no note on CRACKLET_HUGE_PAGES: {notes}"


def no_tail_column(report):
    """None when no timing row has a last-fifth speedup, else what is wrong."""
    if any("tail_speedup" in row for row in report["timing"]):
        return "a last-fifth speedup is left"
    return None


def verdict(status, report, stderr, expected, reason, extra):
    """None when compare.py did what the check expects, else what it did instead."""
    if status != expected:
        return f"exit {status}, expected {expected}"
    if expected == 2:
        return None if re.search(reason, stderr) else f"exit 2, but the refusal does not match {reason!r}"
    if report is None:
        return f"exit {status} without a --json report: {stderr.strip()[-300:]}"
    reasons = failure_reasons(report)
    if expected == 0 and reasons:
        return f"exit 0 with failures: {reasons}"
    if expected == 1:
        unrelated = [r for r in reasons if not re.search(reason, r)]
        if not reasons or unrelated:
            return f"exit 1, but not only for {reason!r}: {reasons}"
    return extra(report) if extra else None


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    source = Path(sys.argv[1]).resolve()
    # name, alteration, alter the baseline too, compare.py options, expected
    # exit code, the reason every failure must match, an extra test of the report
    checks = [
        ("identical copy", None, False, ["--correctness-only"], 0, None, None),
        ("scaled by 1+1e-13", lambda r: scale_dumps(r, 1 + 1e-13), False, ["--correctness-only"], 0, None, None),
        ("scaled by 1+1e-8", lambda r: scale_dumps(r, 1 + 1e-8), False, ["--correctness-only"], 1,
         r"^field .*: over tolerance$", None),
        ("NaN in both sets", put_nan, True, ["--correctness-only"], 1, r"^field .*: non-finite$", None),
        ("one field file truncated in the candidate", truncate_field, False, ["--correctness-only"], 1,
         r"^field .*\.f64 has \d+ values, shape says", None),
        ("one output file missing in the candidate", drop_output, False, ["--correctness-only"], 1,
         r"^outputs/.* missing in candidate$", None),
        ("candidate dump failed once before a successful rerun", fail_dump_before_rerun, False,
         ["--correctness-only"], 1, r"^candidate dump run failed 1 time\(s\) before a successful rerun$", None),
        ("candidate repetition failed once before a successful rerun", fail_run_before_rerun, False, TIMING, 1,
         r"^1 failed repetition\(s\) in candidate$", None),
        ("one case missing in the candidate, dumps", drop_case, False, ["--correctness-only"], 1,
         r"^missing in candidate$", None),
        ("one case missing in the candidate, timing", drop_case, False, TIMING, 1,
         r"^missing in candidate$", None),
        ("results.json missing in the candidate", drop_results, False, ["--correctness-only"], 2,
         r"results\.json not found", None),
        ("different tier", change_tier, False, ["--correctness-only"], 2, r"tier: baseline", None),
        ("candidate cases loaded libcRacklet from LD_LIBRARY_PATH", library_from_environment, False,
         ["--correctness-only"], 2, r"candidate: the cases loaded a libcRacklet from LD_LIBRARY_PATH", None),
        ("both sets loaded the same libcRacklet", same_library, True, ["--correctness-only"], 0, None,
         says_same_library),
        ("OMP_PROC_BIND set in the candidate's runs", bind_threads, False, TIMING, 2,
         r"OpenMP environment of the timing runs", None),
        ("CRACKLET_HUGE_PAGES=0 in the candidate's runs", no_huge_pages, False, TIMING, 0, None,
         notes_huge_pages),
        ("timing of an identical copy", None, False, TIMING, 0, None, None),
        ("last fifth three times slower in the candidate", slow_tail, False, TIMING, 1,
         r"^last-fifth speedup", None),
        ("tail_s removed from both sets", strip_tail, True, TIMING, 0, None, no_tail_column),
    ]
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        for name, alter, both, options, expected, reason, extra in checks:
            if alter is slow_tail and not has_tail(source):
                print(f"skip {name}: no case in {source} reports tail_s")
                continue
            if alter is drop_output and first_output(source) is None:
                print(f"skip {name}: no dump in {source} has output files")
                continue
            base, cand = Path(tmp) / "base", Path(tmp) / "cand"
            for d in (base, cand):
                shutil.rmtree(d, ignore_errors=True)
                shutil.copytree(source, d, ignore=shutil.ignore_patterns("logs", "work"))
            if alter and both:
                alter(base)
            if alter:
                alter(cand)
            report_json = Path(tmp) / "compare.json"
            report_json.unlink(missing_ok=True)
            proc = subprocess.run([sys.executable, str(COMPARE), str(base), str(cand), *options,
                                   "--json", str(report_json)],
                                  stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
            report = json.loads(report_json.read_text()) if report_json.exists() else None
            problem = verdict(proc.returncode, report, proc.stderr, expected, reason, extra)
            failures += problem is not None
            print(f"{'ok  ' if problem is None else 'FAIL'} {name}: "
                  + (f"compare.py exit {proc.returncode} as expected" if problem is None else problem))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
