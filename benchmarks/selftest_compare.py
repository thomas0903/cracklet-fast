#!/usr/bin/env python3
"""Check that compare.py catches what it must catch.

usage: selftest_compare.py RESULT_DIR

RESULT_DIR is a run.py result directory with dumps (the smoke tier is
enough). The test copies it, alters the copy and runs compare.py on the
original and the copy:

  identical copy                                  must pass
  every float64 field and output scaled by 1+1e-13  must pass
  every float64 field and output scaled by 1+1e-8   must fail
  one NaN in a field of both sets                 must fail
  one case removed from the candidate             must fail
  a different tier in the candidate               must be refused (exit 2)
  timing of an identical copy (--min-speedup 0.5) must pass
  last fifth of the steps (tail_s) three times slower in the candidate
                                                  must fail, although the
                                                  whole-run speedup passes
  tail_s removed from both sets                   must pass, without a
                                                  last-fifth speedup in any row

The timing checks use --allow-cpu-flags: smoke runs are too short for the
CPU time check of run.py. The last-fifth check is skipped when no case of
RESULT_DIR reports tail_s.

Exits 0 when compare.py behaves as expected, 1 otherwise.
"""

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

COMPARE = Path(__file__).resolve().parent / "compare.py"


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


def drop_case(root):
    results = json.loads((root / "results.json").read_text())
    case = results["summary"][0]["case"]
    for key in ("runs", "summary", "dumps"):
        results[key] = [r for r in results[key] if r["case"] != case]
    (root / "results.json").write_text(json.dumps(results))


def change_tier(root):
    results = json.loads((root / "results.json").read_text())
    results["tier"] = "another-tier"
    (root / "results.json").write_text(json.dumps(results))


def slow_tail(root, factor=3.0):
    """Make the last fifth of the steps slower in every row that reports it."""
    results = json.loads((root / "results.json").read_text())
    for row in results["summary"]:
        if "tail_s_median" in row:
            row["tail_s_median"] *= factor
    (root / "results.json").write_text(json.dumps(results))


def strip_tail(root):
    """Remove tail_s, as in result sets of cases that do not report it."""
    results = json.loads((root / "results.json").read_text())
    for row in results["summary"]:
        row.pop("tail_s_median", None)
    for run in results["runs"]:
        run.get("phases", {}).pop("tail_s", None)
    (root / "results.json").write_text(json.dumps(results))


def has_tail(root):
    return any("tail_s_median" in row for row in json.loads((root / "results.json").read_text())["summary"])


def no_tail_column(json_path):
    """compare.py --json output: no row has a last-fifth speedup."""
    return all("tail_speedup" not in row for row in json.loads(Path(json_path).read_text())["timing"])


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    source = Path(sys.argv[1]).resolve()
    checks = [
        ("identical copy", None, ["--correctness-only"], 0),
        ("scaled by 1+1e-13", lambda r: scale_dumps(r, 1 + 1e-13), ["--correctness-only"], 0),
        ("scaled by 1+1e-8", lambda r: scale_dumps(r, 1 + 1e-8), ["--correctness-only"], 1),
        ("NaN in both sets", put_nan, ["--correctness-only"], 1),
        ("one case missing in the candidate", drop_case, ["--min-speedup", "0"], 1),
        ("different tier", change_tier, ["--correctness-only"], 2),
        ("timing of an identical copy", None, ["--timing-only", "--min-speedup", "0.5", "--allow-cpu-flags"], 0),
        ("last fifth three times slower in the candidate", slow_tail,
         ["--timing-only", "--min-speedup", "0.5", "--allow-cpu-flags"], 1),
        ("tail_s removed from both sets", strip_tail,
         ["--timing-only", "--min-speedup", "0.5", "--allow-cpu-flags"], 0),
    ]
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        for name, alter, options, expected in checks:
            if alter is slow_tail and not has_tail(source):
                print(f"skip {name}: no case in {source} reports tail_s")
                continue
            base, cand = Path(tmp) / "base", Path(tmp) / "cand"
            for d in (base, cand):
                shutil.rmtree(d, ignore_errors=True)
                shutil.copytree(source, d, ignore=shutil.ignore_patterns("logs", "work"))
            if alter in (put_nan, strip_tail):
                alter(base)
            if alter:
                alter(cand)
            report_json = Path(tmp) / "compare.json"
            status = subprocess.run([sys.executable, str(COMPARE), str(base), str(cand), *options,
                                     "--json", str(report_json)],
                                    stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode
            ok = status == expected
            if ok and alter is strip_tail and not no_tail_column(report_json):
                ok, status = False, f"{status} with a last-fifth speedup left"
            failures += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name}: compare.py exit {status}, expected {expected}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
