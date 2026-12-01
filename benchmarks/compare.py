#!/usr/bin/env python3
"""Compare two benchmark result sets written by run.py.

Timing: for every case, size and thread count present in both sets, the
speedup baseline/candidate of the median wall time and the ratio of peak RSS
candidate/baseline. Every pair must reach --min-speedup.

Correctness: for every field dump present in both sets (same case, size and
thread count, or with --cross-threads every candidate dump against the
baseline dump with the fewest threads):
  max_abs      max |a - b|
  max_rel      max |a - b| / max |a|        (pass: <= --field-tol)
  rel_l2       ||a - b|| / ||a||            (pass: <= --l2-tol)
and for every column of the observable time series the max difference
relative to the column's max magnitude (pass: <= --obs-tol). Binary
space-time dumps (st/*.cra) are compared like fields. a is the
baseline. A NaN or inf that is not matched by the same value at the same
place fails.

Prints a Markdown report, optionally writes it and a JSON summary to files,
and exits 1 when any check fails (2 on usage errors).
"""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np


def load_results(path):
    path = Path(path)
    if path.is_dir():
        path = path / "results.json"
    if not path.exists():
        sys.exit(f"compare.py: {path} not found")
    data = json.loads(path.read_text())
    data["_root"] = path.parent
    return data


# --------------------------------------------------------------------------
# Timing
# --------------------------------------------------------------------------
def compare_timing(base, cand, min_speedup):
    base_by_key = {(s["case"], s["size"], s["threads"]): s for s in base["summary"]}
    rows, missing = [], []
    for s in cand["summary"]:
        key = (s["case"], s["size"], s["threads"])
        b = base_by_key.get(key)
        if b is None or "wall_median_s" not in b or "wall_median_s" not in s:
            missing.append(key)
            continue
        speedup = b["wall_median_s"] / s["wall_median_s"]
        rows.append({
            "case": key[0], "size": key[1], "threads": key[2],
            "baseline_median_s": b["wall_median_s"], "candidate_median_s": s["wall_median_s"],
            "speedup": speedup,
            "speedup_min": b["wall_min_s"] / s["wall_min_s"],
            "baseline_rss_mib": b["max_rss_mib"], "candidate_rss_mib": s["max_rss_mib"],
            "rss_ratio": s["max_rss_mib"] / b["max_rss_mib"],
            "pass": speedup >= min_speedup,
        })
    rows.sort(key=lambda r: (r["case"], r["size"], r["threads"]))
    return rows, missing


# --------------------------------------------------------------------------
# Fields and observables
# --------------------------------------------------------------------------
def load_field(directory, name):
    meta = json.loads((directory / f"{name}.json").read_text())
    data = np.fromfile(directory / f"{name}.f64", dtype="<f8")
    if data.size != math.prod(meta["shape"]):
        raise ValueError(f"{directory / name}.f64 has {data.size} values, shape says {meta['shape']}")
    return data, meta["shape"]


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


def load_observables(path):
    lines = path.read_text().splitlines()
    names = lines[0].lstrip("#").split()
    rows = np.array([[float(x) for x in line.split()] for line in lines[1:] if line.strip()])
    return names, rows.reshape(-1, len(names))


def field_entry(name, a, b, args):
    max_abs, max_rel, rel_l2 = difference(a, b)
    return {"field": name, "max_abs": max_abs, "max_rel": max_rel, "rel_l2": rel_l2,
            "pass": max_rel <= args.field_tol and rel_l2 <= args.l2_tol}


def compare_dump(base_dir, cand_dir, args):
    """Field and observable differences between two dump directories."""
    fields, problems = [], []
    base_fields = sorted(p.stem for p in (base_dir / "fields").glob("*.json"))
    for name in base_fields:
        if name in args.skip_field:
            continue
        if not (cand_dir / "fields" / f"{name}.json").exists():
            problems.append(f"field {name} missing in candidate")
            continue
        a, shape_a = load_field(base_dir / "fields", name)
        b, shape_b = load_field(cand_dir / "fields", name)
        if shape_a != shape_b:
            problems.append(f"field {name}: shape {shape_a} vs {shape_b}")
            continue
        fields.append(field_entry(name, a, b, args))

    # Binary space-time dumps written by DataDumper: raw float64, all dumps in a row.
    for path in sorted((base_dir / "st").glob("*.cra")):
        name = f"st/{path.name}"
        if name in args.skip_field:
            continue
        other = cand_dir / "st" / path.name
        if not other.exists():
            problems.append(f"{name} missing in candidate")
            continue
        a, b = np.fromfile(path, dtype="<f8"), np.fromfile(other, dtype="<f8")
        if a.size != b.size:
            problems.append(f"{name}: {a.size} values vs {b.size}")
            continue
        fields.append(field_entry(name, a, b, args))

    observables = []
    base_obs, cand_obs = base_dir / "observables.txt", cand_dir / "observables.txt"
    if base_obs.exists():
        if not cand_obs.exists():
            problems.append("observables.txt missing in candidate")
        else:
            names_a, rows_a = load_observables(base_obs)
            names_b, rows_b = load_observables(cand_obs)
            if names_a != names_b or rows_a.shape != rows_b.shape or \
                    not np.array_equal(rows_a[:, 0], rows_b[:, 0]):
                problems.append("observables: columns or steps differ")
            else:
                for j, name in enumerate(names_a[1:], start=1):
                    _, max_rel, _ = difference(rows_a[:, j], rows_b[:, j])
                    observables.append({"column": name, "max_rel": max_rel,
                                        "pass": max_rel <= args.obs_tol})
    return fields, observables, problems


def pair_dumps(base, cand, cross_threads):
    base_by_key = {(d["case"], d["size"], d["threads"]): d for d in base["dumps"] if d["returncode"] == 0}
    lowest = {}
    for (case, size, threads), d in base_by_key.items():
        if (case, size) not in lowest or threads < lowest[(case, size)]["threads"]:
            lowest[(case, size)] = d
    pairs, missing = [], []
    for d in cand["dumps"]:
        if d["returncode"] != 0:
            missing.append((d["case"], d["size"], d["threads"], "candidate run failed"))
            continue
        b = lowest.get((d["case"], d["size"])) if cross_threads else \
            base_by_key.get((d["case"], d["size"], d["threads"]))
        if b is None:
            missing.append((d["case"], d["size"], d["threads"], "no baseline dump"))
        else:
            pairs.append((b, d))
    return pairs, missing


def compare_correctness(base, cand, args):
    pairs, missing = pair_dumps(base, cand, args.cross_threads)
    results = []
    for b, c in pairs:
        fields, observables, problems = compare_dump(
            base["_root"] / b["dir"], cand["_root"] / c["dir"], args)
        results.append({
            "case": c["case"], "size": c["size"],
            "baseline_threads": b["threads"], "candidate_threads": c["threads"],
            "fields": fields, "observables": observables, "problems": problems,
            "pass": not problems and all(f["pass"] for f in fields + observables),
        })
    results.sort(key=lambda r: (r["case"], r["size"], r["candidate_threads"]))
    return results, missing


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------
def finite_json(x):
    """Replace inf (from non-finite differences) by the string "inf" for strict JSON."""
    if isinstance(x, float) and not math.isfinite(x):
        return "inf"
    if isinstance(x, dict):
        return {k: finite_json(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [finite_json(v) for v in x]
    return x


def fmt(x, digits=3):
    return "inf" if x == math.inf else f"{x:.{digits}g}"


def markdown_report(base, cand, timing, timing_missing, correctness, corr_missing, args):
    lines = [f"# Benchmark comparison",
             "",
             f"Baseline: {base.get('label') or base['_root']} ({base['build'].get('cracklet_source', {}).get('commit')}), "
             f"candidate: {cand.get('label') or cand['_root']} ({cand['build'].get('cracklet_source', {}).get('commit')})",
             ""]
    if timing is not None:
        lines += [f"## Timing (pass: speedup >= {args.min_speedup})", "",
                  "| case | size | threads | baseline s | candidate s | speedup | speedup (min) "
                  "| baseline RSS MiB | candidate RSS MiB | RSS ratio | pass |",
                  "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
        for r in timing:
            lines.append(
                f"| {r['case']} | {r['size']} | {r['threads']} | {r['baseline_median_s']:.2f} "
                f"| {r['candidate_median_s']:.2f} | {r['speedup']:.2f} | {r['speedup_min']:.2f} "
                f"| {r['baseline_rss_mib']:.0f} | {r['candidate_rss_mib']:.0f} | {r['rss_ratio']:.2f} "
                f"| {'yes' if r['pass'] else 'NO'} |")
        for key in timing_missing:
            lines.append(f"| {key[0]} | {key[1]} | {key[2]} | missing in baseline or failed | | | | | | | NO |")
        lines.append("")

    if correctness is not None:
        lines += [f"## Correctness (pass: field max_rel <= {args.field_tol:g}, rel_l2 <= {args.l2_tol:g}, "
                  f"observables max_rel <= {args.obs_tol:g})", "",
                  "| case | size | threads (base/cand) | worst field | max_rel | rel_l2 "
                  "| worst observable | max_rel | pass |",
                  "|---|---|---|---|---:|---:|---|---:|---|"]
        for r in correctness:
            wf = max(r["fields"], key=lambda f: (f["max_rel"], f["rel_l2"]), default=None)
            wo = max(r["observables"], key=lambda o: o["max_rel"], default=None)
            lines.append(
                f"| {r['case']} | {r['size']} | {r['baseline_threads']}/{r['candidate_threads']} "
                f"| {wf['field'] if wf else '-'} | {fmt(wf['max_rel']) if wf else '-'} "
                f"| {fmt(wf['rel_l2']) if wf else '-'} | {wo['column'] if wo else '-'} "
                f"| {fmt(wo['max_rel']) if wo else '-'} | {'yes' if r['pass'] else 'NO'} |")
            for problem in r["problems"]:
                lines.append(f"| {r['case']} | {r['size']} | | {problem} | | | | | NO |")
        for case, size, threads, why in corr_missing:
            lines.append(f"| {case} | {size} | -/{threads} | {why} | | | | | NO |")
        lines.append("")

        offenders = [(f["max_rel"], f["rel_l2"], r, f["field"]) for r in correctness for f in r["fields"]]
        offenders += [(o["max_rel"], None, r, "obs:" + o["column"]) for r in correctness for o in r["observables"]]
        offenders.sort(key=lambda x: x[0], reverse=True)
        worst = [o for o in offenders[:args.worst] if o[0] > 0]
        lines += [f"### Worst offenders (top {args.worst}, nonzero only)", ""]
        if worst:
            for max_rel, rel_l2, r, what in worst:
                l2 = f", rel_l2 {fmt(rel_l2)}" if rel_l2 is not None else ""
                lines.append(f"- {r['case']} {r['size']} t{r['candidate_threads']}: {what} max_rel {fmt(max_rel)}{l2}")
        else:
            lines.append("- none: all compared values are identical")
        lines.append("")
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("baseline", help="baseline result directory or results.json")
    p.add_argument("candidate", help="candidate result directory or results.json")
    p.add_argument("--min-speedup", type=float, default=1.0, help="required speedup per pair (default 1.0)")
    p.add_argument("--field-tol", type=float, default=1e-6,
                   help="max |a-b| / max |a| per field (default 1e-6)")
    p.add_argument("--l2-tol", type=float, default=1e-8, help="||a-b|| / ||a|| per field (default 1e-8)")
    p.add_argument("--obs-tol", type=float, default=1e-6,
                   help="max |a-b| / max |a| per observable column (default 1e-6)")
    p.add_argument("--skip-field", action="append", default=[], help="field name to leave out (repeatable)")
    p.add_argument("--cross-threads", action="store_true",
                   help="compare every candidate dump with the baseline dump with the fewest threads")
    p.add_argument("--timing-only", action="store_true")
    p.add_argument("--correctness-only", action="store_true")
    p.add_argument("--worst", type=int, default=10, help="number of worst offenders to list (default 10)")
    p.add_argument("--markdown", type=Path, help="also write the Markdown report here")
    p.add_argument("--json", type=Path, help="write the JSON summary here")
    args = p.parse_args()
    if args.timing_only and args.correctness_only:
        p.error("--timing-only and --correctness-only exclude each other")

    base, cand = load_results(args.baseline), load_results(args.candidate)
    timing = timing_missing = correctness = corr_missing = None
    if not args.correctness_only:
        timing, timing_missing = compare_timing(base, cand, args.min_speedup)
    if not args.timing_only:
        correctness, corr_missing = compare_correctness(base, cand, args)

    timing_pass = timing is None or (bool(timing) and not timing_missing and all(r["pass"] for r in timing))
    corr_pass = correctness is None or (bool(correctness) and not corr_missing and all(r["pass"] for r in correctness))

    report = markdown_report(base, cand, timing, timing_missing, correctness, corr_missing, args)
    verdict = f"timing: {'PASS' if timing_pass else 'FAIL'}" if timing is not None else ""
    if correctness is not None:
        verdict += (", " if verdict else "") + f"correctness: {'PASS' if corr_pass else 'FAIL'}"
    report += f"\nResult: {verdict}\n"
    print(report)
    if args.markdown:
        args.markdown.write_text(report)
    if args.json:
        args.json.write_text(json.dumps(finite_json({
            "baseline": {"label": base.get("label"), "build": base.get("build")},
            "candidate": {"label": cand.get("label"), "build": cand.get("build")},
            "settings": {"min_speedup": args.min_speedup, "field_tol": args.field_tol,
                         "l2_tol": args.l2_tol, "obs_tol": args.obs_tol,
                         "skip_field": args.skip_field, "cross_threads": args.cross_threads},
            "timing": timing, "timing_missing": [list(k) for k in timing_missing or []],
            "correctness": correctness, "correctness_missing": [list(k) for k in corr_missing or []],
            "timing_pass": timing_pass, "correctness_pass": corr_pass,
        }), indent=1) + "\n")
    return 0 if timing_pass and corr_pass else 1


if __name__ == "__main__":
    sys.exit(main())
