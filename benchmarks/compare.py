#!/usr/bin/env python3
"""Compare two benchmark result sets written by run.py.

The baseline defines what must be compared: every timing row (case, size,
thread count) and every field dump of the baseline must be present and
successful in the candidate, or the comparison fails. --cases and --threads
restrict the comparison to a subset on purpose; the report says so.

Before comparing, the two sets must be comparable: same CPU model and core
count, same compiler, build type and OpenMP setting, same OpenMP environment
and the same tier, and the cases of each set must have loaded the libcRacklet
of their own build (not one from LD_LIBRARY_PATH). Otherwise compare.py
refuses (exit 2) unless --allow-mismatch is given. The report notes
differences in flags, libraries, machine settings, CRACKLET_* variables and
the storage of the convolution history (CRACKLET_SINGLE_PRECISION_HISTORY),
and says so when both sets loaded the same libcRacklet.

Timing: per row, the speedup baseline/candidate of the median wall time and
the ratio of peak RSS candidate/baseline. Cases that also report the wall
time of the last fifth of their time steps (tail_s) get a second speedup for
that part. A row fails when its speedup, or its last-fifth speedup where there
is one, is below --min-speedup, when a repetition failed on either side (also
one that a resumed run.py ran again successfully), or when a run used more CPU
time than its thread count allows or far less than it should (see run.py,
cpu_check); --allow-cpu-flags turns the last check off. Fewer than 3
repetitions on either side gives a warning.

Correctness: for every baseline dump (same case, size and thread count, or
with --cross-threads every candidate dump of the case and size against the
baseline dump with the fewest threads), with a the baseline and b the
candidate:
  max_abs      max |a - b|
  max_rel      max |a - b| / max |a|        (pass: <= --field-tol)
  rel_l2       ||a - b|| / ||a||            (pass: <= --l2-tol)
for every field and every binary output file (outputs/, read with the
dtype run.py stored in outputs/dtypes.json), and for
every column of the observable time series max |a - b| / max |a| over the
rows (pass: <= --obs-tol). Any NaN or infinity in either set fails unless
--allow-nonfinite is given, a dump without fields fails, and so does a dump
whose run failed, also when a resumed run.py ran it again successfully.

Prints a Markdown report, optionally writes it and a JSON summary to files,
and exits 0 when everything passes, 1 when a check fails, 2 on usage errors
or when the sets are not comparable.
"""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run import cpu_check  # noqa: E402

MIN_REPS = 3
OUTPUT_DIRS = ("outputs",)  # binary output files of a dump, raw float64


def load_results(path):
    path = Path(path)
    if path.is_dir():
        path = path / "results.json"
    if not path.exists():
        print(f"compare.py: {path} not found", file=sys.stderr)
        sys.exit(2)
    data = json.loads(path.read_text())
    data["_root"] = path.parent
    if not data.get("sessions"):  # result files written before sessions existed
        data["sessions"] = [{"session": f"session-{data.get('created_utc')}", "started_utc": data.get("created_utc"),
                             "ended_utc": data.get("resumed_utc"),
                             "machine": data.get("machine", {}), "build": data.get("build", {})}]
    return data


def selected(row, args):
    return (not args.cases or row["case"] in args.cases) and \
           (not args.threads or row["threads"] in args.threads)


# --------------------------------------------------------------------------
# Comparability
# --------------------------------------------------------------------------
def timing_env(results):
    """The set of OpenMP environments of the timing runs (OMP_NUM_THREADS left out)."""
    envs = set()
    for r in results["runs"]:
        env = r.get("env", results.get("settings", {}).get("omp_env", {}))
        envs.add(tuple(sorted((k, v) for k, v in env.items()
                              if k != "OMP_NUM_THREADS" and not k.startswith("CRACKLET_"))))
    return envs


def cracklet_env(results):
    """The CRACKLET_* settings of all runs: a set with one tuple of (name, value)
    pairs per distinct setting, () for runs without any (and for result sets
    that did not record them)."""
    return {tuple(sorted((k, v) for k, v in r.get("env", {}).items() if k.startswith("CRACKLET_")))
            for r in results["runs"] + results["dumps"]}


def describe_envs(envs):
    """"none" or "CRACKLET_HUGE_PAGES=0", one entry per distinct setting."""
    return "; ".join(" ".join(f"{k}={v}" for k, v in env) or "none" for env in sorted(envs))


def same_library(base, cand):
    """True when both sets recorded the libcRacklet they loaded and it is the same file."""
    a, b = (r.get("build", {}).get("cracklet_library") or {} for r in (base, cand))
    return a.get("sha256") is not None and a.get("sha256") == b.get("sha256")


def comparability(base, cand):
    """Differences that make a comparison meaningless, and differences worth noting."""
    refuse, note = [], []
    checks = [("machine", "cpu_model"), ("machine", "usable_cpus"), ("machine", "logical_cpus"),
              ("build", "compiler_version"), ("build", "build_type"), ("build", "multi_threaded")]
    notes = [("machine", "memory_gib"), ("machine", "kernel"), ("machine", "os"),
             ("machine", "transparent_hugepages"), ("machine", "smt"),
             ("build", "cxx_flags"), ("build", "libraries"), ("build", "single_precision_history")]
    for (section, key), out in [(c, refuse) for c in checks] + [(n, note) for n in notes]:
        a, b = base.get(section, {}).get(key), cand.get(section, {}).get(key)
        if a is not None and b is not None and a != b:
            out.append(f"{section} {key}: baseline {a!r}, candidate {b!r}")
    if base.get("tier") != cand.get("tier"):
        refuse.append(f"tier: baseline {base.get('tier')!r}, candidate {cand.get('tier')!r}")
    env_a, env_b = timing_env(base), timing_env(cand)
    if base["runs"] and cand["runs"] and env_a != env_b:
        refuse.append(f"OpenMP environment of the timing runs: baseline {sorted(env_a)}, "
                      f"candidate {sorted(env_b)}")
    for name, envs in (("baseline", env_a), ("candidate", env_b)):
        if len(envs) > 1:
            note.append(f"{name} timing runs used several OpenMP environments: {sorted(envs)}")
    # The CRACKLET_* switches change how the fork runs, not its results, and
    # upstream ignores them: a variant of the fork (CRACKLET_HUGE_PAGES=0) is
    # meant to be compared with upstream, so a difference is noted.
    crack_a, crack_b = cracklet_env(base), cracklet_env(cand)
    if crack_a and crack_b and crack_a != crack_b:
        note.append(f"CRACKLET_ variables of the runs: baseline {describe_envs(crack_a)}, "
                    f"candidate {describe_envs(crack_b)}")
    # Results from another library than the build recorded belong to no
    # build the report can name.
    for name, results in (("baseline", base), ("candidate", cand)):
        if (results.get("build", {}).get("cracklet_library") or {}).get("overridden_by_environment"):
            refuse.append(f"{name}: the cases loaded a libcRacklet from LD_LIBRARY_PATH or LD_PRELOAD, "
                          "not the one of their build")
    return refuse, note


def same_session(base, cand):
    names = {s.get("session") for s in base["sessions"]} & {s.get("session") for s in cand["sessions"]}
    return bool(names - {None})


def session_span(results):
    starts = [s.get("started_utc") for s in results["sessions"] if s.get("started_utc")]
    ends = [s.get("ended_utc") or s.get("started_utc") for s in results["sessions"] if s.get("started_utc")]
    return f"{min(starts)} to {max(ends)}" if starts else "unknown"


# --------------------------------------------------------------------------
# Timing
# --------------------------------------------------------------------------
def run_groups(results):
    groups = {}
    for r in results["runs"]:
        g = groups.setdefault((r["case"], r["size"], r["threads"]), {"ok": 0, "failed": 0, "cpu": []})
        if r["returncode"] != 0:
            g["failed"] += 1
            continue
        g["ok"] += 1
        flag = r.get("cpu_check") or cpu_check(r["threads"], r["user_s"], r["sys_s"], r["wall_s"])
        if flag:
            g["cpu"].append(flag)
    return groups


def compare_timing(base, cand, args):
    cand_by_key = {(s["case"], s["size"], s["threads"]): s for s in cand["summary"]}
    groups = {"baseline": run_groups(base), "candidate": run_groups(cand)}
    rows, warnings = [], []
    for b in base["summary"]:
        if not selected(b, args):
            continue
        key = (b["case"], b["size"], b["threads"])
        c = cand_by_key.get(key)
        row = {"case": key[0], "size": key[1], "threads": key[2], "problems": []}
        if c is None:
            row["problems"].append("missing in candidate")
        for side, s in (("baseline", b), ("candidate", c)):
            if s is None:
                continue
            g = groups[side].get(key, {"ok": 0, "failed": 0, "cpu": []})
            if g["failed"]:
                row["problems"].append(f"{g['failed']} failed repetition(s) in {side}")
            if g["cpu"] and not args.allow_cpu_flags:
                row["problems"].append(f"{side} CPU time check: {', '.join(sorted(set(g['cpu'])))}")
            if g["ok"] < MIN_REPS:
                warnings.append(f"{key[0]} {key[1]} {key[2]} threads: only {g['ok']} successful "
                                f"repetition(s) in {side}")
        if c is not None and "wall_median_s" in b and "wall_median_s" in c:
            row.update({
                "baseline_median_s": b["wall_median_s"], "candidate_median_s": c["wall_median_s"],
                "speedup": b["wall_median_s"] / c["wall_median_s"],
                "speedup_min": b["wall_min_s"] / c["wall_min_s"],
                "baseline_rss_mib": b["max_rss_mib"], "candidate_rss_mib": c["max_rss_mib"],
                "rss_ratio": c["max_rss_mib"] / b["max_rss_mib"],
            })
            if row["speedup"] < args.min_speedup:
                row["problems"].append(f"speedup {row['speedup']:.2f} < {args.min_speedup:g}")
            # Wall time of the last fifth of the steps, where a long production
            # run spends most of its time (cases with a TailTimer).
            if "tail_s_median" in b and "tail_s_median" in c:
                row.update({"baseline_tail_s": b["tail_s_median"], "candidate_tail_s": c["tail_s_median"],
                            "tail_speedup": b["tail_s_median"] / c["tail_s_median"]})
                if row["tail_speedup"] < args.min_speedup:
                    row["problems"].append(f"last-fifth speedup {row['tail_speedup']:.2f} < {args.min_speedup:g}")
        elif c is not None:
            row["problems"].append("no successful repetition on one side")
        row["pass"] = not row["problems"]
        rows.append(row)
    base_keys = {(s["case"], s["size"], s["threads"]) for s in base["summary"]}
    for key in cand_by_key:
        if key not in base_keys and selected({"case": key[0], "threads": key[2]}, args):
            warnings.append(f"{key[0]} {key[1]} {key[2]} threads: in the candidate only, not compared")
    rows.sort(key=lambda r: (r["case"], r["size"], r["threads"]))
    return rows, warnings


# --------------------------------------------------------------------------
# Fields and observables
# --------------------------------------------------------------------------
def load_field(directory, name):
    meta = json.loads((directory / f"{name}.json").read_text())
    data = np.fromfile(directory / f"{name}.f64", dtype="<f8")
    if data.size != math.prod(meta["shape"]):
        raise ValueError(f"{directory / name}.f64 has {data.size} values, shape says {meta['shape']}")
    return data, meta["shape"]


def difference(a, b, allow_nonfinite=False):
    """max_abs, max_rel and rel_l2 of b against a.

    A NaN or infinity in a or b gives inf for all three, unless allow_nonfinite
    is set; then values that are non-finite in the same way on both sides are
    left out and any other non-finite value still gives inf.
    """
    fin_a, fin_b = np.isfinite(a), np.isfinite(b)
    if not (fin_a.all() and fin_b.all()):
        if not allow_nonfinite:
            return math.inf, math.inf, math.inf
        same = ~fin_a & ~fin_b & ((a == b) | (np.isnan(a) & np.isnan(b)))
        if np.any((~fin_a | ~fin_b) & ~same):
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
    max_abs, max_rel, rel_l2 = difference(a, b, args.allow_nonfinite)
    entry = {"field": name, "max_abs": max_abs, "max_rel": max_rel, "rel_l2": rel_l2,
             "pass": max_rel <= args.field_tol and rel_l2 <= args.l2_tol}
    if not (np.isfinite(a).all() and np.isfinite(b).all()):
        entry["nonfinite"] = True
    return entry


def compare_dump(base_dir, cand_dir, args):
    """Field, output file and observable differences between two dump directories."""
    fields, problems = [], []
    for name in sorted(p.stem for p in (base_dir / "fields").glob("*.json")):
        if name in args.skip_field:
            continue
        if not (cand_dir / "fields" / f"{name}.json").exists():
            problems.append(f"field {name} missing in candidate")
            continue
        try:
            a, shape_a = load_field(base_dir / "fields", name)
            b, shape_b = load_field(cand_dir / "fields", name)
        except (OSError, ValueError) as error:
            problems.append(f"field {name}: {error}")
            continue
        if shape_a != shape_b:
            problems.append(f"field {name}: shape {shape_a} vs {shape_b}")
            continue
        fields.append(field_entry(name, a, b, args))
    if not fields and not problems:
        problems.append("the baseline dump has no fields")

    for sub in OUTPUT_DIRS:
        dtype_file = base_dir / sub / "dtypes.json"
        dtypes = json.loads(dtype_file.read_text()) if dtype_file.exists() else {}
        for path in sorted((base_dir / sub).glob("*.cra")):
            name = f"{sub}/{path.name}"
            if name in args.skip_field:
                continue
            other = cand_dir / sub / path.name
            if not other.exists():
                problems.append(f"{name} missing in candidate")
                continue
            dtype = dtypes.get(path.name, "<f8")
            a = np.fromfile(path, dtype=dtype).astype(np.float64)
            b = np.fromfile(other, dtype=dtype).astype(np.float64)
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
            try:
                names_a, rows_a = load_observables(base_obs)
                names_b, rows_b = load_observables(cand_obs)
            except (OSError, ValueError, IndexError) as error:
                problems.append(f"observables.txt unreadable: {error}")
                return fields, observables, problems
            if names_a != names_b or rows_a.shape != rows_b.shape or \
                    not np.array_equal(rows_a[:, 0], rows_b[:, 0]):
                problems.append("observables: columns or steps differ")
            else:
                for j, name in enumerate(names_a[1:], start=1):
                    _, max_rel, _ = difference(rows_a[:, j], rows_b[:, j], args.allow_nonfinite)
                    observables.append({"column": name, "max_rel": max_rel,
                                        "pass": max_rel <= args.obs_tol})
    return fields, observables, problems


def dump_groups(results, args):
    """Selected dumps by (case, size, threads): the dump to compare and the number of failed runs.

    A resumed run.py keeps a failed dump run on record and runs it again, so a
    key can have several dumps; the one to compare is the last successful one,
    or the last one when none succeeded.
    """
    groups = {}
    for d in results["dumps"]:
        if selected(d, args):
            groups.setdefault((d["case"], d["size"], d["threads"]), []).append(d)
    return {key: (next((d for d in reversed(g) if d["returncode"] == 0), g[-1]),
                  sum(d["returncode"] != 0 for d in g))
            for key, g in groups.items()}


def dump_failure(side, dump, nb_failed):
    """The problem with a dump of one side, or None."""
    if dump["returncode"] != 0:
        return f"{side} dump run failed"
    if nb_failed:
        return f"{side} dump run failed {nb_failed} time(s) before a successful rerun"
    return None


def pair_dumps(base, cand, args):
    """(baseline dump, candidate dump or None, problems) for every selected baseline dump."""
    base_groups, cand_groups = dump_groups(base, args), dump_groups(cand, args)
    pairs = []
    if args.cross_threads:
        lowest = {}
        for (case, size, threads), (b, _) in base_groups.items():
            if b["returncode"] == 0 and threads < lowest.get((case, size), (math.inf,))[0]:
                lowest[(case, size)] = (threads, b)
        compared = {(case, size, threads) for (case, size), (threads, _) in lowest.items()}
        for key, (b, nb_failed) in base_groups.items():
            problem = dump_failure("baseline", b, nb_failed)
            if problem and key not in compared:
                pairs.append((b, None, [problem]))
        for (case, size), (threads, b) in lowest.items():
            base_problem = dump_failure("baseline", b, base_groups[(case, size, threads)][1])
            mine = [c for key, c in cand_groups.items() if key[:2] == (case, size)]
            if not mine:
                pairs.append((b, None, [p for p in (base_problem, "no candidate dump") if p]))
            for c, nb_failed in mine:
                pairs.append((b, c, [p for p in (base_problem, dump_failure("candidate", c, nb_failed)) if p]))
        return pairs
    for key, (b, nb_failed) in base_groups.items():
        c, cand_failed = cand_groups.get(key, (None, 0))
        cand_problem = "missing in candidate" if c is None else dump_failure("candidate", c, cand_failed)
        pairs.append((b, c, [p for p in (dump_failure("baseline", b, nb_failed), cand_problem) if p]))
    return pairs


def compare_correctness(base, cand, args):
    results = []
    for b, c, problems in pair_dumps(base, cand, args):
        entry = {"case": b["case"], "size": b["size"], "baseline_threads": b["threads"],
                 "candidate_threads": c["threads"] if c else None,
                 "fields": [], "observables": [], "problems": list(problems)}
        if c is not None and b["returncode"] == 0 and c["returncode"] == 0:
            entry["fields"], entry["observables"], dump_problems = compare_dump(
                base["_root"] / b["dir"], cand["_root"] / c["dir"], args)
            entry["problems"] += dump_problems
        entry["pass"] = not entry["problems"] and all(f["pass"] for f in entry["fields"] + entry["observables"])
        results.append(entry)
    results.sort(key=lambda r: (r["case"], r["size"], r["candidate_threads"] or 0))
    return results


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------
def finite_json(x):
    """Replace inf (from non-finite differences) by the string "inf" for strict JSON."""
    if isinstance(x, float) and not math.isfinite(x):
        return "inf"
    if isinstance(x, dict):
        return {k: finite_json(v) for k, v in x.items() if not k.startswith("_")}
    if isinstance(x, (list, tuple)):
        return [finite_json(v) for v in x]
    return x


def fmt(x, digits=3):
    return "inf" if x == math.inf else f"{x:.{digits}g}"


def markdown_report(base, cand, timing, warnings, correctness, context, args):
    def commit(r):
        return (r.get("build", {}).get("cracklet_source") or {}).get("commit")
    lines = ["# Benchmark comparison", "",
             f"Baseline: {base.get('label') or base['_root']} ({commit(base)}), "
             f"candidate: {cand.get('label') or cand['_root']} ({commit(cand)}).", ""]
    if args.cases or args.threads:
        lines += [f"Partial comparison: only cases {', '.join(args.cases) or 'all'} and thread counts "
                  f"{', '.join(map(str, args.threads)) or 'all'}.", ""]
    for text in context:
        lines.append(f"- {text}")
    if context:
        lines.append("")

    if timing is not None:
        lines += [f"## Timing (pass: speedup >= {args.min_speedup:g})", "",
                  "| case | size | threads | baseline s | candidate s | speedup | speedup (min) "
                  "| speedup, last fifth | baseline RSS MiB | candidate RSS MiB | RSS ratio | pass |",
                  "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
        for r in timing:
            if "speedup" in r:
                tail = f"{r['tail_speedup']:.2f}" if "tail_speedup" in r else ""
                cells = (f"{r['baseline_median_s']:.2f} | {r['candidate_median_s']:.2f} | {r['speedup']:.2f} "
                         f"| {r['speedup_min']:.2f} | {tail} | {r['baseline_rss_mib']:.0f} "
                         f"| {r['candidate_rss_mib']:.0f} | {r['rss_ratio']:.2f}")
            else:
                cells = " | | | | | | | "
            verdict = "yes" if r["pass"] else "NO: " + "; ".join(r["problems"])
            lines.append(f"| {r['case']} | {r['size']} | {r['threads']} | {cells} | {verdict} |")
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
            verdict = "yes" if r["pass"] else "NO" + (": " + "; ".join(r["problems"]) if r["problems"] else "")
            lines.append(
                f"| {r['case']} | {r['size']} | {r['baseline_threads']}/{r['candidate_threads'] or '-'} "
                f"| {wf['field'] if wf else '-'} | {fmt(wf['max_rel']) if wf else '-'} "
                f"| {fmt(wf['rel_l2']) if wf else '-'} | {wo['column'] if wo else '-'} "
                f"| {fmt(wo['max_rel']) if wo else '-'} | {verdict} |")
        lines.append("")
        nonfinite = [(r, f["field"]) for r in correctness for f in r["fields"] if f.get("nonfinite")]
        for r, name in nonfinite:
            lines.append(f"- non-finite values: {r['case']} {r['size']} t{r['candidate_threads']} {name}")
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

    if warnings:
        lines += ["## Warnings", ""] + [f"- {w}" for w in warnings] + [""]
    return "\n".join(lines)


def int_list(text):
    return [int(x) for x in text.split(",") if x]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("baseline", help="baseline result directory or results.json")
    p.add_argument("candidate", help="candidate result directory or results.json")
    p.add_argument("--min-speedup", type=float, default=1.0, help="required speedup per row (default 1.0)")
    p.add_argument("--field-tol", type=float, default=1e-9,
                   help="max |a-b| / max |a| per field (default 1e-9)")
    p.add_argument("--l2-tol", type=float, default=1e-10, help="||a-b|| / ||a|| per field (default 1e-10)")
    p.add_argument("--obs-tol", type=float, default=1e-9,
                   help="max |a-b| / max |a| per observable column (default 1e-9)")
    p.add_argument("--cases", type=lambda s: s.split(","), default=[],
                   help="compare only these cases (comma separated); the report says it is partial")
    p.add_argument("--threads", type=int_list, default=[],
                   help="compare only these thread counts (comma separated)")
    p.add_argument("--skip-field", action="append", default=[], help="field name to leave out (repeatable)")
    p.add_argument("--cross-threads", action="store_true",
                   help="compare every candidate dump with the baseline dump with the fewest threads")
    p.add_argument("--allow-mismatch", action="store_true",
                   help="compare even when machine, compiler, build, OpenMP setup or tier differ")
    p.add_argument("--allow-nonfinite", action="store_true",
                   help="accept NaN and infinity where both sets have the same non-finite value")
    p.add_argument("--allow-cpu-flags", action="store_true",
                   help="do not fail rows whose runs failed the CPU time check")
    p.add_argument("--timing-only", action="store_true")
    p.add_argument("--correctness-only", action="store_true")
    p.add_argument("--worst", type=int, default=10, help="number of worst offenders to list (default 10)")
    p.add_argument("--markdown", type=Path, help="also write the Markdown report here")
    p.add_argument("--json", type=Path, help="write the JSON summary here")
    args = p.parse_args()
    if args.timing_only and args.correctness_only:
        p.error("--timing-only and --correctness-only exclude each other")

    base, cand = load_results(args.baseline), load_results(args.candidate)
    refuse, notes = comparability(base, cand)
    if refuse and not args.allow_mismatch:
        print("compare.py: the result sets are not comparable (use --allow-mismatch to compare anyway):",
              file=sys.stderr)
        for r in refuse:
            print(f"  {r}", file=sys.stderr)
        return 2
    context = [f"not comparable, compared anyway: {r}" for r in refuse] + [f"differs: {n}" for n in notes]
    if same_library(base, cand):
        context.append("baseline and candidate loaded the same libcRacklet (identical SHA-256): "
                       "this compares one library with itself")

    timing = correctness = None
    warnings = []
    if not args.correctness_only:
        timing, warnings = compare_timing(base, cand, args)
        if not same_session(base, cand):
            context.append(f"baseline and candidate timings were not measured in the same session "
                           f"(baseline {session_span(base)}, candidate {session_span(cand)})")
    if not args.timing_only:
        correctness = compare_correctness(base, cand, args)

    timing_pass = timing is None or (bool(timing) and all(r["pass"] for r in timing))
    corr_pass = correctness is None or (bool(correctness) and all(r["pass"] for r in correctness))
    if timing is not None and not timing:
        warnings.append("no timing rows to compare")
    if correctness is not None and not correctness:
        warnings.append("no dumps to compare")

    report = markdown_report(base, cand, timing, warnings, correctness, context, args)
    verdict = []
    if timing is not None:
        verdict.append(f"timing: {'PASS' if timing_pass else 'FAIL'}"
                       + ("" if same_session(base, cand) else " (different sessions)"))
    if correctness is not None:
        verdict.append(f"correctness: {'PASS' if corr_pass else 'FAIL'}")
    if args.cases or args.threads:
        verdict.append("partial comparison")
    report += f"\nResult: {', '.join(verdict)}\n"
    print(report)
    if args.markdown:
        args.markdown.write_text(report)
    if args.json:
        args.json.write_text(json.dumps(finite_json({
            "baseline": {"label": base.get("label"), "build": base.get("build"), "sessions": base["sessions"]},
            "candidate": {"label": cand.get("label"), "build": cand.get("build"), "sessions": cand["sessions"]},
            "settings": {k: (str(v) if isinstance(v, Path) else v) for k, v in vars(args).items()},
            "comparability": {"not_comparable": refuse, "notes": notes},
            "same_session": same_session(base, cand),
            "same_cracklet_library": same_library(base, cand),
            "timing": timing, "correctness": correctness, "warnings": warnings,
            "timing_pass": timing_pass, "correctness_pass": corr_pass,
        }), indent=1) + "\n")
    return 0 if timing_pass and corr_pass else 1


if __name__ == "__main__":
    sys.exit(main())
