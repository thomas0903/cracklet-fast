#!/usr/bin/env python3
"""Run the cRacklet benchmark matrix and write one JSON result file.

For every case x size x thread count the matrix runs the case executable
`--reps` times, measures the wall time of the whole process and its peak RSS
(os.wait4), and records the per-phase times the case prints itself. Before the
timing runs, one extra run per case, size and selected thread count writes the
final fields and the observable time series ("dumps") for compare.py.

Output directory layout:
    results.json                 machine, build, settings, runs, summary, dumps
    summary.md                   median wall time and peak RSS table
    dumps/<case>/<size>/t<N>/    fields/*.f64 + *.json, observables.txt,
                                 st/ (binary space-time dumps, if the case writes them)
    logs/                        stdout of every run

Python 3.8+ standard library only (numpy is needed by compare.py, not here).
"""

import argparse
import datetime
import json
import os
import platform
import re
import shlex
import shutil
import statistics
import subprocess
import sys
import threading
import time
from pathlib import Path

CASES = [
    "asperity_3d",
    "asperity_restart_3d",
    "bimaterial_3d",
    "rate_state_3d",
    "rough_surface_3d",
    "bimaterial_2d",
    "rate_state_2d",
    "viscoelastic_2d",
]

# (nx, nz, steps[, threads]) per case and tier; nz = 1 marks a 2D case. An
# entry with a thread tuple runs only at those thread counts.
# standard: upstream 1-thread runs of about 10 to 60 s on a 16 vCPU EPYC Milan,
#   except rough_surface_3d, sized like a production run (about 10 min at
#   1 thread), whose mode histories are mostly filled after 2000 steps.
# large: a few minutes per upstream 1-thread run; rough_surface_3d at 512^2
#   (about 6 GB) only at 4 and 16 threads.
# xlarge: rough_surface_3d at 1024^2 (about 24 GB for upstream), 16 threads;
#   meant to be run once with --reps 1.
TIERS = {
    "smoke": {
        "asperity_3d": [(64, 16, 100)],
        "asperity_restart_3d": [(64, 16, 100)],
        "bimaterial_3d": [(32, 16, 100)],
        "rate_state_3d": [(32, 32, 50)],
        "rough_surface_3d": [(32, 32, 100)],
        "bimaterial_2d": [(512, 1, 500)],
        "rate_state_2d": [(128, 1, 2000)],
        "viscoelastic_2d": [(32, 1, 2000)],
    },
    "standard": {
        "asperity_3d": [(256, 64, 600)],
        "asperity_restart_3d": [(256, 64, 400)],
        "bimaterial_3d": [(128, 128, 400)],
        "rate_state_3d": [(128, 128, 400)],
        "rough_surface_3d": [(256, 256, 2000, (1, 4, 16))],
        "bimaterial_2d": [(2048, 1, 3500)],
        "rate_state_2d": [(256, 1, 20001)],
        "viscoelastic_2d": [(512, 1, 5000)],
    },
    "large": {
        "asperity_3d": [(512, 128, 600)],
        "bimaterial_3d": [(256, 256, 400)],
        "rate_state_3d": [(256, 256, 400)],
        "rough_surface_3d": [(512, 512, 2000, (4, 16))],
    },
    "xlarge": {
        "rough_surface_3d": [(1024, 1024, 1000, (16,))],
    },
}

# Extra arguments for every run of a case. rough_surface_3d writes the binary
# space-time dumps of a production run, so they are part of its timing.
CASE_ARGS = {"rough_surface_3d": ["--st-dumps"]}

DEFAULT_THREADS = [1, 2, 4, 8, 16]
BENCH_LINE = re.compile(r"^\[bench\](.*)$", re.MULTILINE)


def size_label(nx, nz, steps):
    return f"{nx}x{nz}_s{steps}"


def usable_cpus():
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:  # macOS
        return os.cpu_count() or 1


# --------------------------------------------------------------------------
# Machine and build information
# --------------------------------------------------------------------------
def command_output(args, cwd=None):
    try:
        out = subprocess.run(args, cwd=cwd, capture_output=True, text=True, timeout=30)
        return out.stdout.strip() if out.returncode == 0 else None
    except (OSError, subprocess.SubprocessError):
        return None


def cpu_model():
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return command_output(["sysctl", "-n", "machdep.cpu.brand_string"]) or platform.processor()


def memory_gib():
    try:
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemTotal:"):
                return round(int(line.split()[1]) / 2**20, 1)
    except OSError:
        pass
    mem = command_output(["sysctl", "-n", "hw.memsize"])
    return round(int(mem) / 2**30, 1) if mem else None


def os_name():
    try:
        for line in Path("/etc/os-release").read_text().splitlines():
            if line.startswith("PRETTY_NAME="):
                return line.split("=", 1)[1].strip('"')
    except OSError:
        pass
    return platform.platform()


def machine_info():
    return {
        "cpu_model": cpu_model(),
        "logical_cpus": os.cpu_count(),
        "usable_cpus": usable_cpus(),
        "memory_gib": memory_gib(),
        "os": os_name(),
        "kernel": platform.release(),
        "arch": platform.machine(),
        "python": platform.python_version(),
    }


def read_cmake_cache(path):
    entries = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"^([A-Za-z0-9_\-.]+):[A-Z]+=(.*)$", line)
        if m:
            entries[m.group(1)] = m.group(2)
    return entries


def find_upwards(start, name):
    for d in [start, *start.parents]:
        if (d / name).exists():
            return d / name
    return None


def git_info(directory):
    if directory is None or not Path(directory).is_dir():
        return {"commit": None, "dirty": None}
    commit = command_output(["git", "rev-parse", "HEAD"], cwd=directory)
    status = command_output(["git", "status", "--porcelain", "--untracked-files=no"], cwd=directory)
    return {"commit": commit, "dirty": bool(status) if status is not None else None}


def build_info(case_dir):
    """Compiler, flags and source commit of the cRacklet library the cases link to."""
    info = {"case_dir": case_dir.name}
    bench_cache_path = find_upwards(case_dir, "CMakeCache.txt")
    if bench_cache_path is None:
        return info
    bench_cache = read_cmake_cache(bench_cache_path)
    lib_cache = bench_cache
    standalone = "cRacklet_DIR" in bench_cache and "cRacklet_SOURCE_DIR" not in bench_cache
    if standalone:
        lib_cache_path = Path(bench_cache["cRacklet_DIR"]) / "CMakeCache.txt"
        lib_cache = read_cmake_cache(lib_cache_path) if lib_cache_path.exists() else {}
    build_type = lib_cache.get("CMAKE_BUILD_TYPE", "")
    compiler = lib_cache.get("CMAKE_CXX_COMPILER")
    version = command_output([compiler, "--version"]) if compiler else None
    info.update({
        "benchmarks_built": "standalone" if standalone else "in-tree",
        "compiler": Path(compiler).name if compiler else None,
        "compiler_version": version.splitlines()[0] if version else None,
        "build_type": build_type,
        "cxx_flags": " ".join(filter(None, [
            lib_cache.get("CMAKE_CXX_FLAGS", ""),
            lib_cache.get(f"CMAKE_CXX_FLAGS_{build_type.upper()}", "")])).strip(),
        "multi_threaded": lib_cache.get("CRACKLET_MULTI_THREADED") in ("ON", "TRUE", "1"),
        "benchmark_cxx_flags": " ".join(filter(None, [
            bench_cache.get("CMAKE_CXX_FLAGS", ""),
            bench_cache.get(f"CMAKE_CXX_FLAGS_{bench_cache.get('CMAKE_BUILD_TYPE', '').upper()}", "")])).strip(),
        "cracklet_source": git_info(lib_cache.get("cRacklet_SOURCE_DIR")),
    })
    return info


# --------------------------------------------------------------------------
# Running one process
# --------------------------------------------------------------------------
def measure(cmd, cwd, env, log_path, timeout):
    """Run cmd once; wall time from start to exit, peak RSS and CPU time from os.wait4."""
    with open(log_path, "wb") as log:
        load = os.getloadavg()[0]
        started = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
        start = time.perf_counter()
        proc = subprocess.Popen(cmd, cwd=cwd, env=env, stdout=log, stderr=subprocess.STDOUT)
        timer = threading.Timer(timeout, proc.kill) if timeout else None
        if timer:
            timer.start()
        _, status, rusage = os.wait4(proc.pid, 0)
        wall = time.perf_counter() - start
        if timer:
            timer.cancel()
    proc.returncode = os.WEXITSTATUS(status) if os.WIFEXITED(status) else -os.WTERMSIG(status)
    # ru_maxrss is in KiB on Linux and in bytes on macOS.
    rss_bytes = rusage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    return {
        "wall_s": wall,
        "max_rss_mib": rss_bytes / 2**20,
        "user_s": rusage.ru_utime,
        "sys_s": rusage.ru_stime,
        "returncode": proc.returncode,
        "loadavg_1min_before": load,
        "started_utc": started,
    }


def run_process(cmd, cwd, threads, log_path, timeout, prefix):
    """Run cmd with OMP_NUM_THREADS set and return its measurement and [bench] phases.

    With a prefix (a command such as a lock wrapper that may wait before it
    runs its arguments), run.py starts itself under the prefix in --measure
    mode, so the measured time starts only once the prefix lets the run go.
    """
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    if prefix:
        result_path = Path(f"{log_path}.measure.json")
        wrapper = [*shlex.split(prefix), sys.executable, str(Path(__file__).resolve()), "--measure",
                   str(result_path), str(log_path), str(timeout), "--", *cmd]
        status = subprocess.run(wrapper, cwd=cwd, env=env).returncode
        if result_path.exists():
            rec = json.loads(result_path.read_text())
            result_path.unlink()
        else:
            rec = {"wall_s": 0.0, "max_rss_mib": 0.0, "user_s": 0.0, "sys_s": 0.0,
                   "returncode": status or 1, "loadavg_1min_before": None}
    else:
        rec = measure(cmd, cwd, env, log_path, timeout)
    # More CPU time than the thread count allows means OMP_NUM_THREADS did not
    # reach the case.
    if rec["wall_s"] > 0 and (rec["user_s"] + rec["sys_s"]) > 1.25 * threads * rec["wall_s"] + 0.5:
        print(f"run.py: warning: {cmd[0]} used {rec['user_s'] + rec['sys_s']:.1f} s CPU in "
              f"{rec['wall_s']:.1f} s with {threads} thread(s)", flush=True)
        rec["cpu_exceeds_threads"] = True
    rec["phases"] = {}
    if Path(log_path).exists():
        match = BENCH_LINE.findall(Path(log_path).read_text(errors="replace"))
        for item in (match[-1].split() if match else []):
            key, _, value = item.partition("=")
            rec["phases"][key] = float(value)
    return rec


def measure_main(argv):
    """--measure RESULT LOG TIMEOUT -- CMD...: measure CMD and write the result as JSON."""
    result_path, log_path, timeout = argv[0], argv[1], float(argv[2])
    rec = measure(argv[4:], os.getcwd(), os.environ, log_path, timeout)
    Path(result_path).write_text(json.dumps(rec))
    return 0


# --------------------------------------------------------------------------
# Matrix
# --------------------------------------------------------------------------
def locate_cases(build):
    for d in (build / "benchmarks" / "cases", build / "cases", build):
        if (d / "bench_asperity_3d").exists():
            return d
    sys.exit(f"run.py: no bench_asperity_3d under {build} (looked in benchmarks/cases, cases, .)")


def parse_int_list(text):
    return [int(x) for x in text.split(",") if x]


def select_dump_threads(spec, threads):
    if spec == "none":
        return []
    if spec == "all":
        return list(threads)
    if spec == "minmax":
        return sorted({min(threads), max(threads)})
    return [t for t in parse_int_list(spec) if t in threads]


def markdown_summary(results):
    """Median wall time per thread count and peak RSS, one row per case and size."""
    rows = {}
    for s in results["summary"]:
        rows.setdefault((s["case"], s["size"]), {})[s["threads"]] = s
    threads = sorted({s["threads"] for s in results["summary"]})
    m, b = results["machine"], results["build"]
    lines = [f"# Benchmark results: {results['label'] or results['tier']}", "",
             f"Tier `{results['tier']}`, repetitions: {results['settings']['reps']}, created {results['created_utc']}.",
             f"Machine: {m['cpu_model']}, {m['usable_cpus']} usable vCPUs, {m['memory_gib']} GiB, {m['os']}.",
             f"Build: cRacklet {(b.get('cracklet_source') or {}).get('commit')}, {b.get('compiler_version')}, "
             f"{b.get('build_type')} `{b.get('cxx_flags')}`, OpenMP {'on' if b.get('multi_threaded') else 'off'}.",
             "",
             "Median wall time of the whole process in seconds (min to max over the repetitions in brackets "
             "when they differ by more than 5%), and the largest peak RSS over all runs of the row.",
             "",
             "| case | size | " + " | ".join(f"{t} thr" for t in threads) + " | peak RSS MiB |",
             "|---|---|" + "---:|" * (len(threads) + 1)]
    for (case, size), by_t in rows.items():
        cells = []
        for t in threads:
            s = by_t.get(t)
            if s is None:
                cells.append("")
            elif "wall_median_s" not in s:
                cells.append("failed")
            else:
                cell = f"{s['wall_median_s']:.2f}"
                if s["wall_max_s"] > 1.05 * s["wall_min_s"]:
                    cell += f" ({s['wall_min_s']:.2f} to {s['wall_max_s']:.2f})"
                cells.append(cell)
        rss = max((s.get("max_rss_mib", 0) for s in by_t.values()), default=0)
        lines.append(f"| {case} | {size} | " + " | ".join(cells) + f" | {rss:.0f} |")
    return "\n".join(lines) + "\n"


def summarise(runs):
    groups = {}
    for r in runs:
        groups.setdefault((r["case"], r["size"], r["threads"]), []).append(r)
    summary = []
    for (case, size, threads), rs in groups.items():
        ok = [r for r in rs if r["returncode"] == 0]
        entry = {"case": case, "size": size, "nx": rs[0]["nx"], "nz": rs[0]["nz"],
                 "steps": rs[0]["steps"], "threads": threads, "reps": len(rs),
                 "failed": len(rs) - len(ok)}
        if ok:
            walls = [r["wall_s"] for r in ok]
            rss = [r["max_rss_mib"] for r in ok]
            entry.update({
                "wall_min_s": min(walls),
                "wall_median_s": statistics.median(walls),
                "wall_max_s": max(walls),
                "max_rss_mib": max(rss),
                "max_rss_median_mib": statistics.median(rss),
            })
            for key in ok[0]["phases"]:
                values = [r["phases"].get(key) for r in ok if key in r["phases"]]
                entry[f"{key}_median"] = statistics.median(values)
        summary.append(entry)
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--build", required=True, type=Path,
                   help="build directory holding the case executables (in-tree or standalone build)")
    p.add_argument("--out", required=True, type=Path, help="result directory to create")
    p.add_argument("--tier", choices=sorted(TIERS), default="smoke")
    p.add_argument("--cases", default="all", help="comma separated case names (default: all in the tier)")
    p.add_argument("--threads", help="comma separated thread counts (default: 1,2,4,8,16 up to the core count)")
    p.add_argument("--reps", type=int, default=3, help="timing repetitions (default 3)")
    p.add_argument("--dump-threads", default="minmax",
                   help="thread counts that get a field dump run: minmax (default), all, none, or a list")
    p.add_argument("--label", default="", help="free text stored in results.json, e.g. 'upstream'")
    p.add_argument("--exclusive-prefix", default="",
                   help="command put in front of every timing run, e.g. 'flock /path/to/lock'; "
                        "the measured time starts after it lets the run go")
    p.add_argument("--shared-prefix", default="",
                   help="command put in front of every field dump run (untimed)")
    p.add_argument("--timeout", type=float, default=3600, help="seconds before a run is killed (default 3600)")
    p.add_argument("--resume", action="store_true",
                   help="continue an interrupted run in --out: keep its successful runs and dumps, run the rest")
    p.add_argument("--dry-run", action="store_true", help="print the matrix and exit")
    args = p.parse_args()

    tier = TIERS[args.tier]
    cases = [c for c in CASES if c in tier] if args.cases == "all" else args.cases.split(",")
    unknown = [c for c in cases if c not in tier]
    if unknown:
        sys.exit(f"run.py: cases not in tier {args.tier}: {', '.join(unknown)}")
    cpus = usable_cpus()
    threads = parse_int_list(args.threads) if args.threads else [t for t in DEFAULT_THREADS if t <= cpus]
    configs = []  # (case, nx, nz, steps, thread counts, dump thread counts)
    for c in cases:
        for nx, nz, steps, *only in tier[c]:
            ts = [t for t in only[0] if t <= cpus and (not args.threads or t in threads)] if only else threads
            if ts:
                configs.append((c, nx, nz, steps, ts, select_dump_threads(args.dump_threads, ts)))

    n_runs = sum(len(ts) * args.reps + len(ds) for *_, ts, ds in configs)
    print(f"tier {args.tier}: {len(configs)} case sizes, {args.reps} reps, {n_runs} runs")
    for c, nx, nz, steps, ts, ds in configs:
        print(f"  {c:22s} {size_label(nx, nz, steps):16s} threads {ts}, dumps at {ds or 'none'}")
    if args.dry_run:
        return 0

    case_dir = locate_cases(args.build.resolve())
    out = args.out.resolve()
    previous = None
    if args.resume and (out / "results.json").exists():
        previous = json.loads((out / "results.json").read_text())
    elif out.exists() and any(out.iterdir()):
        sys.exit(f"run.py: {out} exists and is not empty (use --resume to continue it)")
    work, logs = out / "work", out / "logs"
    for d in (work, logs):
        d.mkdir(parents=True, exist_ok=True)

    results = {
        "schema": 1,
        "label": args.label,
        "tier": args.tier,
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "machine": machine_info(),
        "build": build_info(case_dir),
        "harness": git_info(Path(__file__).resolve().parent),
        "settings": {
            "threads": threads, "reps": args.reps, "dump_threads": args.dump_threads,
            "omp_env": {k: v for k, v in os.environ.items() if k.startswith(("OMP_", "GOMP_", "KMP_"))
                        and k != "OMP_NUM_THREADS"},
        },
        "runs": [], "summary": [], "dumps": [],
    }
    if previous:
        # Keep the original metadata; the resumed part must use the same build.
        for key in ("created_utc", "machine", "build", "harness", "settings"):
            results[key] = previous[key]
        results["settings"]["reps"] = args.reps
        results["resumed_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
        results["runs"] = [r for r in previous["runs"] if r["returncode"] == 0]
        results["dumps"] = [d for d in previous["dumps"] if d["returncode"] == 0]
    done_runs = {(r["case"], r["size"], r["threads"], r["rep"]) for r in results["runs"]}
    done_dumps = {(d["case"], d["size"], d["threads"]) for d in results["dumps"]}

    def write_results():
        results["summary"] = summarise(results["runs"])
        tmp = out / "results.json.tmp"
        tmp.write_text(json.dumps(results, indent=1) + "\n")
        tmp.replace(out / "results.json")
        (out / "summary.md").write_text(markdown_summary(results))

    def execute(case, nx, nz, steps, t, tag, dump):
        run_dir = work / f"{case}-{size_label(nx, nz, steps)}-t{t}-{tag}"
        shutil.rmtree(run_dir, ignore_errors=True)
        run_dir.mkdir()
        cmd = [str(case_dir / f"bench_{case}"), "--nx", str(nx), "--steps", str(steps), "--out", str(run_dir)]
        if nz > 1:
            cmd += ["--nz", str(nz)]
        cmd += CASE_ARGS.get(case, [])
        if dump:
            cmd.append("--dump")
        log = logs / f"{case}-{size_label(nx, nz, steps)}-t{t}-{tag}.log"
        prefix = args.shared_prefix if dump else args.exclusive_prefix
        rec = run_process(cmd, case_dir, t, log, args.timeout, prefix)
        rec.update({"case": case, "size": size_label(nx, nz, steps), "nx": nx, "nz": nz,
                    "steps": steps, "threads": t})
        status = "ok" if rec["returncode"] == 0 else f"FAILED rc={rec['returncode']}, see {log.name}"
        print(f"  {case:22s} {rec['size']:16s} t={t:<3d} {tag:6s} {rec['wall_s']:9.2f} s "
              f"{rec['max_rss_mib']:9.1f} MiB  {status}", flush=True)
        return rec, run_dir

    # Field dumps first: they also check that every case runs before the timing.
    for case, nx, nz, steps, _, dump_threads in configs:
        for t in dump_threads:
            if (case, size_label(nx, nz, steps), t) in done_dumps:
                continue
            rec, run_dir = execute(case, nx, nz, steps, t, "dump", True)
            dest = out / "dumps" / case / rec["size"] / f"t{t}"
            shutil.rmtree(dest, ignore_errors=True)
            dest.mkdir(parents=True)
            for name in ("fields", "observables.txt", "case.json"):
                if (run_dir / name).exists():
                    shutil.move(str(run_dir / name), str(dest / name))
            st_files = sorted(run_dir.glob("ST_*.cra"))
            if st_files:
                (dest / "st").mkdir()
                for f in st_files:
                    shutil.move(str(f), str(dest / "st" / f.name))
            shutil.rmtree(run_dir)
            rec["dir"] = str(dest.relative_to(out))
            results["dumps"].append(rec)
            write_results()

    # Timing runs, repetitions interleaved so slow drifts spread over all configs.
    for rep in range(args.reps):
        for case, nx, nz, steps, run_threads, _ in configs:
            for t in run_threads:
                if (case, size_label(nx, nz, steps), t, rep) in done_runs:
                    continue
                rec, run_dir = execute(case, nx, nz, steps, t, f"rep{rep}", False)
                shutil.rmtree(run_dir)
                rec["rep"] = rep
                results["runs"].append(rec)
                write_results()

    shutil.rmtree(work, ignore_errors=True)
    failed = [r for r in results["runs"] + results["dumps"] if r["returncode"] != 0]
    print(f"wrote {out / 'results.json'}" + (f", {len(failed)} failed runs" if failed else ""))
    return 1 if failed else 0


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--measure":
        sys.exit(measure_main(sys.argv[2:]))
    sys.exit(main())
