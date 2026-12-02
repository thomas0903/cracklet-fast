#!/usr/bin/env python3
"""Time two or more builds back to back on one case, size and thread count.

Written for a shared many-core machine where every series runs in its own
container pinned to a set of idle cores: the builds alternate within each
repetition (A B, then B A, ...), so a change of load from other users hits
both, and every run records the load average just before it starts.

    pair_run.py --build upstream=DIR --build fork=DIR --case rough_surface_3d \\
                --nx 1024 --nz 1024 --steps 1000 --threads 16 --reps 3 --dump \\
                --out OUT [--prefix 'numactl --interleave=all'] [--env OMP_PROC_BIND=close] \\
                [--numa-every 20]

OUT/<label>/ gets a results.json in the format of benchmarks/run.py (tier
"custom"), so benchmarks/compare.py works on two labels as on two run.py
result sets. With --dump each build first makes one untimed run with --dump;
after all runs, compare.py compares the first label with each other one
(OUT/compare-<label>.md), the SHA-256 of every dump file is written to
OUT/<label>/dump_sha256.txt (to check bitwise identity across thread counts
measured in other containers) and, unless --keep-dumps is given, the large
binary dump files are deleted so that only small files remain.

Several labels may use the same build with a different placement: --label-prefix
LABEL=numactl+--interleave=0,1 puts a command (+ for blanks) in front of the
runs of one label, --label-env LABEL=OMP_PROC_BIND=close,OMP_PLACES=cores adds
environment variables to them.

--numa-every S reads /proc/<pid>/numa_maps of every timed run every S seconds
and records the resident memory of the process per NUMA node.
"""
import argparse
import datetime
import hashlib
import json
import os
import re
import shlex
import shutil
import statistics
import subprocess
import sys
import threading
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import run as harness  # noqa: E402  benchmarks/run.py


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def numa_resident(pid, top=6):
    """Resident MiB of a process per NUMA node, from /proc/<pid>/numa_maps, and
    the same for its largest mappings (the engine's arrays are separate mappings)."""
    per_node, regions = {}, []
    try:
        text = Path(f"/proc/{pid}/numa_maps").read_text()
    except OSError:
        return None
    for line in text.splitlines():
        page_kib = 4
        m = re.search(r"kernelpagesize_kB=(\d+)", line)
        if m:
            page_kib = int(m.group(1))
        region = {}
        for node, pages in re.findall(r"\bN(\d+)=(\d+)", line):
            mib = int(pages) * page_kib / 1024
            per_node[node] = per_node.get(node, 0) + mib
            region[node] = region.get(node, 0) + mib
        if region:
            regions.append((sum(region.values()), line.split()[0], region))
    regions.sort(key=lambda r: -r[0])
    return {"total": {k: round(v, 1) for k, v in sorted(per_node.items())},
            "largest": [{"addr": a, "mib": {k: round(v, 1) for k, v in sorted(r.items())}}
                        for _, a, r in regions[:top]]}


def allowed(field):
    for line in Path("/proc/self/status").read_text().splitlines():
        if line.startswith(field + ":"):
            return line.split(":", 1)[1].strip()
    return None


def measure(cmd, cwd, env, log_path, timeout, numa_every):
    """Wall time, peak RSS and CPU time of one run (os.wait4), as run.py measures."""
    samples = []
    with open(log_path, "wb") as log:
        load = os.getloadavg()
        started = now()
        start = time.perf_counter()
        proc = subprocess.Popen(cmd, cwd=cwd, env=env, stdout=log, stderr=subprocess.STDOUT)
        done = threading.Event()

        def sample():
            while not done.wait(numa_every):
                s = numa_resident(proc.pid)
                if s:
                    samples.append({"t_s": round(time.perf_counter() - start, 1), "mib": s})

        sampler = threading.Thread(target=sample, daemon=True) if numa_every else None
        if sampler:
            sampler.start()
        timer = threading.Timer(timeout, proc.kill)
        timer.start()
        _, status, rusage = os.wait4(proc.pid, 0)
        wall = time.perf_counter() - start
        done.set()
        timer.cancel()
    rc = os.WEXITSTATUS(status) if os.WIFEXITED(status) else -os.WTERMSIG(status)
    rec = {"wall_s": wall, "max_rss_mib": rusage.ru_maxrss / 1024, "user_s": rusage.ru_utime,
           "sys_s": rusage.ru_stime, "returncode": rc, "loadavg_1min_before": load[0],
           "loadavg_before": list(load), "started_utc": started,
           "env": {k: v for k, v in env.items() if k.startswith(("OMP_", "GOMP_", "KMP_"))}}
    if numa_every:
        rec["numa_samples"] = samples
    threads = int(env["OMP_NUM_THREADS"])
    rec["cpu_check"] = harness.cpu_check(threads, rec["user_s"], rec["sys_s"], wall)
    rec["phases"] = {}
    match = harness.BENCH_LINE.findall(Path(log_path).read_text(errors="replace"))
    for item in (match[-1].split() if match else []):
        key, _, value = item.partition("=")
        rec["phases"][key] = float(value)
    return rec


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--build", action="append", required=True, help="LABEL=DIR, repeat; first is the baseline")
    p.add_argument("--case", required=True)
    p.add_argument("--nx", type=int, required=True)
    p.add_argument("--nz", type=int, default=1)
    p.add_argument("--steps", type=int, required=True)
    p.add_argument("--threads", type=int, required=True)
    p.add_argument("--reps", type=int, default=3)
    p.add_argument("--dump", action="store_true")
    p.add_argument("--keep-dumps", action="store_true")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--prefix", default="", help="command put in front of every run, e.g. numactl options")
    p.add_argument("--env", action="append", default=[], help="KEY=VALUE for every run, repeat")
    p.add_argument("--label-prefix", action="append", default=[], help="LABEL=CMD+ARG+... repeat")
    p.add_argument("--label-env", action="append", default=[], help="LABEL=KEY=VALUE,KEY=VALUE repeat")
    p.add_argument("--numa-every", type=float, default=0)
    p.add_argument("--timeout", type=float, default=7200)
    p.add_argument("--note", default="", help="free text stored in results.json (cores, nodes, ...)")
    args = p.parse_args()

    builds = [b.split("=", 1) for b in args.build]
    size = harness.size_label(args.nx, args.nz, args.steps)
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads))
    env.update(kv.split("=", 1) for kv in args.env)
    prefix = shlex.split(args.prefix)
    label_prefix = {k: v.split("+") for k, v in (x.split("=", 1) for x in args.label_prefix)}
    label_env = {k: dict(kv.split("=", 1) for kv in v.split(",")) for k, v in (x.split("=", 1) for x in args.label_env)}
    work = args.out / "work"
    work.mkdir(parents=True, exist_ok=True)
    placement = {"cpus_allowed": allowed("Cpus_allowed_list"), "mems_allowed": allowed("Mems_allowed_list"),
                 "usable_cpus": harness.usable_cpus(), "prefix": args.prefix, "note": args.note}
    print(f"pair_run: {args.case} {size} t={args.threads} placement {placement}", flush=True)

    results = {}
    for label, build in builds:
        case_dir = harness.locate_cases(Path(build))
        session = {"session": args.out.name, "started_utc": now(), "machine": harness.machine_info(),
                   "build": harness.build_info(case_dir), "settings": vars(args) | {"out": str(args.out)}}
        results[label] = {"label": label, "tier": "custom", "created_utc": now(),
                          "machine": session["machine"], "build": session["build"],
                          "settings": {"reps": args.reps}, "placement": placement,
                          "sessions": [session], "runs": [], "dumps": [], "_case_dir": case_dir}
        (args.out / label / "logs").mkdir(parents=True, exist_ok=True)

    def execute(label, tag, dump):
        r = results[label]
        pre = label_prefix.get(label, prefix)
        run_env = dict(env, **label_env.get(label, {}))
        run_dir = work / f"{label}-{tag}"
        shutil.rmtree(run_dir, ignore_errors=True)
        run_dir.mkdir()
        exe = r["_case_dir"] / f"bench_{harness.CASE_EXECUTABLE.get(args.case, args.case)}"
        cmd = pre + [str(exe), "--nx", str(args.nx), "--steps", str(args.steps), "--out", str(run_dir)]
        if args.nz > 1:
            cmd += ["--nz", str(args.nz)]
        cmd += harness.CASE_ARGS.get(args.case, [])
        if dump:
            cmd.append("--dump")
        log = args.out / label / "logs" / f"{args.case}-{size}-t{args.threads}-{tag}.log"
        rec = measure(cmd, r["_case_dir"], run_env, log, args.timeout, 0 if dump else args.numa_every)
        rec.update({"case": args.case, "size": size, "nx": args.nx, "nz": args.nz, "steps": args.steps,
                    "threads": args.threads, "prefix": " ".join(pre), "command": " ".join(cmd[len(pre):]).replace(str(r["_case_dir"]) + "/", "")})
        print(f"  {now()} {label:10s} {tag:6s} {rec['wall_s']:9.2f} s {rec['max_rss_mib']:9.0f} MiB "
              f"load {rec['loadavg_1min_before']:.1f} phases {rec['phases']} rc={rec['returncode']}", flush=True)
        return rec, run_dir

    def write(label):
        r = results[label]
        r["summary"] = harness.summarise(r["runs"])
        r["sessions"][0]["ended_utc"] = now()
        out = {k: v for k, v in r.items() if not k.startswith("_")}
        (args.out / label / "results.json").write_text(json.dumps(out, indent=1, default=str) + "\n")

    if args.dump:
        for label, _ in builds:
            rec, run_dir = execute(label, "dump", True)
            dest = args.out / label / "dumps" / args.case / size / f"t{args.threads}"
            shutil.rmtree(dest, ignore_errors=True)
            dest.mkdir(parents=True)
            for name in ("fields", "observables.txt", "case.json"):
                if (run_dir / name).exists():
                    shutil.move(str(run_dir / name), str(dest / name))
            dtypes = {f.name: dt for pat, dt in harness.CASE_OUTPUTS.get(args.case, {}).items()
                      for f in run_dir.glob(pat)}
            if dtypes:
                (dest / "outputs").mkdir()
                for name in dtypes:
                    shutil.move(str(run_dir / name), str(dest / "outputs" / name))
                (dest / "outputs" / "dtypes.json").write_text(json.dumps(dtypes, indent=1) + "\n")
            shutil.rmtree(run_dir)
            rec["dir"] = str(dest.relative_to(args.out / label))
            results[label]["dumps"].append(rec)
            write(label)

    for rep in range(args.reps):
        order = builds if rep % 2 == 0 else builds[::-1]
        for label, _ in order:
            rec, run_dir = execute(label, f"rep{rep}", False)
            shutil.rmtree(run_dir)
            rec["rep"] = rep
            results[label]["runs"].append(rec)
            write(label)
    shutil.rmtree(work, ignore_errors=True)

    # Medians and spread per build
    lines = []
    for label, _ in builds:
        for s in results[label]["summary"]:
            if "wall_median_s" in s:
                lines.append(f"{label} {s['case']} {s['size']} t={s['threads']}: median {s['wall_median_s']:.2f} s "
                             f"(min {s['wall_min_s']:.2f}, max {s['wall_max_s']:.2f}), solve median "
                             f"{s.get('solve_s_median', float('nan')):.2f} s, peak RSS {s['max_rss_mib']:.0f} MiB")
    base_label = builds[0][0]
    base = next((s for s in results[base_label]["summary"] if "wall_median_s" in s), None)
    for label, _ in builds[1:]:
        cand = next((s for s in results[label]["summary"] if "wall_median_s" in s), None)
        if base and cand:
            lines.append(f"speedup {base_label}/{label}: median {base['wall_median_s'] / cand['wall_median_s']:.2f} "
                         f"(from the fastest runs {base['wall_min_s'] / cand['wall_min_s']:.2f})")
    (args.out / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)

    if args.dump:
        for label, _ in builds:
            root = args.out / label / "dumps"
            sums = [f"{sha256(f)}  {f.relative_to(root)}" for f in sorted(root.rglob("*")) if f.is_file()]
            (args.out / label / "dump_sha256.txt").write_text("\n".join(sums) + "\n")
        for label, _ in builds[1:]:
            cmd = [sys.executable, str(HERE.parent / "compare.py"), str(args.out / base_label), str(args.out / label),
                   "--correctness-only", "--json", str(args.out / f"compare-{label}.json")]
            res = subprocess.run(cmd, capture_output=True, text=True)
            (args.out / f"compare-{label}.md").write_text(res.stdout + res.stderr)
            print(f"compare.py {base_label} vs {label}: exit {res.returncode}, "
                  f"{(res.stdout.strip().splitlines() or [''])[-1]}", flush=True)
        if not args.keep_dumps:
            for label, _ in builds:
                for f in (args.out / label / "dumps").rglob("*"):
                    if f.suffix in (".f64", ".cra"):
                        f.unlink()


if __name__ == "__main__":
    main()
