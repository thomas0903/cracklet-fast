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
                                 outputs/ (binary output files, if the case writes them)
    logs/                        stdout of every run

Python 3.8+ standard library only (numpy is needed by compare.py, not here).
"""

import os

# The CPUs this process may use when it starts, before anything can change it.
# Loading an OpenMP runtime with OMP_PROC_BIND set pins the loading thread to
# one CPU, and every process started afterwards inherits that mask; the cases
# are started with this mask instead (see start_affinity()).
START_AFFINITY = os.sched_getaffinity(0) if hasattr(os, "sched_getaffinity") else None

import argparse
import datetime
import hashlib
import json
import platform
import re
import shlex
import shutil
import statistics
import subprocess
import sys
import threading
import time
import typing
from pathlib import Path

CASES = [
    "asperity_3d",
    "asperity_restart_3d",
    "asperity_restart_3d_output",
    "bimaterial_3d",
    "rate_state_3d",
    "rough_surface_3d",
    "mode2_slip_weakening_3d",
    "mode2_rate_state_3d",
    "bimaterial_2d",
    "rate_state_2d",
    "viscoelastic_2d",
    "mode2_slip_weakening_2d",
    "mode2_rate_state_2d",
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
# mode2_*: the two programs the upstream maintainers run in production, in 2D
#   as they run them and in 3D with full histories; the 3D step counts keep
#   the upstream baseline of all mode2 entries at about three hours.
TIERS = {
    "smoke": {
        "asperity_3d": [(64, 16, 100)],
        "asperity_restart_3d": [(64, 16, 100)],
        "asperity_restart_3d_output": [(64, 16, 100)],
        "bimaterial_3d": [(32, 16, 100)],
        "rate_state_3d": [(32, 32, 50)],
        "rough_surface_3d": [(32, 32, 100)],
        "bimaterial_2d": [(512, 1, 500)],
        "rate_state_2d": [(128, 1, 2000)],
        "viscoelastic_2d": [(32, 1, 2000)],
        "mode2_slip_weakening_3d": [(32, 32, 100)],
        "mode2_rate_state_3d": [(32, 32, 100)],
        "mode2_slip_weakening_2d": [(256, 1, 1200)],
        "mode2_rate_state_2d": [(128, 1, 2000)],
    },
    "standard": {
        "asperity_3d": [(256, 64, 600)],
        "asperity_restart_3d": [(256, 64, 400)],
        "asperity_restart_3d_output": [(256, 64, 400, (1, 4, 16))],
        "bimaterial_3d": [(128, 128, 400)],
        "rate_state_3d": [(128, 128, 400)],
        "rough_surface_3d": [(256, 256, 2000, (1, 4, 16))],
        "bimaterial_2d": [(2048, 1, 3500)],
        "rate_state_2d": [(256, 1, 20001)],
        "viscoelastic_2d": [(512, 1, 5000)],
        "mode2_slip_weakening_3d": [(256, 256, 1000)],
        "mode2_rate_state_3d": [(256, 256, 1000)],
        "mode2_slip_weakening_2d": [(1024, 1, 5000)],
        "mode2_rate_state_2d": [(512, 1, 20000)],
    },
    "large": {
        "asperity_3d": [(512, 128, 600)],
        "bimaterial_3d": [(256, 256, 400)],
        "rate_state_3d": [(256, 256, 400)],
        "rough_surface_3d": [(512, 512, 2000, (4, 16))],
        "mode2_slip_weakening_3d": [(512, 512, 500, (4, 16))],
        "mode2_rate_state_3d": [(512, 512, 500, (4, 16))],
    },
    "xlarge": {
        "rough_surface_3d": [(1024, 1024, 1000, (16,))],
        "mode2_slip_weakening_3d": [(1024, 1024, 400, (16,))],
        "mode2_rate_state_3d": [(1024, 1024, 400, (16,))],
    },
}

# Extra arguments for every run of a case. rough_surface_3d writes the binary
# space-time dumps of a production run, so they are part of its timing, and
# asperity_restart_3d_output is asperity_restart_3d with the output of its
# upstream example.
CASE_ARGS = {"rough_surface_3d": ["--output"], "asperity_restart_3d_output": ["--output"]}
# The mode II production cases run 2D or 3D from one source each, chosen by nz.
CASE_EXECUTABLE = {"asperity_restart_3d_output": "asperity_restart_3d",
                   "mode2_slip_weakening_2d": "mode2_slip_weakening",
                   "mode2_slip_weakening_3d": "mode2_slip_weakening",
                   "mode2_rate_state_2d": "mode2_rate_state",
                   "mode2_rate_state_3d": "mode2_rate_state"}
# Binary output files a case writes besides its field dump, with their numpy
# dtype (DataDumper writes each value in its own type: Real fields as float64,
# the crack state as 32-bit unsigned integers). Dump runs keep them in outputs/
# with a dtypes.json for compare.py.
CASE_OUTPUTS = {"rough_surface_3d": {"ST_*.cra": "<f8"},
                "asperity_restart_3d_output": {"ST_Diagram_id*.cra": "<u4", "ST_Diagram_nor_velo_jump*.cra": "<f8",
                                               "mid-points_fields*.cra": "<f8"}}

# Build and machine properties a resumed run must share with the first session.
RESUME_KEYS = {"build": ["compiler_version", "build_type", "cxx_flags", "multi_threaded", "cracklet_source",
                         "cracklet_library"],
               "machine": ["cpu_model", "logical_cpus", "usable_cpus"]}

# Environment variables recorded with every run: the OpenMP set-up, and the
# switches the fork reads (CRACKLET_HUGE_PAGES), which upstream ignores.
OPENMP_ENV_PREFIXES = ("OMP_", "GOMP_", "KMP_")
CRACKLET_ENV_PREFIX = "CRACKLET_"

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
def command_output(args, cwd=None, env=None):
    try:
        out = subprocess.run(args, cwd=cwd, env=env, capture_output=True, text=True, timeout=30)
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


def read_first_line(path):
    try:
        return Path(path).read_text().splitlines()[0].strip()
    except (OSError, IndexError):
        return None


def transparent_hugepages():
    """Selected values of the THP settings, e.g. {'enabled': 'madvise', 'defrag': 'madvise'}."""
    values = {}
    for key in ("enabled", "defrag"):
        line = read_first_line(f"/sys/kernel/mm/transparent_hugepage/{key}")
        m = re.search(r"\[(\w+)\]", line or "")
        if m:
            values[key] = m.group(1)
    return values or None


def smt():
    control = read_first_line("/sys/devices/system/cpu/smt/control")
    siblings = read_first_line("/sys/devices/system/cpu/cpu0/topology/thread_siblings_list")
    if control is None and siblings is None:
        return None
    threads = len(re.split(r"[,-]", siblings)) if siblings else None
    if siblings and "-" in siblings:
        lo, hi = siblings.split("-")
        threads = int(hi) - int(lo) + 1
    return {"control": control, "threads_per_core": threads}


def machine_info():
    return {
        "transparent_hugepages": transparent_hugepages(),
        "smt": smt(),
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


def start_affinity():
    """Give this process back the CPUs it started with, so that the cases it starts inherit them."""
    if START_AFFINITY is not None:
        os.sched_setaffinity(0, START_AFFINITY)


# Version strings are read in a short-lived child: loading a library here
# could pull in an OpenMP runtime, which with OMP_PROC_BIND set would pin this
# process (and so every case it starts) to one CPU.
VERSION_PROBE = """
import ctypes, sys
lib = ctypes.CDLL(sys.argv[1])
symbol = {"fftw3": "fftw_version", "gsl": "gsl_version"}[sys.argv[2]]
if sys.argv[2] == "fftw3":
    print((ctypes.c_char * 64).in_dll(lib, symbol).value.decode())
else:
    print(ctypes.c_char_p.in_dll(lib, symbol).value.decode())
"""


def library_version(path, name):
    if name not in ("fftw3", "gsl"):
        return None
    env = {k: v for k, v in os.environ.items() if not k.startswith(OPENMP_ENV_PREFIXES)}
    try:
        out = subprocess.run([sys.executable, "-c", VERSION_PROBE, path, name], capture_output=True,
                             text=True, timeout=30, env=env)
        if out.returncode != 0:
            return None
        return out.stdout.strip() or None
    except (OSError, subprocess.SubprocessError):
        return None


def library_versions(executable):
    """Path and version of the FFTW, GSL and OpenMP runtime libraries the cases load."""
    if sys.platform == "darwin":
        listing = command_output(["otool", "-L", str(executable)]) or ""
        paths = re.findall(r"^\s+(\S+)", listing, re.MULTILINE)
    else:
        listing = command_output(["ldd", str(executable)]) or ""
        paths = re.findall(r"=>\s+(\S+)", listing)
    libraries = {}
    for name in ("fftw3", "fftw3_omp", "gsl", "gomp", "omp"):
        for path in paths:
            if re.search(rf"/lib{name}[.-]", path):
                entry = {"file": Path(os.path.realpath(path)).name}
                version = library_version(path, name)
                owner = command_output(["dpkg-query", "-S", os.path.realpath(path)])
                if owner:
                    package = owner.split(":")[0]
                    entry["package"] = f"{package} " + (command_output(
                        ["dpkg-query", "-W", "-f", "${Version}", package]) or "")
                if version:
                    entry["version"] = version
                libraries[name] = entry
                break
    return libraries


def cracklet_library(executable, cwd, environ=None):
    """File name and SHA-256 of the libcRacklet the cases load (Linux; None elsewhere or when linked statically).

    ldd runs in cwd, the working directory of the cases, because the dynamic
    loader reads an empty LD_LIBRARY_PATH entry as the current directory.
    overridden_by_environment is true when LD_LIBRARY_PATH or LD_PRELOAD (in
    environ, by default this process's environment) makes the cases load
    another libcRacklet than the one their own run path finds: one with other
    contents, or none at all. A byte-identical copy, such as an installed
    library, counts as the same.
    """
    if not sys.platform.startswith("linux"):
        return None
    environ = os.environ if environ is None else environ

    def resolve(env):
        """The libcRacklet ldd reports with env: a dependency it resolved
        ("libcRacklet.so => /path (0x...)"), a preloaded library or one found
        through an empty LD_LIBRARY_PATH entry ("path/libcRacklet.so (0x...)")."""
        listing = command_output(["ldd", str(executable)], cwd=cwd, env=dict(env)) or ""
        for line in listing.splitlines():
            m = (re.match(r"\s*libcRacklet\S*\s+=>\s+(/\S+)", line)
                 or re.match(r"\s*(\S*libcRacklet[^\s/]*)\s+\(0x", line))
            if m:
                return Path(os.path.realpath(Path(cwd) / m.group(1)))
        return None

    def sha256(path):
        return hashlib.sha256(path.read_bytes()).hexdigest() if path and path.is_file() else None

    loaded = resolve(environ)
    linked = resolve({k: v for k, v in environ.items() if k not in ("LD_LIBRARY_PATH", "LD_PRELOAD")})
    if loaded is None and linked is None:
        return None
    loaded_sha256 = sha256(loaded)
    return {"file": loaded.name if loaded else None,
            "sha256": loaded_sha256,
            "overridden_by_environment": linked is not None and sha256(linked) != loaded_sha256}


def cxx_flags(cache, build_type):
    """C++ flags of a build type from a CMake cache. cRacklet records the flags
    its targets use in CRACKLET_CXX_FLAGS_<CONFIG>: its CMAKE_CXX_FLAGS_<CONFIG>
    keeps the value the user gave. Upstream's builds have only the latter."""
    config = build_type.upper()
    per_config = cache.get(f"CRACKLET_CXX_FLAGS_{config}", cache.get(f"CMAKE_CXX_FLAGS_{config}", ""))
    return " ".join(filter(None, [cache.get("CMAKE_CXX_FLAGS", ""), per_config])).strip()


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
        "cxx_flags": cxx_flags(lib_cache, build_type),
        "multi_threaded": lib_cache.get("CRACKLET_MULTI_THREADED") in ("ON", "TRUE", "1"),
        # The convolution history in float instead of double: results differ
        # from the default build by about 1e-7 of the field scale
        "single_precision_history": lib_cache.get("CRACKLET_SINGLE_PRECISION_HISTORY") in ("ON", "TRUE", "1"),
        "benchmark_cxx_flags": cxx_flags(bench_cache, bench_cache.get("CMAKE_BUILD_TYPE", "")),
        "cracklet_source": git_info(lib_cache.get("cRacklet_SOURCE_DIR")),
        "libraries": library_versions(case_dir / "bench_asperity_3d"),
        "cracklet_library": cracklet_library(case_dir / "bench_asperity_3d", case_dir),
    })
    return info


# --------------------------------------------------------------------------
# Running one process
# --------------------------------------------------------------------------
def cpu_check(threads, user_s, sys_s, wall_s):
    """None when the CPU time of a run fits its thread count, else what is wrong.

    More CPU seconds per wall second than 1.25 x threads means OMP_NUM_THREADS
    did not reach the case; for more than one thread, fewer than
    max(1.5, 0.3 x threads) means the threads did not run (or the machine was
    busy). The committed upstream runs stay above 0.6 x threads.
    """
    if wall_s <= 0:
        return None
    ratio = (user_s + sys_s) / wall_s
    if ratio > 1.25 * threads + 0.5 / wall_s:
        return "too_high"
    if threads > 1 and ratio < max(1.5, 0.3 * threads):
        return "too_low"
    return None


def steal_jiffies():
    """Machine-wide steal time in clock ticks from /proc/stat (None where unavailable)."""
    try:
        fields = Path("/proc/stat").read_text().splitlines()[0].split()
        return int(fields[8]) if fields[0] == "cpu" and len(fields) > 8 else None
    except (OSError, ValueError, IndexError):
        return None


def utc_now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def measure(cmd, cwd, env, log_path, timeout, sampler=None, sample_every=0):
    """Run cmd once; wall time from start to exit, peak RSS and CPU time from os.wait4.

    With a sampler, sampler(pid) is called every sample_every seconds while the
    run lasts, and the values it returns other than None come back in
    "samples", each with the time since the start (many_threads/pair_run.py
    records memory per NUMA node this way).
    """
    samples = []
    with open(log_path, "wb") as log:
        load = os.getloadavg()[0]
        started = utc_now()
        steal_before = steal_jiffies()
        start_affinity()
        start = time.perf_counter()
        proc = subprocess.Popen(cmd, cwd=cwd, env=env, stdout=log, stderr=subprocess.STDOUT)
        timer = threading.Timer(timeout, proc.kill) if timeout else None
        if timer:
            timer.start()
        stop_sampling = threading.Event()

        def sample():
            while not stop_sampling.wait(sample_every):
                value = sampler(proc.pid)
                if value is not None:
                    samples.append({"t_s": round(time.perf_counter() - start, 1), "value": value})

        sampling = threading.Thread(target=sample, daemon=True) if sampler else None
        if sampling:
            sampling.start()
        _, status, rusage = os.wait4(proc.pid, 0)
        wall = time.perf_counter() - start
        steal_after = steal_jiffies()
        if timer:
            timer.cancel()
        if sampling:
            stop_sampling.set()
            sampling.join()
    returncode = os.WEXITSTATUS(status) if os.WIFEXITED(status) else -os.WTERMSIG(status)
    # ru_maxrss is in KiB on Linux and in bytes on macOS.
    rss_bytes = rusage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    rec = {
        "wall_s": wall,
        "max_rss_mib": rss_bytes / 2**20,
        "user_s": rusage.ru_utime,
        "sys_s": rusage.ru_stime,
        "returncode": returncode,
        "loadavg_1min_before": load,
        "started_utc": started,
        # Machine-wide CPU seconds stolen by the hypervisor during the run.
        "steal_s": (steal_after - steal_before) / os.sysconf("SC_CLK_TCK")
        if steal_before is not None and steal_after is not None else None,
        # The OpenMP and cRacklet environment as the case saw it (inside any prefix command).
        "env": {k: v for k, v in env.items() if k.startswith(OPENMP_ENV_PREFIXES + (CRACKLET_ENV_PREFIX,))},
    }
    if sampler:
        rec["samples"] = samples
    return rec


def parse_bench_phases(log_path):
    """The phase times of the last "[bench] setup_s=... solve_s=..." line in a case's log, as a dict."""
    if not Path(log_path).exists():
        return {}
    lines = BENCH_LINE.findall(Path(log_path).read_text(errors="replace"))
    phases = {}
    for item in (lines[-1].split() if lines else []):
        key, _, value = item.partition("=")
        phases[key] = float(value)
    return phases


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
        start_affinity()
        status = subprocess.run(wrapper, cwd=cwd, env=env).returncode
        if result_path.exists():
            rec = json.loads(result_path.read_text())
            result_path.unlink()
        else:
            rec = {"wall_s": 0.0, "max_rss_mib": 0.0, "user_s": 0.0, "sys_s": 0.0,
                   "returncode": status or 1, "loadavg_1min_before": None}
    else:
        rec = measure(cmd, cwd, env, log_path, timeout)
    rec["cpu_check"] = cpu_check(threads, rec["user_s"], rec["sys_s"], rec["wall_s"])
    if rec["cpu_check"] and rec["returncode"] == 0:
        print(f"run.py: warning: CPU time check {rec['cpu_check']}: {Path(cmd[0]).name} used "
              f"{rec['user_s'] + rec['sys_s']:.1f} s CPU in {rec['wall_s']:.1f} s with {threads} thread(s)",
              flush=True)
    rec["phases"] = parse_bench_phases(log_path)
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
class Config(typing.NamedTuple):
    """One case at one size: the timing repetitions per thread count, and the
    thread counts that get a field dump run."""
    case: str
    nx: int
    nz: int
    steps: int
    reps: dict
    dump_threads: list

    @property
    def size(self):
        return size_label(self.nx, self.nz, self.steps)

    @property
    def threads(self):
        return list(self.reps)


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
             f"Tier `{results['tier']}`, repetitions: {results['settings']['reps']}"
             + (f" ({results['settings']['reps_top']} at the highest thread count)"
                if results['settings'].get('reps_top', 0) > results['settings']['reps'] else "")
             + f", created {results['created_utc']}.",
             f"Machine: {m['cpu_model']}, {m['usable_cpus']} usable vCPUs, {m['memory_gib']} GiB, {m['os']}.",
             f"Build: cRacklet {(b.get('cracklet_source') or {}).get('commit')}, {b.get('compiler_version')}, "
             f"{b.get('build_type')} `{b.get('cxx_flags')}`, OpenMP {'on' if b.get('multi_threaded') else 'off'}"
             + (", convolution history in single precision" if b.get('single_precision_history') else "") + ".",
             "",
             "Median wall time of the whole process in seconds (min to max over the repetitions in brackets "
             "when they differ by more than 5%, and the number of failed runs, which a resumed run repeats), "
             "and the largest peak RSS over all runs of the row.",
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
                if s["failed"]:
                    cell += f", {s['failed']} failed"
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
                # CPU seconds (user + system) per wall second; about the thread
                # count when every thread had a core of its own
                "cpu_per_wall_median": statistics.median(
                    (r["user_s"] + r["sys_s"]) / r["wall_s"] if r["wall_s"] > 0 else 0.0 for r in ok),
                "cpu_check_flags": sorted({r["cpu_check"] for r in ok if r.get("cpu_check")}),
            })
            for key in ok[0]["phases"]:
                values = [r["phases"].get(key) for r in ok if key in r["phases"]]
                entry[f"{key}_median"] = statistics.median(values)
        summary.append(entry)
    return summary


def parse_arguments():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--build", required=True, type=Path,
                   help="build directory holding the case executables (in-tree or standalone build)")
    p.add_argument("--out", required=True, type=Path, help="result directory to create")
    p.add_argument("--tier", choices=sorted(TIERS), default="smoke")
    p.add_argument("--cases", default="all", help="comma separated case names (default: all in the tier)")
    p.add_argument("--grid", help="NX,NZ,STEPS: run the cases given with --cases at this one size instead "
                                  "of the sizes of a tier (NZ = 1 for 2D); the results get the tier name 'custom'")
    p.add_argument("--threads", help="comma separated thread counts (default: 1,2,4,8,16 up to the core count)")
    p.add_argument("--reps", type=int, default=3, help="timing repetitions (default 3)")
    p.add_argument("--reps-top", type=int, default=5,
                   help="timing repetitions at the highest thread count of each case and size, where "
                        "run-to-run spread is largest (default 5, never fewer than --reps)")
    p.add_argument("--session", default="",
                   help="name of this measuring session; give upstream and candidate runs timed together "
                        "the same name so that compare.py knows (default: a name from the start time)")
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
                   help="continue an interrupted run in --out: run what is missing or failed; earlier "
                        "failures stay in the results")
    p.add_argument("--dry-run", action="store_true", help="print the matrix and exit")
    args = p.parse_args()
    args.reps_top = max(args.reps, args.reps_top)
    return args


def build_matrix(args):
    """The tier name, the thread counts and the configurations the command line asks for."""
    if args.grid:
        if args.cases == "all":
            sys.exit("run.py: --grid needs --cases")
        nx, nz, steps = parse_int_list(args.grid)
        tier_name, tier = "custom", {c: [(nx, nz, steps)] for c in args.cases.split(",")}
    else:
        tier_name, tier = args.tier, TIERS[args.tier]
    cases = [c for c in CASES if c in tier] if args.cases == "all" else args.cases.split(",")
    unknown = [c for c in cases if c not in tier or c not in CASES]
    if unknown:
        sys.exit(f"run.py: cases not in tier {tier_name}: {', '.join(unknown)}")
    cpus = usable_cpus()
    # A thread count given twice (--threads 1,1,4) runs once; the order is kept.
    threads = (list(dict.fromkeys(parse_int_list(args.threads))) if args.threads
               else [t for t in DEFAULT_THREADS if t <= cpus])
    configs = []
    for case in cases:
        for nx, nz, steps, *only in tier[case]:
            run_threads = ([t for t in only[0] if t <= cpus and (not args.threads or t in threads)]
                           if only else threads)
            if run_threads:
                reps = {t: args.reps_top if t == max(run_threads) else args.reps for t in run_threads}
                configs.append(Config(case, nx, nz, steps, reps,
                                      select_dump_threads(args.dump_threads, run_threads)))
    return tier_name, threads, configs


def print_matrix(tier_name, configs, args):
    nb_runs = sum(sum(c.reps.values()) + len(c.dump_threads) for c in configs)
    print(f"tier {tier_name}: {len(configs)} case sizes, {args.reps} reps ({args.reps_top} at the highest "
          f"thread count), {nb_runs} runs")
    for c in configs:
        print(f"  {c.case:22s} {c.size:16s} threads {c.threads}, dumps at {c.dump_threads or 'none'}")


# --------------------------------------------------------------------------
# Result set
# --------------------------------------------------------------------------
def open_output(out, resume):
    """Create the output directory; return the results.json of an earlier session when resuming."""
    previous = None
    if resume and (out / "results.json").exists():
        previous = json.loads((out / "results.json").read_text())
    elif out.exists() and any(out.iterdir()):
        sys.exit(f"run.py: {out} exists and is not empty (use --resume to continue it)")
    for d in (out / "work", out / "logs"):
        d.mkdir(parents=True, exist_ok=True)
    return previous


def new_session(args, threads, case_dir):
    """Machine, build, harness and settings of this invocation of run.py."""
    now = utc_now()
    return {
        "session": args.session or f"session-{now}",
        "started_utc": now,
        "ended_utc": now,
        "machine": machine_info(),
        "build": build_info(case_dir),
        "harness": git_info(Path(__file__).resolve().parent),
        "settings": {
            "threads": threads, "reps": args.reps, "reps_top": args.reps_top,
            "dump_threads": args.dump_threads,
            "exclusive_prefix": bool(args.exclusive_prefix), "shared_prefix": bool(args.shared_prefix),
            "omp_env": {k: v for k, v in os.environ.items() if k.startswith(OPENMP_ENV_PREFIXES)
                        and k != "OMP_NUM_THREADS"},
            "cracklet_env": {k: v for k, v in os.environ.items() if k.startswith(CRACKLET_ENV_PREFIX)},
        },
    }


def new_results(label, tier_name, session):
    # The top-level machine, build, harness and settings are those of the first
    # session; every session keeps its own copy in "sessions".
    return {"schema": 2, "label": label, "tier": tier_name, "created_utc": session["started_utc"],
            **{k: session[k] for k in ("machine", "build", "harness", "settings")},
            "sessions": [session], "runs": [], "summary": [], "dumps": []}


def resume_results(results, previous, session, args, out):
    """Continue the result set of earlier sessions; exit when the tier, build or machine changed."""
    if previous.get("tier") != results["tier"]:
        sys.exit(f"run.py: refusing to resume, {out} holds tier {previous.get('tier')!r}, "
                 f"this command runs tier {results['tier']!r}")
    first = previous.get("sessions", [previous])[0]
    changed = [f"{section} {key}: was {first[section].get(key)!r}, now {session[section].get(key)!r}"
               for section, keys in RESUME_KEYS.items() for key in keys
               if key in first.get(section, {}) and key in session[section]
               and first[section][key] != session[section][key]]
    if changed:
        sys.exit("run.py: refusing to resume, the build or machine changed since the first session:\n  "
                 + "\n  ".join(changed))
    for key in ("label", "created_utc", "machine", "build", "harness", "settings"):
        results[key] = previous.get(key, results[key])
    results["settings"]["reps"] = max(args.reps, results["settings"].get("reps", 0))
    results["settings"]["reps_top"] = max(args.reps_top, results["settings"].get("reps_top", 0))
    results["sessions"] = previous.get("sessions") or [{
        "session": f"session-{previous.get('created_utc')}", "started_utc": previous.get("created_utc"),
        "ended_utc": previous.get("resumed_utc"), "machine": previous["machine"],
        "build": previous["build"], "harness": previous.get("harness"), "settings": previous["settings"]}]
    results["sessions"].append(session)
    # A failed run stays on record, so that the summary and compare.py still
    # count it; run_matrix runs its repetition or dump again.
    results["runs"] = previous["runs"]
    results["dumps"] = previous["dumps"]


def write_results(out, results, session):
    """Write results.json (replacing it in one step) and summary.md."""
    session["ended_utc"] = utc_now()
    results["summary"] = summarise(results["runs"])
    tmp = out / "results.json.tmp"
    tmp.write_text(json.dumps(results, indent=1) + "\n")
    tmp.replace(out / "results.json")
    (out / "summary.md").write_text(markdown_summary(results))


# --------------------------------------------------------------------------
# Running the matrix
# --------------------------------------------------------------------------
def run_case(config, threads, tag, dump, case_dir, out, args):
    """Run one case once, a timing repetition or a dump run; return its record and run directory."""
    name = f"{config.case}-{config.size}-t{threads}-{tag}"
    run_dir = out / "work" / name
    shutil.rmtree(run_dir, ignore_errors=True)
    run_dir.mkdir()
    executable = case_dir / f"bench_{CASE_EXECUTABLE.get(config.case, config.case)}"
    cmd = [str(executable), "--nx", str(config.nx), "--steps", str(config.steps), "--out", str(run_dir)]
    if config.nz > 1:
        cmd += ["--nz", str(config.nz)]
    cmd += CASE_ARGS.get(config.case, [])
    if dump:
        cmd.append("--dump")
    log = out / "logs" / f"{name}.log"
    prefix = args.shared_prefix if dump else args.exclusive_prefix
    rec = run_process(cmd, case_dir, threads, log, args.timeout, prefix)
    rec.update({"case": config.case, "size": config.size, "nx": config.nx, "nz": config.nz,
                "steps": config.steps, "threads": threads})
    status = "ok" if rec["returncode"] == 0 else f"FAILED rc={rec['returncode']}, see {log.name}"
    print(f"  {config.case:22s} {rec['size']:16s} t={threads:<3d} {tag:6s} {rec['wall_s']:9.2f} s "
          f"{rec['max_rss_mib']:9.1f} MiB  {status}", flush=True)
    return rec, run_dir


def keep_dump(rec, run_dir, out):
    """Move the fields, observables and output files of a dump run to dumps/<case>/<size>/t<N>/."""
    dest = out / "dumps" / rec["case"] / rec["size"] / f"t{rec['threads']}"
    shutil.rmtree(dest, ignore_errors=True)
    dest.mkdir(parents=True)
    for name in ("fields", "observables.txt", "case.json"):
        if (run_dir / name).exists():
            shutil.move(str(run_dir / name), str(dest / name))
    dtypes = {f.name: dtype for pattern, dtype in CASE_OUTPUTS.get(rec["case"], {}).items()
              for f in run_dir.glob(pattern)}
    if dtypes:
        (dest / "outputs").mkdir()
        for name in dtypes:
            shutil.move(str(run_dir / name), str(dest / "outputs" / name))
        (dest / "outputs" / "dtypes.json").write_text(json.dumps(dtypes, indent=1) + "\n")
    shutil.rmtree(run_dir)
    rec["dir"] = str(dest.relative_to(out))


def run_matrix(configs, results, session, case_dir, out, args):
    """Run every dump and timing repetition that has no successful run in results yet."""
    done_dumps = {(d["case"], d["size"], d["threads"]) for d in results["dumps"] if d["returncode"] == 0}
    done_runs = {(r["case"], r["size"], r["threads"], r["rep"]) for r in results["runs"] if r["returncode"] == 0}

    # Field dumps first: they also check that every case runs before the timing.
    for config in configs:
        for threads in config.dump_threads:
            if (config.case, config.size, threads) in done_dumps:
                continue
            rec, run_dir = run_case(config, threads, "dump", True, case_dir, out, args)
            keep_dump(rec, run_dir, out)
            results["dumps"].append(rec)
            write_results(out, results, session)

    # Timing runs, repetitions interleaved so slow drifts spread over all configs.
    nb_reps = max((n for config in configs for n in config.reps.values()), default=0)
    for rep in range(nb_reps):
        for config in configs:
            for threads, config_reps in config.reps.items():
                if rep >= config_reps or (config.case, config.size, threads, rep) in done_runs:
                    continue
                rec, run_dir = run_case(config, threads, f"rep{rep}", False, case_dir, out, args)
                shutil.rmtree(run_dir)
                rec["rep"] = rep
                results["runs"].append(rec)
                write_results(out, results, session)


def main():
    args = parse_arguments()
    tier_name, threads, configs = build_matrix(args)
    print_matrix(tier_name, configs, args)
    if args.dry_run:
        return 0

    case_dir = locate_cases(args.build.resolve())
    out = args.out.resolve()
    previous = open_output(out, args.resume)
    session = new_session(args, threads, case_dir)
    results = new_results(args.label, tier_name, session)
    if previous:
        resume_results(results, previous, session, args, out)
    earlier_failures = sum(r["returncode"] != 0 for r in results["runs"] + results["dumps"])

    run_matrix(configs, results, session, case_dir, out, args)

    shutil.rmtree(out / "work", ignore_errors=True)
    failed = [r for r in results["runs"] + results["dumps"] if r["returncode"] != 0]
    print(f"wrote {out / 'results.json'}" + (f", {len(failed)} failed runs" if failed else "")
          + (f" ({earlier_failures} of them in earlier sessions)" if earlier_failures else ""))
    return 1 if failed else 0


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--measure":
        sys.exit(measure_main(sys.argv[2:]))
    sys.exit(main())
