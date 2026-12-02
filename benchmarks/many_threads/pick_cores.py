#!/usr/bin/env python3
"""Pick idle physical cores on a shared Linux machine, by NUMA node.

    pick_cores.py N [--nodes 0,1 | --nnodes M] [--per-node K] [--exclude 0-7,40] [--seconds 5]

Samples per-CPU utilisation from /proc/stat for a few seconds, treats a
physical core as idle when every hardware thread of it is at least 90% idle,
and prints a CPU list of N idle cores (one hardware thread per core) for
docker --cpuset-cpus, followed by the NUMA nodes the cores lie on. Cores are
taken from the given nodes in order (all nodes by default), at most K per
node when --per-node is given, so 16 cores can be put in one node or spread
over several. --nnodes M takes the M nodes with the most idle cores. With
--fill, when a node has too few idle cores, its least busy cores make up the
number (on a shared machine 64 idle cores may not exist). Exits with status 1
when not enough cores are found.
"""
import argparse
import sys
import time
from pathlib import Path


def cpu_list(text):
    cpus = set()
    for part in filter(None, text.split(",")):
        a, _, b = part.partition("-")
        cpus.update(range(int(a), int(b or a) + 1))
    return cpus


def busy_fraction(seconds):
    def snap():
        out = {}
        for line in Path("/proc/stat").read_text().splitlines():
            f = line.split()
            if f[0].startswith("cpu") and f[0] != "cpu":
                v = list(map(int, f[1:]))
                out[int(f[0][3:])] = (sum(v), v[3] + v[4])  # total, idle + iowait
        return out
    a = snap()
    time.sleep(seconds)
    b = snap()
    return {c: 1 - (b[c][1] - a[c][1]) / max(1, b[c][0] - a[c][0]) for c in b}


def topology():
    """{core id: [cpus]} and {cpu: node} from sysfs."""
    cores, node_of = {}, {}
    for d in Path("/sys/devices/system/node").glob("node[0-9]*"):
        for cpu in cpu_list((d / "cpulist").read_text().strip()):
            node_of[cpu] = int(d.name[4:])
    for cpu in node_of:
        topo = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        key = (int((topo / "physical_package_id").read_text()), int((topo / "core_id").read_text()))
        cores.setdefault(key, []).append(cpu)
    return {k: sorted(v) for k, v in cores.items()}, node_of


def main():
    p = argparse.ArgumentParser()
    p.add_argument("n", type=int)
    p.add_argument("--nodes", default="")
    p.add_argument("--nnodes", type=int, default=0)
    p.add_argument("--per-node", type=int, default=0)
    p.add_argument("--exclude", default="")
    p.add_argument("--fill", action="store_true")
    p.add_argument("--seconds", type=float, default=5)
    args = p.parse_args()

    cores, node_of = topology()
    busy = busy_fraction(args.seconds)
    exclude = cpu_list(args.exclude)
    def idle_core(key):
        return max(busy[c] for c in cores[key]) <= 0.10 and not set(cores[key]) & exclude

    nodes = [int(x) for x in args.nodes.split(",")] if args.nodes else sorted(set(node_of.values()))
    if args.nnodes:
        idle_in = {n: sum(1 for k in cores if node_of[cores[k][0]] == n and idle_core(k)) for n in nodes}
        nodes = sorted(sorted(nodes, key=lambda n: -idle_in[n])[:args.nnodes])
    def load(key):
        return max(busy[c] for c in cores[key])

    chosen, topped_up = [], 0
    for node in nodes:
        in_node = [k for k in cores if node_of[cores[k][0]] == node and not set(cores[k]) & exclude]
        candidates = sorted((k for k in in_node if idle_core(k)), key=lambda k: cores[k][0])
        if args.fill:
            candidates += sorted((k for k in in_node if not idle_core(k)), key=load)
        for key in candidates[:args.per_node or None]:
            if len(chosen) == args.n:
                break
            chosen.append(cores[key][0])
            topped_up += not idle_core(key)
    used_nodes = sorted({node_of[c] for c in chosen})
    idle = sum(1 for k in cores if max(busy[c] for c in cores[k]) <= 0.10)
    print(",".join(map(str, chosen)), ",".join(map(str, used_nodes)))
    print(f"pick_cores: {len(chosen)} of {args.n} cores ({topped_up} of them busy), nodes {used_nodes}, "
          f"{idle} of {len(cores)} physical cores idle machine-wide", file=sys.stderr)
    return 0 if len(chosen) == args.n else 1


if __name__ == "__main__":
    sys.exit(main())
