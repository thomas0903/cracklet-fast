#!/usr/bin/env python3
"""Group a flat perf profile of a benchmark case into the stages of a time step.

    perf report -i perf.data --stdio --no-children --sort dso,sym > all.txt
    perf_stages.py all.txt [main.txt ...]

Each argument is the output of perf report with --sort dso,sym (the second
one typically restricted to the main thread with --tid). Prints one Markdown
table with the share of samples per stage for each file. The stages:

- convolution sweep: the sweep over past samples at block starts
- in-block pushes: the per-step update of the current block (completeLane, pushMode)
- traction assembly: SpectralModel::assembleTractionSpectrum
- FFTs: everything in libfftw3
- interface law: the laws, contact, jump fields and point velocities
- OpenMP runtime (waiting): everything in libgomp, which is idle threads
  spinning at barriers and the ends of parallel regions
- kernel: samples in the kernel (page faults, futex sleeps and wake-ups, I/O)
- rest: everything else (memcpy and memset in libc, displacement updates, output)
"""
import re
import sys

STAGES = [
    ("convolution sweep", r"modalConvolutionSweep|sweepPastSamples"),
    ("in-block pushes", r"completeLane|pushMode|ModalConvolutionEngine::push\b|rebuildPendingSums"),
    ("traction assembly", r"assembleTractionSpectrum"),
    ("FFTs", r"^libfftw3"),
    ("interface law", r"CohesiveLaw|RateAndState|Coulomb|ContactLaw|InterfaceLaw|computeJumpFields|"
                      r"computeVelocit|Interfacer|computeInterfaceFields"),
    ("OpenMP runtime (waiting)", r"^libgomp"),
    ("kernel", r"^\[kernel|\[k\]|^\[unknown\]"),
]
LINE = re.compile(r"^\s*([\d.]+)%\s+(\S+)\s+(\[.\])\s+(.*)$")


def stages(path):
    shares = {name: 0.0 for name, _ in STAGES}
    shares["rest"] = 0.0
    top_rest = {}
    for line in open(path, errors="replace"):
        m = LINE.match(line)
        if not m:
            continue
        pct, dso, kind, sym = float(m.group(1)), m.group(2), m.group(3), m.group(4).strip()
        text = f"{dso} {kind} {sym}"
        for name, pattern in STAGES:
            if re.search(pattern, dso) or re.search(pattern, sym) or (kind == "[k]" and name == "kernel"):
                shares[name] += pct
                break
        else:
            shares["rest"] += pct
            top_rest[text] = top_rest.get(text, 0) + pct
    return shares, sorted(top_rest.items(), key=lambda kv: -kv[1])[:5]


def main():
    tables = [(p, *stages(p)) for p in sys.argv[1:]]
    print("| stage | " + " | ".join(p for p, _, _ in tables) + " |")
    print("|---|" + "---:|" * len(tables))
    for name in [n for n, _ in STAGES] + ["rest"]:
        print(f"| {name} | " + " | ".join(f"{s[name]:.1f}%" for _, s, _ in tables) + " |")
    for p, _, rest in tables:
        print(f"\nLargest items in 'rest' of {p}: " + "; ".join(f"{t} {v:.1f}%" for t, v in rest))


if __name__ == "__main__":
    main()
