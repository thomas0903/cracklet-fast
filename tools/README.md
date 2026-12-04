# Tools

Scripts for checking a change against `main` or against upstream cRacklet.
None of them is part of the build. The header comment of each script
describes its arguments and its output.

`compare_test_outputs.sh <build A> <build B> [threads] [filter]` runs every
C++ test program of two build trees and compares stdout, stderr, the exit
status and every file the programs write, byte for byte. Run it before
merging any change that should not change results (a refactor, a cleanup, a
speed-up that keeps the order of operations): build `main` and the branch
with the same compiler and flags, then compare them with one thread and with
four. The last line is `IDENTICAL: ...` (exit status 0) or `DIFFERENT: ...`
(exit status 1) after a list of the files that differ; the filter, an
extended regular expression on `<dir>/<program>`, runs a subset such as
`friction`. Results differ at roundoff level between compilers and between
x86-64 and ARM, so compare builds made on the same machine.

`check_instruction_sets.sh <sde64> <build dir> <work dir>` runs one Linux
x86-64 build under Intel SDE twice, emulating an AVX2 CPU and an AVX-512
CPU, and requires the same bits from both runs. It also checks which clone
of the sweep in `src/modal_convolution_engine.cc` the loader picks on each.
CI runs it in the `avx512-sde` jobs; run it yourself after changing the
sweep, its `target_clones` list or the compiler flags.

`series/check_series.sh [ref]` checks the branches prepared for upstream
([docs/upstream-series.md](../docs/upstream-series.md)), as fetched from
`origin`: that each contains the one before, the first one upstream's
`64520a3`, that none touches the fork's tooling, and that the last one holds
the library of the ref (default `main`), apart from the two fork-only blocks
it names.

`compat/` holds the compatibility tools: snapshots and comparisons of the
public C++ API and the Python interface, restart files exchanged between
upstream and this fork, the examples of two builds side by side, and a check
of the installed CMake package. Run them after a change to a public header,
the Python bindings, the restart files or the output formats.
[`tests/compat/README.md`](../tests/compat/README.md) says what each one
checks and how to run it, and
[`docs/appendix/compatibility-details.md`](../docs/appendix/compatibility-details.md)
gives the results.
