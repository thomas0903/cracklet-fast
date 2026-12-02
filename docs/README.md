# cracklet-fast documentation

Status: 2 December 2026. The process and technical documents are written. The benchmark results are interim until the final harness run after pull requests #17 and #19; the places to update are marked in each document.

cracklet-fast is a fork of [cRacklet](https://gitlab.com/cracklet/cracklet) (upstream commit `64520a3`) whose goal is the same results at least ten times faster, with the same C++ API, Python bindings, output files and restart files.

## How the work was organised

| Document | Contents |
|---|---|
| [process/how-this-was-built.md](process/how-this-was-built.md) | What the owner asked for, which models and agents did what, the phases in order, the checks every change passed, what the reviews found, what went wrong |
| [process/ledger.md](process/ledger.md) | Cloud machines with hourly prices and running cost, model usage as far as it was recorded |
| [diagrams/](diagrams/) | Agent architecture, life of one change, timeline of the phases; for the technical documents, one time step before and after, the block scheme and the rotated basis. Each diagram is an HTML page and a standalone SVG |

## Compatibility with upstream

[compatibility.md](compatibility.md) lists what is compatible with upstream cRacklet and what differs, with the pull request behind each difference, and how the guards in `tests/compat/` check it.

## Technical documentation

| Document | Contents |
|---|---|
| [design/convolution-engine.md](design/convolution-engine.md) | The block convolution engine and the shared kernel table: what upstream computes, the three ideas, threads, memory, correctness evidence, what was rejected, known limits |
| [design/fft.md](design/fft.md) | How the FFTs of the interface fields are computed, why the results do not depend on the thread count, and the measurements behind the choices |
| [optimisations.md](optimisations.md) | Every merged change in order, with its measured effect, its effect on results and the files it touched, and where the time goes in one step |
| [benchmarks.md](benchmarks.md) | Benchmark cases, machine, method, correctness tolerances, results against upstream at every thread count |
| [questions-for-maintainers.md](questions-for-maintainers.md) | Open questions and the upstream bugs and oddities found, with what the fork does about each |
