# cracklet-fast documentation

Status: 1 December 2026, 16:15 UTC. The process documents are written and will be updated while the work runs. The technical documents are not written yet; they need the final measurements.

cracklet-fast is a fork of [cRacklet](https://gitlab.com/cracklet/cracklet) (upstream commit `64520a3`) whose goal is the same results at least ten times faster, with the same C++ API, Python bindings, output files and restart files.

## How the work was organised

| Document | Contents |
|---|---|
| [process/how-this-was-built.md](process/how-this-was-built.md) | What the owner asked for, which models and agents did what, the phases in order, the checks every change passed, what the reviews found, what went wrong |
| [process/ledger.md](process/ledger.md) | Cloud machines with hourly prices and running cost, model usage as far as it was recorded |
| [diagrams/](diagrams/) | Agent architecture, life of one change, timeline of the phases. Each diagram is an HTML page and a standalone SVG |

## Compatibility with upstream

[compatibility.md](compatibility.md) lists what is compatible with upstream cRacklet and what differs, with the pull request behind each difference, and how the guards in `tests/compat/` check it.

## Technical documentation

| Document | Contents |
|---|---|
| [design/fft.md](design/fft.md) | How the FFTs of the interface fields are computed, why the results do not depend on the thread count, and the measurements behind the choices |

## Technical documentation (not yet written)

| Planned document | Contents |
|---|---|
| `design/convolution-engine.md` | The block convolution engine, the shared kernel table and how they reproduce upstream's convolution |
| `benchmarks.md` | Benchmark cases, machines, method, results against upstream at every thread count |
| `optimisations.md` | Every change outside the convolution engine, with its measured effect and its correctness evidence |
| `questions-for-maintainers.md` | Physics and compatibility questions for the upstream cRacklet maintainers |
