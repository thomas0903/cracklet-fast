# cracklet-fast documentation

Status: 2 December 2026, 18:30 UTC. All code work is merged (`main` at `23fa345`). The final official benchmark run started at 18:18 UTC; its numbers go into the blocks marked `FINAL-RESULTS` in [benchmarks.md](benchmarks.md) and [process/how-this-was-built.md](process/how-this-was-built.md).

cracklet-fast is a fork of [cRacklet](https://gitlab.com/cracklet/cracklet) (upstream commit `64520a3`) whose goal is the same results at least ten times faster, with the same C++ API, Python bindings, output files and restart files.

## Results at a glance

- The maintainers' production regime (3D, one material, rate-and-state or slip-weakening law, full histories, tcut 100, beta 0.2): 11.2x to 23.8x faster than upstream at 1 to 16 threads at 256x256, 10.1x to 18.7x at 512x512 and 14.4x to 15.7x at 1024x1024, also over the last fifth of the steps, which stands for the bulk of a long run (#26, upstream and the fork in one session, 16-core AMD EPYC Milan). On a 4-core Intel Ice Lake machine: 10.3x to 14.7x at 1 to 8 threads.
- 32 and 64 threads, measured on one socket of a shared 96-core AMD EPYC 9654: 12.2x and 11.8x on the 1024x1024 rough-surface case. Nothing has run on a two-socket node or at 4096x4096; `benchmarks/cluster/bench_node.sh` measures both on one of the maintainers' nodes.
- Misses: most 2D rows from 4 threads up (6.2x to 9.6x), where a step lasts 70 to 230 µs and the cost of the parallel regions dominates, and `viscoelastic_2d` at one thread (9.4x). The project stopped there under the owner's stop rule ([benchmarks.md](benchmarks.md#where-the-targets-stand) has every row).
- Results: every field within 1e-9 of upstream's maximum, worst 4.2e-12 after 20 000 steps; crack states identical; independent of the thread count. They differ from upstream at roundoff level and depend on the x86 instruction set at that level.
- Memory: 0.74 to 0.75 of upstream in the production regime. At 4096x4096 that is about 283 GB against 380 GB, extrapolated; both still need the 64-core request at 7 GB per core.
- Compatibility: the same C++ API, Python module, output files and restart files, which load in both directions; code compiled against upstream must be recompiled ([compatibility.md](compatibility.md)).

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
| [benchmarks.md](benchmarks.md) | The production cases and the other benchmark cases, where each target stands, method and tolerances, results against upstream at every thread count, on Intel, at 16 to 64 threads, memory at 4096x4096, and what is not measured |
| [questions-for-maintainers.md](questions-for-maintainers.md) | The questions the maintainers answered and what the answers changed, the open questions, and the upstream bugs and oddities found, with what the fork does about each |
