# cracklet-fast documentation

Status: 2 December 2026, when the work ended. All code work is merged (`main` at `23fa345`), and the results below come from the final official benchmark run of that commit unless a source is named.

cracklet-fast is a fork of [cRacklet](https://gitlab.com/cracklet/cracklet) (upstream commit `64520a3`) whose goal is the same results at least ten times faster, with the same C++ API, Python bindings, output files and restart files.

## Results at a glance

On the maintainers' production cases (3D, one material, rate-and-state or slip-weakening law, full histories) the fork is 10x to 22x faster than upstream at every thread count from 1 to 16, on grids up to 1024x1024. Its results agree with upstream's to roundoff, the crack states are identical, and the results do not depend on the thread count.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/speedup-production-3d-dark.svg">
  <img alt="Speedup over upstream against OpenMP threads for the three production 3D cases at 256x256: every point lies above the 10x target line, from about 11x at one thread to about 22x at 16" src="figures/speedup-production-3d-light.svg">
</picture>

All three production 3D cases stay above the 10x target at every thread count. At 1024x1024 on 16 threads, a run that took upstream 404 seconds takes the fork 24.

The speedup held on the two other machines it was checked on: a 4-core Intel Ice Lake machine, the CPU family of the maintainers' nodes, and one socket of a 96-core AMD server at 32 and 64 threads.

Where the fork falls short:

- Some rows miss 10x. Five rows of the other 3D cases end just under it. The 2D cases miss it from four threads up, because a 2D step is too short for the threads to pay off, and `viscoelastic_2d` misses at one and two threads as well, because its viscoelastic law gained little. The project stopped there under the owner's stop rule. Every case is still faster than upstream at every thread count.
- The speedup falls as the grid grows, from 256x256 to 512x512, and was level from there to 1024x1024. The maintainers run 4096x4096.
- Not measured: a two-socket node, 4096x4096 and a long run on fragmented memory. `benchmarks/cluster/bench_node.sh` measures the first two on one of the maintainers' nodes.

Memory: the fork needs about a quarter less than upstream on the production cases, and less in every case except `bimaterial_2d` (2% more). At 4096x4096 that is still too much to drop from the 64-core request to the 32-core one.

Compatibility: the same C++ API, Python module, output files and restart files, which load in both directions; code compiled against upstream must be recompiled ([compatibility.md](compatibility.md)).

[benchmarks.md](benchmarks.md) has the figures for every case, the method and the limits; [benchmark-tables.md](benchmark-tables.md) has every number behind them.

New to the code? [how-it-got-faster.md](how-it-got-faster.md) explains in plain words what made the fork faster and why the results stay the same.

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
| [benchmarks.md](benchmarks.md) | The results in figures, where each target stands, the production cases and the other benchmark cases, method and tolerances, Intel, 16 to 64 threads, memory at 4096x4096, the 2D cases, and what is not measured |
| [benchmark-tables.md](benchmark-tables.md) | Reference: every table behind the benchmark figures, at every thread count and size, with the earlier official runs |
| [figures/](figures/) | The result figures as SVG, the data files they are drawn from and the script that draws them |
| [questions-for-maintainers.md](questions-for-maintainers.md) | The questions the maintainers answered and what the answers changed, the open questions, and the upstream bugs and oddities found, with what the fork does about each |
