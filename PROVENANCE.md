# December 2026 experiment

[Results](results/december/README.md) · [Build the benchmark](experiments/README.md) · [Source manifest](tests/kernel_source_manifest.json)

The reference is the **December 4 submission** (`hpc_mwm_complete_o1_20261204`),
setup 2454680 and array 2454681. The collection was made on December 29.
All 780 main timing records identify the same `clean-o1` executable, built
from the four translation units `driver/clean.cc`, `src/Graph.cc`,
`src/MatchingEngine.cc` and `src/Stats.cc`.

| Record | SHA-256 |
|---|---|
| Results archive | `d89c4b75d17a059687211c401d6524a4f5028843d193df999d618fcd6aab863b` |
| Submitted source manifest | `9f9c323d8ddb382c248879e6386adec7b3442d51bc7809ab96f7ec5e75c9f27c` |
| Clean binary, as recorded by the cluster | `9601cb5ec7bc07c2e4d010407a0af1711a897e3a3af149960e1c1f73058bfe6d` |

## What matches

The 45 project files in the compiler's clean dependency lists match the
archived sources byte for byte. The manifest also covers the separate
instrumented builds, binary-lifting comparison, independent LEMON driver,
NCA test and fixture. Identical headers are stored once and restored to
each original path for the benchmark build. No source patch is applied.
A match to these sources is not a claim that a different compiler produces
a byte-identical executable.

The public CMake library and CLI are convenience interfaces. Both the library
and the timed driver select `MBX_NCA_SECTION4_INTEGRATION`: constant-time
nearest-common-ancestor queries with amortized maintenance and reclamation.
Edmonds and Gabow retain shared tie ordering, initialization and persistent
search. The binary-lifting variant is a separate comparison. All measured
programs start with an empty matching. Profiling and counting use separate
executables; their timings do not enter the main rankings.

The cluster used GCC 11.4.1, GNU C++17, OpenMP, `-O3 -DNDEBUG`,
`-march=x86-64-v3 -mtune=generic` on AMD EPYC 9334 nodes. Trial members ran
sequentially, each on one CPU with one thread, within an exclusive allocation.
The portable CMake default differs from that target. The benchmark build
replays the recorded switches and include order with local paths.

## Independent checks

All 780 main timed solves passed. Of 780 array tasks across all modes, 778
passed and two independent oracle tasks failed a stored cardinality check.
Both LEMON outputs reported valid, feasible unrestricted matchings with the
same optimal weights as the classical solvers:

| Task | Graph | Edmonds/Gabow edges | LEMON edges | Weight |
|---|---|---:|---:|---:|
| 669 | `kron_g500-logn21` | 442,119 | 442,121 | 351,291,540 |
| 673 | `rgg_n_2_23_s0` | 4,192,118 | 4,192,122 | 3,746,021,659 |

Unrestricted maximum-weight matching does not require equal cardinality
across tied optima. The [exporter](results/december/export.py) rechecks
these two saved outputs against the run and input identities, CPU and
memory observations, feasibility and reference weights. It preserves both
original failures in the [oracle records](results/december/oracles.tsv).
The independent perfect-matching checks still require a perfect solution.
The public checker operates on exported records, not the original graph edges.

## Earlier release

The [November measurements](results/README.md) use the binary-lifting version.
The pre-repair solver snapshot is tagged `hpc-experiments-20261104-v3`.
The [v1.0.0 provenance](https://github.com/AzizFaraj/maximum-weight-matching/blob/v1.0.0/PROVENANCE.md)
documents the subsequent empty-row fix and the original release checks.
The December HPC sources already contain that fix; the November
[repair record](tests/post_campaign_repairs.json) is historical only.
The two datasets are not pooled.
