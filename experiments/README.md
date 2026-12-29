# Rebuilding the December benchmark

The CMake CLI is for general use. To build the actual timing driver, use
Linux x86-64 with x86-64-v3 support, GCC with OpenMP, and Python 3.9+.
Run from the repository root:

```bash
python3 experiments/paper.py --build clean-o1 --smoke
```

This verifies the source hashes, reconstructs the compiler's recorded
dependency tree in a temporary directory and writes
`build-experiments/clean-o1`. The smoke test binds each process to one CPU,
checks the input digest, runs all three solvers on the [four-vertex
fixture](fixtures/eligible.mtx) and checks the complete matching of weight 13.
It is not a timing experiment. Use `--output DIR` to choose a new location;
the builder refuses to overwrite an existing executable.

| Build name | Use |
|---|---|
| `clean-o1` | All main timings and the constant-query half of the NCA comparison |
| `clean-lifting` | Binary-lifting half of that comparison |
| `trace-o1` | Logical search diagnostics |
| `count-o1` | Operation counts |
| `anchor-o1`, `profile-o1` | Adjacent clean anchors and phase times |
| `nca-detail-o1` | Detailed NCA timings |
| `oracle` | Independent check; add `--lemon-include DIR` containing `lemon/matching.h` |

The manifest also records two plain qualification builds and a compact NCA
unit test. The embedded build label contains `20261201`; it is the literal
label in the December 4 compiler receipt.

## Running an original input

Use the exact weighted Matrix Market file corresponding to one row of
[graphs.tsv](../results/december/graphs.tsv). The driver requires:

```text
clean-o1 ENGINE GRAPH_PATH GRAPH_KIND file W SEED REQUIRE_PERFECT TRIAL
```

Use the row's graph kind, W and seed and a positive trial number. Set
`HPC_INPUT_SUITE=A` for historical suite A, `B` for historical suites B and N.
For **paper** Suite B the campaign set REQUIRE_PERFECT to 1 for all engines;
otherwise it used 0. Scaling was run on paper Suite B only.

Set `HPC_EXPECT_N`, `HPC_EXPECT_M` and `HPC_EXPECT_DIGEST` from the row,
`OMP_NUM_THREADS=1`, `OMP_DYNAMIC=FALSE` and `OMP_PROC_BIND=FALSE`. Bind the
process to exactly one CPU and set `HPC_EXPECT_CPU` to its number. Use a
**new** output filename for `HPC_AUDIT_MATES` on every invocation: the original
driver writes the mate vector there. See [paper.py](paper.py) for a working
fixture example. The driver prints local paths and the hostname; review logs
before sharing.

## Archive verification

Public checks need only this checkout. With the original private collection,
the following also verify the source mapping, normalized compiler arguments,
executable references in the task receipts and exported data:

```bash
python3 experiments/verify_archive.py ARCHIVE.tar.gz
python3 results/december/export.py ARCHIVE.tar.gz --check
```

The collection, cluster scripts, large inputs, binary executables and full
matching outputs are not bundled. See [provenance](../PROVENANCE.md).
