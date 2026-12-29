# December 2026 results

[Per-graph tables](TABLES.md) · [Trial data](clean_timings.tsv) · [Graph inventory](graphs.tsv) · [Provenance](../../PROVENANCE.md)

The main comparison uses 780 uninstrumented solves on 99 graphs. Each trial
ran the programs sequentially on one node. There were three trials per graph,
or six for the six cases marked in the inventory. Times exclude input and
validation; peak RSS includes both. Node labels are pseudonyms.

| Panel | Graphs | Solves | Comparison |
|---|---:|---:|---|
| Suite A, original | 25 | 186 | Edmonds and Gabow |
| Suite A, targeted | 24 | 144 | Same pair, 12 constructions with two topology seeds each |
| Suite B | 50 | 450 | Both plus Scaling; unrestricted and perfect optima have equal weight |

Gabow had the lower median on all 24 targeted graphs and on two original
graphs, `spal_004` and `er1`. The latter was close: Gabow won two of three
trials. The targeted graphs were selected to look for advantages of Gabow's
candidate structure. They are not a representative sample. Scaling had the
lowest median on 36 of 50 Suite B graphs, including all 29 ordinary
Erdős–Rényi instances.

## Reading the data

- In [clean_timings.tsv](clean_timings.tsv), filter `group=timing` for the main
  results. Pair by graph, task and trial before taking the median ratio.
  The 16 exploratory controls and three paired NCA comparisons have separate
  groups and just one trial each.
- [Diagnostics](diagnostics.tsv) cover all 99 graphs. Logical checkpoint
  agreement is probabilistic. [Phase profiles](phase_medians.tsv) cover
  45 graphs for Edmonds and Gabow, including 17 also profiled for Scaling.
  For phase shares, divide median stage time by the sum of stage medians.
  Among those 45 graphs, Edmonds spent 35.83–79.21% on candidate selection
  where Gabow won and 0.62–23.66% elsewhere. These ranges describe this panel
  only. [Scaling checkpoints](scaling_checkpoints.tsv) are cumulative, not
  per-scale increments. In [operation totals](scaling_operation_totals.tsv),
  blanks indicate unmeasured fields and `zeroRootCleanupOrderDigest` is a
  fingerprint, not a count.
- [NCA timings](nca_detail.tsv) cover two graphs, three trials each.
  Divide `exclusiveSumNs` by `compute_ns` within a trial; `queryNs` is already
  included. The median shares were 2.71% on the torus and 3.01% on odd-clique
  modules. These timings are separate from the clean backend comparison.
- [LEMON references](oracles.tsv) preserve two failed checks (tasks 669 and
  673). The original validator required equal cardinality even for
  unrestricted matching. The reported matchings were valid and had the
  same optimal weight with different cardinalities. For those two rows the
  oracle table uses the original solver output; [process records](process_summary.tsv)
  retain the missing measurements. All main timing runs passed. Perfect
  matching still requires full cardinality.

## Reproduce the tables

From the repository root, using Python 3.9+:

```bash
python3 results/december/check_results.py
python3 results/december/check_results.py --write-tables
```

The checker verifies the exported tables against [manifest.json](manifest.json)
and recomputes the summaries without running solvers. The raw archive, graphs
and full mate vectors are not distributed. With the original archive, compare
the data in place or regenerate it in a new directory:

```bash
python3 results/december/export.py ARCHIVE.tar.gz --check
python3 results/december/export.py ARCHIVE.tar.gz --output NEW_DIRECTORY
```
