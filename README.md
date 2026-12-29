# Maximum-Weight Matching

C++17 research implementations of [Edmonds (GMG-style)][edmonds-paper], [Gabow][gabow-paper]
and [Scaling][scaling-paper] for weighted undirected graphs.

Edmonds and Gabow solve maximum-weight matching. Gabow uses a supporting
forest with [constant-time nearest-common-ancestor queries](src/classic/bounded_section4_nca.h).
Scaling implements the Hybrid algorithm of Ran Duan, Seth Pettie and Hsin-Hao
Su for maximum-weight perfect matching.

Paper: [An Experimental Evaluation of Maximum Weighted Matching Algorithms:
Edmonds, Gabow, and Scaling on General Graphs](https://arxiv.org/abs/2611.36531).

## Code

| Algorithm | Public function | Implementation |
|---|---|---|
| [Edmonds (GMG-style)][edmonds-paper] | `Matchbox::Edmonds` | [MatchingEngine.h](src/classic/MatchingEngine.h) |
| [Gabow][gabow-paper] | `Matchbox::Gabow` | [MatchingEngine.h](src/classic/MatchingEngine.h) |
| [Scaling (Hybrid)][scaling-paper] | `Matchbox::Scaling` | [ScalingMatching.h](src/scaling/ScalingMatching.h) |

The [public API](include/MatchingAlgorithms.h) is implemented by a small
[adapter](src/MatchingAlgorithms.cc). Other headers provide required data structures.

## Build and test

Requires CMake 3.20+, a C++17 compiler and OpenMP. Python 3.9+ runs the
source and results checks. GNU/Linux is the primary supported platform.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
```

## Run

Input: a weighted square Matrix Market graph.

```bash
build/bin/mwm_run edmonds graph.mtx
build/bin/mwm_run gabow graph.mtx
build/bin/mwm_run scaling graph.mtx
```

Scaling reports `no-perfect-matching` when no perfect matching exists.

## Results and reproducibility

The [December results](results/december/README.md) include 780 timed solves on
99 graphs, phase profiles on 45 graphs, and separate controls. The
[November results](results/README.md) remain available for the earlier version.

The library and the [original benchmark](experiments/README.md) use the same
solver sources. To verify the files and reproduce the December tables:

```bash
python3 experiments/paper.py
python3 results/december/check_results.py
```

See [provenance](PROVENANCE.md) for build settings and independent LEMON checks.
Large graphs and raw matching exports are not included.

## Citation

```bibtex
@misc{alfaraj2026experimental,
  title={An Experimental Evaluation of Maximum Weighted Matching Algorithms: Edmonds, Gabow, and Scaling on General Graphs},
  author={Abdulaziz Alfaraj and Ahmed Al-Herz},
  year={2026},
  eprint={2611.36531},
  archivePrefix={arXiv},
  primaryClass={cs.DS},
  url={https://arxiv.org/abs/2611.36531}
}
```

## License

Derived from [Matchbox](https://github.com/CSCsw/matchbox) under GPL-3.0.
See [LICENSE](LICENSE) and [NOTICE.md](NOTICE.md).

[edmonds-paper]: https://doi.org/10.1137/0215009
[gabow-paper]: https://arxiv.org/abs/1611.07541
[scaling-paper]: https://arxiv.org/abs/1411.1919
