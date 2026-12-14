# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/ponorogo/vertex-cover-kernel/rank.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/ponorogo/vertex-cover-kernel/reward.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 graphs of up to
40 vertices, as fast as pure Python allows. The program reads the batch
from `/input/<id>.in` and writes one answer per line to `/output/<id>.out`.

## How it works

Adjacency is one integer bitmask per vertex, so duplicate or reversed
edge lines collapse automatically and isolated vertices drop out. Each
connected component is solved separately:

- **Bipartite components** (trees, forests, grids, crowns, and denser
  bipartite graphs up to average degree 13) are answered by König's
  theorem: the cover size equals the size of a maximum matching, seeded
  greedily and finished with Kuhn's augmenting-path search from the
  smaller colour class.
- **Everything else** goes through a maximum independent set, which is a
  maximum clique of the complement graph. A bitset branch-and-bound
  (BBMC style) searches it: greedy colouring of the complement — colour
  classes are cliques of the original graph, built with bitmask
  intersections — gives a per-class upper bound that prunes the search,
  and a min-degree greedy independent set seeds the lower bound. The
  cover size is `n − α(G)`. On sparse/medium components the vertices are
  first relabelled by ascending degree, which makes the colouring bound
  much tighter, and leaves are stripped by the standard reduction (a
  leaf and its neighbour can both be removed, raising α by one) before
  searching.

The solver is deterministic and uses only the Python 3.13 standard
library.

## Verification

- All three public examples (including the 38-graph random-regular
  practice test) match the reference output exactly.
- Checked against brute-force subset enumeration on thousands of small
  random graphs (varied densities, duplicate edges, isolated vertices).
- Benchmarked on synthetic batches mirroring the hidden-test families:
  random regular, dense and medium random, bipartite, forests, planted
  covers, sparse, circulant and disjoint-union graphs.
