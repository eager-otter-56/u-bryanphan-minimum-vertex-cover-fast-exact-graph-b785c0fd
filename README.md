# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover sizes for a batch of up to 64 undirected graphs
of up to 40 vertices, in pure Python (standard library only, no network).

Reads the batch file from `MAKEFUN_INPUT_DIR` (fallback `/input`) and writes
one integer per graph, in input order, to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (fallback `/output`).

## Method

The answer for each connected component is `|V| - alpha(G)`, where `alpha`
is the maximum independent set size. Adjacency is held in Python-int
bitmasks throughout.

- Sparse components (average degree <= 4.5): branch-and-bound independent
  set search with degree-<=1 reductions, degree-2 folding, a greedy
  clique-cover upper bound and a greedy lower bound.
- Denser components: bit-parallel maximum-clique search with a greedy
  colouring bound on the complement graph, whose cliques are exactly the
  independent sets of the original graph.

Duplicate edge lines are harmless (adjacency is built with bitwise OR).
Isolated vertices never enter a cover.

## Algorithm notes

- The sparse/dense crossover (average degree 4.5, `SPARSE_DEG2_LIMIT` in
  the code) was chosen by sweeping regular graphs by degree: the folding
  search wins up to degree 4, the complement-clique search from degree 5.
  Neither search dominates everywhere, so the split is per component, not
  per graph — a batch graph that mixes a sparse part with a dense core
  sends each part to the search that handles it best.
- Degree-2 folding: a degree-2 vertex whose two neighbours are
  non-adjacent is folded with them into a single vertex `w` inheriting
  both neighbours' adjacency, with `alpha(G) = alpha(G') + 1`. Taking `w`
  stands for taking both neighbours; skipping `w` stands for taking the
  degree-2 vertex. In a triangle (neighbours adjacent) folding would be
  unsound, so that case branches normally.
- Both searches seed `best` with a greedy lower bound before branching —
  minimum-degree greedy on the sparse side, greedy clique on the dense
  side — so their upper bounds (clique cover / colouring) prune from the
  first node instead of only after the first leaf.
- Dense-side vertices are sorted by ascending degree in `G`, i.e.
  descending degree in the complement, which tightens both the greedy
  seed and the colouring bound.
- Everything is exact: the bounds only prune branches that provably
  cannot beat the incumbent, and the reductions preserve `alpha`.

## Verification

- All three public kit examples match the reference outputs exactly.
- Checked against brute-force enumeration on 830 random small graphs
  (N <= 20, densities 0 to 1) plus structured cases: empty graph, K40,
  C39/C40, star, path, K20,20, disjoint triangles and 5-cycles, Petersen,
  5-cube, crown graph, Paley(17), Kneser K(8,2).
- Revision re-check (greedy seed on the dense side, named crossover
  constant): public examples still match exactly, 300 further random
  graphs (N <= 14, with duplicated/reversed edge lines) match brute
  force, and outputs on dense/sparse/mixed 64-graph N=40 batches are
  identical to the pre-revision version.

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/eager-otter-56/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/eager-otter-56/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
