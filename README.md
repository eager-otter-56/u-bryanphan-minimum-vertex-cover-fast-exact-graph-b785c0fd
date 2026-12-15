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

## Verification

- All three public kit examples match the reference outputs exactly.
- Checked against brute-force enumeration on 830 random small graphs
  (N <= 20, densities 0 to 1) plus structured cases: empty graph, K40,
  C39/C40, star, path, K20,20, disjoint triangles and 5-cycles, Petersen,
  5-cube, crown graph, Paley(17), Kneser K(8,2).

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/eager-otter-56/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/eager-otter-56/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
