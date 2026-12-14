# Minimum Vertex Cover — fast exact solver

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank/bg4sgp.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward/bg4sgp.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of graphs with up to 40
vertices, in pure Python 3.13 (standard library only), using integer
bitmasks for adjacency.

Approach:

- Kernelise first: a leaf's neighbour belongs to some minimum cover, so
  take it and drop both vertices, repeating as new leaves appear;
  isolated vertices never count. Duplicate edges collapse in the bitmask.
- Split the remainder into connected components (bitset BFS, which also
  2-colours each component).
- Bipartite components are solved exactly by König's theorem: the cover
  size equals a maximum matching (Kuhn's augmenting-path algorithm).
- Sparse components (average degree at most 3.5) use branch and bound on
  maximum independent sets — branch on a maximum-degree vertex, always
  take degree-≤1 vertices — bounded by a greedy clique cover of the
  remaining vertices and memoised on the vertex mask.
- Denser components use the complement: a maximum independent set is a
  maximum clique of the complement graph, found with a Tomita-style
  branch and bound whose greedy colouring gives a tight bound there.

Reads the single `.in` file from `$MAKEFUN_INPUT_DIR` (default `/input`)
and writes the matching `.out` file to `$MAKEFUN_OUTPUT_DIR` (default
`/output`); with no input file present it falls back to stdin/stdout.

Built for the make.fun bounty. Join make.fun: https://make.fun/r/gxfzhvwe
