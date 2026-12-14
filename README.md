# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Saripudin7/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Saripudin7/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)


Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python (standard library only).

## Approach

Minimum vertex cover equals `N` minus a maximum independent set. Each
graph is solved exactly with a bitmask branch-and-bound search:

- connected components are solved separately and summed;
- sparse components branch on a maximum-degree vertex (take it, or
  leave it out), taking degree-0/1 vertices immediately;
- denser components run a maximum-clique search on the complement
  graph, bounded by a greedy colouring of the complement (a partition
  into cliques of the original graph);
- greedy independent sets seed the incumbent both searches prune
  against.

Duplicate edges, isolated vertices, and edgeless graphs are handled.

## I/O

Reads the single batch file from `MAKEFUN_INPUT_DIR` (default `/input`):
`T`, then per graph `N M` followed by `M` edge lines `u v`. Writes one
integer per line to the matching `.out` file in `MAKEFUN_OUTPUT_DIR`
(default `/output`).

## License

MIT — see [LICENSE](LICENSE).
