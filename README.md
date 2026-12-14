# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/shincanx/min-vertex-cover-kernel-d/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/shincanx/min-vertex-cover-kernel-d/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of undirected graphs (up to 64
graphs of up to 40 vertices), built for the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

`main.py` (Python standard library only) reads the batch from
`/input/<id>.in` and writes one integer per graph to `/output/<id>.out`
(with no input file present it reads stdin and writes stdout instead).

Algorithm: sparse graphs are first tested for bipartiteness by bitset BFS
layering and, when bipartite, answered exactly by Koenig's theorem via a
maximum matching (Kuhn's augmenting paths). Otherwise the graph is split
into connected components and each component is solved as a maximum
independent set problem (vertex cover = vertices outside a maximum
independent set) with a bitmask branch-and-bound: degree-0/1 vertices are
taken, degree-2 vertices are taken when their neighbours are adjacent and
branched on otherwise (take the vertex, or take both neighbours),
universal vertices are dropped, and the search branches on a
maximum-degree vertex with a greedy incumbent and a remaining-vertex
bound.
