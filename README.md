# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/cocolats18-svg/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/cocolats18-svg/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for a batch of up to 64 undirected graphs
of up to 40 vertices each, in pure Python 3.13 (standard library only).
The program reads the batch from the single file in `/input` and writes one
integer per graph to the matching file in `/output`.

## Approach

A minimum vertex cover is the complement of a maximum independent set, and
a maximum independent set of a graph is a maximum clique of its complement
graph, so the solver computes maximum independent set sizes and subtracts
from N.

- **Bitmask adjacency.** Each vertex's neighbours are one Python integer,
  so neighbourhood intersections and degree counts are single big-int
  operations. Duplicate and reversed edge lines collapse naturally.
- **Kernelisation.** Isolated vertices are taken into the independent set
  at once; for a leaf, some maximum independent set contains the leaf, so
  the leaf is taken and it and its neighbour are dropped. This repeats
  until every remaining vertex has degree at least 2, and connected
  components are then solved separately and summed.
- **Colouring-bound branch and bound.** Each component is relabelled by
  increasing degree and solved as a maximum clique problem on the
  complement graph with a Tomita-style search: candidates are greedily
  coloured (a clique cover of the original graph), and the colour numbers
  bound how much any branch can still grow, pruning branches that cannot
  beat the incumbent.
- **Greedy incumbent.** Two minimum-degree greedy independent sets (with
  opposite tie-breaking) seed the incumbent, so on most graphs the search
  only has to prove optimality — and when the colouring bound already
  matches the incumbent, it does not run at all.

Input is parsed by splitting the raw bytes and mapping to integers in C,
keeping parsing overhead negligible even for batches with duplicated edges.
