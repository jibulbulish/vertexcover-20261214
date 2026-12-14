# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/jibulbulish/vertexcover-20261214/rank.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/jibulbulish/vertexcover-20261214/reward.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected
graphs (up to 40 vertices each), in pure standard-library Python.
Reads `/input/<id>.in`, writes `/output/<id>.out`, one integer per
graph; with no `/input` batch it reads stdin and writes stdout, so the
public sample check works as written.

Minimum vertex cover is computed as `N` minus a maximum independent
set. The independent-set search combines isolated-vertex and leaf
reductions, connected-component decomposition, König's theorem
(maximum matching) for sparse bipartite components, and a
Tomita-style maximum-clique branch and bound (MCS, greedy-colouring
bounds) on the complement graph for everything else, all over integer
bitmasks. Duplicate edges collapse naturally in the bitmask adjacency.

Run it with:

```sh
python3 main.py < sample.txt
```
