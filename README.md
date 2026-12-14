# minimum-vertex-cover-kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/xoman222-max/minimum-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/xoman222-max/minimum-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
(up to 40 vertices each), in pure Python (standard library only), tuned for
least CPU time. Reads the batch from `/input/<id>.in` and writes one integer
per graph to `/output/<id>.out`.

How it works:

- Adjacency as Python integer bitmasks; fast integer parsing of the batch.
- Dense graphs: Tomita MCS maximum-clique search on the complement graph
  (a maximum independent set), with a greedy-colouring bound.
- Sparse and medium graphs: split into connected components; bipartite
  components are solved exactly by Koenig's theorem (maximum matching,
  Kuhn's algorithm); other components get leaf stripping, then the same
  MCS search with a degeneracy or degree ordering and a greedy lower bound
  improved by 1-swap local search.

## Run it

```sh
python3 -P -s main.py   # reads /input/<id>.in, writes /output/<id>.out
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
