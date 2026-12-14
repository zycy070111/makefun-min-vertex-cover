# makefun-min-vertex-cover

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/zycy070111/makefun-min-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/zycy070111/makefun-min-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of small undirected graphs
(T up to 64, N up to 40), optimised for CPU time. The solver keeps the
graph as Python-int bitmasks and combines degree-0/1 kernelisation,
connected-component splitting, a greedy maximal-matching lower bound,
memoisation on vertex masks, and branch-and-bound on a maximum-degree
vertex (take it, or take all its neighbours). Bipartite components are
solved exactly in polynomial time via König's theorem (maximum matching
= minimum vertex cover), which covers a classic hard case for branching.
Pure Python standard library, no network.

## Run it

Reads every `/input/<id>.in` and writes `/output/<id>.out` when input
files are present; otherwise reads stdin and writes stdout. Input is
`T`, then per graph `N M` followed by `M` lines `u v`; output is one
exact minimum vertex-cover size per line.

```bash
printf '3\n5 5\n0 1\n1 2\n2 3\n3 4\n4 0\n4 6\n0 1\n0 2\n0 3\n1 2\n1 3\n2 3\n4 3\n0 1\n1 2\n2 3\n' | python3 main.py
# 3
# 3
# 2
```

<sub>Entered on [make.fun](https://make.fun/?ref=6syxhnzg&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
