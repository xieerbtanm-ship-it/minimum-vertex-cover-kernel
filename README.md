# Minimum Vertex Cover: Fast Exact Graph Kernel

[![Bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![Rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/xieerbtanm-ship-it/minimum-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard)
[![Reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/xieerbtanm-ship-it/minimum-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard)

Exact minimum vertex cover for batches of graphs with up to 40 vertices,
in pure Python 3 (standard library only, no network).

## Approach

Minimum vertex cover equals `N - (maximum independent set)`, and a maximum
independent set in `G` is a maximum clique in the complement of `G`. The
solver splits each graph into connected components and handles each one by
the cheapest exact route:

- **Bipartite components** are solved in polynomial time via König's
  theorem (minimum vertex cover = maximum matching, found with
  augmenting paths). This covers paths, cycles, stars, trees and complete
  bipartite graphs instantly.
- **Other components** go to a bitmask branch-and-bound maximum-clique
  search on the complement graph (Tomita-style greedy colouring bound),
  with every vertex set held in a Python integer bitmask and a greedy
  maximal-clique lower bound computed up front. This stays fast on dense
  and sparse 40-vertex regular graphs alike.

Duplicate and reversed edges are deduplicated while building the adjacency
bitmasks.

## Input / output

The program runs once per batch: it reads the only file in the input
directory (`MAKEFUN_INPUT_DIR`, default `/input`) and writes one integer
per graph — the exact minimum vertex cover size — to the output directory
(`MAKEFUN_OUTPUT_DIR`, default `/output`) under the same stem with a
`.out` extension.

Input format: first line `T`, then per graph a line `N M` followed by `M`
lines `u v` (undirected edges, vertices `0..N-1`).

## Run / test

```sh
mkdir -p /tmp/in /tmp/out
printf '3\n5 5\n0 1\n1 2\n2 3\n3 4\n4 0\n4 6\n0 1\n0 2\n0 3\n1 2\n1 3\n2 3\n4 3\n0 1\n1 2\n2 3\n' > /tmp/in/sample.txt
MAKEFUN_INPUT_DIR=/tmp/in MAKEFUN_OUTPUT_DIR=/tmp/out python3 -P -s main.py
cat /tmp/out/sample.out   # 3, 3, 2
```
