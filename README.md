[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Masque999/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Masque999/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Reads a batch of graphs (up to 64 graphs of up to 40 vertices) from the
single `.in` file in the input directory and writes, for each graph, the
size of a minimum vertex cover to the matching `.out` file in the output
directory, one integer per line.

How it solves each graph exactly:

- The graph is split into connected components, two-colouring each one
  level by level with bitmasks.
- A bipartite component is answered by Koenig's theorem: its minimum
  vertex cover equals a maximum matching, found by augmenting paths.
- Any other component is answered through its maximum independent set
  (cover = vertices - independent set), found by a bitmask branch and
  bound. Candidate sets are partitioned greedily into cliques; since an
  independent set meets each clique in at most one vertex, the clique
  count bounds the search. Vertices are ordered lowest-degree first and
  greedy independent sets seed the lower bound.

Run it the way the grader does:

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

Python 3.13, standard library only.
