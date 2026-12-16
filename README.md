# maxflow-blitz

[![make.fun](https://make.fun/badge/u-namduong-dev1809-max-flow-blitz-fastest-64-network-a6456bec.svg)](https://make.fun/bounty/u-namduong-dev1809-max-flow-blitz-fastest-64-network-a6456bec)
[![rank](https://make.fun/badge/u-namduong-dev1809-max-flow-blitz-fastest-64-network-a6456bec/ryocookie/maxflow-blitz/rank.svg)](https://make.fun/bounty/u-namduong-dev1809-max-flow-blitz-fastest-64-network-a6456bec)
[![reward](https://make.fun/badge/u-namduong-dev1809-max-flow-blitz-fastest-64-network-a6456bec/ryocookie/maxflow-blitz/reward.svg)](https://make.fun/bounty/u-namduong-dev1809-max-flow-blitz-fastest-64-network-a6456bec)

Entry for the make.fun bounty [Max-Flow Blitz: Fastest 64-Network Solver](https://make.fun/bounty/u-namduong-dev1809-max-flow-blitz-fastest-64-network-a6456bec): a Python 3.13 program that answers the exact integer maximum flow (source node 0, sink node N-1) for every directed network in a test file, ranked by least CPU time among entries that pass every hidden test.

## Approach

Per network, one pass over the bulk-parsed integers filters useless edges (zero capacity, self-loops, edges into the source, edges out of the sink), peels direct source->sink capacity, computes the upper bound `min(capacity out of source, capacity into sink)`, and builds a flat residual graph (`to`/`cap`/`nxt` linked adjacency, reverse edge = index ^ 1). Parallel edges are aggregated only for mid-size low-bound networks, where measurement showed aggregation pays (it loses elsewhere). Every solver stops as soon as the flow reaches the upper bound.

The solver is picked by measured dispatch over replica generators of the disclosed hidden families:

- **Small dense networks** (N <= 60): recursive Dinic blocking flow.
- **Unit-capacity, grid-like (bound <= 4000, source out-degree <= 4) and wide-source (out-degree >= 100) networks**: highest-label push-relabel with the gap heuristic, exact initial heights from a reverse BFS, and periodic global relabeling. A work budget guards it: if push-relabel's measured work exceeds the budget (rare thrash cases), it aborts and Dinic takes over on restored capacities.
- **Everything else**: Dinic whose level graph is pruned each phase by reverse marking of the nodes that can still reach the sink on a shortest path, then a recursive blocking-flow DFS with current arcs.

Replica benchmark (6 networks per family, build+solve, ms per network; "chosen" is this entry's dispatch):

| family | push-relabel | Dinic (pruned) | chosen |
|---|---:|---:|---:|
| bipartite | 2.886 | 3.130 | 3.293 |
| dense | 1.598 | 1.876 | 1.501 |
| edge cases | 0.009 | 0.009 | 0.064 |
| grids | 2.818 | 4.574 | 3.391 |
| large values | 0.665 | 0.683 | 0.870 |
| long paths | 9.895 | 5.048 | 5.314 |
| planted cuts | 5.836 | 4.524 | 4.895 |
| random | 4.618 | 3.871 | 4.311 |
| repeated edges | 2.163 | 1.942 | 2.374 |
| unit capacities | 3.129 | 4.437 | 3.606 |
| **total** | **33.617** | **30.094** | **29.619** |

Correctness was verified against a brute-force Edmonds-Karp reference on 3,105 random small/medium networks (including parallel edges, self-loops, zero capacities, disconnected graphs, 1e9 capacities and the capacity-1 middle-edge trap) plus replica samples of every hidden family: 0 mismatches. Output is deterministic across repeated runs.

## Usage

Grading runs `python3 -P -s main.py`: the program reads the single test file `/input/<id>.in` (6-7 networks back to back, no leading count) and writes one exact max-flow integer per line to `/output/<id>.out`. For local testing, when no `/input` test file is present it reads stdin and writes stdout instead:

```
python3 -P -s main.py < input.in
```

Standard library only; the repository is a single `main.py` plus this README and the license.
