# Exact Set Cover Benchmark (Python)

[![make.fun](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/WuYuanJie-211/set-cover-20261227/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/WuYuanJie-211/set-cover-20261227/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover for batches of instances (U ≤ 40, M ≤ 64),
pure standard library, least CPU wins.

## Approach

- Bitmask representation; root reductions: deduplication, dominated
  subset removal, essential (forced) subsets, disconnected component
  splitting, and reindexing elements by ascending frequency so the
  lowest set bit is a rarest element.
- Upper bound from greedy cover with redundancy elimination.
- Lower bounds: greedy packing of pairwise incompatible elements,
  capacity (largest subset sizes), and water-filling dual weights for
  the fractional packing LP.
- Decision DFS for k = lower bound, lower bound + 1, ... branching on
  a rarest uncovered element over its maximal candidates ordered by
  dual gain weight, with a failed-residual memo. Node bounds combine
  the dual weight sum, a capacity bound over incrementally maintained
  subset gains (bytearray, top-rem via byte counts), and a hybrid
  packing/capacity bound: packing elements need distinct subsets each
  covering at most its best gain, the rest at most the largest gains.

Reads `/input/<id>.in` and writes `/output/<id>.out` as the graders
do, with a stdin/stdout fallback for local testing.
