# Exact Set Cover Benchmark (Python)

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/4rland/makefun-u-luna-dev-exact-set-cover-benchmark-python-1efc1918/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/4rland/makefun-u-luna-dev-exact-set-cover-benchmark-python-1efc1918/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Entry for the make.fun bounty: https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918

`main.py` (Python 3, standard library only) reads the single `.in` file in
`/input`, solves each exact Set Cover instance (minimum number of subsets
covering the universe, or -1 if impossible), and writes one integer per line
to `/output/<id>.out`. With no input file it falls back to stdin/stdout.

Approach: bitmask subsets with dominated-subset removal, greedy and
fractional-cover (multiplicative-weights dual) bounds, then a branch-and-bound
decision search from the lower bound upward using packing and dual-weight
pruning.
