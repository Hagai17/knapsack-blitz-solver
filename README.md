# 0/1 Knapsack Blitz: Fastest Solver Wins

[![badge](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![badge](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/Hagai17/knapsack-blitz-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![badge](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/Hagai17/knapsack-blitz-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in Python 3.13 (standard library only). It reads
the batch of cases from the only file in `/input` and writes one optimal
value per case to the matching file in `/output`.

Per case it picks the cheapest exact method for the case's shape:

- everything fits: answer is the total value;
- branch-and-bound in density order with an exact integer
  fractional-knapsack bound, under a deterministic node budget;
- SWAR packed DP over capacities or over values, with the whole DP table
  packed into one big integer and updated limb-parallel;
- meet-in-the-middle with subsets encoded as single integers, for the
  small-n, huge-weight/value cases where the bound does not finish.

Items sharing a weight (or a value) are pruned to the few that can ever be
taken together before any of the above runs.
