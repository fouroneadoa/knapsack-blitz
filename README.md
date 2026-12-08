# Knapsack Blitz — Exact 0/1 Knapsack Solver

[![0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![Rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/fouroneadoa/knapsack-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![Reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/fouroneadoa/knapsack-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver for the make.fun bounty
**0/1 Knapsack Blitz: Fastest Solver Wins** — one Python 3.13 program,
standard library only, no network. It reads the batch in `/input/<id>.in`
and writes one optimal value per case to `/output/<id>.out`.

## How it wins on CPU time

Every case is solved exactly, by the cheapest exact method for that case:

1. **Drop the useless** — items heavier than `W` and zero-value items.
2. **All-fit shortcut** — if every usable item fits, the answer is the
   value sum (no DP at all).
3. **Dominance prune** — sort by weight, keep only strictly rising
   values. A dominated item can never be in an optimum, and random
   fields collapse from hundreds of items to a handful.
4. **Cheapest exact engine**, picked per case by a calibrated cost model:
   - **SWAR packed-field DP over capacities** — the whole DP array lives
     in one big int (one field per capacity); each item costs ~14 C-level
     big-int ops instead of one Python step per cell. Wins for large `W`.
   - **Plain DP over capacities** (list-comprehension inner loop) for
     small `W`.
   - **DP over values** when the total value is the small dimension.
   - **Meet-in-the-middle** when `n ≤ 30` but `W` and values are huge.

## Entry point

`main.py` at the repository root. No dependencies, no network, no files
outside the repository.
