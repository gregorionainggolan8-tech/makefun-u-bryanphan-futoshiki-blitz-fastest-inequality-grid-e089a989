# Futoshiki Blitz — Inequality-Propagating Bitmask Solver

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/gregorionainggolan8-tech/makefun-u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/gregorionainggolan8-tech/makefun-u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Solves batches of Futoshiki puzzles (Latin square + inequality clues)
in `main.py`, Python 3 standard library only.

## Approach

Three candidate approaches were considered:

1. **Plain backtracking** in reading order, checking inequalities only
   against filled cells — far too slow on minimally-clued 8×8 grids.
2. **Bitmask domains + queue propagation + MRV**: each cell keeps a
   bitmask of candidate values; a work queue processes cells whose
   domain shrank, removing singletons from row/column peers and
   pushing inequality bounds through empty cells
   (`a < b` trims `a` below `max(b)` and `b` above `min(a)`).
3. **(2) plus hidden singles**: every value a cell loses triggers a
   check for that value in the affected row/column — one remaining
   home forces it, none is a contradiction.

Approach 3 was chosen because it prunes the search on minimally-clued
Latin grids while only scanning a unit when a value actually leaves
it, instead of rescanning every unit at every node. Branching picks
the cell with the fewest candidates left (ties by inequality degree).

## I/O

Reads the batch from `$MAKEFUN_INPUT_DIR/<id>.in` (fallback `/input`)
and writes `$MAKEFUN_OUTPUT_DIR/<id>.out` (fallback `/output`). With
no input file present it reads stdin and writes stdout, so the public
sample works locally: `python3 main.py < sample.txt`.
