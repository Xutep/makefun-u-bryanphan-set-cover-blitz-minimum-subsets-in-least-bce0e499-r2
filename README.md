# Set Cover Blitz: Minimum Subsets in Least CPU

[![make.fun competition](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Xutep/makefun-u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499-r2/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Xutep/makefun-u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499-r2/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Entry for the make.fun bounty [Set Cover Blitz: Minimum Subsets in Least CPU](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499).

`main.py` runs on Python 3.13 with the standard library only. Each run
reads the single input file in `$MAKEFUN_INPUT_DIR` (falling back to
`/input`), solves every exact set-cover instance in the batch, and writes
one minimum-cover size per line (or -1 when some element is in no subset)
to the matching file in `$MAKEFUN_OUTPUT_DIR` (falling back to `/output`).

Approach: subsets as Python integer bitmasks, dominated-subset and
redundant-element reductions, essential-element forcing, greedy upper
bound, packing/ceiling lower bounds, and an iterative-deepening
branch-and-bound on the uncovered element with the fewest covering
subsets, with a failure memo. Exact optimum only.
