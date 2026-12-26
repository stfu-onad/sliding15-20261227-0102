# Sliding 15-Puzzle Blitz: fastest exact solver

[![make.fun bounty](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/stfu-onad/sliding15-20261227-0102/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/stfu-onad/sliding15-20261227-0102/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

`python3 main.py` reads the boards in `/input/<id>.in` (1–14 boards,
four lines of four integers each, 0 is the blank) and writes one line
per board to `/output/<id>.out`: the minimum number of single-tile
slides that solves the board. With no `/input` file it reads boards
from standard input and writes answers to standard output instead.

## Method

Exact A* search. The bound is the maximum over three different
partitions of the 15 tiles into groups of five of an additive
(disjoint) pattern-database heuristic: for each group, a table built
beforehand by 0-1 BFS over the abstract state space (the group's five
tiles plus the blank; sliding a group tile costs 1, sliding any other
tile costs 0), minimised over the blank position, gives the fewest
moves of that group's tiles that bring them home. Summed over the
disjoint groups of a partition this never overestimates the true
number of moves, so when the solved board leaves the open list its
move count is proven minimal — no answer is printed before that proof.

Tables are kept in `table.txt` (zlib-compressed, base64 text), indexed
by the five tile positions of a group packed into 20 bits
(bit-transposed for compression), storing
`(pattern value - group Manhattan distance) / 2` per placement, so a
slide updates each partition's bound with one table lookup. The open
list is bucketed by `f = g + h`, deepest board first inside a bucket,
with a transposition table of the best `g` seen per board.

Local check: all seven public kit files (ex1, ex2, p1–p5) reproduce
the reference answers exactly; each practice file (10–13 boards, up to
60 moves) runs in about 0.43–0.71 s locally including table unpacking,
inside the 1.92 s per-file limit.
