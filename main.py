"""Exact 15-puzzle solver: A* guided by additive pattern databases.

Heuristic: for three different partitions of the 15 tiles into groups of
five, h_partition = Manhattan distance + 2 * (sum of per-group deltas),
where a group's delta is (pattern-database value - group Manhattan) / 2.
The pattern database for a group holds, for every placement of its five
tiles, the minimum number of moves of those tiles needed to bring them
home (minimised over the blank position), computed beforehand by 0-1 BFS
on the abstract state space (group tiles + blank; sliding a group tile
costs 1, sliding any other tile costs 0).  Summing over the disjoint
groups of a partition never overestimates the true number of moves, and
the maximum over the three partitions is used as the A* bound, so the
first time the solved board is taken from the open list its move count
is proven minimal.  Tables are stored in table.txt (zlib + base64),
indexed by the five tile positions packed into 20 bits (bit-transposed,
which compresses far better) so that updating the bound after a slide
is a single table lookup per partition.
"""

import base64
import os
import sys
import zlib

# Neighbours of each cell (blank moves).
NB = [(1, 4), (0, 2, 5), (1, 3, 6), (2, 7),
      (0, 5, 8), (1, 4, 6, 9), (2, 5, 7, 10), (3, 6, 11),
      (4, 9, 12), (5, 8, 10, 13), (6, 9, 11, 14), (7, 10, 15),
      (8, 13), (9, 12, 14), (10, 13, 15), (11, 14)]
GOAL = sum(t << (4 * (t - 1)) for t in range(1, 16))
MDIST = [[0] * 16] + [[abs(c // 4 - (t - 1) // 4) + abs(c % 4 - (t - 1) % 4)
                       for c in range(16)] for t in range(1, 16)]

# Three partitions of the tiles into groups of five.
PARTS = [[[1, 2, 5, 6, 9], [3, 4, 7, 8, 12], [10, 11, 13, 14, 15]],
         [[1, 2, 3, 5, 6], [9, 10, 13, 14, 15], [4, 7, 8, 11, 12]],
         [[1, 2, 3, 4, 8], [5, 6, 7, 9, 10], [11, 12, 13, 14, 15]]]

# A group's code packs its five tile positions into 20 bits, bit
# transposed: bit b of the position of the tile in slot s sits at bit
# b * 5 + s of the code.  CONTRIB[s][p] is that packing of one position;
# sliding a tile from q into the blank xors the code with
# CONTRIB[s][blank ^ q].
CONTRIB = [tuple(sum(((p >> b) & 1) << (b * 5 + s) for b in range(4))
                 for p in range(16)) for s in range(5)]

# Neighbour moves as (cell, cell * 4, blank ^ cell, blank * 16 + cell).
NBX = [[(q, q << 2, blank ^ q, (blank << 4) | q) for q in NB[blank]]
       for blank in range(16)]

# INFO[t]: for each partition, (shift of the group's 20-bit code inside
# the packed codes word, table offset of the group, CONTRIB[slot]);
# plus Manhattan-distance changes indexed by blank * 16 + cell.
INFO = [None] * 16
for _pi, _part in enumerate(PARTS):
    for _gi, _group in enumerate(_part):
        for _slot, _t in enumerate(_group):
            _e = INFO[_t] or [0] * 10
            _e[3 * _pi] = 20 * _gi
            _e[3 * _pi + 1] = (3 * _pi + _gi) << 20
            _e[3 * _pi + 2] = CONTRIB[_slot]
            _e[9] = tuple(MDIST[_t][blank] - MDIST[_t][q]
                          for blank in range(16) for q in range(16))
            INFO[_t] = _e
INFO = [tuple(e) if e else None for e in INFO]


def load_table():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        'table.txt')
    with open(path, 'rb') as fh:
        return zlib.decompress(base64.b64decode(fh.read()))


def solve(board, tab):
    """Minimum number of single-tile slides solving one board."""
    state = 0
    pos = [0] * 16
    blank = 0
    md = 0
    for cell, t in enumerate(board):
        state |= t << (4 * cell)
        pos[t] = cell
        if t == 0:
            blank = cell
        else:
            md += MDIST[t][cell]
    cps = []
    ds = []
    for pi, part in enumerate(PARTS):
        cp = 0
        for gi, group in enumerate(part):
            code = 0
            for slot, t in enumerate(group):
                code |= CONTRIB[slot][pos[t]]
            cp |= code << (20 * gi)
        cps.append(cp)
        ds.append(tab[(3 * pi << 20) + (cp & 0xFFFFF)]
                  + tab[((3 * pi + 1) << 20) + ((cp >> 20) & 0xFFFFF)]
                  + tab[((3 * pi + 2) << 20) + ((cp >> 40) & 0xFFFFF)])
    cp1, cp2, cp3 = cps
    d1, d2, d3 = ds
    h = md + 2 * max(d1, d2, d3)
    # Open list bucketed by f = g + h (all f share h's parity, step 2),
    # deepest board first inside a bucket.
    buckets = [[[] for _ in range(80)] for _ in range(48)]
    ptr = [-1] * 48
    cur = h >> 1
    buckets[cur][0].append((state, blank, cp1, cp2, cp3,
                             d1 | (d2 << 4) | (d3 << 8)))
    ptr[cur] = 0
    seen = {state: 0}
    seen_get = seen.get
    info = INFO
    nbx = NBX
    goal = GOAL
    parity = h & 1
    while True:
        while cur < 48 and ptr[cur] < 0:
            cur += 1
        f = (cur << 1) | parity
        g = ptr[cur]
        sub = buckets[cur][g]
        state, blank, cp1, cp2, cp3, dp = sub.pop()
        if not sub:
            p = g - 1
            row = buckets[cur]
            while p >= 0 and not row[p]:
                p -= 1
            ptr[cur] = p
        if seen_get(state, 999) < g:
            continue
        if state == goal:
            return g
        ng = g + 1
        b4 = blank << 2
        d1 = dp & 15
        d2 = (dp >> 4) & 15
        d3 = dp >> 8
        m = d1
        if d2 > m:
            m = d2
        if d3 > m:
            m = d3
        base = ng + f - g - 2 * m
        for q, q4, bxq, bq in nbx[blank]:
            t = (state >> q4) & 15
            child = state ^ (t << b4) ^ (t << q4)
            if seen_get(child, 999) <= ng:
                continue
            seen[child] = ng
            ish1, off1, masks1, ish2, off2, masks2, \
                ish3, off3, masks3, mdelta = info[t]
            mask = masks1[bxq]
            code = (cp1 >> ish1) & 0xFFFFF
            nd1 = d1 - tab[off1 + code] + tab[off1 + (code ^ mask)]
            ncp1 = cp1 ^ (mask << ish1)
            mask = masks2[bxq]
            code = (cp2 >> ish2) & 0xFFFFF
            nd2 = d2 - tab[off2 + code] + tab[off2 + (code ^ mask)]
            ncp2 = cp2 ^ (mask << ish2)
            mask = masks3[bxq]
            code = (cp3 >> ish3) & 0xFFFFF
            nd3 = d3 - tab[off3 + code] + tab[off3 + (code ^ mask)]
            ncp3 = cp3 ^ (mask << ish3)
            m = nd1
            if nd2 > m:
                m = nd2
            if nd3 > m:
                m = nd3
            nf = base + mdelta[bq] + 2 * m
            bi = nf >> 1
            buckets[bi][ng].append((child, q, ncp1, ncp2, ncp3,
                                     nd1 | (nd2 << 4) | (nd3 << 8)))
            if ng > ptr[bi]:
                ptr[bi] = ng
            if bi < cur:
                cur = bi


def main():
    tab = load_table()
    in_dir = '/input'
    names = []
    if os.path.isdir(in_dir):
        names = [n for n in os.listdir(in_dir) if n.endswith('.in')]
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), 'rb') as fh:
            data = fh.read()
    else:
        name = None
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    answers = [str(solve(nums[i:i + 16], tab))
               for i in range(0, len(nums), 16)]
    out = '\n'.join(answers) + ('\n' if answers else '')
    if name is not None:
        os.makedirs('/output', exist_ok=True)
        with open(os.path.join('/output', name[:-3] + '.out'),
                  'w', encoding='utf-8') as fh:
            fh.write(out)
    else:
        sys.stdout.write(out)


if __name__ == '__main__':
    main()
