"""Verify the T_7 constructions using integer arithmetic and the Python standard library."""

import argparse
from collections import Counter
import itertools
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent
I = (0, 1, 2, 3)
P = tuple(itertools.permutations(I))
RHO = (I, (0, 1, 3, 2), (0, 2, 3, 1))
H = (I, (1, 2, 0, 3), (2, 0, 1, 3))
K = (I, (1, 0, 3, 2), (2, 3, 1, 0), (3, 2, 0, 1))
N = 14


def require(ok, message):
    if not ok:
        raise ValueError(message)


def add_one(x, j):
    return tuple(x[i] + (i == j) for i in I)


def action(p, x):
    return tuple(x[p.index(i)] for i in I)


def compose(p, q):
    return tuple(p[i] for i in q)


def blocks(n):
    for i in range(n + 1):
        for j in range(n - i + 1):
            for k in range(n - i - j + 1):
                yield i, j, k, n - i - j - k


def read_table():
    rows = (BASE / 't7.hex').read_text().splitlines()
    require(len(rows) == 3, 'need three layers')
    for s, row in enumerate(rows, 1):
        masks = bytes.fromhex(row)
        cells = list(blocks(N - s - 1))
        require(len(masks) == len(cells) and max(masks) < 64, 'invalid table')
        for b, mask in zip(cells, masks):
            for j, p in enumerate(P[:6]):
                if (mask >> j) & 1:
                    for r in I:
                        yield add_one(b, 0), p[r:] + p[:r]


def moves():
    for h in H:
        yield (1, h, (0, 0, 0, 0))
    for k in K:
        yield (1, k, tuple(int(i == 3) - int(i == k[0]) for i in I))


def images(Q):
    for b, p in Q:
        for sign, g, t in moves():
            dest = tuple(v + d for v, d in zip(action(g, b), t))
            yield dest, compose(g, p)


def document(Q):
    return dict(poly='T', N=N, k=7, maps=list(moves()), prototype=Q)


def check_cover(Q):
    actual = Counter(images(Q))
    target = Counter((b, p) for s in (1, 2, 3) for b in blocks(N - s) for p in P)
    require(actual == target, 'missing, repeated or out-of-bounds chamber')
    layers = [sum(N - sum(b) == s for b, p in Q) for s in (1, 2, 3)]
    require(layers == [1920, 1560, 1248], 'layer counts')
    print(f'{layers} -> {sum(layers)} x 7 = {len(actual)} chambers')


# Flag vertices are listed in colour order and multiplied by 12.
V1 = ((0, 0, 0, 12), (0, 0, 6, 6), (0, 4, 4, 4), (3, 3, 3, 3))
V2 = ((0, 0, 12, 12), (0, 6, 6, 12), (0, 8, 8, 8), (6, 6, 6, 6))


def opposite(V):
    return tuple(tuple(12 - a for a in v[::-1]) for v in V)


FLAGS = {1: (V1,), 2: (V2, opposite(V2)), 3: (opposite(V1),)}


def flags(Q):
    for b, p in Q:
        for V in FLAGS[N - sum(b)]:
            yield tuple(tuple(12 * b[i] + u for i, u in enumerate(action(p, v)))
                        for v in V)


def pieces(simplices, by_edges):
    # A graph node represents a flag or one band of a flag.
    # Connect two nodes only at a whole shared edge (or vertex in the simple variant).
    parent = []
    first = {}

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for num, v in enumerate(simplices):
        parent.append(num)
        contacts = ([(v[a], v[b]) for a in (0, 2) for b in (1, 3)]
                    if by_edges else v)
        for key in contacts:
            parent[find(num)] = find(first.setdefault(key, num))
    return len(parent), sum(i == j for i, j in enumerate(parent))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='write the first unbanded seed as JSON')
    parser.add_argument('--original', action='store_true', help='also verify the older T7-14.json')
    args = parser.parse_args()
    Q = list(read_table())
    seeds = [[(b, compose(p, rho)) for b, p in Q] for rho in RHO]
    for seed in seeds:
        check_cover(seed)
    simple = pieces(flags(Q), False)
    mixed = pieces(itertools.chain.from_iterable(flags(seed) for seed in seeds), True)
    require(simple == (6288, 1) and mixed == (18864, 1), 'connectivity')
    print(f'unbanded: {simple[0]} flags, {simple[1]} vertex component')
    print(f'banded: {mixed[0]} bands, {mixed[1]} cross-edge component')
    if args.original:
        old = json.loads((BASE / 'T7-14.json').read_text())
        atoms = [(tuple(b), tuple(p)) for b, p in old['prototype']]
        require(old == json.loads(json.dumps(document(atoms))), 'older JSON metadata')
        check_cover(atoms)
        require(pieces(flags(atoms), False) == (6288, 1), 'older vertex graph')
        print('original T7-14.json: 1 vertex component')
    if args.export:
        args.export.write_text(json.dumps(document(Q), separators=(',', ':')) + '\n')


if __name__ == '__main__':
    main()
