"""Exact verifier for O27.md using the Python standard library.

Each row describes a complete tiling on one of three disjoint residue sets.
With --full, also expand every image on the 24 angular sectors in each cell.
"""
import argparse
from itertools import permutations, product
import json
from pathlib import Path


def require(condition, *reason):
    if not condition:
        raise ValueError(*reason)


def cells():
    for x in range(-53, 54):
        for y in range(-53, 54):
            if (x-y) % 2:
                continue
            m = 53 - abs(x) - abs(y)
            for z in range(-m, m+1):
                if not (x-z) % 2 and (x % 2 or not (x+y+z) % 4):
                    yield x, y, z


def rotations():
    for axes in permutations((1, 2, 3)):
        inv = sum(x > y for i, x in enumerate(axes) for y in axes[i+1:])
        for a, b, c in product((-1, 1), repeat=3):
            if a*b*c == (-1)**inv:
                yield a*axes[0], b*axes[1], c*axes[2]


def act(h, q):
    a, b, c = h
    return ((q[a-1] if a > 0 else -q[-a-1]),
            (q[b-1] if b > 0 else -q[-b-1]),
            (q[c-1] if c > 0 else -q[-c-1]))


def minus(x, y):
    return tuple(a-b for a, b in zip(x, y))


G = sorted(rotations())
H = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
BLOCKS = sorted({tuple(sorted(act(r, h) for r in H)) for h in G})
V = (6, 0, -2)
OFFSETS = {h: act(next(g for g in G if act(h, g) == H[0]), V) for h in G}
POINTS = list(cells())
PARTS = [{p for p in POINTS if sum(p) % 4 == i} for i in (0, 1, 3)]


def decode(data, part, support):
    available = PARTS[part].copy()
    require(isinstance(data, list), 'bad row')
    result = []
    for token in data:
        require(type(token) is int, 'bad code type')
        index, number = divmod(token, 3**8)
        require(0 <= index < len(POINTS), 'bad index', token)
        q = POINTS[index]
        require(q in available, 'invalid or repeated center', q)
        available.remove(q)
        for block in BLOCKS:
            number, k = divmod(number, 3)
            h = block[k]
            p = minus(q, OFFSETS[h])
            require(p in available, 'invalid or repeated leaf', q, p)
            available.remove(p)
            u = minus(act(h, q), V)
            require(u == act(h, p), 'inconsistent angular action')
            result.append((u, h))
            support.add(u)
    require(not available, 'missing sites', len(available))
    return result


def expand(prototype):
    actions = [(g, (0, 0, 0)) for g in G] + [(g, V) for g in H]
    product_bit = {(g, h): 1 << G.index(act(g, h)) for g in G for h in G}
    coverage = {p: 0 for p in POINTS}
    for u, h in prototype:
        for g, (x, y, z) in actions:
            w = act(g, (u[0]+x, u[1]+y, u[2]+z))
            coverage[w] |= product_bit[g, h]
    require(len(prototype) * len(actions) == len(POINTS) * len(G), 'volume')
    require(set(coverage.values()) == {(1 << len(G))-1}, 'angular images')


def check_graph(support):
    offsets = list(product((-1, 1), repeat=3))
    reached = {min(support)}
    work = list(reached)
    degree = 0
    for x, y, z in work:
        for a, b, c in offsets:
            p = x+a, y+b, z+c
            if p in support:
                degree += 1
                if p not in reached:
                    work.append(p)
                    reached.add(p)
    require(reached == support, 'disconnected support', len(support-reached))
    print('connected cells', len(reached), 'shared triangular faces', degree//2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', action='store_true')
    args = parser.parse_args()
    require(len(G) == 24 and len(BLOCKS) == 8, 'angular group')
    require(list(map(len, PARTS)) == [13131, 13104, 13104], 'site count')
    file = Path(__file__).with_name('O27.json')
    data = json.loads(file.read_text())
    require(len(data) == 3 and all(data), 'residue sets')
    support = set()
    groups = [[decode(row, j, support) for row in group]
              for j, group in enumerate(data)]
    print('stars per row', *(len(part)//9 for part in PARTS))
    print('rows per residue set', *map(len, groups))
    print('even cells', sum(not x % 2 for x, y, z in support))
    check_graph(support)
    if args.full:
        for j in range(max(map(len, groups))):
            q = [sector for group in groups for sector in group[j % len(group)]]
            expand(q)
            print('tiling', j+1, 'prototype sectors', len(q), 'cells',
                  len({p for p, h in q}))
    print('PASS O27')


if __name__ == '__main__':
    main()
