"""Octahedron 23+2, exhaustive angular test over all real displacement ratios.
Only Python standard library. See 两组奇数排除.md, section 6.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product

from pair_filter import G, I, RAYS, inverse_image, mul


def inv(g):
    return tuple(g.index(i)+1 if i in g else -g.index(-i)-1 for i in I)


# A pair (r,s) imposes f(g r^{-1}) + f(g s^{-1}) = [g not in {I,b}].
# For each fixed pair, precompute the two indices in every row.
INDEX = {g: j for j, g in enumerate(G)}
ROWS = {(r, s): tuple((INDEX[mul(g, inv(r))], INDEX[mul(g, inv(s))]) for g in G)
        for r, s in combinations(G, 2)}


def consistent(b, pairs):
    graph = [[] for _ in G]
    zeros = set()
    for pair in pairs:
        for g, (x, y) in zip(G, ROWS[pair]):
            if g == I or g == b:
                zeros.update((x, y))
            else:
                graph[x].append(y)
                graph[y].append(x)
    value = [-1]*48
    for seed in list(zeros) + list(range(48)):
        if value[seed] >= 0:
            if seed in zeros and value[seed]:
                return False
            continue
        value[seed] = 0
        todo = [seed]
        for x in todo:
            for y in graph[x]:
                if value[y] == value[x]:
                    return False
                if value[y] < 0:
                    value[y] = 1 - value[x]
                    todo.append(y)
    return True


@lru_cache(None)
def pairs_for(b):
    return [p for p in ROWS if consistent(b, [p])]


@lru_cache(None)
def possible_with(b, first):
    return [p for p in pairs_for(b) if consistent(b, [first, p])]


def vectors(rays, h=I):
    """Rows are coefficients of h^{-1}v on the selected parameter rays."""
    return tuple(inverse_image(h, r) for r in rays)


def add(U, V, sign=1):
    return tuple(tuple(a+sign*b for a, b in zip(p, q)) for p, q in zip(U, V))


def equal(U, V):
    dif = add(U, V, -1)
    if U == V:
        return True
    if any(min(q) >= 0 and max(q) > 0 or max(q) <= 0 and min(q) < 0 for q in zip(*dif)):
        return False
    raise ValueError("nonconstant equality", U, V)


def positive_cone(U):
    # x >= |y|+|z| at every strictly positive combination of these rays.
    forms = [[x+i*y+j*z for x, y, z in U] for i, j in product((1, -1), repeat=2)]
    if all(min(q) >= 0 for q in forms):
        return True
    if any(max(q) <= 0 and min(q) < 0 for q in forms):
        return False
    raise ValueError("nonconstant cone test", U)


def test_dominant(bits):
    rays = tuple(r for r, bit in zip(RAYS, bits) if bit)
    v = vectors(rays)
    d = {h: vectors(rays, h) for h in G}
    counts = [0]*5
    for b in G:
        if b == I or b[0] != 1:
            continue
        for first in pairs_for(b):
            r, s = first
            if r[0] != -1 or s[0] != -1 or equal(d[r], d[s]):
                continue
            counts[0] += 1
            candidates = possible_with(b, first)
            for child in candidates:
                if not all(positive_cone(add(v, d[g])) for g in child):
                    continue
                counts[1] += 1
                for parent in candidates:
                    for a, c in (parent, parent[::-1]):
                        h = inv(a)
                        w = mul(c, h)
                        if equal(v, d[w]) or not positive_cone(add(v, d[w], -1)):
                            continue
                        if not positive_cone(add(v, d[h])):
                            continue
                        counts[2] += 1
                        if not consistent(b, (first, child, parent)):
                            continue
                        counts[3] += 1
                        if any(equal(d[g], tuple(tuple(-x for x in row) for row in v))
                               and h != g for g in first):
                            continue
                        counts[4] += 1
    print("dominant", bits, counts)
    if counts[-1]:
        raise ValueError("case remains")


def test_edge():
    v = (1, 1, 0)
    d = {h: inverse_image(h, v) for h in G}
    cnt = Counter()
    for b in G:
        if b == I:
            continue
        for first in pairs_for(b):
            r, s = first
            if r[0] not in (-1, -2) or s[0] not in (-1, -2) or d[r] == d[s]:
                continue
            ratios = set()
            for a, c in possible_with(b, first):
                if d[a] == d[c]:
                    ratios.update((mul(a, inv(c)), mul(c, inv(a))))
            if ratios:
                cnt[b, tuple(sorted(ratios))] += 1
                if mul(b, b) != I or len(ratios) != 1:
                    raise ValueError("unhandled case")
                k, = ratios
                u = mul(b, k)
                if mul(u, mul(u, u)) != I:
                    raise ValueError("odd-order contradiction unavailable")
    print("edge", cnt)


if __name__ == "__main__":
    test_edge()
    for bits in product((0, 1), repeat=3):
        if bits not in ((0, 0, 0), (0, 1, 0)):
            test_dominant(bits)
    print("PASS 23+2 excluded")
