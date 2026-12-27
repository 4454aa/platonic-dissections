"""Independent inverse check of the seven-site library in golden/i14.md.

Run from the repository root with Python 3.10+ and assertions enabled.
No project code is imported. This verifies local orbit covers only.
"""
from itertools import product
import json
from pathlib import Path
import zlib


# a + b p with p^2 = p + 1
Z, ONE, P, Q, TWO = (0, 0), (1, 0), (0, 1), (-1, 1), (2, 0)


def neg(x):
    return -x[0], -x[1]


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def mul(x, y):
    a, b = x
    c, d = y
    return a*c+b*d, a*d+b*c+b*d


def dot(u, v):
    a, b, c = map(mul, u, v)
    return add(a, add(b, c))


def normal(u, v):
    return tuple(add(mul(u[i-2], v[i-1]), neg(mul(u[i-1], v[i-2]))) for i in range(3))


def orbit(v):
    return {w[i:] + w[:i] for w in product(*[(x, neg(x)) for x in v]) for i in range(3)}


d, other = (Z, P, ONE), (Z, P, neg(ONE))
I = orbit(d)
points = sorted(I | orbit((TWO, Z, Z)) | orbit((ONE, P, Q)))
idx = {x: i for i, x in enumerate(points)}
pole = idx[neg(TWO), Z, Z]
region = {idx[x] for x in (
    (neg(ONE), P, Q), (neg(P), neg(Q), ONE), (Z, neg(TWO), Z),
    (P, neg(Q), neg(ONE)), (neg(Q), ONE, neg(P)), (ONE, P, neg(Q))
)}


def frame(u, v):
    # Images of the frame (u, v, u cross v) determine a proper rotation.
    w = normal(u, v)
    assert dot(w, w) != Z
    out = [(dot(u, a), dot(v, a), dot(w, a)) for a in points]
    assert len(set(out)) == len(points) == 42
    return out


def rotations():
    assert len(I) == 12 and {dot(a, a) for a in I} == {dot(d, d)}
    base = frame(d, other)
    group = []
    for u, v in product(I, repeat=2):
        if dot(u, v) != dot(d, other):
            continue
        target = frame(u, v)
        g = tuple(target.index(x) for x in base)
        assert {points[g[idx[a]]] for a in I} == I
        group.append(g)
    assert len(group) == len(set(group)) == 60
    return sorted(group)


def inverse_candidates(group):
    K = [g for g in group if g.index(pole) in region]
    J = [g for g in group if g[pole] == pole]
    assert (len(K), len(J)) == (12, 2)
    # Given target label g, the arrow satisfies h = inverse(g) k or inverse(g) j.
    number = {g: i for i, g in enumerate(group)}
    return [[number[tuple(g.index(y) for y in a)] for a in K + J] for g in group]


def main():
    group = rotations()
    candidates = inverse_candidates(group)
    A = (d, other, (P, ONE, Z))
    E = ((neg(ONE), Z, P), (neg(ONE), Z, neg(P)), (P, neg(ONE), Z))
    tables = json.loads(zlib.decompress((Path(__file__).resolve().parents[1] / 'golden/fourteen/seven.z').read_bytes()))
    assert list(map(len, tables)) == [600, 214]
    labels = trials = 0
    for basis, table in zip((A, E), tables):
        step = {}
        for axis, vector in enumerate(basis):
            for sign, point in ((1, vector), (-1, tuple(map(neg, vector)))):
                step[point] = tuple(sign if i == axis else 0 for i in range(3))
        assert len(step) == 6
        delta = [step.get(points[h[idx[d]]]) for h in group]
        for sites, arrows in table:
            assert len(sites) == len(arrows) == 7
            dest = set(map(tuple, sites))
            assert len(dest) == 7
            source = {(tuple(x), h) for x, row in zip(sites, arrows) for h in row}
            assert len(source) == sum(map(len, arrows)) == 30
            assert all(0 <= h < 60 and delta[h] is not None for _, h in source)
            for x, y, z in dest:
                for row in candidates:
                    hits = sum(((x, y, z), h) in source for h in row[:12])
                    for h in row[12:]:
                        if delta[h] is not None:
                            i, j, k = delta[h]
                            hits += ((x-i, y-j, z-k), h) in source
                    assert hits == 1
                    labels += 1
                    trials += len(row)
    assert (labels, trials) == (341880, 4786320)
    print(f'I14: 60 oriented edges, {labels} local targets, {trials} inverse candidates. PASS')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required. Run without -O.')
    main()
