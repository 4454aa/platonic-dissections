"""Exact dual witnesses for the neighbourhood of the identity in interval.md."""
from fractions import Fraction as F
from itertools import permutations, combinations
from pathlib import Path
from re import findall

INDICES = range(4)
ID = tuple(INDICES)
UNITS = [tuple(int(i == j) for i in range(7)) for j in range(7)]
ZERO = (0,)*7


def add(*rows):
    return tuple(map(sum, zip(*rows)))


def scale(q, v):
    return tuple(q*x for x in v)


def minus(x, y):
    return add(x, scale(-1, y))


def inverse(m):
    t = [list(map(F, row + unit)) for row, unit in zip(m, UNITS)]
    for j in range(7):
        k = next(i for i in range(j, 7) if t[i][j])
        t[j], t[k] = t[k], t[j]
        t[j] = scale(1/t[j][j], t[j])
        for i in range(7):
            if i != j:
                t[i] = minus(t[i], scale(t[i][j], t[j]))
    return [row[7:] for row in t]


def mul(v, m):
    return add(*(scale(c, row) for c, row in zip(v, m)))


def groups():
    yield [(1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0)]
    for p in permutations(ID):
        if len({0, p[0], p[p[0]], p[p[p[0]]]}) == 4 and p[0] < p.index(0):
            yield [p, tuple(p[k] for k in p), tuple(map(p.index, ID))]


def setup():
    k = [[ZERO for _ in ID] for _ in ID]
    for a, x in enumerate(UNITS[4:]):
        b, c = (a+1) % 4, (a+2) % 4
        for i, j in [(a, b), (b, c), (c, a)]:
            k[i][j] = add(k[i][j], x)
            k[j][i] = minus(k[j][i], x)
    assert all(add(*r) == ZERO for r in k)
    assert [k[0][1], k[3][1], k[3][0]] == UNITS[4:]
    y = [[add(UNITS[i], k[i][j]) for j in ID] for i in ID]
    norms = UNITS[:4]+[k[i][j] for i, j in combinations(ID, 2)]
    return y, norms


def inequalities(g, y):
    eta = add(*UNITS[:4])
    rows = [eta]
    for j in range(3):
        for i in ID:
            if i != j:
                z = y[i][j]
                rows += [z, minus(z, eta) if (i, j) == (3, 2) else minus(eta, z)]
    for p in g:
        t = p[1]
        if t:
            for i in ID:
                if i != t:
                    rows.append(minus(y[p.index(i)][1], y[i][t]))
    return rows


CHOICES = [
    [18, 1, 24, 19, 4, 6, 20, 14],
    [13, 6, 21, 18, 11, 15, 22, 7],
    [4, 6, 18, 19, 1, 20, 22, 24],
    [9, 18, 3, 19, 21, 23, 24, 1],
]


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O")
    y, norms = setup()
    gs = list(groups())
    assert len(gs) == 4
    moves = [p for g in gs for p in g if p[1] in (2, 3)]
    cpp = Path(__file__).with_name('global.cpp').read_text()
    entries = cpp.split("V moves[4][2]=")[1].split(";")[0]
    assert list(map(int, findall(r"\d+", entries))) == [i for p in moves for i in p]
    for i, g in enumerate(gs):
        rows = inequalities(g, y)
        m = [rows[r] for r in CHOICES[i]]
        d = inverse(m[:7])
        dep = (*mul(scale(-1, m[-1]), d), F(1))
        assert min(dep) > 0 and mul(dep, m) == ZERO
        cap = 0
        for u in norms:
            for sign in (-1, 1):
                target = scale(sign, u)
                a = (*mul(target, d), F(0))
                w = add(a, scale(max(-v/t for v, t in zip(a, dep)), dep))
                assert min(w) >= 0 and mul(w, m) == target
                cap = max(cap, sum(w))
        print('group', i, 'max dual weight', cap)
        assert cap <= 9
    assert 28 * 9 < 1024
    print('PASS local')


if __name__ == '__main__':
    verify()
