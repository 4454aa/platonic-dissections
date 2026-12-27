"""Exact signed-permutation matrices for Theorem AB. Python 3.10+."""
from collections import Counter
from itertools import product
import argparse
import json

# (signed one-based input indices, translation), on POINTS.
def compose(g, h):
    a, v = g
    b, w = h
    return (tuple((1 if i > 0 else -1) * b[abs(i)-1] for i in a),
            tuple(t+(1 if i > 0 else -1) * w[abs(i)-1] for i, t in zip(a, v)))


def shift(x, y, z):
    return (1, 2, 3), (x, y, z)


def cell(g, u):
    # Lower corner of image of the unit cube at u.
    return tuple(t+(u[i-1] if i > 0 else -1-u[-i-1]) for i, t in zip(*g))


def parameters(table):
    m, n = len(table), len(table[0])
    assert all(len(row) == n and set(row) <= {'0', '1'} for row in table)
    assert n
    return m, n, m*n


def generators(table):
    m, n, L = parameters(table)
    J = (1, 2, -3), (0, 0, L+1)
    K = (2, 3, 1), (0, 0, 0)
    W0, W1 = [], []
    for b, a in product(range(2*m), range(L)):
        g = shift(0, b*n, a)
        W0.extend((g, compose(g, J)))
        W1.append(g)
    for b, i, j in product(range(m), range(m), range(n)):
        g = compose(shift(i*n, b*n+j, int(table[i][j])*L), K)
        W1.extend((g, compose(g, J)))
    assert len(W0) == len(W1) == 4*m*L
    for idx in product(range(4), range(2), range(2)):
        offsets = tuple(i*d for i, d in zip(idx, (L, 2*L, 2*L)))
        for g in (W1 if idx == (1, 0, 0) else W0):
            yield compose(shift(*offsets), g)


def check(table):
    m, n, L = parameters(table)
    ops = list(generators(table))
    assert len(set(ops)) == len(ops) == 64*m*L
    assert shift(0, 0, 0) in ops and shift(3*L, 4*L-n, 3*L-1) in ops
    points = [(x, y, L*(1-int(table[x//n][y]))) for x, y in product(range(L), range(n))]
    occ = Counter(cell(g, u) for g in ops for u in points)
    assert len(occ) == (4*L)**3 and set(occ.values()) == {1}
    assert all(0 <= a < 4*L for u in occ for a in u)
    # Matrix of every input unit cell in the forced support -> output cells.
    # Independent check of full column rank mod 2.
    pivots = {}
    for u in product(range(L), range(n), range(L+1)):
        rows = set()
        for g in ops:
            p = cell(g, u)
            assert all(0 <= a < 4*L for a in p)
            rows.symmetric_difference_update({p})
        while rows:
            lo = min(rows)
            if lo not in pivots:
                pivots[lo] = rows
                break
            rows ^= pivots[lo]
        assert rows
    assert len(pivots) == L*n*(L+1)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('table', nargs='*', help='binary strings, outer index x, inner index y')
    p.add_argument('--out', help='write the motions as JSON (signed input indices, translation)')
    args = p.parse_args()
    if args.table:
        m, n, L = parameters(args.table)
        ops = list(generators(args.table))
        if args.out:
            with open(args.out, 'w', encoding='utf-8') as f:
                json.dump(dict(table=args.table, side=4*L, motions=ops), f)
        else:
            check(args.table)
        print('grid', m, n, 'side', 4*L, 'motions', len(ops))
        return
    c = 0
    for m, n in ((1, 1), (1, 2), (2, 1), (2, 2), (3, 1), (1, 3)):
        for bits in product('01', repeat=m*n):
            check([''.join(bits[n*i:n*i+n]) for i in range(m)])
            c += 1
    for table in (['100', '011'], ['11', '01', '10'], ['101', '011', '100']):
        check(table)
        c += 1
    print('matrix forcing:', c, 'tables checked, exact coverage and full column rank mod 2')


if __name__ == '__main__':
    main()
