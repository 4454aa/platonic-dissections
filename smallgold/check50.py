"""Finite checks for D50.md. Python 3.10+ and the adjacent golden directory."""
from __future__ import annotations

import sys
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "golden"))
from check_bars import det, flat
from verify import D, Z, zero, one, p, q, dot, cross, sub, cyc, plus, neg, d as root
from check42 import F, Q, p as P, q as QP

DD = sorted(D, key=flat)
idx = {u: i for i, u in enumerate(DD)}
E = tuple(range(20))
base = (one,) * 3
basis = [DD[i] for i in [1, 13, 9, 0, 2, 4]]
J_IDS = (6, 11, 16, 21, 26, 31, 40, 47, 54, 58)
WORDS = ("01122001021021", "01100202201202")


def perm(f):
    return tuple(idx[f(u)] for u in DD)


def mul(g, h):
    return tuple(g[i] for i in h)


def products(A, B):
    return {mul(a, b) for a in A for b in B}


def group(*gens):
    todo, seen = [E], {E}
    while todo:
        a = todo.pop()
        for h in gens:
            b = mul(h, a)
            if b not in seen:
                todo.append(b)
                seen.add(b)
    return seen


def axis_turn(i):
    return perm(lambda u: tuple(x if j == i else -x for j, x in enumerate(u)))


def half_turn(n):
    assert dot(n, n) == Z(4)
    return perm(lambda u: sub(tuple((x * dot(u, n)).half() for x in n), u))


L = [axis_turn(i) for i in range(3)]
W = [half_turn(cyc(root, i)) for i in range(3)]
C = group(perm(cyc))
H = group(perm(cyc), W[1])
G = group(*W, *L)
J = {sorted(G)[i] for i in J_IDS}
T = {min(products([g], H)) for g in G}
K = products(T, [E, W[1]])


def direction(g):
    return DD[g.index(idx[base])]


def labels():
    assert len(G) == 60 and len(C) == 3 and len(H) == 6
    assert C <= H <= G
    assert C == {g for g in G if direction(g) == base}
    assert H == {g for g in G if direction(g) in (base, neg(base))}
    assert all(w in H and direction(w) == neg(base) for w in W)
    assert {direction(g) for g in G} == D
    assert len(J) == 10 and len(K) == 20
    assert products(J, H) == products(K, C) == G
    assert products(J, [L[0]]) == J and products(K, [W[1]]) == K
    for j in [1, 2]:
        S = (C - {E}) | {L[j]} | products(C, [L[0]])
        assert len(S) == 6 and products(J, S) == G
    print("D50: all rotation factorizations verified.")


rows = [flat(v) for v in basis]
DEN = det(rows)
assert DEN == 8


def coord(v):
    nums = [det(rows[:i]+[flat(v)]+rows[i+1:]) for i in range(6)]
    assert all(y % DEN == 0 for y in nums)
    return tuple(y // DEN for y in nums)


S = {u: coord(u) for u in D}
O = (0,) * 6


def step(z, g, i=1):
    return plus(z, tuple(i * x for x in S[direction(g)]))


def check_positions(tiles, atoms):
    assert len(set(tiles)) == len(tiles) and len(set(atoms)) == len(atoms)
    # Directly expand all 50 positions, one label per orbit point.
    count = defaultdict(Counter)
    for z, g in atoms:
        count[z].update(mul(h, g) for h in J)
        for i in (1, 2):
            count[step(z, g, i)].update(mul(h, g) for h in K)
    assert count == {u: Counter(G) for u in tiles}


def bar(g):
    cells = [step(O, g, k) for k in range(-2, 3)]
    check_positions(cells, [(O, h) for h in products(H, [g])])
    return cells


def ring(word):
    h = W[0]
    z, cells, atoms = O, [], []
    for j, digit in enumerate(map(int, word)):
        e = int(word[j-1])
        tags = (C - {E}) | {L[e]}
        tail = W[1] if e == 0 else L[0]
        tags |= products(C, [tail])
        assert len(tags) == 6
        atoms.extend((z, g) for g in products(tags, [h]))
        cells.extend((z, step(z, h), step(z, h, 2),
                      step(z, mul(tail, h)), step(z, mul(tail, h), 2)))
        z = step(z, h, 3)
        h = mul(L[digit], mul(W[1], h))
    assert h == W[0] and z == O and len(cells) == 70
    check_positions(cells, atoms)
    assert len({u[:2]+u[3:] for u in cells}) == len(cells)
    return cells


def characters():
    for g in G:
        if direction(g) not in (basis[2], neg(basis[2])):
            assert len({u[:2]+u[3:] for u in bar(g)}) == 5
        else:
            bar(g)
    rings = [ring(w) for w in WORDS]
    print("D50: full coverage and Z-line separation of both 70-point rings verified.")
    left = Counter()

    def val(a, v):
        return sum(x * y for x, y in zip(a, v)) % 5

    for c in product(range(1, 5), repeat=5):
        a = c[:2]+(1,)+c[2:]
        if any(not val(a, s) for s in S.values()):
            continue
        left[0] += 1
        for k, cells in enumerate(rings, 1):
            if Counter(val(a, v) for v in cells) != {i: 14 for i in range(5)}:
                break
            left[k] += 1
    assert (left[0], left[1], left[2]) == (454, 6, 0)
    print("D50: remaining projective characters after bars and both rings:", [left[i] for i in range(3)])


def chamber():
    r = q*q*q
    assert dot(basis[0], cross(basis[1], basis[2])) != zero
    forms = [(one,zero,zero),(zero,one,zero),(-p,-p*p,one),(one,zero,p)]
    rows = [[dot(f, v) for v in basis[:3]] for f in forms]
    assert rows == [
        [-one, p, zero], [-one, zero, q], [Z(2)*p*p, -Z(2)*p, zero],
        [r*p*p, r*p*p, p*p]
    ]
    aux = tuple(q*a+b-q*c for a,b,c in zip(*basis[:3]))
    assert aux == (one, -one, -one) and aux in D
    R = QP*QP*QP
    lam = 5-1/R
    assert 4 < 1/R < 5 and lam == 2*QP*QP
    assert R < F(".237") and 5*(1-4*R) > F(".278")
    assert QP/4 < F(".155") and lam/6 < F(".128") and 1/P == QP
    assert P/(2+R) > F(".72")
    assert R*(1+QP) == QP*QP
    assert (5*(1+QP)-P) == 4*P == 6 + lam*QP
    # At t=B/2, z=q² t: the slope and plateau of the added wall remain
    # uniformly to the left of the fixed starting line.
    assert F("-4.5")/(4*P) < -QP/2 - F(".35")
    assert (F("-4.5")+lam*QP*QP/2)/6 < -QP/2-F(".35")
    assert 1 - R*P == QP
    print("D50: chamber, auxiliary direction, opening and corner constants verified.")


def release_examples():
    """Small independent examples of (5)--(6), using exact field arithmetic."""
    from math import floor
    def fl(x):
        # Rational seed within one unit in the range below, then exact sign checks.
        y = F(x)
        k = floor(y.a + y.b * Q(1618034, 1000000))
        if y < k:
            k -= 1
        elif y >= k+1:
            k += 1
        assert k <= y < k+1
        return k

    R = QP*QP*QP
    n = 0
    for alpha, beta, tau in product((Q(1,7), Q(5,6)), repeat=3):
        M = 16
        b = {i: -fl(P*(i+alpha)+tau) for i in range(-20, 25)}
        d = {j: -fl(-(j+beta)/R-alpha+tau) for j in range(-35, 50)}
        j0 = {i: max(j for j, v in d.items() if i+v <= b[i]) for i in b}
        assert all(d[j+1] - d[j] in (4, 5) for j in range(-35,49))
        F0 = {}
        for i in b:
            for j in d:
                start = max(b[i], i+d[j])
                count = max(0, M+i-max(j,j0[i]))
                v = (b[i] + 5*(M+i-j0[i]) if j <= j0[i]
                     else 5*M + 6*i + d[j] - 5*j)
                assert start + 5*count == max(start, v)
                if (i-1,j) in F0:
                    assert v >= F0[i-1,j]+2
                if (i,j-1) in F0:
                    assert v <= F0[i,j-1]
                F0[i,j] = v
                n += 1
    print(f"D50: {n} exact opening formula examples passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Do not use -O")
    labels()
    characters()
    chamber()
    release_examples()
