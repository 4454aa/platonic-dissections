"""Finite checks in D6.md. No floating point, no search, no external packages."""
from itertools import product
from collections import Counter

# The spatial direction (0,1,p) is recorded as e_y+p e_z.
# A pair of signed coordinate indices records its two summands.
T = {(j, s) for j in range(3) for s in range(8)}


def bitrotate(s, j):
    return ((s << j) | (s >> (3 - j))) & 7


def mul(a, b):
    # a=C^{-i}D_s, b=C^{-j}D_t, C(x,y,z)=(z,x,y)
    i, s = a
    j, t = b
    return (i + j) % 3, bitrotate(s, j) ^ t


def rotate(a, d):
    # action of a^{-1}=D_s C^i on a signed coordinate axis
    j = (abs(d) - 1 + a[0]) % 3
    return (j + 1) * (-1 if (d < 0) ^ ((a[1] >> j) & 1) else 1)


def ray(a):
    return rotate(a, 2), rotate(a, 3)


def parity(a):
    return a[1].bit_count() % 2


d = (2, 3)
e = (-2, 3)
r = (3, 1)
K = {g for g in T if not parity(g)}
J = {(j, s) for j in range(3) for s in (0, 2)}
negative = lambda v: (-v[0], -v[1])
straight = [(0, j) for j in (0, 1, 6, 7)]
row_d = [(0, 3), (0, 5), (1, 0), (1, 2)]
row_e = [(0, 1), (0, 7), (1, 0), (1, 2)]


def local_checks():
    assert len(K) == 12 and len(J) == 6
    assert {mul(a, b) for a in T for b in T} == T
    assert {mul(a, b) for a in K for b in K} == K
    assert len({ray(a) for a in T}) == 12
    for M in (straight, row_d, row_e):
        assert Counter(mul(j, a) for a in M for j in J) == Counter(T)
        for a in M:
            assert {mul(g, a) for g in K} == {g for g in T if parity(g) == parity(a)}
    assert [(ray(a), parity(a)) for a in straight] == [
        (d, 0), (d, 1), (negative(d), 0), (negative(d), 1)]
    for M, direction, sign in ((row_d, e, 0), (row_e, d, 1)):
        assert [(ray(a), parity(a)) for a in M] == [
            (direction, sign), (negative(direction), sign), (r, 0), (r, 1)]


def cross_check(k):
    # Coordinates are coefficients of d,e,r.
    shifts = {d: (1, 0, 0), e: (0, 1, 0), r: (0, 0, 1),
              negative(d): (-1, 0, 0), negative(e): (0, -1, 0)}
    P = range(-k, k + 1)
    V = {(i, j, 0) for i, j in product(P, repeat=2) if i or j}
    W = {(i, j, t) for i, j, _ in V if i * j == 0 for t in range(1, k + 1)}
    C = Counter()
    for x in V:
        i, j, _ = x
        if i * j:
            continue
        for a in row_d if i else row_e:
            for h in J:
                C[x, mul(h, a)] += 1
            for t in range(1, k + 1):
                y = tuple(u + t * v for u, v in zip(x, shifts[ray(a)]))
                for h in K:
                    C[y, mul(h, a)] += 1
    assert C == Counter(product(V | W, T))
    assert len(V | W) == 4 * k * (2 * k + 1)
    return len(C)


def lattice_checks():
    # Each ordered pair means a+b p. With axes in
    # (u,t,w) order, X=-u+pw, Y=-t+pu, Z=-w+pt.
    neg = lambda u: (-u[0], -u[1])
    mulp = lambda u: (u[1], u[0] + u[1])
    add = lambda u, v: (u[0] + v[0], u[1] + v[1])
    def xyz(v):
        return tuple(add(neg(v[i]), mulp(v[i-1])) for i in range(3))
    zero, one, p, q = (0, 0), (1, 0), (0, 1), (-1, 1)
    assert xyz((p, one, p)) == (one, p, zero)
    assert xyz((neg(p), neg(p), neg(one))) == (zero, neg(one), neg(p))
    assert xyz((p, p, p)) == (one, one, one)
    for j in range(3):
        v = tuple(one if i == j else zero for i in range(3))
        out = xyz(v)
        for i in range(3):
            assert add(mulp(out[i]), out[(i+1) % 3]) == add(
                mulp(mulp(v[i-1])), neg(v[(i+1) % 3]))
    assert mulp(q) == one
    assert mulp(mulp(one)) == add(p, one)
    # Lattice columns for the three axes and the three external steps.
    # In each coordinate plane the two steps give separate 2 and 2p.
    R = {ray(a) for a in T}
    for a, b in ((1, 2), (2, 3), (3, 1)):
        assert (a, b) in R and (-a, b) in R


if __name__ == '__main__':
    local_checks()
    lattice_checks()
    print("D6: 3 local tables and lattice identities verified.")
    print("Cross, numbers of position-label pairs verified for k=1,...,7:")
    print([cross_check(k) for k in range(1, 8)])
