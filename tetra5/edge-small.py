"""Integer polynomial and S4 checks for a fifth apex on an edge.
Python 3 standard library only. See edge.md for the geometric reductions.
Permutation convention: input index -> output index.
"""
from itertools import permutations, product, combinations
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions are required.")


class Poly:
    """Bivariate polynomial with integer coefficients."""
    def __init__(self, value=0):
        self.p = (value if isinstance(value, dict) else {(0, 0): value})

    def __add__(self, other):
        if not isinstance(other, Poly):
            other = Poly(other)
        z = self.p.copy()
        for key, a in other.p.items():
            z[key] = z.get(key, 0) + a
        return Poly(z)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.p.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if not isinstance(other, Poly):
            other = Poly(other)
        z = {}
        for (i, j), a in self.p.items():
            for (k, l), b in other.p.items():
                z[i+k, j+l] = z.get((i+k, j+l), 0) + a*b
        return Poly(z)

    __rmul__ = __mul__

    def negative(self):
        return max(self.p.values()) <= 0 and min(self.p.values()) < 0


X, Y = Poly({(1, 0): 1}), Poly({(0, 1): 1})
S = list(permutations(range(4)))
I = S[0]
indices = {p: i for i, p in enumerate(S)}
full = 2**24 - 1
E = [p for p in S if p[2] < p[3]]
edge = [E.index(p[:2] + tuple(sorted(p[2:]))) for p in S]
eta = (2, 0, 3, 1)
P1 = (I, (1, 3, 0, 2), (2, 0, 1, 3), (3, 1, 2, 0))
P2 = (I, (1, 3, 0, 2), eta, (3, 1, 2, 0))
a0, a1, a2, a3 = [tuple(int(i == j) for i in I) for j in I]


def add(*vectors):
    return tuple(map(sum, zip(*vectors)))


def mul(k, vector):
    return tuple(k*v for v in vector)


def sub(a, b):
    return add(a, mul(-1, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def perm(p, a):
    return tuple(a[p.index(i)] for i in I)


def bits(m):
    while m:
        w = m & -m
        yield w.bit_length() - 1
        m -= w


def packings(P):
    """Exactly the packings with identity assigned to the fifth copy."""
    im = [sum(1 << indices[tuple(p[i] for i in h)] for p in P) for h in S]

    def walk(k, u, v):
        yield u, v
        for j in range(k, 24):
            if not (1 & im[j]) and v & im[j] == im[j]:
                yield from walk(j+1, u | (1 << j), v ^ im[j])

    return walk(0, 0, full)


def conflict():
    b = (1+X, X, 0, 0)
    v = [sub(perm(p, b), b) for p in E]
    bad = set()
    for i, j in combinations(range(1, 12), 2):
        a, c = v[i], v[j]
        d = dot(a, c)
        if d.negative() or (4*d*d - dot(a, a)*dot(c, c)).negative():
            bad.add((i, j))
    return bad


def signatures():
    count = count2 = 0
    first = Counter()
    last = Counter()
    bad = conflict()
    allowed = sum(1 << k for k, i in enumerate(edge) if i in {0, 1, 2, 3, 6, 9})
    for tail in product(*[[p for p in S if p[0] == i] for i in (1, 2, 3)]):
        P = (I,) + tail
        for u, v in packings(P):
            count += 1
            if u & ~allowed:
                continue
            d = {edge[i] for i in bits(v)} - {0}
            if 3 in d or any(i in d and j in d for i, j in bad):
                continue
            count2 += 1
            f = d & {1, 4, 6, 7}
            g = d & {2, 5, 9, 10}
            assert f or g
            if f and g:
                assert ({4, 5} <= d or {4, 10} <= d or {5, 7} <= d)
                continue
            if g:
                continue  # exchange 2 and 3
            if 1 in d:
                assert len(f) >= 2
                continue
            if {4, 11} <= d:
                continue
            assert 6 in d and d in ({4, 6, 8}, {6, 7, 11}, {6, 8, 11})
            q = {edge[i] for i in bits(u)}
            first[tuple(sorted(d))] += 1
            if len(q & {3, 6, 9}) > 1:
                continue
            assert 3 in q and 11 in d
            if P == P1:
                assert d == {6, 7, 11} and (v & (1 << indices[(0, 1, 3, 2)]))
            else:
                assert P == P2 and d == {6, 8, 11} and v & (1 << indices[eta])
            last[P] += 1
    print("markers", count, "after initial exclusions", count2)
    print("one-sided cases", sorted(first.items()))
    print("final markers", last[P1], last[P2])
    assert count == 122736 and (last[P1], last[P2]) == (1, 2)


def rays(u, v):
    """Parameters u/v and common positive denominator L."""
    L = v*v + 3*u*u
    C = v*v - 2*u*v - 3*u*u
    S1 = 4*u*v
    c = -2*u*(v+u)
    e = 2*u*(v-u)
    d1, d2, d3 = [sub(w, a0) for w in (a1, a2, a3)]
    r1 = add(mul(C, d1), mul(S1, d2))
    r2 = add(mul(-S1, d1), mul(C+S1, d2))
    r3 = add(mul(L, d3), mul(c, d1), mul(e, d2))
    return L, C, c, e, r1, r2, r3


def dual(R, i):
    return sub(mul(4, R[i]), add(*R))


def check_tangent():
    L, _, _, _, f, r, _ = rays(X, 3+3*X)
    m = (-1, -1, -1, 3)
    v, u = 1+Y, Y
    p, w, q = v*v, v*u, u*u
    R = [mul(3, add(mul(p-2*q, f), mul(2*q, r), mul(w*L, m))),
         mul(3*(p+2*q), r),
         add(mul(p-8*w-2*q, f), mul(p+4*w+4*q, r), mul((p+w-2*q)*L, m))]
    z = 2*dot(dual(R, 0), perm(eta, R[0])) + 3*dot(dual(R, 2), perm(eta, R[2]))
    assert z.negative() and z.p[1, 0] < 0
    print("tangent polynomial", sum(a < 0 for a in z.p.values()), "negative coefficients")


def check_facet():
    L, C, c, e, r1, r2, r3 = rays(X, 16+16*X)
    for R in ([r3, r1, r2], [r3, r2, r1]):
        Q, D = [], []
        for u, v in [(-c, L), (e, C)]:
            B = mul(2*L, add(mul(v, a0), mul(u, a1)))
            A = mul(2*L*(v+u), a0)
            y = add(B, mul(u, r2))
            q, d = [], []
            for h in S:
                z = perm(h, y)
                q.append(add(mul(L, B), *(mul(z[j+1], R[j]) for j in range(3))))
                d.append(add(mul(4*L, A),
                             *(mul(dot(dual(R, j), sub(z, B)), sub(a, a0))
                               for j, a in enumerate((a1, a2, a3)))))
            Q.append(q)
            D.append(d)

        def possible(table):
            return sum(1 << k for k in range(24)
                       if not any(all(row[k][j].negative() for row in table) for j in I))

        q, d = possible(Q), possible(D)
        survivors = [(u, v) for u, v in packings(P2) if not (u & ~q or v & ~d)]
        print("facet masks", q, d, "survivors", len(survivors))
        assert not survivors


if __name__ == "__main__":
    signatures()
    check_tangent()
    check_facet()
    print("PASS")
