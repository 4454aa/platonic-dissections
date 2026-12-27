"""Exact T7 test for two preimages of the corners in icosahedral orientations.

Standard Python 3.10+.  All quadratic-field coefficients below are pairs
(a,b) = a + b sqrt(5), with integer a,b.  The cone calculation uses rays
and homogeneous coordinates, so only positive scaling is needed.
"""
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd


def require(condition, label):
    if not condition:
        raise ValueError(label)


Z = (0, 0)
E = (1, 0)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def sub(x, y):
    return x[0] - y[0], x[1] - y[1]


def mul(x, y):
    a, b = x
    c, d = y
    return a*c + 5*b*d, a*d + b*c


def scale(x, k):
    return k*x[0], k*x[1]


def sign(x):
    a, b = x
    if b >= 0:
        return 1 if a >= 0 and (a or b) or 5*b*b > a*a else (-1 if a else 0)
    return 1 if a > 0 and a*a > 5*b*b else -1


def dot(x, y):
    u = v = 0
    for (a, b), (c, d) in zip(x, y):
        if (a or b) and (c or d):
            u += a*c + 5*b*d
            v += a*d + b*c
    return u, v


def plus(u, v):
    return tuple(map(add, u, v))


def minus(u, v):
    return tuple(map(sub, u, v))


def times(u, k):
    return tuple(scale(x, k) for x in u)


def by(u, a):
    return tuple(mul(x, a) for x in u)


def transpose(M):
    return tuple(zip(*M))


def mm(M, N):
    cols = transpose(N)
    return tuple(tuple(dot(r, c) for c in cols) for r in M)


def diagonal(n):
    return tuple(tuple((int(i == j), 0) for j in range(n)) for i in range(n))


def normalize(v):
    x, y = next(z for z in v if z != Z)
    w = by(v, (x, -y))
    d = gcd(*(i for pair in w for i in pair))
    if sign((x, -y)) < 0:
        d = -d
    return tuple((a//d, b//d) for a, b in w)


def comp(p, q):
    return tuple(p[j] for j in q)


def inv(p):
    return tuple(p.index(i) for i in range(5))


I = tuple(range(5))
J = tuple(range(4))
EDGES = tuple(combinations(J, 2))
G = tuple(p for p in permutations(I) if sum(i > j for i, j in combinations(p, 2)) % 2 == 0)
A = tuple(p for p in G if p[4] == 4)
H = tuple(p for p in A if p[0] == 0)
RHO = (1, 0, 2, 4, 3)
ANTI = (4, 1, 3, 2, 0)


def permmat(p):
    return tuple(tuple((4*int(p[j] == i)-1, 0) for j in J) for i in J)


def compose(M, N):
    P = mm(M, N)
    require(all(a % 4 == b % 4 == 0 for row in P for a, b in row), 'group denominators')
    return tuple(tuple((a//4, b//4) for a, b in row) for row in P)


def matrices():
    # Matrices are 4 times the action on the coordinate-sum-zero space.
    R = (((0, -1), (-1, 0), (0, 1), E),
         ((-1, 0), (0, 1), (0, -1), E),
         ((0, 1), (0, -1), (-1, 0), E),
         (E, E, E, (-3, 0)))
    M = {h: permmat(h) for h in A}
    for a in A:
        for b in A:
            g = comp(a, comp(RHO, b))
            matrix = compose(M[a], compose(R, M[b]))
            require(M.setdefault(g, matrix) == matrix, 'well-defined group action')
    require(len(set(M.values())) == len(M) == 60, 'distinct group elements')
    for g in G:
        require(M[inv(g)] == transpose(M[g]), 'orthogonality')
        for h in (RHO, *A):
            require(M[comp(g, h)] == compose(M[g], M[h]), 'group action')
    representatives = {min(comp(a, comp(r, b)) for a in H for b in H)
                       for r in G if r not in A and sign(add(M[r][0][0], E)) < 0}
    require(representatives == {RHO, ANTI}, 'two corners, possible directions')
    require(M[ANTI] == (((-3, 0), E, E, E), (E, (-1, 0), (0, -1), (0, 1)),
                        (E, (0, -1), (0, 1), (-1, 0)),
                        (E, (0, 1), (-1, 0), (0, -1))), 'antipodal case')
    # In every external orientation precisely one row has its unique
    # minimum at the chosen source apex (column zero).
    for g in set(G) - set(A):
        rows = [i for i in J if all(sign(sub(M[g][i][k], M[g][i][0])) > 0
                                     for k in (1, 2, 3))]
        require(len(rows) == 1, 'preferred row')
    return M


M = matrices()


def cut(cone, form, equality=False):
    # The cone stores all extreme rays together with the bitmask of their
    # tight constraints.  Two different extreme rays are adjacent iff no
    # third ray has every one of their common tight constraints.
    bit, rays = cone
    pos, neg = [], []
    new = {}
    for v, mask in rays.items():
        a = dot(form, v)
        t = sign(a)
        if not t:
            new[v] = mask | bit
        else:
            (pos if t > 0 else neg).append((v, mask, a))
    if not equality:
        if not neg:
            return cone
        for v, z, _ in pos:
            new[v] = z
    if pos and neg:
        masks = tuple(rays.values())
        for u, z, a in pos:
            for v, w, b in neg:
                common = z & w
                if common.bit_count() < len(u) - 2:
                    continue
                if any(m != z and m != w and (m & common) == common for m in masks):
                    continue
                r = normalize(minus(by(v, a), by(u, b)))
                require(r not in new, 'duplicate crossing')
                new[r] = common | bit
    return bit << 1, new


def orthant(n):
    return 1 << n, {v: (1 << n)-1-(1 << i) for i, v in enumerate(diagonal(n))}


def possible(cone, positive):
    return bool(cone[1]) and all(any(sign(dot(form, v)) > 0 for v in cone[1])
                                 for form in positive)


def clip(cone, forms, positive=(), equality=False):
    for form in forms:
        cone = cut(cone, form, equality)
        if not cone[1]:
            return None
    return cone if possible(cone, positive) else None



# Each tuple lists (row, a, b), meaning a positive multiple a+b*sqrt(5)
# of a row of (X,Y,X',Y',W,Z) in that order, all coordinates scaled by 16.
# Only necessary consequences are used; the coefficients of X_1..X_3
# and of the extra point on the target edge must cancel exactly.
CAPS = {
    RHO: {
        (0, 1, 4, 2, 3): (
            ((7, 1, 0), (11, 1, 0)),
            ((2, 3, -1), (7, -2, 2), (14, 2, 0), (21, 5, -1)),
            ((2, 1, 0), (14, 1, 0), (16, 1, 0), (21, 1, 0)),
            ((2, 2, 0), (11, -2, 2), (14, 3, -1), (16, 5, -1)),
            ((7, 4, 0), (14, 2, 0), (18, -1, 1), (21, 0, 2), (23, -1, 1)),
            ((2, 2, 0), (11, 4, 0), (16, 0, 2), (18, -1, 1), (23, -1, 1)),
            ((16, 1, 0), (18, 1, 0), (21, 1, 0), (23, 1, 0))),
        (0, 4, 1, 3, 2): (
            ((2, 1, 1), (15, -1, 1), (16, 4, 0), (22, 2, 0)),
            ((16, 1, 0), (17, 1, 0), (22, 1, 0), (23, 1, 0))),
        (4, 0, 1, 2, 3): (
            ((3, 5, -1), (14, 5, 1), (18, 0, 2), (20, 0, 4)),
            ((18, 1, 0), (19, 1, 0), (20, 1, 0), (21, 1, 0))),
    },
    ANTI: {
        (0, 1, 3, 4, 2): (((1, -1, 1), (15, -1, 1), (16, 2, 0), (22, 2, 0)),),
        (0, 1, 4, 2, 3): (((3, -1, 1), (13, -1, 1), (16, 2, 0), (23, 2, 0)),),
        (0, 4, 1, 3, 2): (((2, -1, 1), (14, -1, 1), (16, 2, 0), (22, 2, 0)),),
    },
}


def preferred(g):
    return next(i for i in J if all(sign(sub(M[g][i][k], M[g][i][0])) > 0
                                   for k in (1, 2, 3)))


def sumrows(rows):
    it = iter(rows)
    acc = next(it)
    for row in it:
        acc = plus(acc, row)
    return acc


def affine_point(t, x):
    return (minus(t, sumrows(x)), *x)


def other_caps(r, s):
    i, j = preferred(s), preferred(comp(s, inv(r)))
    require(i != j, 'distinct mandatory endpoints')
    # Temporary coordinates are (1,b1,b2,b3,length,x1,x2,x3,t).
    T, b1, b2, b3, length, x1, x2, x3, t = diagonal(9)
    zero = times(T, 0)
    A0 = (T, zero, zero, zero)
    B = affine_point(T, (b1, b2, b3))
    X = affine_point(T, (x1, x2, x3))
    Y = tuple(plus(times(v, 4), w) for v, w in zip(A0, mm(M[r], tuple(map(minus, X, B)))))
    # D represents 4 S^t (e_i-e_j).
    D = minus(M[s][i], M[s][j])
    RD = tuple(dot(row, D) for row in M[r])
    target = tuple(t if k == i else minus(T, t) if k == j else zero for k in J)
    forms = [times(v, 16) for v in X] + [times(v, 4) for v in Y]
    forms.extend(plus(times(v, 16), times(by(length, d), 4)) for v, d in zip(X, D))
    forms.extend(plus(times(v, 4), by(length, d)) for v, d in zip(Y, RD))
    for apex in (A0, B):
        disp = mm(M[s], tuple(map(minus, apex, X)))
        forms.extend(plus(times(v, 16), times(w, 4)) for v, w in zip(target, disp))
    out = []
    for recipe in CAPS[r][s]:
        require(all(sign((a, b)) > 0 for _, a, b in recipe), 'nonnegative certificate')
        v = sumrows(by(forms[k], (a, b)) for k, a, b in recipe)
        require(all(z == Z for z in v[5:]), 'eliminated coordinates')
        out.append(normalize(v[:5]))
    return tuple(out)


# Coordinates of the cone are t, b1, b2, b3, L_A1, L_A2, L_A3, L_B1, L_B2, L_B3.
T, b1, b2, b3, *L = diagonal(10)
B = affine_point(T, (b1, b2, b3))
ZERO = times(T, 0)
APEX = (T, ZERO, ZERO, ZERO)


class Model:
    def __init__(self, r):
        self.r = r
        self.R = M[r]
        self.C4 = tuple(minus(times(v, 4), w) for v, w in
                        zip(APEX, mm(self.R, tuple(map(minus, B, APEX)))))
        self.forms = [B[0], *self.C4]
        for a in range(6):
            k = a % 3 + 1
            if a < 3:
                rot, p = self.R, self.C4
            else:
                rot, p = transpose(self.R), tuple(times(y, 4) for y in B)
            for row, coord in zip(rot, p):
                delta = sub(row[k], row[0])
                if sign(delta) < 0:
                    self.forms.append(plus(coord, by(L[a], delta)))
        others = {min(comp(h, s) for h in A) for s in G
                  if s not in A and comp(s, inv(r)) not in A}
        require(others == CAPS[r].keys(), 'three remaining orientation classes')
        self.caps = [other_caps(r, s) for s in sorted(others)]

    @lru_cache(None)
    def initial(self, clean, rest, shared):
        cone = clip(orthant(10), clean, equality=True)
        if cone:
            cone = clip(cone, (*rest, *self.forms), [T, *(L[:3] if shared else L)])
        return cone

    def positions(self, n, shared):
        endpoint_choices = [tuple(p for p in A if p[0] == i) for i in range(3 if shared else 4)]
        for P in product(*endpoint_choices):
            gaps = []
            for i, j in EDGES:
                at_i = L[(3 if i >= n else 0)+P[i].index(j)-1]
                if shared and j == 3:
                    at_j = sumrows(L[3:])
                else:
                    at_j = L[(3 if j >= n else 0)+P[j].index(i)-1]
                gaps.append(minus(T, plus(at_i, at_j)))
            yield P, gaps

    def preliminary(self, n, shared=False):
        counts = [0, 0]
        for P, gaps in self.positions(n, shared):
            for chosen in combinations(range(6), 5 if shared else 3):
                counts[0] += 1
                rest = tuple(k for k in range(6) if k not in chosen)
                cone = self.initial(tuple(sorted(gaps[i] for i in chosen)),
                                    tuple(sorted(gaps[i] for i in rest)), shared)
                if not cone:
                    continue
                counts[1] += 1
                if shared:
                    cycle = (1, 2, 0, 3, 4)
                    require({comp(cycle, p) for p in P} == set(P), 'shared residual symmetry')
                else:
                    for k in rest:
                        require(not clip(cone, [gaps[k]], [T, *L], True), 'four clean edges')
                    yield P, gaps, rest, cone
        print(''.join(map(str, self.r)), 'shared' if shared else str(n)+'+'+str(4-n),
              'edge configurations', counts, flush=True)


    def extensions(self, cone, gaps, rest, chosen=(), strict=(T, *L)):
        if not rest:
            require(all(j < 6 for j in chosen), 'extra orientation outside both families')
            yield chosen
            return
        row = gaps[rest[0]]
        for j in range(6):
            d = B[0] if j < 3 else self.C4[0]
            node = clip(cone, (minus(row, L[j]),), (*strict, d), equality=True)
            if node:
                yield from self.extensions(node, gaps, rest[1:], chosen+(j,), (*strict, d))
        for k, caps in enumerate(self.caps):
            forms = [plus((*f[:4], *(Z,)*6), by(row, f[4])) for f in caps]
            node = clip(cone, forms, strict)
            if node:
                yield from self.extensions(node, gaps, rest[1:], chosen+(6+k,), strict)

    def run(self):
        require(not list(self.preliminary(3, True)), 'shared branch')
        for n in (3, 2):
            counts = [0, 0, 0, 0]
            for P, gaps, rest, cone in self.preliminary(n):
                main = tuple(p if i < n else comp(p, self.r) for i, p in enumerate(P))
                for labels in self.extensions(cone, gaps, rest):
                    counts[0] += 1
                    options = [tuple(h for h in A if {h[0], h[j % 3+1]} == set(EDGES[k]))
                               for k, j in zip(rest, labels)]
                    require(all(len(o) == 2 for o in options), 'endpoint choices')
                    for extra in product(*options):
                        counts[1] += 1
                        parts = main+tuple(p if j < 3 else comp(p, self.r)
                                           for p, j in zip(extra, labels))
                        r, s = rank_pair(tuple(sorted(parts)))
                        if r == 60:
                            continue
                        counts[2] += 1
                        if r != s:
                            continue
                        counts[3] += 1
                        self.final(n, P, rest, labels, extra)
            print(' ' * 5, 'aligned labels, full directions, singular, compatible', counts)

    def final(self, n, P, rest, labels, extra):
        require(self.r == RHO and n == 3 and rest == (2, 4, 5), 'last edge pattern')
        cycle = (1, 2, 0, 3, 4)
        C = (I, cycle, inv(cycle))
        require(P[:3] == C, 'last triple')
        h = next(h for h in C if h[P[3][1]] == 0)
        require(comp(h, P[3]) == (3, 0, 2, 1, 4), 'last B placement')
        normalized = {h[EDGES[k][0]]: (j, comp(h, p)) for k, j, p in zip(rest, labels, extra)}
        require(normalized == {0: (2, (3, 2, 1, 0, 4)),
                               1: (3, (3, 1, 0, 2, 4)),
                               2: (3, (2, 3, 0, 1, 4))}, 'last three extra placements')


@lru_cache(None)
def rank_pair(parts):
    # Exact integer row elimination on [M_0 | C].  A row g lies in the
    # right coset A r indexed by g^{-1}(4) = r^{-1}(4).
    rows = [[0]*65 for _ in G]
    for j, h in enumerate(G):
        for p in parts:
            rows[G.index(comp(p, h))][j] += 1
        rows[j][60+h.index(4)] = 1
    r = 0
    for i in range(65):
        if i == 60:
            first = r
        p = next((p for p in range(r, 60) if rows[p][i]), None)
        if p is None:
            continue
        rows[p], rows[r] = rows[r], rows[p]
        a = rows[r][i]
        for p in range(r+1, 60):
            b = rows[p][i]
            if b:
                v = [a*x-b*y for x, y in zip(rows[p], rows[r])]
                d = gcd(*v)
                rows[p] = [x//d for x in v] if d else v
        r += 1
    return first, r


if __name__ == '__main__':
    for r in (RHO, ANTI):
        Model(r).run()
    print('PASS')
