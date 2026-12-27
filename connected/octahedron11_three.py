"""Integer verification for O11-three.md. Uses only the standard library."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import gcd


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


G = [tuple(a * b for a, b in zip(p, s))
     for p in permutations((1, 2, 3)) for s in product((1, -1), repeat=3)
     if (sum(a > b for a, b in combinations(p, 2)) + s.count(-1)) % 2 == 0]
I = (1, 2, 3)
ZERO = (0, 0, 0)


def compose(a, b):
    return tuple(a[abs(j)-1] * (1 if j > 0 else -1) for j in b)


INVERSE = {a: next(b for b in G if compose(a, b) == I) for a in G}


def conj(x, y):
    return compose(compose(x, y), INVERSE[x])


def act(g, v):
    w = [0, 0, 0]
    for j, a in zip(g, v):
        w[abs(j)-1] = a * (1 if j > 0 else -1)
    return tuple(w)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


FACES = sorted({act(g, (1, 1, 1)) for g in G})
EDGES = sorted({act(g, (1, 1, 0)) for g in G})
AXES = sorted({act(g, (1, 0, 0)) for g in G})
require((len(G), len(FACES), len(EDGES)) == (24, 8, 12), 'directions')


def matrix(dirs, h, g, d):
    """B evaluated at exp(t) = 2."""
    m = [[Fraction() for _ in dirs] for _ in dirs]
    for j, x in enumerate(dirs):
        for q in [I, h]:
            m[dirs.index(act(q, x))][j] += 1
        m[dirs.index(act(g, x))][j] += Fraction(2) ** dot(x, d)
    return m


def rank_and_positive(m):
    """Is a strictly positive solution of Mx = 1 ruled out by one row?"""
    a = [row + [Fraction(1)] for row in m]
    n = len(a)
    r = 0
    for j in range(n):
        k = next((i for i in range(r, n) if a[i][j]), None)
        if k is None:
            continue
        a[k], a[r] = a[r], a[k]
        a[r] = [x / a[r][j] for x in a[r]]
        for i in range(n):
            if i != r:
                a[i] = [x - a[i][j] * y for x, y in zip(a[i], a[r])]
        r += 1
    bad = any((not any(row[:-1]) and row[-1]) or
              (any(row[:-1]) and min(row[:-1]) >= 0 and row[-1] <= 0)
              for row in a)
    return r, not bad


H = (-3, -2, -1)
K = (-2, -3, 1)


def check_pairs():
    pairs = [(h, g) for h in G if h != I for g in G]
    good = [(h, g) for h, g in pairs
            if rank_and_positive(matrix(FACES, h, g, ZERO))[0] < 8]
    reps = Counter(min((conj(x, r), conj(x, s)) for x in G
                       for r, s in [(h, g), (INVERSE[h], compose(INVERSE[h], g))])
                   for h, g in good)
    print('pairs, singular pairs, representatives:', len(pairs), len(good), len(reps))
    require(len(pairs) == 552 and len(reps) == 5 and (H, K) in reps, 'normalisation')
    for (h, g), count in sorted(reps.items()):
        # With target axis i and source axis j, discard a common row.
        A = matrix(AXES, h, g, ZERO)
        survivors = 0
        for i, j in product(range(3), repeat=2):
            B = [[A[r][s] + (x[i] != 0) * (4 if y[j] else -2)
                  for s, y in enumerate(AXES)] for r, x in enumerate(AXES)]
            survivors += rank_and_positive(B)[0] < 6
        print('h, g, count, surviving axis pairs:', h, g, count, survivors)
        if survivors and (h, g) != (H, K):
            require(compose(compose(h, h), h) == I, 'order three')
            for d in EDGES:
                rank, possible = rank_and_positive(matrix(FACES, h, g, d))
                require(rank == 8 or not possible, ('root direction', h, g, d))


def polynomial(dirs, col=-1, values=None):
    """det B or a Cramer numerator, as a finite map exponent vector -> coefficient."""
    p = Counter()
    rows = []
    for j, x in enumerate(dirs):
        if j == col:
            rows.append([(i, ZERO) for i, y in enumerate(values) if y])
        else:
            rows.append([(dirs.index(act(g, x)), y)
                         for g, y in ((I, ZERO), (H, ZERO), (K, x))])

    def expand(j, used, s, sign):
        if j == len(rows):
            p[s] += sign
            return
        for i, v in rows[j]:
            if used & (1 << i):
                continue
            factor = -1 if bin(used >> i).count('1') % 2 else 1
            t = tuple(a + b for a, b in zip(s, v))
            expand(j + 1, used | (1 << i), t, sign * factor)

    expand(0, 0, ZERO, 1)
    return {k: v for k, v in p.items() if v}


def derivative(p, d, n):
    return sum(v * dot(x, d) ** n for x, v in p.items())


def check_faces():
    p = polynomial(FACES)
    q = polynomial(FACES, 0, [1] * 8)
    r = polynomial(FACES, 1, [1] * 8)
    # Each side has degree at most 3 in each coordinate.
    for d in product(range(4), repeat=3):
        a, b, c = d
        u = 3*a + b + c
        require(derivative(p, d, 2) == -6*(a + 3*b - c)*u, 'D2')
        require(derivative(q, d, 2) == -6*(a + b - c)*u, 'C02')
        require(derivative(r, d, 2) == 6*(a - b - c)*u, 'C12')
        require(derivative(q, d, 3) == -18*(a + b - c) *
                (2*a*a + a*b + 2*a*c + b*b + b*c), 'C03')
    for d in [(0, 1, -1), (1, -1, -2), (1, -2, -1), (1, 0, 1)]:
        rank, possible = rank_and_positive(matrix(FACES, H, K, d))
        print('face direction, rank, passes positivity:', d, rank, possible)
        require(possible == (d == (1, 0, 1)), 'positive solutions')


D = (1, 0, 1)


def axis_equations():
    det = polynomial(AXES)
    require(rank_and_positive(matrix(AXES, H, K, D))[0] == 6, 'regular point')
    require(all(derivative(det, D, n) == 0 for n in range(2)), 'order')
    c = derivative(det, D, 2)
    require(c != 0, 'order two')
    print('axis determinant second derivative:', c)
    lines = {}
    for i in range(3):
        t = [x[i] != 0 for x in AXES]
        q = [polynomial(AXES, j, t) for j in range(6)]
        require(all(derivative(p, D, 0) == 0 for p in q), 'vanishing constants')
        for j in range(3):
            w = [4 if x[j] else -2 for x in AXES]
            b = c + sum(u * derivative(p, D, 2) for u, p in zip(w, q))
            a = [2 * sum(u * x[k] * derivative(p, D, 1)
                         for x, u, p in zip(AXES, w, q)) for k in range(3)]
            g = 0
            for y in a + [b]:
                g = gcd(g, y)
            if next(y for y in a + [b] if y) < 0:
                g = -g
            line = tuple(y // g for y in a + [b])
            require(all(x % 4 == 0 for x in line[:3]) and line[3] % 2, line)
            lines[i, j] = line
    for j in range(3):
        print('input axis', j+1, [lines[i, j] for i in range(3)])


if __name__ == '__main__':
    check_pairs()
    check_faces()
    axis_equations()
