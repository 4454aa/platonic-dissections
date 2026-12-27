"""Exhaust the c=2 branch in octa-seven.md. Standard library, integer arithmetic.

Run directly with Python 3.10+. A failure to eliminate ANY branch stops the
check. Heights are variables, not a bounded sample of integer vectors.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import gcd, lcm


def require(test, *context):
    if not test:
        raise ArithmeticError(context)


def patterns():
    """Positive and negative counts, starting with the common level (1,1)."""
    for row in ((2, 1, 2), (1, 2, 2), (1, 1, 3), (1, 1, 1, 2)):
        for a in product(*(range(x+1) for x in row)):
            pairs = tuple((x, n-x) for x, n in zip(a, row))
            if row in ((2, 1, 2), (1, 2, 2)) and any(x+y == 2 and x != y
                                                       for x, y in pairs):
                continue  # (4) in small-axis.md
            r = [x-y for x, y in pairs if x != y]
            if r[0] > 0 and r[-1] > 0 and r[0] % r[-1] == 0:
                yield ((1, 1), *pairs)


def residues(c):
    out = []
    for y in product(range(7), repeat=len(c)-1):
        if next((t for t in y if t), 0) != 1:
            continue
        p, q = [0]*7, [0]*7
        for (a, b), t in zip(c, (0, *y)):
            p[t] += a
            q[t] += b
        counts = [sum(p[j]*p[(j+d) % 7] - q[j]*q[(j+d) % 7]
                      for j in range(7)) for d in range(7)]
        if min(counts) == max(counts):
            out.append(y)
    return out


def subtract(a, b):
    return tuple(x-y for x, y in zip(a, b))


def times(v, m):
    return tuple(x*m for x in v)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def normalize(v):
    v = tuple(v)
    g = gcd(*v)
    return tuple(x//g for x in v) if g > 1 else v


def eliminate(a, b):
    """Positive multiple of a minus a multiple of b, killing b's pivot."""
    j = next(j for j, x in enumerate(b) if x)
    require(b[j] > 0, b)
    return tuple(x*b[j] - y*a[j] for x, y in zip(a, b))


def project(q, B):
    # Do not normalize. Every input row gets the same positive multiplier.
    for b in B:
        q = eliminate(q, b)
    return q


def extend(B, q):
    """Primitive integer representatives of the reduced echelon basis."""
    v = normalize(project(q, B))
    if next(x for x in v if x) < 0:
        v = times(v, -1)
    return tuple(sorted((v, *(normalize(eliminate(b, v)) for b in B)),
                        reverse=True))


@cache
def feasible(rows):
    """Fourier-Motzkin elimination for strict homogeneous inequalities."""
    if not rows:
        return True
    pos, neg, rest = [], [], set()
    for q in rows:
        if not any(q):
            return False
        if q[0] > 0:
            pos.append(q)
        elif q[0] < 0:
            neg.append(q)
        else:
            rest.add(q[1:])
    for y in pos:
        for x in neg:
            rest.add(normalize(eliminate(x, y)[1:]))
    return feasible(frozenset(rest))


def height_strata(c, Y, forms, single):
    """Group forms by all possible equalities on actual strictly ordered heights."""
    n = len(c)-1
    ids = [j-1 for j, (p, q) in enumerate(c) if p != q]
    strict = [tuple(int(k == j)-int(k+1 == j) for k in range(n))
              for j in range(n)]
    strict.append(tuple(int(k == ids[0])+int(k == ids[-1])-int(k == n-1)
                        for k in range(n)))
    seen = set()

    def visit(B):
        if B in seen:
            return
        seen.add(B)
        if not any(all(dot(y, b) % 7 == 0 for b in B) for y in Y):
            return
        if not feasible(frozenset(normalize(project(t, B)) for t in strict)):
            return
        groups = {}
        for t in forms:
            groups.setdefault(project(t, B), []).append(t)
        lone = next((u[0] for u in groups.values()
                     if len(u) == 1 and u[0] in single), None)
        representatives = [u[0] for u in groups.values()]
        if lone is None:
            # Check also the stratum where there are NO additional equalities.
            yield B
            extra = combinations(representatives, 2)
        else:
            extra = ((lone, t) for t in representatives if t != lone)
        if len(B) < n-1:
            for t, v in extra:
                yield from visit(extend(B, subtract(t, v)))

    yield from visit(())


def placement_labels(c):
    return [(h, e) for h, (p, q) in enumerate(c)
            for e in [1]*p+[-1]*q]


def coefficients(c, signs, eta):
    """Expand (K) in five angle variables and len(c)-1 height variables."""
    h, e = zip(*placement_labels(c))
    s = (1, 1, *signs)
    z = [tuple(int(i == j) for j in range(2, 7)) for i in range(7)]
    out = {}
    for i, j, l in product(range(2, 7), range(7), range(7)):
        if e[j] != e[l] or (j < 2 and l < 2):
            continue
        a = tuple(int(h[i] == k)+int(h[j] == k)-int(h[l] == k)
                  for k in range(1, len(c)))
        v = tuple(m+eta*s[i]*s[l]*(x-y)
                  for m, x, y in zip(z[l], z[j], z[i]))
        out.setdefault(a, Counter())[v] += e[l]*e[i]*s[j]*s[l]
    return {a: {k: i for k, i in q.items() if i}
            for a, q in out.items() if any(q.values())}


def combine(V, B):
    accum = {}
    for a, r in V.items():
        accum.setdefault(project(a, B), Counter()).update(r)
    return [{w: x for w, x in r.items() if x}
            for r in accum.values() if any(r.values())]


# z^v = zeta_30^t. B is an integer row echelon basis with phase labels.
N = 30
HALF = N//2


def reduce_angle(v, B):
    t = 0
    for i, (u, h) in sorted(B.items()):
        m = v[i]//u[i]
        if m:
            v = subtract(v, times(u, m))
            t += m*h
    return v, t % N


def insert_angle(v, t, B):
    while True:
        v, d = reduce_angle(v, B)
        t = (t-d) % N
        i = next((i for i, x in enumerate(v) if x), -1)
        if i < 0:
            return t == 0
        if v[i] < 0:
            v, t = times(v, -1), (-t) % N
        old = B.get(i)
        B[i] = (v, t)
        if old is None:
            return True
        require(0 < v[i] < old[0][i])
        v, t = old


def shorten(V, B):
    """Subtract only cycles which already sum to zero under the relations."""
    W = Counter()
    for v, c in V.items():
        w, h = reduce_angle(v, B)
        if c < 0:
            h += HALF
        W[w, h % N] += abs(c)
    for w, t in list(W):
        for step in (N//2, N//3, N//5):
            cycle = [(w, (t+i) % N) for i in range(0, N, step)]
            copies = min(W[p] for p in cycle)
            if copies:
                for p in cycle:
                    W[p] -= copies
    return list(W.elements())


def polygon(row):
    n = len(row)
    x, t = row[0]
    for idx in permutations(range(1, n)):
        yield [(subtract(v, x), (t-u+j*(N//n)) % N)
               for (v, u), j in zip(row[1:], idx)]


def decompose(row):
    n = len(row)
    if n in (2, 3, 5):
        yield from polygon(row)
    if n in (4, 5):
        for i, j in combinations(range(n), 2):
            if n == 4 and i:  # do not count 2+2 twice
                break
            for pair in polygon([row[i], row[j]]):
                for other in polygon([q for h, q in enumerate(row)
                                      if h not in (i, j)]):
                    yield pair+other


def solutions(B):
    """Solve an entire triangular lattice, as fractions of a turn."""
    require(len(B) == 5, 'unresolved positive-dimensional branch', B)

    def rec(j, V):
        if j < 0:
            yield tuple(reversed(V))
            return
        v, h = B[j]
        r = Fraction(h, N)-dot(v[j+1:], reversed(V))
        for d in range(v[j]):
            yield from rec(j-1, V+[((r+d)/v[j]) % 1])
    yield from rec(4, [])


def divide(a, b):
    """Ordinary monic division, coefficients in ascending order."""
    require(b[-1] == 1)
    r = list(a)
    q = [0]*max(0, len(r)-len(b)+1)
    for j in reversed(range(len(q))):
        m = r[j+len(b)-1]
        q[j] = m
        if m:
            for k, x in enumerate(b):
                r[j+k] -= m*x
    return q, r[:len(b)-1]


@cache
def cyclotomic(m):
    p = [-1] + [0]*(m-1) + [1]
    for d in range(1, m):
        if m % d == 0:
            p, r = divide(p, cyclotomic(d))
            require(not any(r))
    return tuple(p)


def vanishes(row, angles):
    turns = [(dot(v, angles)+Fraction(h, N)) % 1 for v, h in row]
    m = lcm(*(x.denominator for x in turns))
    p = [0]*m
    for t in turns:
        p[int(t*m)] += 1
    return not any(divide(p, cyclotomic(m))[1])


def eliminate_angles(G, B, stats):
    rows = sorted((r for V in G if (r := shorten(V, B))), key=len)
    require(rows, 'unresolved exact cancellation', B)
    if len(rows[0]) <= 5:
        for rel in decompose(rows[0]):
            U = B.copy()
            if all(insert_angle(v, t, U) for v, t in rel):
                require(U != B, 'stale branch')
                eliminate_angles(G, U, stats)
        return
    stats['triangular'] += 1
    for angles in solutions(B):
        stats['angles'] += 1
        # Check the original polynomials, independently of phase simplification.
        require(any(not vanishes(shorten(V, {}), angles) for V in G),
                'surviving angles', angles)


def cross_check(c, signs, eta, V):
    """Compare (K) with the adjugate expression at a split finite-field point."""
    p, ii = 101, 10   # ii**2 = -1 (mod p)
    inv = lambda a: pow(a, -1, p)
    z = [1, 1, 3, 13, 36, 5, 41]
    heights = [1, 17, 31, 67, 19][:len(c)]
    s = [1, 1, *signs]
    labels = placement_labels(c)

    def mat(group, star):
        value = [0]*4
        for j, (h, g) in enumerate(labels):
            if g != group:
                continue
            x = (z[j]+inv(z[j]))*inv(2) % p
            y = (z[j]-inv(z[j]))*inv(2*ii) % p
            term = (x, -s[j]*y, y, s[j]*x)
            a = inv(heights[h]) if star else heights[h]
            value = [(b+a*w) % p for b, w in zip(value, term)]
        return tuple(value)

    def apply(A, v):
        a, b, c, d = A
        x, y = v
        return (a*x+b*y) % p, (c*x+d*y) % p

    a, b, d, e = subtract(mat(1, False), mat(-1, False))
    L = (eta*e, -eta*b, -d, a)
    def term(g):
        return apply(mat(g, True), apply(L, apply(mat(g, False), (0, 1))))

    x, y = subtract(term(1), term(-1))
    rhs = (x*inv(ii)+y) % p

    def monomial(v, values):
        result = 1
        for exponent, val in zip(v, values):
            result = result*pow(val, exponent, p) % p
        return result
    lhs = sum(monomial(v, heights[1:]) * sum(k*monomial(w, z[2:])
              for w, k in row.items()) for v, row in V.items()) % p
    require(lhs == rhs, c, signs, eta, lhs, rhs)


def check(c):
    Y = residues(c)
    stats = Counter(residues=len(Y))
    if not Y:
        return stats
    allV = []
    for eta in (1, -1):
        for signs in product((1, -1), repeat=5):
            V = coefficients(c, signs, eta)
            cross_check(c, signs, eta, V)
            allV.append(V)
    forms = sorted(set.union(*(set(w) for w in allV)))
    single = set.intersection(*({x for x, r in w.items()
                                 if sum(map(abs, r.values())) == 1}
                                for w in allV))
    stats['forms'] = len(forms)
    stats['single'] = len(single)
    for B in height_strata(c, Y, forms, single):
        stats['strata'] += 1
        stats['higher'] += int(len(B) < len(c)-2)
        for V in allV:
            G = combine(V, B)
            if any(2*max(map(abs, r.values())) > sum(map(abs, r.values()))
                   for r in G):
                continue
            stats['triangle'] += 1
            eliminate_angles(G, {}, stats)
    return stats


if __name__ == '__main__':
    print('Positive and negative level counts with nonzero heights')
    tables = []
    for c in patterns():
        stats = check(c)
        print(c[1:], dict(stats), flush=True)
        tables.append(tuple(stats[s] for s in ('residues', 'forms', 'single',
                      'strata', 'higher', 'triangle', 'triangular', 'angles')))
    require(tables == [
        (8, 25, 3, 6, 0, 320, 0, 0), (8, 25, 3, 5, 1, 230, 8, 256),
        (0,)*8, (0,)*8,
        (32, 46, 20, 4, 0, 170, 0, 0), (26, 51, 18, 6, 0, 242, 0, 0)
    ], 'audit totals', tables)
    print('No surviving stratum or angle assignment.')
