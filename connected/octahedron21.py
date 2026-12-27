"""Finite checks for O21-obstruction.md. Standard library, integer arithmetic."""
from itertools import combinations, permutations, product
from collections import Counter
from math import comb

# g[i] gives the signed image of the (i+1)-st positive coordinate axis.
G = [tuple(x * y for x, y in zip(p, s))
     for p in permutations((1, 2, 3)) for s in product((1, -1), repeat=3)]
N = len(G)
ALL = (1 << N) - 1


def require(ok, info):
    if not ok:
        raise ArithmeticError(info)


def compose(a, b):
    return G.index(tuple(a[j - 1] if j > 0 else -a[-j - 1] for j in b))


def sign(a):
    return (-1) ** (sum(abs(x) > abs(y) for x, y in combinations(a, 2)) +
                    sum(x < 0 for x in a))


M = [[compose(a, b) for b in G] for a in G]
INV = [row.index(0) for row in M]
S = [sign(a) for a in G]
PROPER = {g for g in range(N) if S[g] == 1}
OTHER = set(range(N)) - PROPER
MIRROR = {g for g in OTHER if M[g][g] == 0 and G[g] != (-1, -2, -3)}
require(N == 48 and len(PROPER) == 24 and len(MIRROR) == 9, 'group size')


def compatible(k):
    """All negative elements that can be paired with these positive ones."""
    return OTHER - {M[a][r] for a in k for r in MIRROR}


def choices(t):
    """Positive part of a template, with identity included."""
    for tail in combinations(sorted(PROPER - {0}), t - 1):
        yield (0,) + tail


def mask(values):
    return sum(1 << g for g in values)


def right(a, g):
    return frozenset(M[i][g] for i in a)


def tiles_group(a):
    """Four right translates have disjoint union G. Fix one of them to a."""
    shifts = {mask(right(a, g)) for g in range(N)}
    x = mask(a)
    for y, z in combinations([v for v in shifts if not v & x], 2):
        if not y & z and ALL ^ (x | y | z) in shifts:
            return True
    return False


def mixed_rows(f, e):
    """Four disjoint translates of f include f itself after normalisation."""
    shifts = [mask(right(f, g)) for g in range(N)]

    def go(selected, used, start):
        if len(selected) == 4:
            a = frozenset(i for i in range(N) if not (used >> i & 1))
            if min(len(a & PROPER), len(a & OTHER)) != e:
                return
            if not a & OTHER <= compatible(a & PROPER):
                return
            if tiles_group(a):
                yield a, frozenset(selected)
            return
        for g in range(start, N):
            if not used & shifts[g]:
                yield from go(selected + [g], used | shifts[g], g + 1)

    yield from go([0], shifts[0], 1)


D0 = frozenset(G.index(a) for a in
               [(1, 2, 3), (-1, -2, 3), (-1, 2, -3), (1, -2, -3)])
D = frozenset(G.index(a) for a in
              [(1, 2, 3), (-1, -2, 3), (2, 1, -3), (-2, -1, -3)])
H = frozenset(g for g in PROPER if abs(G[g][2]) == 3)


def conjugate(a, g):
    return frozenset(M[M[g][x]][INV[g]] for x in a)


def orbit_counts():
    for order in (12, 24, 48, 60):
        excluded = []
        for k in range(2, order):
            if order % k == 0:
                continue
            valid = []
            for b in range(1, k // 2 + 1):
                a = k - b
                differences = [s - (order - a * s) // b for s in range(order // a + 1)
                               if (order - a * s) % b == 0]
                if differences and min(differences) < 0 < max(differences):
                    valid.append((a, b))
            if (order, k) == (48, 21):
                require(valid == [(12, 9)], valid)
            if not valid:
                excluded.append(k)
        print('order, excluded:', order, excluded)


def classify():
    counts = [sum(comb(len(compatible(k)), 12 - t) for k in choices(t))
              for t in range(1, 7)]
    print('12-element choices, minority size 1..6:', counts)
    pairs = [(e, f) for e in range(7) if e == 0 or counts[e - 1]
             for f in range(5) if 12 - 2 * e in [m * (9 - 2 * f) for m in (0, 2, 4)]]
    require(pairs == [(0, 3), (1, 2), (4, 4)], pairs)
    unique = {}
    types = Counter()
    for e, f in pairs:
        nchoices = nhits = 0
        for k in choices(f):
            for tail in combinations(sorted(compatible(k)), 9 - f):
                nchoices += 1
                family = k + tail
                for a, d in mixed_rows(family, e):
                    nhits += 1
                    require(a <= PROPER, 'orientation')
                    stabilizer = {g for g in range(N) if right(a, g) == a}
                    require(d == stabilizer, 'right stabilizer')
                    key = (family, min(mask(right(a, g)) for g in range(N)))
                    require(unique.setdefault(key, d) == d, 'D depends on choice')
                    if d == D0:
                        types[0] += 1
                    else:
                        types[1] += 1
                        mates = {g for g in PROPER if right(a, g).isdisjoint(a)}
                        require(any(conjugate(d, g) == D and conjugate(d | mates, g) == H
                                    for g in range(N)), 'type of D, H')
        print('e, f, F choices, survivors:', e, f, nchoices, nhits)
    print('D0, other, distinct normalised keys:', types[0], types[1], len(unique))
    require((types[0], types[1], len(unique)) == (72, 72, 144), types)


def solve(rows):
    """Branch on an unknown literal of an exact-one system with signed literals."""
    state = [0] * (1 + max(abs(x) for row in rows for x in row))

    def search(values):
        while True:
            changed = False
            branch = None
            for row in rows:
                found = 0
                unknown = []
                for x in row:
                    v = values[abs(x)]
                    if not v:
                        unknown.append(x)
                    elif (x > 0) == (v > 0):
                        found += 1
                if found > 1 or not found and not unknown:
                    return False
                if not unknown:
                    continue
                if found or len(unknown) == 1:
                    for x in unknown:
                        value = 1 if (x > 0) != bool(found) else -1
                        if values[abs(x)] == -value:
                            return False
                        values[abs(x)] = value
                    changed = True
                elif branch is None or len(unknown) < len(branch):
                    branch = unknown
            if not changed:
                break
        if branch is None:
            return True
        for x in branch:
            new = values.copy()
            new[abs(x)] = 1 if x > 0 else -1
            if search(new):
                return True
        return False

    return search(state)


def cosets(subgroup):
    rep = [min(M[u][g] for u in subgroup) for g in range(N)]
    return sorted(set(rep)), rep


DC, dc = cosets(D)
HC, hc = cosets(H)


def action(g, point):
    out = [0, 0, 0]
    for i, j in enumerate(G[g]):
        out[abs(j) - 1] = point[i] if j > 0 else -point[i]
    return tuple(out)


def add(p, d, scale=1):
    return tuple(tuple(x + scale * y for x, y in zip(a, b)) for a, b in zip(p, d))


def outside(p):
    """A strict cone violation on the entire relative interior."""
    for a, b in product((1, -1), repeat=2):
        values = [x + a * y + b * z for x, y, z in p]
        if min(values) >= 0 and max(values) > 0:
            return True
    return False


def local(h, region):
    # Each sequence of integer triples stores a point at all parameter endpoints.
    def points(b):
        return [(-1-b, 0, 2*b), (-1-b, b, b), (-1-b, 2*b, 0),
                (-1, 1, 0), (-b, 0, b), (-b, b, 0)]

    marked = sorted(set(zip(*(points(b) for b in region))))
    delta = [tuple(action(INV[q], (1, b, 0)) for b in region) for q in range(N)]
    variables, rows = {}, []

    def var(*key):
        return variables.setdefault(key, len(variables) + 1)

    def r(p, g):
        if outside(p) or any(outside(add(p, delta[M[d][g]], -1)) for d in D):
            return None
        return var('r', p, dc[g])

    for p in marked:
        rs = {g: x for g in DC if (x := r(p, g)) is not None}
        for signum in (1, -1):
            rows.append(list(rs.values()) + [var('t', p, j) for j in HC if S[j] == signum])
        for g in DC:
            z = var('z', p, g)
            rows.append(([rs[g]] if g in rs else []) + [var('t', p, hc[g]), -z])
            choices = []
            for d in D:
                q = M[INV[h]][M[d][g]]
                x = r(add(p, delta[q]), q)
                if x is not None:
                    choices.append(x)
            rows.append(choices + [-z])
    return solve(rows), len(marked), len(rows)


if __name__ == '__main__':
    orbit_counts()
    classify()
    for endpoints in ((0,), (0, 1)):
        data = [local(h, endpoints) for h in DC]
        require(not any(found for found, n, m in data), 'surviving local system')
        print('endpoints, positions, equations, excluded:',
              endpoints, data[0][1], data[0][2], len(data))
    print('PASS')
