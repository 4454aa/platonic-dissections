"""Exact checks for the 3+4 two-orbit obstruction. Standard Python 3."""
from functools import lru_cache
from itertools import combinations, permutations, product

# (a,b) denotes a+b*sqrt(5). All matrices for the rotation group store 4R.
V = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
I = (0, 1, 2)
J = (0, 1, 2, 3)
R0 = (((-2, 0), (-1, -1), (-1, 1)),
      ((-1, -1), (-1, 1), (-2, 0)),
      ((-1, 1), (-2, 0), (-1, -1)))


def require(ok, label):
    if not ok:
        raise ValueError(label)


def times(a, b):
    x, y = a
    z, w = b
    return x * z + 5 * y * w, x * w + y * z


def total(terms):
    x = y = 0
    for a, b in terms:
        x += a
        y += b
    return x, y


def dot(row, v):
    return total((a * t, b * t) for (a, b), t in zip(row, v))


def quarter(z):
    require(z[0] % 4 == z[1] % 4 == 0, 'matrix denominators')
    return z[0] // 4, z[1] // 4


def transpose(g):
    return tuple(zip(*g))


def compose(g, h):
    return tuple(tuple(quarter(total(times(a, b) for a, b in zip(row, col)))
                       for col in transpose(h)) for row in g)


def mat(rotation, signs):
    return tuple(tuple((4 * signs[i] * int((i + rotation) % 3 == j), 0)
                       for j in I) for i in I)


H = tuple(mat(h, V[0]) for h in I)
K = tuple(mat(0, k) for k in V)
A = {compose(h, k) for h in H for k in K}
ID = H[0]
REPS = (R0, compose(R0, K[1]))


def closure(generators):
    group = {ID}
    todo = [ID]
    for x in todo:
        for g in generators:
            y = compose(g, x)
            if y not in group:
                group.add(y)
                todo.append(y)
    return group


def conjugate(G, r):
    return frozenset(compose(compose(r, g), transpose(r)) for g in G)


def group_check():
    G = closure([H[1], K[1], R0])
    require(len(G) == 60 and len(A) == 12, 'group order')
    require(all(compose(g, transpose(g)) == ID for g in G), 'orthogonality')
    # Action on the five left cosets of the tetrahedral rotation group.
    cosets = list({frozenset(compose(g, a) for a in A) for g in G})
    require(len(cosets) == 5, 'coset count')
    lookup = {g: i for i, C in enumerate(cosets) for g in C}
    representation = {tuple(lookup[compose(g, next(iter(C)))] for C in cosets) for g in G}
    require(len(representation) == 60 and
            all(sum(i > j for i, j in combinations(p, 2)) % 2 == 0 for p in representation),
            'A5 action')
    fours = {conjugate(K, g) for g in G}
    require(len(fours) == 5 and conjugate(K, R0) != frozenset(K), 'Klein groups')
    for F in fours:
        L = closure(list(F) + [H[1]])
        if F == frozenset(K):
            require(L == A, 'original A4')
        elif F == conjugate(K, R0):
            require(L == conjugate(A, R0), 'other A4')
        else:
            require(L == G, 'icosahedral case')
    # A threefold axis outside the tetrahedral group, together with K,
    # generates the whole icosahedral group.
    for g in G - A:
        if compose(compose(g, g), g) == ID:
            require(closure(list(K) + [g]) == G, 'external threefold')
    double = {compose(compose(g, R), h) for g in A for R in REPS for h in H}
    require(double == G - A, 'double cosets')
    require(tuple((-4, 0) for _ in I) in
            {tuple(dot(row, V[0]) for row in g) for g in G}, 'antipodes')
    print('A5 order=60, Klein groups=5, non-tetrahedral rotations=48')


def nonnegative(z):
    a, b = z
    if b >= 0:
        return a >= 0 or 5 * b * b >= a * a
    return a >= 0 and a * a >= 5 * b * b


def four(v):
    return tuple(4 * x for x in v)


def subtract(u, v):
    return tuple(x - y for x, y in zip(u, v))


def hmove(h, x):
    return x[h:] + x[:h]


def kmove(k, x):
    return tuple(t * w for t, w in zip(V[k], x))


def queries(external):
    # Store 4x rather than x, one representative per relevant group orbit.
    S = set()
    for p in product(range(5), repeat=4):
        if sum(p) != 4 or (external and p[0]):
            continue
        x = tuple(sum(a * v[i] for a, v in zip(p, V)) for i in I)
        S.add(min(hmove(h, kmove(k, x)) for h in I for k in ((0,) if external else J)))
    return sorted(S)


def constraints(R, w, shifted):
    # A linear inequality has five coefficients for p_0,...,p_3,t. Here
    # a=sum p_i v_i, c=t v_0, and Q contains a. The cutting plane orientations
    # in the second family use W_i=4 R^T v_i and U_i=4 R v_i.
    W = [tuple(dot(row, v) for row in transpose(R)) for v in V]
    U = [tuple(dot(row, v) for row in R) for v in V]
    planes = {}

    def bit(basis, slope):
        key = tuple(basis) + (slope,)
        return 1 << planes.setdefault(key, len(planes))

    def option_a(x, external=False):
        mask = 0
        for i in J:
            z = 64 * int(i == w)
            basis = [total((dot(W[i], subtract(x, four(v))), (z, 0))) for v in V]
            slope = (0, 0) if external else dot(W[i], subtract(four(V[0]), x))
            mask |= bit(basis, total((slope, (-z, 0))))
        return mask

    def option_b(x):
        mask = 0
        for i in J:
            u, v = dot(U[i], subtract(x, four(V[w])))
            mask |= bit([(u + 64 * int(i == j), v) for j in J], (-u, -v))
        return mask

    # A condition is a disjunction between two families, each family a
    # conjunction of rows, each row a disjunction of possible placements.
    conditions = []
    if shifted:
        for x in queries(True):
            conditions.append(([[option_a(hmove(h, x), True) for h in I]],))
    for x in queries(False):
        alternatives_a = [[option_a(hmove(h, kmove(k, x))) for h in I] for k in J]
        alternatives_b = [[option_b(kmove(k, hmove(h, x))) for k in J] for h in I]
        conditions.append((alternatives_a, alternatives_b))
    return list(planes), conditions


def possible(mask, conditions):
    return all(any(all(any(mask & opt == opt for opt in row) for row in family)
                   for family in pair) for pair in conditions)


def separate(R, w, shifted):
    planes, cond = constraints(R, w, shifted)
    base = [tuple(4 * int(i == j) for j in J) + (0,) for i in J]
    if shifted:
        top = [p[:4] + (1,) for p in base]
        # Four simplices triangulate Delta^3 x [0,1/4].
        todo = [(base[:i+1] + top[i:], 0) for i in J]
    else:
        todo = [(base, 0)]

    @lru_cache(None)
    def feasible(v):
        return sum(1 << i for i, plane in enumerate(planes) if nonnegative(dot(plane, v)))

    def distance(pair):
        i, j = pair
        return sum(a * a for a in subtract(simplex[i], simplex[j]))

    nodes = maxdepth = 0
    while todo:
        simplex, depth = todo.pop()
        nodes += 1
        maxdepth = max(maxdepth, depth)
        mask = 0
        for v in simplex:
            mask |= feasible(v)
        if not possible(mask, cond):
            continue
        require(depth < 40, 'unresolved simplex')
        i, j = max(combinations(range(len(simplex)), 2), key=distance)
        midpoint = tuple(a + b for a, b in zip(simplex[i], simplex[j]))
        doubled = [tuple(2 * a for a in v) for v in simplex]
        for k in (i, j):
            child = doubled.copy()
            child[k] = midpoint
            todo.append((child, depth + 1))
    feasible.cache_clear()
    return nodes, maxdepth


def main():
    group_check()
    for i, R in enumerate(REPS):
        for w in J:
            result = [separate(R, w, shifted) for shifted in (False, True)]
            print(f'R={i} w={w}: {result}', flush=True)
    print('PASS')


if __name__ == '__main__':
    main()
