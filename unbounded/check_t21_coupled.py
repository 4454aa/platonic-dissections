"""Verify the 12+3+6 model. No finite T21 solution is claimed.

Only the Python 3 standard library is needed. The finite inputs are fixed
site states with incomplete matchings. A matching and cover of equal size certify the
reported defect for each *fixed assignment*, without optimizing over assignments.
"""

from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
G = tuple(permutations(range(4)))
ZERO = (0, 0, 0, 0)


def parity(p):
    return sum(i > j for i, j in combinations(p, 2)) % 2


def plus(x, d):
    return tuple(a + b for a, b in zip(x, d))


def delta(i, j=None):
    """Direct displacement for j=None, otherwise the displacement of the arc."""
    return tuple(1 - 4 * (a == i) + (j is not None) * ((a == j) - (a == i))
                 for a in range(4))


ARCS = {(i, s): [(j, k) for a, j, k, l in G
                 if a == i and parity((a, j, k, l)) == s]
        for i in range(4) for s in range(2)}


def points(n):
    for t in range(n + 1):
        for i in range(t + 1):
            for j in range(t - i + 1):
                yield (n - t, i, j, t - i - j)


def weight(y, k):
    if min(y) >= 3:
        return 0
    if y[k] == 2 and sum(a == 2 for a in y) == 1 and min(y) == 2:
        return 5
    return -2


def check_bound():
    counts = Counter()
    total = 0
    for x in points(18):
        if not min(x):
            cap = -6
        elif min(x) >= 3 or (min(x) == 2 and x.count(2) == 1):
            cap = 1
        else:
            cap = 8
        counts[cap] += 1
        total += cap
        if min(x):
            assert -sum(weight(x, k) for k in range(4)) <= cap
        for i in range(4):
            if x[i] < 5:
                continue
            w = weight(plus(x, delta(i)), i)
            for a, b in product(ARCS[i, 0], ARCS[i, 1]):
                assert w + sum(weight(plus(x, delta(i, j)), k)
                               for j, k in (a, b)) <= cap
    assert counts == {-6: 650, 1: 228, 8: 452}
    assert total == -56
    print("N=18 upper bound", total, dict(counts))


def placements(f):
    for p in G:
        if not parity(p):
            yield p, (4, 0, 0, 0)
        if p[0] == 3 and parity(p) == f:
            yield p, (1, 1, 1, 1)
        if p[1] == 3:
            yield p, (0, 1, 1, 2)


def phase(c, d, q):
    return sum(a * b for a, b in zip(c, d)) % q


def check_periods():
    data = (ROOT / "t21_periods.txt").read_text().strip().split("\n\n")
    sizes = Counter()
    for block in data:
        rows = [tuple(map(int, line.split())) for line in block.splitlines()]
        q, *c = rows[0]
        assert len(c) == 4 and 0 in c and 1 in c
        sites = set()
        seeds = []
        marked = Counter()
        flux = ZERO
        for r, i, j0, k0, j1, k1 in rows[1:]:
            assert 0 <= r < q and r not in sites
            sites.add(r)
            direct = delta(i)
            marked[(r + phase(c, direct, q)) % q, i] += 1
            flux = plus(flux, direct)
            for s, (j, k) in enumerate(((j0, k0), (j1, k1))):
                assert (j, k) in ARCS[i, s]
                d = delta(i, j)
                marked[(r + phase(c, d, q)) % q, k] += 1
                flux = plus(flux, d)
                # The source is g(z+f), where g^{-1}=(i,k,l,j) and z=x-4e_i.
                inverse = (i, k, 6 - i - j - k, j)
                g = tuple(inverse.index(h) for h in range(4))
                seeds.append((r, i, g))
        assert flux == ZERO
        assert marked == Counter((r, k) for r in range(q) if r not in sites
                                 for k in range(4))
        # Repeat with the 21 original placements and all 24 fractional orders.
        for f in (0, 1):
            actions = list(placements(f))
            assert len(set(actions)) == len(actions) == 21
            seen = Counter()
            for r, i, g in seeds:
                for p, v in actions:
                    d = tuple(v[g[a]] - 4 * (i == a) for a in range(4))
                    label = tuple(p[g[a]] for a in range(4))
                    seen[(r + phase(c, d, q)) % q, label] += 1
            assert seen == Counter(product(range(q), G))
        sizes[q] += 1
    assert sizes == {14: 4, 21: 3, 28: 1}
    print("full lattice periods with zero flux", dict(sizes))


def matching(graph):
    """Integer matching with a same-size vertex cover checked independently."""
    owner = {}

    def augment(a, seen):
        for z in graph[a]:
            if z in seen:
                continue
            seen.add(z)
            if z not in owner or augment(owner[z], seen):
                owner[z] = a
                return True
        return False

    for a in graph:
        augment(a, set())
    assert len(owner) == len(set(owner.values()))
    assert all(z in graph[a] for z, a in owner.items())

    # Alternating paths from unmatched vertices on the left.
    left = set(graph) - set(owner.values())
    stack = list(left)
    right = set()
    while stack:
        a = stack.pop()
        for z in graph[a]:
            if z in right:
                continue
            right.add(z)
            assert z in owner
            if owner[z] not in left:
                left.add(owner[z])
                stack.append(owner[z])
    cover = set(graph) - left
    assert len(cover) + len(right) == len(owner)
    assert all(a in cover or z in right for a in graph for z in graph[a])
    return owner


def check_state(n, digits):
    domain = list(points(n))
    assert len(digits) == len(domain)
    state = dict(zip(domain, map(int, digits)))
    graph = {}
    free = {x for x in state if state[x] == 4}
    for x, i in state.items():
        if i == 4:
            assert min(x) > 0
            continue
        assert 0 <= i < 4 and x[i] >= 5
        y = plus(x, delta(i))
        graph[x, -1] = [(y, i)] if y in free else []
        for s in (0, 1):
            graph[x, s] = [(z, k) for j, k in ARCS[i, s]
                           if (z := plus(x, delta(i, j))) in free]
    assert len(graph) == 4 * len(free)
    owner = matching(graph)
    miss = len(graph) - len(owner)
    print(f"N={n}: fixed states, matched {len(owner)}/{len(graph)}, missing {miss}")
    return miss


def check_states():
    data = (ROOT / "t21_states.txt").read_text().splitlines()
    missing = {}
    for line in data:
        n, digits = line.split()
        missing[int(n)] = check_state(int(n), digits)
    assert missing == {25: 28, 26: 42, 27: 43}


if __name__ == "__main__":
    check_bound()
    check_periods()
    check_states()
