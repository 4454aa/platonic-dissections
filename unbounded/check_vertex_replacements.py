"""Finite permutation and corner checks in vertex_large.md (Python 3)."""
from functools import lru_cache
from itertools import combinations, permutations, product

G = list(permutations(range(4)))
I = range(24)
M = (1 << 24) - 1
R = [[G.index(tuple(p[i] for i in q)) for q in G] for p in G]
INV = [row.index(0) for row in R]
PAR = [sum(i > j for i, j in combinations(g, 2)) % 2 for g in G]


def mask(indices):
    return sum(1 << i for i in indices)


def elements(a):
    while a:
        bit = a & -a
        a -= bit
        yield bit.bit_length()-1


def right(a, g):
    return mask(R[i][g] for i in elements(a))


def left(g, a):
    return mask(R[g][i] for i in elements(a))


def representatives():
    # Sets of size 6, up to left and right multiplication.
    seen = set()
    for a in combinations(range(1, 24), 5):
        c = mask(a) | 1
        if c not in seen:
            for h in I:
                t = right(c, h)
                seen.update(left(g, t) for g in I)
            yield c


def fours(c):
    # All tilings by four right translates of C, one being C itself.
    d = [right(c, g) for g in I]
    options = [g for g in I if not d[g] & c]
    return {(i, j, k) for i, j, k in combinations(options, 3)
            if c | d[i] | d[j] | d[k] == M}


def pairs(c, u):
    # All ways to complete C by two right translates of U.
    choices = [(g, d) for g in I if not c & (d := right(u, g))]
    return {(i, j) for (i, a), (j, b) in combinations(choices, 2) if not a & b}


def partners(c):
    # Generate all U for which U and U*g partition the complement of C.
    for g in range(1, 24):
        def search(available, first):
            if not available:
                yield first
                return
            x = (available & -available).bit_length()-1
            for i, j in ((x, R[x][g]), (R[x][INV[g]], x)):
                pair = (1 << i) | (1 << j)
                if available & pair == pair:
                    yield from search(available ^ pair, first | (1 << i))

        yield from search(M ^ c, 0)


def replacements():
    h = mask(i for i in I if G[i][0] == PAR[i] == 0)
    cosets = sorted({right(h, g) for g in I})
    for x, y in combinations(cosets, 2):
        c = x | y
        t = fours(c)
        for w in combinations([a for a in cosets if not a & c], 3):
            q = pairs(c, sum(w))
            if q:
                yield t, q


def check39():
    choices = list(replacements())
    total = tiling = cases = 0
    for c in representatives():
        total += 1
        t = fours(c)
        if not t:
            continue
        tiling += 1
        allowed = [q for t2, q in choices if t <= t2]
        for u in set(partners(c)):
            cases += 1
            p = pairs(c, u)
            if not any(p <= q for q in allowed):
                raise RuntimeError(("missing replacement", c, u))
    print(f"39: classes={total}, tileable={tiling}, pairs={cases}, "
          f"replacements={len(choices)}, failures=0")


def signature(slot, g, parity):
    return 2 * g[slot//2] + ((slot & 1) ^ parity)


def mate(g, p):
    a, b = g[0], g[p]
    return b if a == 0 else a if b == 0 else 6-a-b


def packets(r, a, u, p):
    # In a type-0 orbit the required slots are 0..7 (C3 cosets).
    # In a type-1 orbit the required slots are 8..10 (D8 cosets).
    removed = {signature(slot, G[INV[u]], PAR[u]) for slot in a}
    b = sorted(set(range(8)) - removed)
    for g, parity in zip(G, PAR):
        yield (
            (g[0], 1 << signature(2*r, g, parity)),
            (g[1], mask(signature(slot, g, parity) for slot in a)),
            (g[2], 1 << (7 + mate(g, p))),
            (g[3], mask(signature(slot, g, parity) for slot in b)),
        )


@lru_cache(None)
def children(radius):
    sites = {}
    for t in range(radius+1):
        for i in range(t+1):
            for j in range(t-i+1):
                sites[i, j, t-i-j] = len(sites)
    return [tuple(sites.get(tuple(a+(k+1 == h) for k, a in enumerate(x)))
                  for h in range(4)) for x in sites]


def cap(parameters, radius):
    targets = children(radius)
    rows = set()
    for i in range(len(targets)):
        # Dummy rows discard one of the two sets of slots. Column 11
        # is private to the site, so exactly one dummy must be used.
        for v in (255, 7 << 8):
            rows.add(((1 << 11) | v) << (12*i))
    for packet in packets(*parameters):
        for t in targets:
            v = sum(bits << (12*t[h]) for h, bits in packet if t[h] is not None)
            if v:
                rows.add(v)
    n = 12 * len(targets)
    by_column = [[] for _ in range(n)]
    for row in sorted(rows, reverse=True):
        for j in elements(row):
            by_column[j].append(row)

    def exact(todo):
        if not todo:
            return True
        best = None
        for j in elements(todo):
            choices = [v for v in by_column[j] if v & todo == v]
            if not choices:
                return False
            if best is None or len(choices) < len(best):
                best = choices
                if len(best) == 1:
                    break
        return any(exact(todo ^ v) for v in best)

    return exact((1 << n) - 1)


def check35():
    choices = list(product(range(4), combinations(range(8), 2),
                           [i for i in I if G[i][3] == 1 and G[i][2] == 2],
                           range(1, 4)))
    counts = [len(choices)]
    for radius in (1, 2, 3):
        choices = [p for p in choices if cap(p, radius)]
        counts.append(len(choices))
    if choices:
        raise RuntimeError("unresolved parameters")
    print("35:", counts)


if __name__ == "__main__":
    check39()
    check35()
