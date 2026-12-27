"""Finite checks for the four-cycle section in apex.md. Python 3, standard library."""
from itertools import permutations, product
from collections import Counter
from functools import lru_cache

S = list(permutations(range(4)))
E = S[0]
P = (1, 2, 3, 0)
W = [(1, 2, 3, 0), (1, 3, 0, 2), (2, 3, 1, 0)]


def code(p):
    return "".join(map(str, p))


def perm(t):
    return tuple(map(int, t))


def mul(p, q):
    return tuple(p[i] for i in q)


def inv(p):
    return tuple(p.index(i) for i in E)


@lru_cache(None)
def tables(sigma, w):
    row = [[S.index(mul(d, sigma[i])) for i in E] for d in S]
    alt = []
    for d in S:
        if d[0] != 0:
            continue
        block = []
        for i in E:
            block.append(S.index(d))
            d = mul(d, w)
        alt.append(block)
    assert sorted(sum(alt, [])) == list(range(24))
    return row, alt


def unsat(rows):
    """Each equation is a list of signed literals and their exact sum."""
    incident = {}
    for j, (terms, _) in enumerate(rows):
        for v in terms:
            incident.setdefault(abs(v), []).append(j)
    assignment = {}
    trail = []

    def impose(v):
        if abs(v) in assignment:
            return assignment[abs(v)] == (v > 0)
        assignment[abs(v)] = v > 0
        trail.append(abs(v))
        return True

    def check(j):
        terms, rhs = rows[j]
        free = []
        for v in terms:
            a = assignment.get(abs(v))
            if a is None:
                free.append(v)
            elif a == (v > 0):
                rhs -= 1
        if rhs < 0 or rhs > len(free):
            return False
        if rhs == 0 or rhs == len(free):
            for v in free:
                if not impose(v if rhs else -v):
                    return False
        return True

    def propagate(k):
        while k < len(trail):
            if not all(check(j) for j in incident[trail[k]]):
                return False
            k += 1
        return True

    def restore(k):
        while len(trail) > k:
            del assignment[trail.pop()]

    def impossible():
        # Only certify contradictions. Skipped rows never give a false rejection.
        while True:
            old = len(trail)
            for v in incident:
                if v in assignment:
                    continue
                k = len(trail)
                for q in [v, -v]:
                    impose(q)
                    ok = propagate(k)
                    restore(k)
                    if not ok:
                        if not impose(-q) or not propagate(k):
                            return True
                        break
            if len(trail) == old:
                return False

    return (not all(check(j) for j in range(len(rows)))
            or not propagate(0) or impossible())


def local(sigma, w, n, radius=4):
    row, alt = tables(sigma, w)
    variables = {}
    rows = []
    for y1 in range(n + 1):
        for y2 in range(n + 1 - y1):
            y = (0, y1, y2, n - y1 - y2)
            if n - max(y) > radius:
                continue
            offsets = []
            for a in E:
                if not y[a]:
                    offsets.append(None)
                    continue
                x = tuple(y[i] - (i == a) for i in E)
                if x not in variables:
                    variables[x] = 1 + 24 * len(variables)
                offsets.append(variables[x])
            for j, d in enumerate(S):
                terms = [offsets[d[i]] + row[j][i] for i in E if y[d[i]]]
                rows.append((terms, 1))
    for o in variables.values():
        for a, b, c, d in alt:
            rows.append(([o + a, -o - b, o + c, -o - d], 2))
    return unsat(rows)


def periodic(sigma, w):
    """F_2[X,Y]/(X^6-1,Y^6-1); right side in bit 0."""
    row, alt = tables(sigma, w)
    pivots = {}

    def reduce(v):
        while v > 1:
            k = v.bit_length()
            if k not in pivots:
                pivots[k] = v
                return True
            v ^= pivots[k]
        return v == 0

    def bit(j, x, y):
        return 1 << (1 + 36*j + 6*(x % 6) + y % 6)

    def inconsistent(n):
        pivots.clear()
        rhs = Counter((x % 6, y % 6)
                      for x in range(n + 1) for y in range(n + 1 - x))
        for x, y in product(range(6), repeat=2):
            for j, d in enumerate(S):
                v = rhs[x, y] % 2
                for i in E:
                    if d[i]:
                        v ^= bit(row[j][i], x - (d[i] == 1), y - (d[i] == 2))
                if not reduce(v):
                    return True
            for block in alt:
                v = 0
                for t in block:
                    v ^= bit(t, x, y)
                if not reduce(v):
                    return True
        return False

    return [n for n in range(0, 24, 3) if inconsistent(n)]



def triple(sigma, w, c, n, radius=4):
    """Labels 0 and 1 small. If c is supplied, mother face 3 is exceptional."""
    row, _ = tables(sigma, P)
    variables = {}
    rows = []
    for y0 in range(n + 1):
        for y1 in range(n + 1 - y0):
            for y2 in range(n + 1 - y0 - y1):
                y = (y0, y1, y2, n - y0 - y1 - y2)
                if n - max(y) > radius:
                    continue
                offsets = []
                for a in E:
                    if not y[a]:
                        offsets.append(None)
                        continue
                    x = tuple(y[i] - (i == a) for i in E)
                    if x not in variables:
                        variables[x] = 1 + 24 * len(variables)
                    offsets.append(variables[x])
                for j, d in enumerate(S):
                    terms = [offsets[d[i]] + row[j][i] for i in E if y[d[i]]]
                    if any(y[d[i]] == 0 and d[i] < 2 for i in ([0, 1, 2] if c is not None else E)):
                        rows.append((terms, 1))
    for x, o in variables.items():
        if x[0]:
            continue
        for j, d in enumerate(S):
            if c is None or d[c] == 0:
                rows.append(([o + j, -o - S.index(mul(d, w))], 1))
    return unsat(rows)


def main():
    left = []
    for r in S:
        if r[0] == 2:
            continue
        sigma = (E, P, r, mul(P, r))
        for w in W:
            survivors = [n for n in [3, 6, 9, 12] if not local(sigma, w, n)]
            if survivors:
                left.append((code(r), code(w), survivors))
    print("C4 survivors", *left, sep="\n", flush=True)
    assert left == [
        ("0123", "1302", [3, 9, 12]),
        ("0123", "2310", [3, 9, 12]),
        ("1032", "1230", [9, 12]),
        ("1032", "2310", [3, 6, 9, 12]),
        ("3210", "1230", [9, 12]),
        ("3210", "1302", [3, 6, 9, 12]),
    ]
    residues = periodic((E, P, perm("1032"), mul(P, perm("1032"))), W[2])
    print("mod 6, mod 2 contradiction rows", residues, flush=True)
    assert residues == list(range(0, 24, 3))
    p = perm("1203")
    for r in [perm("0132"), perm("0231")]:
        sigma = (E, p, mul(p, p), r)
        for c in E:
            w = next(g for g in S if g[c] == c and g != E and mul(mul(g, g), g) == E)
            remain = [n for n in range(2, 11) if not triple(sigma, w, c, n)]
            print("C3", code(r), c, remain, flush=True)
            assert not remain
    left = []
    for r in S:
        if r[0] == 3:
            continue
        sigma = (E, P, mul(P, P), r)
        w = mul(P, r)
        remain = [n for n in range(2, 11) if not triple(sigma, w, None, n)]
        if remain:
            left.append(code(r))
    print("C4 triple survivors", left)
    assert left == ["0213", "0312", "0321", "1032", "1230", "2013", "2103", "2310"]
    print("PASS")


if __name__ == "__main__":
    main()
