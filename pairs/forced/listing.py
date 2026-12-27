"""Small exhaustive partition of the four permutations for aligned 2+2."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product

I = tuple(range(4))
LABEL = (0, 0, 1, 1)
SWAP = (1, 0, 3, 2)
S = tuple(permutations(I))
EDGES = tuple(combinations(I, 2))
GROUP = tuple((s, a) for s, a in product(S, repeat=2)
              if all(LABEL[s[i]] == a[LABEL[i]] for i in I))


def compose(a, b):
    return tuple(a[i] for i in b)


def inverse(a):
    return tuple(a.index(i) for i in I)


def rename(p, s, a):
    return tuple(compose(inverse(a), compose(p[j], s)) for j in s)


def code(p):
    return " ".join("".join(map(str, q)) for q in p)


def direct(p):
    return tuple(p[i].index(1-LABEL[i]) for i in I)


def forced(p):
    f = direct(p)
    blocked = {(LABEL[i], p[i][j]) for j, i in enumerate(f)}
    return tuple((i, j) for i in I for j in I if i != j and f[j] != i
                 and (LABEL[i], p[i][j]) in blocked)


def cancellation(p, edges):
    # This test is used only when both possible edges of D are already forced.
    if len(edges) != 2:
        return None
    labels = []
    for i, j in EDGES:
        labels.append(tuple(tuple(sorted((LABEL[a], p[a][b])))
                            for a, b in ((i, j), (j, i))))
    for weight in product((-1, 0, 1), repeat=len(EDGES)):
        w = [x for e, x in zip(EDGES, weight) if e in edges]
        if min(w) < 0 or max(w) == 0 or sum(weight):
            continue
        total = Counter()
        for pair, k in zip(labels, weight):
            for u in pair:
                total[u] += k
        if not any(total.values()):
            return weight
    return None


def classification(p):
    f = direct(p)
    mutual = [(i, j) for i, j in EDGES if f[i] == j and f[j] == i]
    if len(mutual) == 2 or any(LABEL[i] != LABEL[j] for i, j in mutual):
        return "reciprocal"
    if compose(inverse(p[1]), p[0]) == compose(inverse(p[3]), p[2]) == SWAP:
        return "common"
    m = forced(p)
    for (i, j), (k, t) in combinations(m, 2):
        if i != k and j != k and t != i:
            return "distance"
    edges = {tuple(sorted(x)) for x in m}
    if len(edges) > 2 or len(edges) == 2 and not set.intersection(*map(set, edges)):
        return "contact"
    if len({x for x, y in m}) != len(m):
        return "same"
    if cancellation(p, edges):
        return "integral"
    if not m:
        return "empty"
    assert len(m) == 2
    return "chain" if len(edges) == 2 else "reverse"


def normalize_chain(p):
    x, y = forced(p)
    if x[1] != y[0]:
        x, y = y, x
    assert x[1] == y[0] and x[0] != y[1]
    c, l, a = x[0], x[1], y[1]
    b = 6 - a - c - l
    k = p[l][a]
    assert k in (2, 3)
    s = (a, b, c, l)
    u = (LABEL[a], 1 - LABEL[a], k, 5 - k)
    return rename(p, s, u)


def classes():
    groups = defaultdict(set)
    rows = [tuple(a for a in S if a[i] == LABEL[i]) for i in I]
    seen = set()
    for p in product(*rows):
        if p in seen:
            continue
        orbit = {rename(p, s, a) for s, a in GROUP}
        assert all(tuple(g[i][i] for i in I) == LABEL for g in orbit)
        assert p == min(orbit)
        assert not orbit.intersection(seen)
        seen.update(orbit)
        groups[classification(p)].add(p)
    assert len(seen) == 6**4
    return {k: sorted(v) for k, v in groups.items()}


if __name__ == "__main__":
    g = classes()
    print("orbits", sum(map(len, g.values())))
    for k in sorted(g):
        print(k, len(g[k]))
        if k in ("chain", "reverse", "empty", "integral"):
            for p in g[k]:
                if k == "chain":
                    p = normalize_chain(p)
                print("  ", code(p), end="")
                if k == "integral":
                    print("", cancellation(p, {tuple(sorted(x)) for x in forced(p)}), end="")
                print()
