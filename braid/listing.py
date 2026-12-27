"""Exact classification for aligned 3+1. Adapted from pairs/forced/listing.py."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product

I = tuple(range(4))
LABEL = (0, 0, 0, 1)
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


def four_cycle(p):
    # Relabel to the convention of hinge/global.md.
    tail = tuple(tuple((j-i) % 4 for j in I) for i in (1, 2, 3))
    for s in S:
        if s[0] != 3:
            continue
        for a in (I, (0, 1, 3, 2)):
            q = rename(p, s, a)
            if q[1:] == tail and q[0] in ((1, 0, 2, 3), (1, 0, 3, 2)):
                return q
    return None


def two_edges(p):
    hits = set(forced(p))
    for i, j in permutations((0, 1, 2), 2):
        if {(i, j), (j, i), (i, 3)} <= hits:
            return i, j
    return None


def classification(p):
    hits = forced(p)
    for (i, j), (k, t) in combinations(hits, 2):
        if i != k and j != k and t != i:
            return "distance"
    edges = {tuple(sorted(x)) for x in hits}
    if len(edges) > 2 or len(edges) == 2 and not set.intersection(*map(set, edges)):
        return "contact"
    if cancellation(p, edges):
        return "integral"
    f = direct(p)
    if all(f[f[i]] == i for i in I):
        return "reciprocal"
    if two_edges(p):
        return "two"
    if four_cycle(p):
        return "cycle"
    if len(hits) == 1:
        return "one"
    raise AssertionError(code(p))


def check():
    groups = classes()
    print('raw', 6**4, 'orbits', sum(map(len, groups.values())))
    for key, members in sorted(groups.items()):
        print(key, len(members))
        for p in members:
            if key == 'integral':
                edges = {tuple(sorted(x)) for x in forced(p)}
                print(' ', code(p), forced(p), cancellation(p, edges))
            if key == 'cycle':
                print(' ', code(p), '->', code(four_cycle(p)))
            if key == 'one':
                print(' ', code(p), forced(p))
    expected = ["0123 3021 "+r+" "+z for r in ("2301", "3201")
                for z in ("0231", "0321")]
    assert [code(p) for p in groups['one']] == expected
    for k, p in enumerate(groups['one']):
        assert forced(p) == ((2, int(k < 2)),)
        assert direct(p) == (1, 3, 3, 0)
    print('PASS classification')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    check()
