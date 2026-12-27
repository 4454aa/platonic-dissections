"""Exact finite case check for inside.md. Python 3, standard library only."""
from collections import Counter
from itertools import permutations, product, combinations

I = tuple(range(4))
S = tuple(permutations(I))


def compose(p, q):
    return tuple(p[k] for k in q)


def inverse(p):
    return tuple(p.index(i) for i in I)


def contacts():
    # d[i] == i means that V_i lies on no mother edge.
    for d in product(I, repeat=4):
        rows = tuple(i for i in I if d[i] != i)
        if not all((d[i] == j) != (d[j] == i) for i, j in combinations(rows, 2)):
            continue
        assert len(rows) <= 3
        for e in (-1, *I):
            if e in rows or any(d[i] == e for i in rows):
                continue
            if len(rows) == 3 and e == -1:
                continue
            yield d, rows, e


GEOMETRY = list(contacts())


def patterns(labels):
    for u in product(*[[s for s in S if s[labels[i]] == i] for i in I]):
        p = tuple(map(inverse, u))
        f = tuple(u[i][1 - labels[i]] for i in I)
        if any(f[f[i]] == i for i in I):
            continue
        yield u, p, f


def compatible(labels, p, status):
    recorded = {}
    for i, j in permutations(I, 2):
        slot = (labels[i], p[i][j])
        value = status[p[j][i]]
        if recorded.setdefault(slot, value) != value:
            return False
    return True


def test(labels):
    count = Counter()
    same = [tuple(j for j in I if labels[i] == labels[j]) for i in I]
    pairs = [(i, j) for i in I for j in same[i] if i != j]
    for u, p, f in patterns(labels):
        count["pattern"] += 1
        move = {(i, j): compose(u[j], p[i]) for i, j in pairs}
        for a, b in product(range(3), repeat=2):
            status = (2, 2, a, b)
            if not compatible(labels, p, status):
                continue
            count["status"] += 1
            for pi in S:
                rho = inverse(pi)
                t = compose(status, rho)
                sym = [move[i, j] for i, j in pairs if t[i] == t[j] == 2]
                for d, rows, e in GEOMETRY:
                    if e != -1:
                        if any(t[j] for j in same[e] if j != e):
                            continue
                        if any(s[e] != e for s in sym):
                            continue
                    if any(compose(s, d) != compose(d, s) for s in sym):
                        continue
                    count["contacts"] += 1
                    if crossed(labels, same, u, p, f, pi, rho, t, d, rows, e):
                        continue
                    count["remaining"] += 1
                    print("REMAINS", labels, u, status, pi, d, rows, e)
    return count


def crossed(labels, same, u, p, f, pi, rho, t, d, rows, e):
    for j, i in enumerate(f):
        if rho[i] not in (0, 1):
            continue
        if all(f[z] == e for z in same[i]):
            continue
        for k in I:
            if labels[k] != rho[i]:
                continue
            h = u[k][rho[j]]
            if j == e:
                if t[pi[p[h][k]]] == 0:
                    return True
            elif not t[k] or d[k] != h:
                return True
            elif len(rows) == 3 and d[i] == j:
                return True
    return False


if __name__ == "__main__":
    for labels in [(0, 0, 1, 1), (0, 0, 0, 1)]:
        count = test(labels)
        print(labels, *(f"{name}={count[name]}" for name in
                        ("pattern", "status", "contacts", "remaining")),
              flush=True)
        assert not count["remaining"]
    print("PASS")
