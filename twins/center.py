"""Unit propagation on the 76 near-vertex tests of local.md. No LP or rounding."""
from collections import Counter
from itertools import permutations, product

I = tuple(range(4))
r = (1, 2, 3, 0)


def inv(p):
    return tuple(p.index(x) for x in I)


def comp(a, b):
    return tuple(a[t] for t in b)


def rows(p, s):
    a = inv(p)
    b = comp(s, comp(a, inv(r)))
    maps = [inv(x) for x in (a, comp(r, a), b, comp(r, b), I)]
    for i in I:
        for lo in product(range(11), repeat=3):
            if sum(lo) > 10 or any((u - lo[0]) % 4 for u in lo):
                continue
            t = lo[:i] + (0,) + lo[i:]
            row = []
            for j, pi in enumerate(maps):
                z = [0] * 4
                for k in I:
                    if k != i:
                        z[pi[k]] = t[k] - (1 if j == 4 else 4 if j == k else 0)
                if min(z) >= 0:
                    row.append((pi[i], *z))
            yield tuple(row)


def contradiction(p, s):
    tests = list(rows(p, s))
    assert len(tests) == 76
    known = {}
    for step in range(1, 9):
        updates = known.copy()
        for row in tests:
            free = [x for x in row if x not in known]
            remaining = 1 - sum(known.get(x, 0) for x in row)
            if remaining < 0 or not free and remaining:
                return step
            if remaining == 0 or len(free) == 1:
                for x in free:
                    if x in updates and updates[x] != remaining:
                        return step
                    updates[x] = remaining
        known = updates
    raise ValueError((p, s))


if __name__ == "__main__":
    counts = Counter(contradiction((0, *p), (2, *s))
                     for p in permutations((1, 2, 3)) for s in permutations((0, 1, 3)))
    assert sum(counts.values()) == 36
    for d, n in sorted(counts.items()):
        print(f"depth {d}: {n} pairs")
    print("All 36 centered pairs excluded.")
