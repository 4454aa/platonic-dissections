"""Rebuild the residual angular constraints. Requires python-sat."""
import sys
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
from pysat.solvers import Solver


G = [tuple(-x if mask & 1 << i else x for i, x in enumerate(perm))
     for perm in permutations((1, 2, 3)) for mask in range(8)]
RAYS = ((1, 0, 0), (1, 1, 0), (2, 1, 1))


def bits(z):
    return tuple(h for h in range(48) if z & (1 << h))


def act_inverse(h, v):
    return tuple((1 if k > 0 else -1) * v[abs(k) - 1] for k in G[h])


def compose(i, j):
    return G.index(tuple((1 if x > 0 else -1) * G[i][abs(x) - 1]
                         for x in G[j]))


M = [[compose(i, j) for j in range(48)] for i in range(48)]
INV = [row.index(0) for row in M]


def one(solver, row):
    solver.add_clause(row)
    for x, y in combinations(row, 2):
        solver.add_clause([-x, -y])


@lru_cache(maxsize=100000)
def advance(p, d):
    return tuple(tuple(x + y for x, y in zip(a, b))
                 for a, b in zip(p, d))


@lru_cache(maxsize=100000)
def possible(p):
    for a, b in product((-1, 1), repeat=2):
        tests = [x + a * y + b * z for x, y, z in p]
        if min(tests) >= 0 and max(tests) > 0:
            return False
    return True


def cone(p):
    return p[0] + abs(p[1]) + abs(p[2]) <= 0


def corner(depth):
    return [(-r, y, z) for r in range(depth + 1)
            for y in range(-r, r + 1) for z in range(-r, r + 1)
            if (r + y + z) % 2 == 0 and abs(y) + abs(z) <= r]


@lru_cache(maxsize=None)
def sites(f, depth):
    rays = tuple(r for i, r in enumerate(RAYS) if f & (1 << i))
    D = [tuple(act_inverse(h, r) for r in rays) for h in range(48)]
    if f == 2:
        # All sites are forced by N >= 13.
        return D, [((p,), True) for p in corner(depth)]

    def forced(p):
        return all(cone(q) and -q[0] + abs(q[1]) + abs(q[2]) <= sum(r)
                   for q, r in zip(p, rays))

    scale = sum(r[0] for r in rays)
    pts = {tuple((0, 0, 0) for _ in rays)}
    for _ in range(depth):
        pts |= {q for p in pts for d in set(D)
                if possible(q := advance(p, d))
                and -sum(x for x, y, z in q) <= 2 * scale}
    return D, [(p, forced(p)) for p in sorted(pts)]


def exact(f, A, B, depth, engine):
    D, pts = sites(f, depth)
    neg = [tuple(tuple(-x for x in v) for v in d) for d in D]
    ids = {}

    def var(p, h):
        return ids.setdefault((p, h), len(ids) + 1)

    def edge(p, h):
        if possible(p) and possible(advance(p, D[h])):
            return var(p, h)
        return 0

    with Solver(name=engine) as sat:
        for p, required in pts:
            empty = [] if required else [var(p, None)]
            X = [edge(p, h) for h in range(48)]
            Y = [edge(advance(p, neg[h]), h) for h in range(48)]
            for i in range(48):
                row = [X[M[INV[a]][i]] for a in A]
                row += [Y[M[INV[b]][i]] for b in B]
                one(sat, [i for i in row if i] + empty)
        return sat.solve()


def classes(ops):
    columns = {}
    for h in range(48):
        key = frozenset(M[g][h] for g in ops)
        columns.setdefault(key, []).append(h)
    return list(columns), list(columns.values())


def grouped94(A, B, depth, engine):
    P, H = classes(A)
    Q, K = classes(B)
    assert len(Q) == 12 and len(set.union(set(), *Q)) == 48
    modes = [((), range(12))]
    for T in combinations(range(len(P)), 4):
        used = set.union(set(), *(P[t] for t in T))
        if len(used) != 36:
            continue
        free = [j for j, col in enumerate(Q) if col.isdisjoint(used)]
        if len(free) == 3:
            modes.append((T, free))
    D = [act_inverse(h, RAYS[1]) for h in range(48)]
    ids = {}

    def var(p, h):
        return ids.setdefault((p, h), len(ids) + 1)

    def shift(p, h, sign):
        return tuple(x + sign * y for x, y in zip(p, D[h]))

    with Solver(name=engine) as sat:
        for p in corner(depth):
            z = [var(p, 48 + i) for i in range(len(modes))]
            one(sat, z)
            for j, X in enumerate(H):
                row = [z[i] for i, (a, _) in enumerate(modes) if j not in a]
                row.extend(var(p, h) for h in X if cone(shift(p, h, 1)))
                one(sat, row)
            for j, Y in enumerate(K):
                row = [z[i] for i, (_, b) in enumerate(modes) if j not in b]
                row.extend(var(q, h) for h in Y if cone(q := shift(p, h, -1)))
                one(sat, row)
        return sat.solve()


def verify(path, engine):
    count = Counter()
    for line in path.read_text().splitlines():
        f, a, b = map(int, line.split())
        A, B = bits(a), bits(b)
        assert len(A) + len(B) == 13
        if f == 2:
            d = 6 if len(A) == 9 else 4
            good = grouped94(A, B, d, engine) if d == 6 else exact(f, A, B, d, engine)
        else:
            for d in (2, 3):
                good = exact(f, A, B, d, engine)
                if good is False:
                    break
        if good is not False:
            raise RuntimeError(f"Residual case {line} survived at depth {d}")
        count[f, len(A), d] += 1
    for (f, a, d), n in sorted(count.items()):
        print(f"SAT face {f} {a}+{13-a} d{d} UNSAT {n}")
    print(f"SAT total UNSAT {sum(count.values())}")


if __name__ == "__main__":
    engine = sys.argv[1] if len(sys.argv) > 1 else "g4"
    path = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).with_name("cases.txt")
    verify(path, engine)
