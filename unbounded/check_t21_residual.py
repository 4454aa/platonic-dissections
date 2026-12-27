"""Final exact corner tests for t21.md. Requires python-sat with CaDiCaL."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import sys
from pysat.solvers import Solver


def points(t):
    for a in range(t, -1, -1):
        for b in range(t-a, -1, -1):
            for c in range(t-a-b, -1, -1):
                yield a, b, c, t-a-b-c


@lru_cache(None)
def shifts(h):
    vertices = [tuple(h * (i == j) for i in range(4)) for j in range(4)]
    return vertices + [q for q in points(h) if q not in vertices]


@lru_cache(None)
def cap_indices(radius):
    return {q[1:]: i for i, q in enumerate(points(radius))}


@lru_cache(maxsize=128)
def template(h, radius, code):
    """Return contributions as (output column, input row), before sign XOR."""
    offset = shifts(h)[code//4]
    p = code % 4
    ids = cap_indices(radius)
    out = []
    for g_id, g in enumerate(permutations(range(4))):
        odd = sum(a > b for a, b in combinations(g, 2)) % 2
        label = g[p]*2 + odd
        x, y, z = (offset[g.index(j)] for j in (1, 2, 3))
        for (b, c, d), index in ids.items():
            site = ids.get((b+x, c+y, d+z))
            if site is not None:
                out.append((site*8+label, 24*index+g_id+1))
    return out


def feasible(h, codes, mask, radius):
    columns = [[] for _ in range(8*len(cap_indices(radius)))]
    for j, code in enumerate(codes):
        for col, row in template(h, radius, code):
            columns[col ^ (mask >> j & 1)].append(row)
    with Solver(name="cadical195") as solver:
        for col in columns:
            if len(set(col)) != len(col):
                raise ValueError("duplicated marker")
            solver.add_clause(col)
            for a, b in combinations(col, 2):
                solver.add_clause([-a, -b])
        return solver.solve()


def main():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("t21_caps.txt")
    cases = [tuple(map(int, row.split())) for row in path.read_text().splitlines()]
    if len(cases) != len(set(cases)) or Counter(q[0] for q in cases) != {1: 2, 2: 178}:
        raise ValueError("incomplete case list")
    totals = Counter()
    for i, (h, *codes, mask) in enumerate(cases):
        if len(codes) != 7 or not (0 <= mask < 128):
            raise ValueError("invalid pattern")
        for radius in (7, 9, 11, 13):
            if not feasible(h, codes, mask, radius):
                totals[h, radius] += 1
                break
        else:
            raise ValueError(("cap test inconclusive", h, codes, mask))
        if i % 20 == 19:
            print(i+1, "checked", sorted(totals.items()), flush=True)
    print("All residual patterns excluded", sorted(totals.items()))


if __name__ == "__main__":
    main()
