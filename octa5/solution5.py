"""Optional SAT search for five congruent parts. Requires python-sat.
The proof uses verify5.py, which has no solver dependency.
"""
from itertools import combinations, product
from pathlib import Path
import json
import sys

from pysat.solvers import Solver


def domains(n):
    """Even centers, then eight residue classes of odd centers."""
    for parity in (0, 1):
        axis = range(-2*n + 2 - parity, 2*n, 2)
        sets = [[] for _ in range(8 if parity else 1)]
        for u in product(axis, repeat=3):
            if sum(map(abs, u)) >= 2*n:
                continue
            if not parity and (sum(u)//2 + n) % 2 == 0:
                continue
            residue = sum((x % 4 == 3) << i for i, x in enumerate(u)) if parity else 0
            sets[residue].append(u)
        yield from sets


def neighbor(u, l):
    v = list(u)
    v[l-2] = -u[l-2] - 2
    v[l-1] = -u[l-1] + 2
    return tuple(v)


def components(adj):
    unseen = set(range(len(adj)))
    while unseen:
        order = [unseen.pop()]
        for i in order:
            for j in adj[i]:
                if j in unseen:
                    order.append(j)
                    unseen.remove(j)
        yield order


def exactly_one(sol, row):
    sol.add_clause(row)
    for a, b in combinations(row, 2):
        sol.add_clause([-a, -b])


def solve_component(points, adj, order):
    # membership[i] positive means i is A. The remaining variables encode
    # directed choices of one of the three possible neighbors and a sign.
    membership = {i: j+1 for j, i in enumerate(order)}
    edges = {}

    def arc(i, l, sign):
        return edges.setdefault((i, l, sign), len(order) + len(edges) + 1)

    with Solver(name="cadical195") as sol:
        for i in order:
            for sign in (-1, 1):
                row = [-membership[i]]
                for l, j in enumerate(adj[i]):
                    if j >= 0:
                        row.append(arc(i, l, sign))
                exactly_one(sol, row)
            for k in range(3):
                row = [membership[i]]
                for l, j in enumerate(adj[i]):
                    if l != k and j >= 0:
                        sign = 1 if (k-l) % 3 == 1 else -1
                        row.append(arc(j, l, sign))
                exactly_one(sol, row)
        if not sol.solve():
            raise ValueError("no solution on this component")
        selected = set(sol.get_model())

    for (i, l, sign), v in edges.items():
        if v in selected:
            ranks = [(l+sign) % 3, (l-sign) % 3, l]
            center = [sign * points[i][k] for k in ranks]
            yield [center, ranks]


def search(n):
    for points in domains(n):
        ids = {p: i for i, p in enumerate(points)}
        adj = [[ids.get(neighbor(u, l), -1) for l in range(3)] for u in points]
        for order in components(adj):
            yield from solve_component(points, adj, order)


if __name__ == "__main__":
    from verify5 import verify
    dst = Path(sys.argv[1] if len(sys.argv) > 1 else "out5.json")
    rows = sorted(search(20))
    dst.write_text(json.dumps(rows, separators=(",", ":")))
    verify(dst)
