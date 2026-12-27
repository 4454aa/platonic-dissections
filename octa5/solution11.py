"""Optional compressed exact-cover search for eleven octahedron pieces.

Requires python-sat. A new valid answer can differ from octa11.json.
"""
from itertools import combinations
from pathlib import Path
import json
import sys

from pysat.solvers import Solver
from verify11 import images, targets, verify


def A(p):
    return tuple(images(*p))[:8]


def B(p):
    return tuple(images(*p))[8:]


def C(p):
    x, y, z = p
    return B((2-z, 2-y, -x))


def H(p):
    x, y, z = p
    for q in ((x, y, z), (y, z, x), (z, x, y)):
        yield from A(q)


def init(k):
    points = sorted(p for p in targets() if p[0] % 2 == k)
    board = set(points)
    ids, rows = {}, {}
    for p in points:
        key = min(H(p))
        orbit = ids.setdefault(key, len(ids)+1)
        rows[0, min(A(p))] = [-orbit]
        rows[1, min(C(p))] = [orbit]
    candidates = {}
    for p in points:
        moved = B(p)
        if moved[0] not in board or len(set(images(*p))) < 11:
            continue
        v = len(ids) + len(candidates) + 1
        candidates[v] = p
        rows[0, min(A(p))].append(v)
        rows[1, min(moved)].append(v)
    return ids, rows, candidates


def search(k):
    ids, rows, candidates = init(k)
    print(k, len(ids), "rotation orbits,", len(rows), "equations")
    with Solver(name="cadical195") as sol:
        for row in rows.values():
            sol.add_clause(row)
            for a, b in combinations(row, 2):
                sol.add_clause([-a, -b])
        if not sol.solve():
            raise ValueError("infeasible")
        return [candidates[i] for i in sol.get_model() if i in candidates]


if __name__ == "__main__":
    dst = Path(sys.argv[1] if len(sys.argv) > 1 else "out11.json")
    dst.write_text(json.dumps(sorted(search(0) + search(1)), separators=(",", ":")))
    verify(dst)
