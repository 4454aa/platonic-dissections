"""Optional exact-cover search. Only the search requires python-sat."""
from itertools import combinations
from pathlib import Path
import json
import sys

from pysat.solvers import Solver
from verify5whole import images, targets, verify


def search(parity):
    columns = {q: [] for q in sorted(targets()) if q[0] % 2 == parity}
    centers = {}
    for p in columns:
        placed = set(images(*p))
        if len(placed) != 5 or any(q not in columns for q in placed):
            continue
        v = len(centers) + 1
        centers[v] = p
        for q in placed:
            columns[q].append(v)
    with Solver(name="cadical195") as sol:
        for row in columns.values():
            sol.add_clause(row)
            for a, b in combinations(row, 2):
                sol.add_clause([-a, -b])
        if not sol.solve():
            raise ValueError("infeasible")
        return [centers[v] for v in sol.get_model() if v > 0]


if __name__ == "__main__":
    dst = Path(sys.argv[1] if len(sys.argv) > 1 else "out5whole.json")
    dst.write_text(json.dumps(sorted(search(0) + search(1)), separators=(",", ":")))
    verify(dst)
