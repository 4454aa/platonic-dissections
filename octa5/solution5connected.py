"""Optional search for a path-connected closed prototype. Requires python-sat."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import json
import sys

from pysat.solvers import Solver
from verify5whole import targets, images
from verify5connected import vertices, verify


def instance(sol):
    board = {p: [] for p in targets()}
    candidates = [None]
    incidence = defaultdict(list)
    for p in board:
        placed = set(images(*p))
        if len(placed) < 5 or any(q not in board for q in placed):
            continue
        label = len(candidates)
        candidates.append(p)
        for q in placed:
            board[q].append(label)
        for vertex in sorted(vertices(p)):
            incidence[vertex].append(label)
    for row in board.values():
        sol.add_clause(row)
        for a, b in combinations(row, 2):
            sol.add_clause([-a, -b])
    adj = [set() for _ in candidates]
    for group in incidence.values():
        for i in group:
            adj[i].update(group)
    for i in range(1, len(candidates)):
        adj[i].discard(i)
        sol.add_clause([-i, *sorted(adj[i])])
    return candidates, adj


def components(selected, adj):
    unseen = set(selected)
    while unseen:
        part = [unseen.pop()]
        for i in part:
            for j in adj[i]:
                if j in unseen:
                    unseen.remove(j)
                    part.append(j)
        yield part


def search():
    with Solver(name="cadical195") as sol:
        candidates, adj = instance(sol)
        while sol.solve():
            selected = [v for v in sol.get_model() if v > 0]
            parts = sorted(components(selected, adj), key=len, reverse=True)
            if len(parts) == 1:
                return sorted(candidates[i] for i in selected)
            for part in parts[1:]:
                boundary = set.union(*(adj[i] for i in part)) - set(part)
                sol.add_clause([-min(part), *sorted(boundary)])
        raise ValueError("infeasible")


if __name__ == "__main__":
    dst = Path(sys.argv[1] if len(sys.argv) > 1 else "out5connected.json")
    dst.write_text(json.dumps(search(), separators=(",", ":")))
    verify(dst)
