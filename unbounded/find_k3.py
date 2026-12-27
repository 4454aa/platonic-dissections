"""Optional search for k3.json with python-sat. Verification needs no packages.

Usage: python3 find_k3.py > candidate.json
Different versions of CaDiCaL can return different valid tilings.
"""
from itertools import combinations, permutations
import json

from pysat.card import CardEnc, EncType
from pysat.solvers import Solver


def points(total):
    for a in range(total + 1):
        for b in range(total + 1 - a):
            for c in range(total + 1 - a - b):
                yield a, b, c, total - a - b - c


def find(n):
    covered = {v: [] for v in points(n - 1)}
    tile = [(a, 2 - a, 0, 0) for a in range(3)]
    shapes = {tuple(sorted(tuple(w[i] for i in p) for w in tile))
              for p in permutations(range(4))}
    rods = []
    for shape in sorted(shapes):
        i = next(i for i in range(4) if shape[1][i] > shape[0][i])
        j = next(i for i in range(4) if shape[1][i] < shape[0][i])
        for anchor in points(n - 3):
            cells = [tuple(x+y for x, y in zip(anchor, w)) for w in shape]
            rods.append(cells[0] + (i, j))
            for c in cells:
                covered[c].append(len(rods))
    high = len(rods)
    with Solver(name="cadical195") as solver:
        for ids in sorted(covered.values(), key=len):
            solver.add_clause(ids)
            if len(ids) > 12:
                enc = CardEnc.atmost(ids, bound=1, top_id=high, encoding=EncType.seqcounter)
                high = max(high, enc.nv)
                solver.append_formula(enc.clauses)
            else:
                for i, j in combinations(ids, 2):
                    solver.add_clause([-i, -j])
        if not solver.solve():
            raise RuntimeError(f"no cover for n={n}")
        return [rods[i-1] for i in solver.get_model() if 0 < i <= len(rods)]


if __name__ == "__main__":
    print(json.dumps({n: find(n) for n in (25, 26, 27)}, separators=(",", ":")))
