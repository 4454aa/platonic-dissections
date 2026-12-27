"""Optional SAT search for octahedron 21. The verifier uses only the standard library."""
from itertools import combinations, permutations, product
from pathlib import Path
import json
import sys

from pysat.solvers import Solver
from verify21 import block, check_connected, verify


I = (1, 2, 3)
V = (1, 0, -1)
D = (1, -2, -3)
G = [tuple(s*j for s, j in zip(sign, perm)) for perm in permutations(I)
     for sign in product((1, -1), repeat=3)]
A = [tuple(s*j for j in perm) for perm in permutations(I) for s in (1, -1)]
K = [tuple(s*j for s, j in zip(sign, perm)) for perm in (I, (2, 3, 1), (3, 1, 2))
     for sign in product((1, -1), repeat=3) if sign[0]*sign[1]*sign[2] == 1]


def mul(g, h):
    """A signed triple stores the images of the positive coordinate unit vectors."""
    return tuple(g[j-1] if j > 0 else -g[-j-1] for j in h)


def inv(g):
    return tuple(g.index(j)+1 if j in g else -g.index(-j)-1 for j in I)


def act(g, p):
    return tuple(p[j-1] if j > 0 else -p[-j-1] for j in inv(g))


def shift(p, h, sign):
    return tuple(x + 2*sign*y for x, y in zip(p, act(inv(h), V)))


def cosets(subgroup):
    return sorted({tuple(sorted(mul(u, g) for u in subgroup)) for g in G})


def symmetry(parity):
    generators = [(-3, -2, 1)]
    if parity:
        generators.append((-1, 2, 3))
    group = [I]
    for g in group:
        for u in generators:
            h = mul(u, g)
            if h not in group:
                group.append(h)
    return group


def centers(parity):
    axis = range(-12-parity, 14, 2)
    return [p for p in product(axis, repeat=3)
            if sum(map(abs, p)) < 14 and (parity or sum(p) % 4 == 0)]


def search(parity, name="cadical195", budget=200000):
    # At a center, mark 4 accepts all four A cosets. A mark in 0..3
    # accepts just that A coset and requires the four complementary K parts.
    slots, destinations = cosets(A), cosets(K)
    index = {h: c for c, slot in enumerate(slots) for h in slot}
    incoming = [[tuple(h for h in dest if index[mul(D, h)] == c)
                 for dest in destinations] for c in range(4)]
    points = set(centers(parity))
    symmetry_group = symmetry(parity)
    node, edge, reps = {}, {}, []
    serial = 0
    for p in sorted(points):
        if (p, 4) in node:
            continue
        reps.append(p)
        transport = [(act(g, p), inv(g)) for g in symmetry_group]
        for c in range(5):
            if (p, c) in node:
                continue
            serial += 1
            for q, r in transport:
                d = 4 if c == 4 else index[mul(slots[c][0], r)]
                node[q, d] = serial
        for h in G:
            if (p, h) in edge or shift(p, h, 1) not in points:
                continue
            serial += 1
            for q, r in transport:
                edge[q, mul(h, r)] = serial

    with Solver(name=name) as sol:
        def one(row):
            sol.add_clause(row)
            for a, b in combinations(row, 2):
                sol.add_clause([-a, -b])

        for p in reps:
            one([node[p, c] for c in range(5)])
            for c, slot in enumerate(slots):
                one([node[p, d] for d in range(4) if d != c] +
                    [edge[p, h] for h in slot if (p, h) in edge])
                for part in incoming[c]:
                    one([-node[p, c]] +
                        [edge[q, h] for h in part if (q := shift(p, h, -1)) in points])
        sol.conf_budget(budget)
        if not sol.solve_limited():
            raise RuntimeError("no witness from this bounded search")
        model = sol.get_model()
        return [(act(h, p), act(h, I)) for (p, h), v in edge.items() if model[v-1] > 0]


def generate(dst):
    rows = sorted(search(0) + search(1))
    check_connected(rows)
    compact = sorted({min(block(p, f)) for p, f in rows})
    if sorted(y for row in compact for y in block(*row)) != rows:
        raise RuntimeError("compression mismatch")
    text = ",\n".join(json.dumps(row, separators=(",", ":")) for row in compact)
    Path(dst).write_text("[\n" + text + "\n]\n")
    verify(dst)


if __name__ == "__main__":
    generate(sys.argv[1] if len(sys.argv) > 1 else "out21.json")
