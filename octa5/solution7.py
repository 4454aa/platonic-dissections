"""Optional search for seven congruent pieces of an octahedron.
Only the search uses python-sat. The separate verifier does not use this file.
Signed triples in the group code are the images of e1,e2,e3 (columns).
"""
from itertools import combinations, product
from pathlib import Path
import json
import sys

from pysat.solvers import Solver
from verify7 import verify

I = (1, 2, 3)
A = [(-3, -2, -1), (-1, -2, -3), I, (3, 2, 1)]
B = [(-3, -2, 1), (-1, 3, -2), (2, 1, 3)]
SHIFT = (-1, -1, 0)
# Subgroups used to reduce the three component types. These are optional
# symmetry constraints and are only used to find an example.
SYMMETRY = {
    (0, 0): ((-3, 1, -2), (-2, 3, 1), (-1, -2, -3), I, (2, -3, -1), (3, -1, 2)),
    (1, 0): ((-3, -2, 1), (-1, 2, -3), I, (3, -2, -1)),
    (1, 1): ((-3, -1, 2), (-3, 1, -2), (-2, -3, 1), (-2, 3, -1),
             (-1, -2, 3), (-1, 2, -3), (1, -2, -3), I, (2, -3, -1),
             (2, 3, 1), (3, -1, -2), (3, 1, 2)),
}


def compose(g, h):
    return tuple(g[x-1] if x > 0 else -g[-x-1] for x in h)


def inverse(g):
    return tuple(g.index(x)+1 if x in g else -g.index(-x)-1 for x in I)


def action(g, p):
    return tuple(p[x-1] if x > 0 else -p[-x-1] for x in inverse(g))


def closure(generators):
    order = [I]
    for g in order:
        for h in generators:
            a = compose(h, g)
            if a not in order:
                order.append(a)
    return order


def orbits(group, acting):
    return sorted({tuple(sorted(compose(h, g) for h in acting)) for g in group})


# Every target chamber is written h(p, I). A selected chamber covers one
# A-orbit at p and one C-orbit at p + 2 h^{-1} SHIFT.
U = B[0]
C = [compose(g, inverse(U)) for g in B]
H = closure(A + C)
G = closure(A + B)
PACKETS = orbits(G, H)
PACKET = {h: i for i, block in enumerate(PACKETS) for h in block}


def slot_indices():
    left = [orbits(block, A) for block in PACKETS]
    right = [orbits(block, C) for block in PACKETS]
    for h in G:
        y = compose(U, h)
        c, f = PACKET[h], PACKET[y]
        a = next(i for i, slot in enumerate(left[c]) if h in slot)
        b = next(i for i, slot in enumerate(right[f]) if y in slot)
        yield c, f, a, b, action(inverse(h), SHIFT), h


def make_graph(parity):
    axis = range(-26-parity, 28, 2)
    points = [u for u in product(axis, repeat=3) if sum(map(abs, u)) < 28
              and (parity or sum(u) % 4 == 2)]
    roots = [(p, i) for p in points for i in range(len(PACKETS))]
    ids = {root: i for i, root in enumerate(roots, 1)}
    rows = {i: [[-i] for _ in range(3)] + [[i] for _ in range(4)]
            for i in range(1, len(roots)+1)}
    edges = {}
    adj = [set() for _ in range(len(roots)+1)]
    for c, f, a, b, t, h in slot_indices():
        for p in points:
            q = tuple(x+2*y for x, y in zip(p, t))
            j = ids.get((q, f))
            if j is None:
                continue
            i = ids[p, c]
            v = len(ids) + len(edges) + 1
            edges[v] = (p, h)
            rows[i][a].append(v)
            rows[j][3+b].append(v)
            adj[i].add(j)
            adj[j].add(i)
    # Relabeling all chambers by the same right multiplication of h.
    edge_id = {u: i for i, u in edges.items()}
    loc = {i: (p, PACKETS[c][0]) for (p, c), i in ids.items()}
    mult = {(h, g): compose(h, inverse(g)) for h in G for g in G}

    def relabel(i, g):
        p, h = loc[i] if i in loc else edges[i]
        q, u = action(g, p), mult[h, g]
        return ids[q, PACKET[u]] if i in loc else edge_id[q, u]

    parts = []
    part_id = {}
    for i in range(1, len(adj)):
        if i in part_id:
            continue
        part = [i]
        part_id[i] = len(parts)
        for x in part:
            for y in adj[x]:
                if y not in part_id:
                    part_id[y] = len(parts)
                    part.append(y)
        parts.append(part)
    classes = []
    used = set()
    for j, part in enumerate(parts):
        if j in used:
            continue
        move = {}
        for g in G:
            move.setdefault(part_id[relabel(part[0], g)], g)
        classes.append((part, list(move.values())))
        used.update(move)
    return rows, edges, relabel, classes


def solve_part(part, group, rows, edges, relabel):
    var = {}
    equations = set()
    count = 0
    for i in part:
        for row in rows[i]:
            eq = []
            for z in row:
                if abs(z) not in var:
                    count += 1
                    for g in group:
                        var[relabel(abs(z), g)] = count
                eq.append(var[abs(z)] if z > 0 else -var[-z])
            equations.add(tuple(sorted(eq)))
    with Solver(name="cadical195") as sol:
        for eq in sorted(equations):
            sol.add_clause(eq)
            for a, b in combinations(eq, 2):
                sol.add_clause([-a, -b])
        if not sol.solve():
            raise ValueError("infeasible")
        result = set(sol.get_model())
    print("quotient", len(part), "packets", count, "variables", len(equations), "equations")
    return [i for i, v in var.items() if i in edges and v in result]


def search(parity):
    rows, edges, relabel, classes = make_graph(parity)
    for j, (part, moves) in enumerate(classes):
        selected = solve_part(part, SYMMETRY[parity, j], rows, edges, relabel)
        for i in selected:
            for g in moves:
                p, h = edges[relabel(i, g)]
                yield [action(h, p), action(h, I)]


if __name__ == "__main__":
    dst = Path(sys.argv[1] if len(sys.argv) > 1 else "out7.json")
    data = sorted(row for parity in (0, 1) for row in search(parity))
    dst.write_text(json.dumps(data, separators=(",", ":")))
    verify(dst)
