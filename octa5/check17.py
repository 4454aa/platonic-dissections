"""Second stage for the two-position 14+3 impossibility result.

Run after sieve17.cpp. Uses python-sat. Every reported rejection is an
unbounded UNSAT run on a finite set of necessary constraints.
"""
from collections import defaultdict
from itertools import combinations, permutations, product
from pathlib import Path
import sys

from pysat.solvers import Solver


G = [tuple(i*s for i, s in zip(p, signs))
     for p in permutations((1, 2, 3)) for signs in product((1, -1), repeat=3)]
GROUP = frozenset(G)


def mul(g, h):
    return tuple(g[i-1] if i > 0 else -g[-i-1] for i in h)


def step(h):
    # The vector h^{-1}(1,1,0), with h specified by its signed columns.
    return tuple(0 if abs(i) == 3 else (1 if i > 0 else -1) for i in h)


def slots(placements):
    """All orientations covering the same angular subset form a slot."""
    table = defaultdict(list)
    for h in G:
        table[frozenset(mul(a, h) for a in placements)].append(h)
    return list(table.items())


def profiles(A, B):
    left, right = slots(A), slots(B)
    if sum(len(s) for s, _ in right) != 48 or set().union(*(s for s, _ in right)) != GROUP:
        raise ValueError("right slots do not partition the group")
    patterns = defaultdict(list)
    for i, j, k in combinations(range(len(left)), 3):
        occupied = left[i][0] | left[j][0] | left[k][0]
        if len(occupied) != 42:
            continue
        need = tuple(r for r, (s, _) in enumerate(right) if s.isdisjoint(occupied))
        if len(need) == 2:
            patterns[need].append((i, j, k))
    return [t for _, t in left], [t for _, t in right], sorted(patterns.items())


def inside(p):
    x, y, z = p
    return x + abs(y) + abs(z) <= 0


def shifts(p, h, sign):
    return tuple(x+sign*y for x, y in zip(p, step(h)))


def constraints(A, B, depth):
    left, right, patterns = profiles(A, B)
    clauses, ids = [], {}

    def variable(*label):
        return ids.setdefault(label, len(ids)+1)

    def at_most_one(row):
        for u, v in combinations(row, 2):
            clauses.append([-u, -v])

    def one(row):
        clauses.append(row)
        at_most_one(row)

    def same_activity(row, options):
        # Both families are mutually exclusive. Their sums must agree.
        at_most_one(row)
        for u in row:
            clauses.append([-u] + options)
        for u in options:
            clauses.append([-u] + row)

    for r in range(depth+1):
        for y, z in product(range(-r, r+1), repeat=2):
            p = (-r, y, z)
            if sum(p) % 2 or not inside(p):
                continue
            incoming = [[variable("edge", q, h) for h in slot
                         if inside(q := shifts(p, h, -1))] for slot in right]
            outgoing = [[variable("edge", p, h) for h in slot
                         if inside(shifts(p, h, 1))] for slot in left]
            all_right = variable("sink", p)
            if len({shifts(p, h, -1) for h in G if inside(shifts(p, h, -1))}) < 8:
                clauses.append([-all_right])
            colors = [all_right]
            right_options = [[all_right] for _ in right]
            left_options = [[] for _ in left]
            for c, (need, patterns_c) in enumerate(patterns):
                color = variable("color", p, c)
                colors.append(color)
                for j in need:
                    right_options[j].append(color)
                choose = [-color]
                for k, active in enumerate(patterns_c):
                    if not all(outgoing[j] for j in active):
                        continue
                    option = variable("pattern", p, c, k)
                    choose.append(option)
                    for j in active:
                        left_options[j].append(option)
                one(choose)
            one(colors)
            for row, opts in zip(incoming, right_options):
                same_activity(row, opts)
            for row, opts in zip(outgoing, left_options):
                same_activity(row, opts)
    return clauses


def verify(src, engine="g4"):
    rows = Path(src).read_text().splitlines()
    if len(rows) != 14:
        raise ValueError("run sieve17.cpp first and compare its output")
    for j, line in enumerate(rows, 1):
        data = list(map(int, line.split()))
        poses = [tuple(data[k:k+3]) for k in range(0, len(data), 3)]
        A, B = poses[:14], poses[14:]
        if len(set(A)) != 14 or len(B) != 3 or len(set(B)) != 3 or not set(poses) <= GROUP:
            raise ValueError("invalid placement tuple")
        size = len(profiles(A, B)[2])
        clauses = constraints(A, B, depth=5)
        with Solver(name=engine, bootstrap_with=clauses) as solver:
            result = solver.solve()
            print(j, size, len(clauses), "UNSAT" if result is False else result, flush=True)
            if result is not False:
                raise RuntimeError("not excluded")
    print("PASS all 14 templates excluded")


if __name__ == "__main__":
    verify(Path(__file__).with_name("sieve17.txt"), *sys.argv[1:])
