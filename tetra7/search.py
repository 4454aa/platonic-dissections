"""Optional rediscovery of t7.hex using python-sat. Verification uses check.py alone."""
from collections import defaultdict
from itertools import combinations
from pysat.solvers import Solver
from check import BASE, I, K, P, action, blocks, compose, require


def subtract_one(x, j):
    return tuple(x[i] - int(i == j) for i in I)


def parity(p):
    return sum(i > j for i, j in combinations(p, 2)) % 2


def set_up(solver, n):
    ids = {}

    def variable(y, p=None):
        return ids.setdefault((y, p), len(ids) + 1)

    def exactly_one(literals):
        solver.add_clause(literals)
        for i, j in combinations(literals, 2):
            solver.add_clause([-i, -j])

    reps = [p for p in P if all(compose(k, p) >= p for k in K)]
    for y in blocks(n - 1):
        for p in reps:
            exactly_one([variable(y)] + [variable(y, compose(k, p)) for k in K])
    for x in blocks(n):
        for i in I:
            for sign in (0, 1):
                line = [-variable(subtract_one(x, i))] if x[i] else []
                for p in P:
                    if p[i] != 3 or parity(p) != sign:
                        continue
                    j = p.index(0)
                    if x[j]:
                        line.append(variable(subtract_one(x, j), p))
                exactly_one(line)
    rho = (1, 2, 3, 0)
    for (y, p), v in ids.items():
        target = tuple(y[i] for i in rho), None if p is None else compose(p, rho)
        solver.add_clause([-v, ids[target]])
    return {v: (action(p, y), p) for (y, p), v in ids.items() if p is not None}


def solve(n, count):
    with Solver(name='cadical195') as solver:
        atoms = set_up(solver, n)
        used = set()
        for _ in range(count):
            solver.add_clause([v for v, (b, p) in atoms.items() if b not in used])
            solver.conf_budget(200000)
            require(solver.solve_limited(), 'solver did not return a solution')
            model = set(solver.get_model())
            answer = defaultdict(set)
            for v, (b, p) in atoms.items():
                if v in model:
                    answer[b].add(p)
                    used.add(b)
    masks = []
    for b in blocks(n - 1):
        mask = 0
        for j, p in enumerate(P[:6]):
            orbit = {p[r:] + p[:r] for r in I}
            hit = answer[b].intersection(orbit)
            require(not hit or hit == orbit, 'rank symmetry')
            if hit:
                mask |= 1 << j
        masks.append(mask)
    return bytes(masks).hex()


def main():
    rows = (BASE / 't7.hex').read_text().splitlines()
    for expected, n, count in zip(rows, [13, 12, 11], [3, 5, 3]):
        result = solve(n, count)
        require(expected == result, 'solver returned a different model')
        print(f'n={n}: solution {count} matches the stored {len(result) // 2} bytes')


if __name__ == '__main__':
    main()
