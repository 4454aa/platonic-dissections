"""Check the z=2s obstruction in t11_reduction.md, with no SAT dependency."""
from itertools import combinations, permutations, product
from pathlib import Path


def add(x, d, sign=1):
    return tuple(a + sign * b for a, b in zip(x, d))


def moves():
    v = (-4, 1, 1, 2)
    for g in permutations(range(4)):
        d = tuple(v[i] for i in g[1:])
        a = next(k for k in (1, 2, 3) if (g[k] - g[0]) % 2 == 0)
        b = (g.index(1), sum(i > j for i, j in combinations(g, 2)) % 2)
        yield d, a, b


def clauses():
    forced = [x for x in product(range(5), repeat=3) if min(x) == 0]
    edges = list(moves())
    targets = {y for x in forced for d, _, _ in edges
               if min(y := add(x, d)) >= 1}
    active = {y: i + 1 for i, y in enumerate(sorted(targets))}
    top = len(active)
    slots = {}
    for y, i in active.items():
        needs = {b: [-i] for b in product(range(4), range(2))}
        for d, a, b in edges:
            x = add(y, d, -1)
            if min(x) < 0:
                continue
            top += 1
            slots.setdefault((x, a), []).append(top)
            needs[b].append(top)
            if x in active:
                yield [-top, -active[x]]
        for row in needs.values():
            yield row
            for a, b in combinations(row, 2):
                yield [-a, -b]
    for row in slots.values():
        for a, b in combinations(row, 2):
            yield [-a, -b]
    for x in forced:
        for a in (1, 2, 3):
            yield slots[x, a]


def check():
    # For each candidate clause C, assume all its literals false. Repeated
    # unit propagation on older clauses must yield a contradiction.
    occurrences = {}
    units = []

    def insert(row):
        if len(row) == 1:
            units.append(row[0])
        for lit in row:
            occurrences.setdefault(lit, []).append(row)

    def contradiction(row):
        pending = units + [-v for v in row]
        assigned = set()
        while pending:
            lit = pending.pop()
            if -lit in assigned:
                return True
            if lit in assigned:
                continue
            assigned.add(lit)
            for clause in occurrences.get(-lit, []):
                remaining = 0
                for u in clause:
                    if -u not in assigned:
                        if remaining:
                            break
                        remaining = u
                else:
                    if not remaining:
                        return True
                    pending.append(remaining)
        return False

    formula = list(clauses())
    for row in formula:
        insert(row)
    proof = Path(__file__).with_name("t11_ratio.rup").read_text().splitlines()
    for i, line in enumerate(proof, 1):
        row = list(map(int, line.split()))
        if not row or row.pop() != 0 or 0 in row or not contradiction(row):
            raise ValueError(f"Invalid step {i}")
        if not row:
            print(f"clauses={len(formula)} steps={i} contradiction verified")
            return
        insert(row)
    raise ValueError("Missing empty clause")


if __name__ == "__main__":
    check()
