"""Small, standard-library recipes for two of the connected dissections."""
import json
import sys
from check import (ID, PERMS, ZERO, connected, image, neighbours,
                   parity, require, target)


def maps_for(name):
    if name == 'O96':
        shifts = (ZERO, (0, 0, 1, -1), (0, 0, 2, -2), (0, 1, 0, -1))
        for p in PERMS:
            s = parity(p)
            for v in shifts:
                yield s, p, tuple(s*v[p.index(i)] for i in ID)
    elif name == 'T15':
        even = [p for p in PERMS if parity(p) == 1]
        for p in even:
            if p[0] == 0:
                yield 1, p, ZERO
        for p in even:
            yield 1, p, tuple(int(i == p[0]) - int(i == p[1]) for i in ID)
    else:
        raise ValueError(name)


def equations(n, target_flags, maps):
    """One exact-cover equation per target flag. Remove repeated equations."""
    rows = {flag: [] for flag in target_flags}
    candidates = []
    for flag in target_flags:
        drawn = {image(n, g, flag) for g in maps}
        if len(drawn) != len(maps) or not all(q in rows for q in drawn):
            continue
        for q in drawn:
            rows[q].append(len(candidates))
        candidates.append(flag)
    require(all(rows.values()), 'impossible target')
    return candidates, sorted(set(tuple(r) for r in rows.values()))


def components(count, eq):
    graph = [set() for _ in range(count)]
    for row in eq:
        for i in row:
            graph[i].update(row)
    seen = set()
    for i in range(count):
        if i in seen:
            continue
        queue = [i]
        seen.add(i)
        for x in queue:
            for y in graph[x]:
                if y not in seen:
                    seen.add(y)
                    queue.append(y)
        yield set(queue)


def solve(eq):
    """Enumerate and lexicographically order the solutions of one component."""
    flags = {}
    for j, row in enumerate(eq):
        for i in row:
            flags[i] = flags.get(i, 0) | (1 << j)

    def visit(left, chosen):
        if not left:
            yield tuple(sorted(chosen))
            return
        best = None
        bits = left
        while bits:
            bit = bits & -bits
            bits ^= bit
            row = [i for i in eq[bit.bit_length()-1] if not flags[i] & ~left]
            if not row:
                return
            if best is None or len(row) < len(best):
                best = row
                if len(best) == 1:
                    break
        for i in best:
            yield from visit(left ^ flags[i], chosen + [i])

    return sorted(visit((1 << len(eq))-1, []))


def catalogue(name):
    n = 4 if name == 'O96' else 5
    total = n * (2 if name[0] == 'O' else 1)
    moves = list(maps_for(name))
    flags = sorted(target(n, total))
    items, eq = equations(n, flags, moves)
    sections = []
    for group in components(len(items), eq):
        part = [row for row in eq if row[0] in group]
        choices = solve(part)
        sections.append((group, choices))
    return n, total, moves, items, sections


# Each row chooses one exact cover in every connected component.
RECIPES = {
    'T15': [(4, 4, 0, 0, 1, 4, 50, 50),
            (5, 5, 4, 3, 5, 5, 53, 50),
            (4, 2, 5, 4, 4, 3, 47, 52)],
    'O96': [(64, 64, 35, 35),
            (57, 59, 33, 39),
            (59, 58, 44, 44),
            (65, 65, 41, 41),
            (54, 54, 34, 34)]
}


def generate(name):
    n, total, moves, items, sections = catalogue(name)
    seeds, union = [], set()
    for choice in RECIPES[name]:
        require(len(choice) == len(sections), 'invalid recipe length')
        seed = []
        for j, (_, options) in zip(choice, sections):
            for i in options[j]:
                b, p, d = items[i]
                seed.append((b, p, d if total - sum(b) == 2 else 0))
                union.add(items[i])
        seeds.append(seed)
    require(connected(neighbours(total, sorted(union))), 'disconnected support')
    return dict(poly=name[0], N=n, k=len(moves), maps=moves, seeds=seeds,
                bands=[(i, ID, 1) for i in range(len(seeds))])


if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in RECIPES:
        sys.exit('Usage: python3 compact.py T15|O96')
    print(json.dumps(generate(sys.argv[1]), separators=(',', ':')))
