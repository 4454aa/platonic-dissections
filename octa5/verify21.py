"""Check a connected dissection of a regular octahedron into 21 congruent sets.

Only the Python standard library is required. Flags list signed ranks of
coordinate displacements from a cell center. Coordinates of centers are doubled.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
import json
from pathlib import Path


def region_labels():
    flags = [tuple(x*y for x, y in zip(order, signs))
             for order in permutations((1, 2, 3))
             for signs in product((-1, 1), repeat=3)]
    for x, y, z in product(range(-13, 14), repeat=3):
        if abs(x) + abs(y) + abs(z) >= 14:
            continue
        if x % 2 != y % 2 or y % 2 != z % 2:
            continue
        if not (x % 2 or (x+y+z) % 4 == 0):
            continue
        for flag in flags:
            yield (x, y, z), flag


def substitute(flag, table):
    return tuple(table[x-1] if x > 0 else -table[-x-1] for x in flag)


def block(center, flag):
    for _ in range(4):
        yield center, flag
        if center[0] % 2:
            yield center, substitute(flag, (-1, 2, 3))
        flag = substitute(flag, (3, -2, -1))


def images(center, flag):
    for idx in permutations(range(3)):
        for s in (1, -1):
            yield tuple(s*center[j] for j in idx), tuple(s*flag[j] for j in idx)
    x, y, z = center
    a, b, c = flag
    for r, s, t in ((1, 1, 1), (-1, -1, 1), (-1, 1, -1)):
        p = (r*(x+2), s*y, t*(z-2))
        f = (r*a, s*b, t*c)
        for k in range(3):
            yield p[k:] + p[:k], f[k:] + f[:k]


def vertices(p):
    if p[0] % 2 == 0:
        for j in range(3):
            for sign in (1, -1):
                yield tuple(x//2 + sign*(i == j) for i, x in enumerate(p))
    else:
        for signs in product((1, -1), repeat=3):
            v = tuple((x+s)//2 for x, s in zip(p, signs))
            if sum(v) % 2:
                yield v


def contains(p, f, v):
    d = tuple(2*x-u for x, u in zip(v, p))
    return all(a*b >= 0 for a, b in zip(d, f)) and all(
        abs(d[i]) >= abs(d[j]) for i, j in permutations(range(3), 2)
        if abs(f[i]) < abs(f[j]))


def check_connected(rows):
    cells, common = defaultdict(list), defaultdict(set)
    for p, f in rows:
        cells[p].append(f)
    for p, flags in cells.items():
        for v in vertices(p):
            if any(contains(p, f, v) for f in flags):
                common[v].add(p)
    adj = {p: set() for p in cells}
    for ps in common.values():
        for x, y in combinations(ps, 2):
            adj[x].add(y)
            adj[y].add(x)
    start = next(iter(cells))
    reached, queue = {start}, [start]
    for p in queue:
        for q in adj[p] - reached:
            reached.add(q)
            queue.append(q)
    if reached != set(cells):
        raise ValueError("shared-vertex graph disconnected")
    return len(cells)


def verify(src=Path(__file__).with_name("octa21.json")):
    data = json.loads(Path(src).read_text())
    rows = []
    for p, f in data:
        if len(p) != 3 or len(f) != 3 or not all(type(x) is int for x in p + f):
            raise ValueError("invalid integer triple")
        if sorted(map(abs, f)) != [1, 2, 3]:
            raise ValueError("invalid flag")
        rows.extend(block(tuple(p), tuple(f)))
    expected = Counter(region_labels())
    actual = Counter(y for row in rows for y in images(*row))
    if expected != actual:
        raise ValueError(("missing", list((expected-actual).items())[:3],
                          "extra", list((actual-expected).items())[:3]))
    count = check_connected(rows)
    print("PASS", len(data), "blocks", len(rows), "x 21 =", len(actual), "chambers")
    for parity, name in enumerate(("octahedron", "tetrahedron")):
        total = sum(p[0] % 2 == parity for p, f in rows)
        print(name, total, "x 21 =", total*21)
    print("PASS connected through shared vertices,", count, "centers")


if __name__ == "__main__":
    verify()
