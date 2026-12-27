"""Independent integer check of a seven-part octahedron dissection."""
from collections import Counter, defaultdict
from itertools import permutations, product
from pathlib import Path
import json


def labels():
    chamber = [tuple(a*b for a, b in zip(ranks, signs))
               for ranks in permutations((1, 2, 3))
               for signs in product((-1, 1), repeat=3)]
    for i, j, k in product(range(-27, 28), repeat=3):
        if abs(i) + abs(j) + abs(k) >= 28:
            continue
        if not (i % 2 == j % 2 == k % 2):
            continue
        if not i % 2 and (i+j+k) % 4 != 2:
            continue
        for flag in chamber:
            yield (i, j, k), flag


def images(center, flag):
    x, y, z = center
    a, b, c = flag
    yield (x, y, z), (a, b, c)
    yield (z, y, x), (c, b, a)
    yield (-x, -y, -z), (-a, -b, -c)
    yield (-z, -y, -x), (-c, -b, -a)
    yield (z, 2-y, 2-x), (c, -b, -a)
    yield (2-x, -z, y-2), (-a, -c, b)
    yield (y-2, x-2, z), (b, a, c)


def vertices(u):
    if u[0] % 2 == 0:
        for j in range(3):
            for sign in (-1, 1):
                yield tuple(x//2 + sign*(i == j) for i, x in enumerate(u))
    else:
        for signs in product((-1, 1), repeat=3):
            v = tuple((x+s)//2 for x, s in zip(u, signs))
            if sum(v) % 2 == 0:
                yield v


def contains_vertex(center, flag, vertex):
    d = [2*x-y for x, y in zip(vertex, center)]
    if any(x*k < 0 for x, k in zip(d, flag)):
        return False
    return all(abs(d[i]) >= abs(d[j]) for i in range(3) for j in range(3)
               if abs(flag[i]) < abs(flag[j]))


def connected(rows):
    cells = defaultdict(list)
    for center, flag in rows:
        cells[tuple(center)].append(flag)
    incidence = defaultdict(list)
    for u, flags in cells.items():
        for v in vertices(u):
            if not any(contains_vertex(u, f, v) for f in flags):
                raise ValueError(("absent vertex", u, v))
            incidence[v].append(u)
    neighbors = {u: set() for u in cells}
    for group in incidence.values():
        for u in group:
            neighbors[u].update(group)
    reached = [next(iter(cells))]
    seen = set(reached)
    for u in reached:
        for v in neighbors[u]:
            if v not in seen:
                reached.append(v)
                seen.add(v)
    if len(reached) != len(cells):
        raise ValueError("disconnected")
    print("PASS connected", len(cells), "centers", Counter(map(len, cells.values())))


def verify(src=Path(__file__).with_name("octa7.json")):
    rows = json.loads(Path(src).read_text())
    for p, f in rows:
        if len(p) != 3 or sorted(map(abs, f)) != [1, 2, 3]:
            raise ValueError("invalid label")
        if not all(type(v) is int for v in p + f):
            raise ValueError("integer labels required")
    expected = Counter(labels())
    actual = Counter(x for r in rows for x in images(*r))
    if actual != expected:
        raise ValueError(("missing", list((expected-actual).items())[:5],
                          "extra", list((actual-expected).items())[:5]))
    print("PASS", len(rows), "x 7 =", len(actual), "chambers")
    for parity, name in enumerate(("octahedron", "tetrahedron")):
        count = sum(p[0] % 2 == parity for p, f in rows)
        print(name, count, "x 7 =", 7 * count)
    connected(rows)


if __name__ == "__main__":
    verify()
