"""Exact checker for five congruent pieces of a regular octahedron of radius 20."""
from collections import Counter
from itertools import permutations, product
from pathlib import Path
import json


def all_cells():
    for i, j, k in product(range(-39, 40), repeat=3):
        if abs(i) + abs(j) + abs(k) >= 40:
            continue
        if not (i % 2 == j % 2 == k % 2):
            continue
        if i % 2 == 0 and (i + j + k) % 4 != 2:
            continue
        for ranks in permutations(range(3)):
            yield (i, j, k), ranks


def images(center, ranks):
    x, y, z = center
    a, b, c = ranks
    yield (x, y, z), (a, b, c)
    yield (y, z, x), (b, c, a)
    yield (z, x, y), (c, a, b)
    yield (-x - 2, 2 - y, z), (a, b, c)
    yield (x + 2, -z, y - 2), (a, c, b)


def verify(src=Path(__file__).with_name("octa5.json")):
    rows = json.loads(Path(src).read_text())
    for center, ranks in rows:
        if len(center) != 3 or sorted(ranks) != [0, 1, 2]:
            raise ValueError('malformed row')
        if not all(type(x) is int for x in center + ranks):
            raise ValueError('integer inputs required')
    target = Counter(all_cells())
    obtained = Counter(key for row in rows for key in images(*row))
    if target != obtained:
        raise ValueError(("missing", list((target - obtained).items())[:5],
                          "extra", list((obtained - target).items())[:5]))
    print("PASS", len(rows), "x 5 =", len(target), "regions")
    for parity, label in enumerate(("octahedron", "tetrahedron")):
        count = sum(c[0] % 2 == parity for c, r in rows)
        print(label, count, "x 5 =", 5 * count)


if __name__ == "__main__":
    verify()
