"""Verify a five-piece dissection using only whole tetrahedra and octahedra."""
from collections import Counter
from itertools import product
from pathlib import Path
import json


def targets():
    for i, j, k in product(range(-39, 40), repeat=3):
        if abs(i) + abs(j) + abs(k) >= 40:
            continue
        if not (i % 2 == j % 2 == k % 2):
            continue
        if i % 2 or (i + j + k) % 4 == 2:
            yield i, j, k


def images(i, j, k):
    yield i, j, k
    yield j, k, i
    yield k, i, j
    yield -i-2, 2-j, k
    yield i+2, -k, j-2


def verify(src=Path(__file__).with_name("octa5whole.json")):
    rows = json.loads(Path(src).read_text())
    if not all(len(p) == 3 and all(type(a) is int for a in p) for p in rows):
        raise ValueError("three integers per center required")
    expected = Counter(targets())
    actual = Counter(q for p in rows for q in images(*p))
    if actual != expected:
        raise ValueError(("missing", list((expected - actual).items())[:5],
                          "extra", list((actual - expected).items())[:5]))
    print("PASS", len(rows), "x 5 =", len(actual), "whole cells")
    for parity, name in enumerate(("octahedra", "tetrahedra")):
        count = sum(p[0] % 2 == parity for p in rows)
        print(name, count, "x 5 =", 5 * count)


if __name__ == "__main__":
    verify()
