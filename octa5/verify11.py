"""Exact whole-cell verification for eleven congruent octahedron parts."""
from collections import Counter
from itertools import product
from pathlib import Path
import json

from verify5connected import component_sizes


def targets():
    for x, y, z in product(range(-43, 44), repeat=3):
        if abs(x)+abs(y)+abs(z) >= 44:
            continue
        if x % 2 == y % 2 == z % 2 and (x % 2 or (x+y+z) % 4 == 2):
            yield x, y, z


def images(x, y, z):
    for a, b in product((-1, 1), repeat=2):
        yield a*x, b*y, a*b*z
        yield a*z, b*y, -a*b*x
    yield -z, 2-y, 2-x
    yield 2-x, z, y-2
    yield y-2, x-2, -z


def verify(src=Path(__file__).with_name("octa11.json")):
    rows = json.loads(Path(src).read_text())
    if not all(len(p) == 3 and all(type(x) is int for x in p) for p in rows):
        raise ValueError("integer triples required")
    expected = Counter(targets())
    actual = Counter(q for p in rows for q in images(*p))
    if actual != expected:
        raise ValueError(("missing", list((expected - actual).items())[:5],
                          "extra", list((actual - expected).items())[:5]))
    print("PASS", len(rows), "x 11 =", len(actual), "whole cells")
    for parity, name in enumerate(("octahedra", "tetrahedra")):
        count = sum(p[0] % 2 == parity for p in rows)
        print(name, count, "x 11 =", 11 * count)
    for k in (1, 2, 3):
        parts = list(component_sizes(rows, k))
        print("at least", k, "shared vertices:", len(parts), "components, largest", max(parts))


if __name__ == "__main__":
    verify()
