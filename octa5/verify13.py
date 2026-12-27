"""Rebuild the 15 equations in the proof excluding template 13."""
from collections import Counter, defaultdict
from pathlib import Path
import re

DIR = Path(__file__).resolve().parent


def inverse(g):
    return tuple(g.index(i)+1 if i in g else -g.index(-i)-1 for i in (1, 2, 3))


def compose(g, h):
    return tuple(g[i-1] if i > 0 else -g[-1-i] for i in h)


def inside(q):
    x, y, z = q
    if x < -4 or sum(q) % 2:
        raise ValueError("point outside the tested range")
    return x + abs(y) + abs(z) <= 0 and x + y + z <= -2


def verify():
    values = list(map(int, (DIR / "families5.txt").read_text().splitlines()[12].split()))
    groups = [tuple(values[i:i+3]) for i in range(0, 15, 3)]
    probes = (DIR / "五等分第十三行排除.md").read_text().splitlines()
    table = defaultdict(list)
    computed = defaultdict(list)
    n = 0
    for line in probes:
        if not line.startswith("| ") or not re.match(r".*\(-[123],", line):
            continue
        numbers = list(map(int, re.findall(r"-?\d+", line)))
        p = tuple(numbers[:3])
        h = tuple(numbers[3:6])
        if not inside(p) or sorted(map(abs, h)) != [1, 2, 3]:
            raise ValueError("bad target")
        n += 1
        for label in numbers[6:]:
            table[label].append(n)
        for i, g in enumerate(groups):
            r = compose(inverse(g), h)
            w = tuple(0 if abs(x) == 3 else (1 if x > 0 else -1) for x in r)
            q = tuple(x - y*(i >= 3) for x, y in zip(p, w))
            if inside(q) and inside(tuple(x+y for x, y in zip(q, w))):
                computed[r, q].append(n)
    if n != 15 or set(table) != set(range(1, 26)):
        raise ValueError("table shape")
    if Counter(map(tuple, table.values())) != Counter(map(tuple, computed.values())):
        raise ValueError("the incidence columns differ")
    print("PASS", n, "equations on", len(computed), "source variables")


if __name__ == "__main__":
    verify()
