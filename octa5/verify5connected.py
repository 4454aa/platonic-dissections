"""Verify both the covering and closed-set connectivity using integer vertices."""
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path
import json

from verify5whole import verify as verify_cover


def vertices(p):
    if p[0] % 2:
        for delta in product((-1, 1), repeat=3):
            v = tuple((x + t)//2 for x, t in zip(p, delta))
            if sum(v) % 2 == 0:
                yield v
    else:
        for i in range(3):
            for sign in (-1, 1):
                yield tuple(x//2 + sign*(i == j) for j, x in enumerate(p))


def component_sizes(rows, shared=1):
    incidence = defaultdict(list)
    for i, p in enumerate(rows):
        for face in combinations(sorted(vertices(p)), shared):
            incidence[face].append(i)
    neighbors = [set() for _ in rows]
    for group in incidence.values():
        for i in group:
            neighbors[i].update(group)
    unseen = set(range(len(rows)))
    while unseen:
        active = [unseen.pop()]
        for i in active:
            for j in neighbors[i]:
                if j in unseen:
                    unseen.remove(j)
                    active.append(j)
        yield len(active)


def verify(src=Path(__file__).with_name("octa5connected.json")):
    verify_cover(src)
    rows = json.loads(Path(src).read_text())
    sizes = list(component_sizes(rows))
    if sizes != [len(rows)]:
        raise ValueError(("disconnected", sizes))
    print("PASS connected through shared vertices", sizes)
    for k in (2, 3):
        print("at least", k, "shared vertices:", len(list(component_sizes(rows, k))), "components")


if __name__ == "__main__":
    verify()
