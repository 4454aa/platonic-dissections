"""Check a periodic interior, four separate half-spaces and edge patches in the T11 graph.

This does not assert a tiling of any full tetrahedron. See t11_wall.md.
"""

from collections import Counter
from pathlib import Path
from itertools import combinations, permutations


GROUP = tuple(permutations(range(4)))
VECTOR = (-7, 2, 2, 3)
BULK = {
    3: (9, 11, 15),
    4: (17, 21, 23),
    5: (8, 10, 14),
    6: (16, 20, 22),
    7: (6, 7, 12),
    8: (13, 18, 19),
    9: (0, 1, 2),
    10: (3, 4, 5),
}
BOUNDARY = (
    (), (), (1, 2), (8, 9, 10, 0, 1, 2, 3), (1, 2, 3),
    (0, 1, 2), (1, 2, 3), (0, 1, 2, 3), (0, 1, 2, 3), (0, 1, 2, 3),
)
# Axis 3 exchanges 0 <-> 3 and 1 <-> 2 and reverses the phase as c -> 2-c.
EDGE = (
    "...........",
    "...........",
    "..........B",
    "BBBBBBB.B.B",
    "BBB...B...B",
    "...........",
    ".B.B.......",
    "BBBB....B.B",
    ".BBBB...B.B",
    ".BBB.......",
    "..BB.......",
    ".BBB.B.....",
    ".B.B.......",
    ".BB........",
    ".BBB.B.....",
    "..BB.B...B.",
    ".BB........",
    ".BB........",
)


def data(g):
    v = tuple(VECTOR[j] for j in g)
    phase = sum(i * t for i, t in enumerate(v))
    a = g.index(g[0] ^ 2) - 1
    b = 2 * g.index(1) + sum(i > j for i, j in combinations(g, 2)) % 2
    return v, phase, a, b


DARTS = tuple(data(g) for g in GROUP)


def check_bulk():
    left, right = Counter(), Counter()
    flux = [0] * 4
    for c, group in BULK.items():
        for j in group:
            v, dc, a, b = DARTS[j]
            left[c, a] += 1
            right[(c + dc) % 11, b] += 1
            for i in range(4):
                flux[i] += v[i]
    assert left == Counter((c, a) for c in range(3, 11) for a in range(3))
    assert right == Counter((c, b) for c in range(3) for b in range(8))
    assert flux == [0] * 4
    print("interior: 24 edges, flux", flux)


def is_b(axis, x, c):
    if axis in (2, 3):
        c = (2 - c) % 11
    if axis in (1, 2) and x < len(BOUNDARY):
        return c in BOUNDARY[x]
    if axis in (0, 3) and x < len(EDGE):
        return EDGE[x][c] == "B"
    return c < 3


def check_wall(axis):
    width = WIDTH[axis]
    left, right = set(), set()
    for x in range(width):
        for c in range(11):
            if is_b(axis, x, c):
                right.update((x, c, b) for b in range(8))
            else:
                left.update((x, c, a) for a in range(3))

    # The fixed bulk applies to every edge with at least one end at depth
    # >= width. Remove its pre-matched boundary slots, checking uniqueness.
    def end(x, c, j):
        v, dc, _, b = DARTS[j]
        return x + v[axis], (c + dc) % 11, b

    cut_a = cut_b = 0
    for x in range(-7, width + 7):
        for c, group in BULK.items():
            for j in group:
                v, dc, a, b = DARTS[j]
                endpoint = end(x, c, j)
                y = endpoint[0]
                if x < width <= y:
                    left.remove((x, c, a))
                    cut_a += 1
                elif y < width <= x:
                    right.remove(endpoint)
                    cut_b += 1
    assert len(left) == len(right)

    text = Path(__file__).with_name("t11_walls.txt").read_text().splitlines()
    assert len(text) == 4 and len(text[axis]) == len(left)
    chosen = set()
    for u, letter in zip(sorted(left), text[axis]):
        j = ord(letter) - 65
        assert 0 <= j < 24
        x, c, a = u
        assert a == DARTS[j][2]
        right.remove(end(x, c, j))
        chosen.add((x, c, j))
    assert len(chosen) == len(left) and not right
    print(f"wall {axis}: width {width}, cut {cut_a}+{cut_b}, matched {len(chosen)}")
    return chosen


WIDTH = (36, 28, 28, 36)


def selected(walls, axis, x, c, j):
    y = x + DARTS[j][0][axis]
    if min(x, y) < 0:
        return False
    if max(x, y) >= WIDTH[axis]:
        return j in BULK.get(c, ())
    return (x, c, j) in walls[axis]


def correction(walls, i, j):
    # Tangential change in the j-direction in a wall of normal i.
    # Omit bulk arcs that start or end outside the half-space.
    inside = sum(DARTS[g][0][j] for _, _, g in walls[i])
    reference = sum(
        d[j] * (WIDTH[i] - abs(d[i]))
        for group in BULK.values()
        for g in group
        for d, _, _, _ in (DARTS[g],)
    )
    return inside - reference


def check_cut(walls, i, j):
    """Check external assignments and any listed edge certificates."""
    a, b = WIDTH[i] + 7, WIDTH[j] + 7
    occupied = set()
    type_at = {}
    n_left = n_right = 0
    for x in range(a + 7):
        for y in range(b + 7):
            if x < a - 7 and y < b - 7:
                continue
            start = (x < a and y < b)
            for g, (d, dc, left, right) in enumerate(DARTS):
                u, v = x + d[i], y + d[j]
                if min(u, v) < 0 or (u < a and v < b) == start:
                    continue
                for c in range(11):
                    if max(x, u) >= a:
                        ok = selected(walls, j, y, c, g)
                    else:
                        ok = selected(walls, i, x, c, g)
                    if not ok:
                        continue
                    if start:
                        site = x, y, c
                        slot = left
                        n_left += 1
                    else:
                        site = u, v, (c + dc) % 11
                        slot = 3 + right
                        n_right += 1
                    assert (site, slot) not in occupied
                    occupied.add((site, slot))
                    assert type_at.setdefault(site, start) == start
    # Comparing to the bulk restricted to this quadrant gives an
    # independent computation of the net outward flux.
    bulk_loss = sum(
        max(0, d[i]) * max(0, d[j])
        for group in BULK.values()
        for g in group
        for d, _, _, _ in (DARTS[g],)
    )
    assert bulk_loss == 64
    assert n_left - n_right == correction(walls, i, j) + correction(walls, j, i) - 64
    total = 11 * a * b
    num = 8 * total + n_left - n_right
    assert num % 11 == 0
    goal = num // 11
    assert sum(type_at.values()) <= goal <= total - sum(not x for x in type_at.values())
    print(f"edge {i}{j}: cut {n_left}+{n_right}, required A {goal} of {total}")
    if (i, j) in VERIFIED:
        verify_patch(i, j, a, b, occupied, goal)


VERIFIED = {(1, 2)}


def verify_patch(i, j, a, b, occupied, goal):
    code = Path(__file__).with_name(f"t11_edge{i}{j}.txt").read_text().splitlines()
    assert len(code) == a
    sites = {}
    interiors = set()
    for x, line in enumerate(code):
        pos = 0
        for y in range(b):
            for c in range(11):
                u = x, y, c
                sites[u] = (line[pos] != ".")
                if not sites[u]:
                    pos += 1
                    continue
                for slot in range(3):
                    letter = line[pos]
                    pos += 1
                    if letter == "-":
                        assert (u, slot) in occupied
                        continue
                    g = ord(letter) - 65
                    assert 0 <= g < 24
                    d, dc, left, right = DARTS[g]
                    assert left == slot
                    q = x + d[i], y + d[j], (c + dc) % 11
                    assert 0 <= q[0] < a and 0 <= q[1] < b
                    for v, s in ((u, slot), (q, 3 + right)):
                        assert (v, s) not in occupied
                        occupied.add((v, s))
                    interiors.add((x, y, c, g))
        assert pos == len(line)
    assert sum(sites.values()) == goal
    for u, state in sites.items():
        for slot in (range(3) if state else range(3, 11)):
            occupied.remove((u, slot))
    assert not occupied
    print(f"edge {i}{j}: verified {len(interiors)} internal edges")
    return interiors


if __name__ == "__main__":
    check_bulk()
    walls = [check_wall(i) for i in range(4)]
    for i, j in combinations(range(4), 2):
        check_cut(walls, i, j)
