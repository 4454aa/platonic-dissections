"""Integer-only verification of a 51-part regular octahedron dissection."""
from itertools import permutations, product
import json
from pathlib import Path

CERT = Path(__file__).with_name("octa51.json")
SHIFT = (5, 2, 1)


def require(condition, *message):
    if not condition:
        raise ValueError(*message)


def cosets():
    # Signed entries in the three rows. R(x,y,z)=(-y,z,-x).
    all_rows = {tuple(s*t for s,t in zip(signs, axes))
                for signs in product((-1, 1), repeat=3)
                for axes in permutations((1, 2, 3))}
    blocks = []
    while all_rows:
        a,b,c = min(all_rows)
        orbit = sorted(((a,b,c), (-b,c,-a), (-c,-a,b)))
        for h in orbit:
            all_rows.remove(h)
        blocks.append(orbit)
    require(len(blocks) == 16, "angular orbits")
    return blocks


def cells():
    for t in (0, 1):
        for q in product(range(-66-t, 68, 2), repeat=3):
            if sum(map(abs,q)) < 68 and (t or sum(q) % 4 == 2):
                yield q


def verify():
    blocks = cosets()
    universe = set(cells())
    require(len(universe) == 78574, "size")
    octa = sum(p[0] % 2 == 0 for p in universe)
    require(octa == 26214, "octahedron count")
    rows = json.loads(CERT.read_text())
    require(len(rows) == 4622, "record count")

    def take(q):
        require(q in universe, "outside or repeated", q)
        universe.remove(q)

    for rec in rows:
        require(len(rec) == 4 and all(type(i) is int for i in rec), "record", rec)
        *q, code = rec
        require(0 <= code < 3**16, "code", code)
        take(tuple(q))
        for block in blocks:
            code, digit = divmod(code, 3)
            h = block[digit]
            p = q[:]
            for a, d in zip(h, SHIFT):
                p[abs(a)-1] -= (2*d if a > 0 else -2*d)
            take(tuple(p))
    require(not universe, "omissions", len(universe))
    print("PASS O51  4622 stars  73952 leaves  78574 cells")


if __name__ == "__main__":
    verify()
