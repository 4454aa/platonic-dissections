"""Check the O27 certificate with integer arithmetic and the Python standard library."""
import json
from itertools import permutations, product
from pathlib import Path

FILE = Path(__file__).with_name("octa27.json")


def require(ok, *args):
    if not ok:
        raise ValueError(*args)


def cosets():
    # One representative per cyclic orbit. Its least row starts with the
    # numerically smallest of the three signed entries.
    result = []
    for a, b, c in permutations((1, 2, 3)):
        for i, j, k in product((-1, 1), repeat=3):
            if i*j*k != (1 if (b-a) % 3 == 1 else -1):
                continue
            x, y, z = i*a, j*b, k*c
            if x == min(x, y, z):
                result.append(sorted(((x, y, z), (y, z, x), (z, x, y))))
    require(len(result) == 8, "cosets")
    return sorted(result)


def valid(p):
    x, y, z = p
    return (abs(x)+abs(y)+abs(z) < 54 and x % 2 == y % 2 == z % 2
            and (x % 2 == 1 or (x+y+z) % 4 == 0))


def verify():
    blocks = cosets()
    seen = set()
    rows = json.loads(FILE.read_text())
    require(len(rows) == 4371, "record count")

    def take(p):
        require(valid(p), "outside", p)
        require(p not in seen, "duplicate", p)
        seen.add(p)

    for row in rows:
        require(len(row) == 4 and all(type(t) is int for t in row), "invalid", row)
        *q, code = row
        require(0 <= code < 3**8, "code", row)
        take(tuple(q))
        for block in blocks:
            code, r = divmod(code, 3)
            a, b, c = block[r]
            # p = q - 2 h^(-1)(3,0,-1), h in signed row notation.
            p = q[:]
            p[abs(a)-1] += -6 if a > 0 else 6
            p[abs(c)-1] += 2 if c > 0 else -2
            take(tuple(p))

    target = {p for p in product(range(-53, 54), repeat=3) if valid(p)}
    require(seen == target, "uncovered", len(target-seen))
    octa = sum(p[0] % 2 == 0 for p in seen)
    require((octa, len(seen)-octa) == (13131, 26208), "cell counts")
    print("PASS O27  4371 stars  34968 leaves  39339 cells")


if __name__ == "__main__":
    verify()
