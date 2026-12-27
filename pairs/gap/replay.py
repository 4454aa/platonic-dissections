"""Generate the full permutation list and verify the sparse lattice witnesses."""
from collections import Counter
from itertools import permutations, product
from pathlib import Path
from subprocess import run
import sys

HERE = Path(__file__).resolve().parent
I = (0, 1, 2, 3)
S = tuple(permutations(I))


def compose(a, b):
    return tuple(a[i] for i in b)


def inverse(a):
    return tuple(a.index(i) for i in I)


def representatives(r):
    labels = tuple(int(i >= r) for i in I)
    sym = [(s, inverse(a)) for s, a in product(S, repeat=2)
           if all(a[labels[i]] == labels[s[i]] for i in I)]
    rows = [[a for a in S if a[i] == labels[i]] for i in I]
    for p in product(*rows):
        same = []
        for s, u in sym:
            v = tuple(compose(u, compose(p[j], s)) for j in s)
            if v < p:
                break
            if v == p:
                same.append((s, u))
        else:
            for q in S:
                if all(compose(u, compose(q, s)) >= q for s, u in same):
                    yield (*p, q)


def cyclic_reflection(pack):
    a, b, c, d, e = pack
    if compose(inverse(b), a) != (1, 2, 0, 3):
        return False
    if compose(inverse(c), a) != (2, 0, 1, 3):
        return False
    i, j = e.index(0), d.index(0)
    if i == j or i == 3 or j == 3:
        return False
    h = compose(inverse(e), d)
    return h == tuple(j if k == i else i if k == j else k for k in I)


def lattice(packs):
    proven = {}
    count = 0
    for line in (HERE / "lattice.txt").read_text().splitlines():
        row, e, *weights = line.split()
        row, e = int(row), int(e)
        assert 0 <= row < len(packs) and e in I
        assert row not in proven
        p = packs[row]
        coefs = Counter()
        constant = 0
        for item in weights:
            digits, number = item.split(":")
            i, a, b, c = map(int, digits)
            w = int(number)
            assert i in I and min(a, b, c) >= 0
            y = (a, b, c)
            y = y[:i] + (0,) + y[i:]
            constant -= w
            for k, perm in enumerate(p):
                j = perm[i]
                h = e if k == 4 else int(k == 3)
                z = tuple(y[perm.index(t)] - int(t == h and h != j) for t in I)
                if min(z) < 0:
                    continue
                if j == 0 and not any(z):
                    constant += w
                else:
                    coefs[j, z] += w
        assert constant > 0 and all(v >= 0 for v in coefs.values())
        proven[row] = e
        count += len(weights)
    print(f"lattice certificates={len(proven)} rows={count}")
    return proven


def data(r):
    packs = tuple(representatives(r))
    assert len(packs) == (1992 if r == 2 else 2616)
    special = set()
    pure = {}
    if r == 3:
        special = {j for j, p in enumerate(packs) if cyclic_reflection(p)}
        pure = lattice(packs)
        assert not special.intersection(pure)
    print(f"r={r} representatives={len(packs)} cyclic={sorted(special)}")
    rows, expected = {}, {}
    for j, p in enumerate(packs):
        if j in special:
            continue
        digits = " ".join("".join(map(str, a)) for a in p)
        rows[j] = f"{j} {pure.get(j, -1)} {digits}\n"
        same = (p[4].index(0) < r) == (p[4].index(1) < r)
        expected[j] = 5 if same else 4 if r == 2 else 2
    return rows, expected


def replay(r, program):
    rows, expected = data(r)
    process = run([program, str(r)], text=True, check=True, stdout=-1,
                  input="".join(rows.values()))
    seen = set()
    sums = [0] * 6
    maxdepth = maxden = 0
    for line in process.stdout.splitlines():
        row, *counts, depth, den = map(int, line.split())
        assert row not in seen and row in rows
        seen.add(row)
        assert len(counts) == 6 and counts[0] == expected[row]
        for i, n in enumerate(counts):
            assert n >= 0
            sums[i] += n
        maxdepth = max(maxdepth, depth)
        maxden = max(maxden, den)
    assert seen == set(rows)
    names = "branches cycles cuts faces lattice conflicts".split()
    print(f"checked={len(seen)}", *(f"{k}={v}" for k, v in zip(names, sums)))
    print(f"max-depth={maxdepth} max-denominator={maxden}")


if __name__ == "__main__":
    assert __debug__
    for r in (2, 3):
        replay(r, str(Path(sys.argv[1]).resolve()))
    print("PASS")
