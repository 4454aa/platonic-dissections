"""Finite case reduction for the aligned 2+2 gap theorem. Standard library only."""
from itertools import permutations, product, combinations
from pathlib import Path
from subprocess import run
import sys

I = (0, 1, 2, 3)
S = tuple(permutations(I))
labels = (0, 0, 1, 1)


def compose(a, b):
    return tuple(a[i] for i in b)


def inverse(a):
    return tuple(a.index(i) for i in I)


def representatives():
    """p_i maps mother indices to source indices. q is the fifth map."""
    sym = [(s, inverse(r)) for s, r in product(S, repeat=2)
           if all(r[labels[i]] == labels[s[i]] for i in I)]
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
                    yield p, q


def forced(p):
    matched = {(labels[i], p[i][j]) for i in I for j in I
               if i != j and p[j][i] < 2}
    return tuple((i, j) for i in I for j in I if i != j and
                 p[j][i] >= 2 and (labels[i], p[i][j]) in matched)


def geometry(p, q):
    """Return the bit mask of the active coordinates required to be 1/2."""
    pairs = forced(p)
    for (i, j), (k, l) in combinations(pairs, 2):
        if i == k:
            return None
        if j != k and i != l:
            return None
        if i == l and j == k and q[i] >= 2 and q[k] >= 2:
            return None
    mask = 0
    for i, j in pairs:
        if q[i] < 2:
            if q[j] < 2:
                return None
            mask |= 1 << q[i]
    return mask


def as_text(p, q):
    return " ".join("".join(map(str, v)) for v in (*p, q))


# Last cases in the proof.  The two vectors are tested on every ray.
A = ("0123 1032 0213 3021", "0213 2031 0213 3021")
B = ("0132", "1032", "2301", "2310")
C = ("0123 2031 0312 3201",)
E = ("1023", "1032")
expected = {a + " " + b: 1 for a, b in product(A, B)}
expected.update({a + " " + b: 2 for a, b in product(C, E)})


def main():
    assert __debug__
    data = {}
    cases = 0
    for i, (p, q) in enumerate(representatives()):
        cases += 1
        mask = geometry(p, q)
        if mask is not None:
            data[i] = (as_text(p, q), mask)
    print(f"representatives={cases} after-geometry={len(data)}")
    raw = "".join(f"{i} {mask} {s}\n" for i, (s, mask) in data.items())
    result = run([str(Path(sys.argv[1]).resolve())], text=True,
                 input=raw, stdout=-1, check=True)
    seen, remaining = set(), {}
    nodes = 0
    for line in result.stdout.splitlines():
        typ, index, *terms = line.split()
        i = int(index)
        assert i in data
        if typ == "done":
            assert i not in seen and len(terms) == 1
            seen.add(i)
            nodes += int(terms[0])
            continue
        assert typ == "singular" and terms
        s = data[i][0]
        assert s in expected, line
        for ray in terms:
            m, a, b, c = map(int, ray.split(","))
            if expected[s] == 1:
                assert m == 2*a == 2*b and c == 0
            else:
                assert a == b == 0
        remaining[s] = remaining.get(s, 0) + 1
    assert seen == set(data)
    assert set(remaining) == set(expected)
    print(f"nodes={nodes} singular-cones={sum(remaining.values())}")
    for s in sorted(remaining):
        print(f"type={expected[s]} {s} cones={remaining[s]}")
    print("PASS")


if __name__ == "__main__":
    main()
