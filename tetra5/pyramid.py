"""Two tiny rational polytopes in pyramid.md, using the Python standard library."""
from fractions import Fraction as F
from itertools import combinations

if not __debug__:
    raise RuntimeError("Assertions are required.")


def intersection(rows):
    m = [list(map(F, row)) for row in rows]
    n = len(m)
    for j in range(n):
        i = next((k for k in range(j, n) if m[k][j]), None)
        if i is None:
            return None
        m[j], m[i] = m[i], m[j]
        r = m[j][j]
        m[j] = [v/r for v in m[j]]
        for k in range(n):
            if k != j:
                m[k] = [a - m[k][j]*b for a, b in zip(m[k], m[j])]
    return tuple(row[-1] for row in m)


def check(rows, n):
    vertices = set()
    for subset in combinations(rows, n):
        v = intersection(subset)
        if v is not None and all(
                sum(a*b for a, b in zip(row, v)) <= row[-1] for row in rows):
            vertices.add(v)
    largest = max(sum(x*x for x in v) + sum(v)**2 for v in vertices)
    print(f"dimension {n}, vertices {len(vertices)}, maximum {largest}")
    assert largest == F(54200, 117649) < F(1, 2)


r = F(30, 7)
check([(3, 12, 13, r), (13, 3, 12, r),
       (-1, 0, 0, 0), (0, -1, 0, 0), (0, 0, -1, 0)], 3)
rows = [(3, 12, r), (13, 3, r), (1, -1, F(5, 7))]
check(rows + [(-a, -b, d) for a, b, d in rows], 2)
print("PASS")
