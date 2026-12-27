"""Audit the rational volume estimate in icosa_vertices.md."""
from fractions import Fraction as Q
from itertools import combinations


def dot(x, y):
    return sum(u * v for u, v in zip(x, y))


def cross(x, y):
    return tuple(x[i-2] * y[i-1] - x[i-1] * y[i-2] for i in range(3))


def minus(x, y):
    return tuple(a - b for a, b in zip(x, y))


def main():
    s = Q(7, 12)
    normals = ((-1, 0, 0), (0, -1, 0), (0, 0, -1), (1, 1, 1),
               (-2, Q(6, 5), Q(-13, 4)), (Q(6, 5), Q(16, 5), Q(22, 5)))
    bounds = (0, 0, 0, s, 0, 4 - 4*s)
    vertices = ((0, 0, 0), (0, 0, Q(25, 66)), (0, Q(1625, 4704), Q(25, 196)),
                (s, 0, 0), (Q(9, 32), 0, Q(29, 96)), (Q(7, 32), Q(35, 96), 0),
                (Q(173, 1274), Q(2965, 7644), Q(38, 637)))
    found = set()
    for i, j, k in combinations(range(6), 3):
        a, b, c = (normals[t] for t in (i, j, k))
        det = dot(a, cross(b, c))
        if det == 0:
            continue
        x = tuple(Q(bounds[i] * v + bounds[j] * w + bounds[k] * u, det)
                  for v, w, u in zip(cross(b, c), cross(c, a), cross(a, b)))
        if all(dot(x, n) <= h for n, h in zip(normals, bounds)):
            found.add(x)
    assert found == set(vertices)
    faces = ((3, 4, 6, 5), (0, 2, 6, 5), (4, 1, 2, 6))
    coefficients = []
    for face, n, h in zip(faces, normals[3:], bounds[3:]):
        pts = [vertices[i] for i in face]
        assert set(pts) == {x for x in vertices if dot(n, x) == h}
        signs = set()
        area2 = 0
        for x, y in zip(pts, pts[1:] + pts[:1]):
            for z in pts:
                if z != x and z != y:
                    v = dot(n, cross(minus(y, x), minus(z, x)))
                    assert v != 0
                    signs.add(v > 0)
            area2 += cross(x, y)[0]
        assert len(signs) == 1
        coefficients.append(3 * abs(Q(area2, n[0])))
    w = sum(x*h for x, h in zip(coefficients, bounds[3:])) / 3
    ds, da = coefficients[0] - 4*coefficients[2], coefficients[1] - coefficients[2]
    bound = w * (1 + ds * (Q(1, 2) - s) / (3*w))**3
    print("facet coefficients", *(str(x) for x in coefficients))
    print("volume fraction", w)
    print("upper bound", bound)
    assert ds < 0 and da < 0 and bound < Q(141, 1000) < Q(1, 7)
    print("PASS")


if __name__ == "__main__":
    main()
