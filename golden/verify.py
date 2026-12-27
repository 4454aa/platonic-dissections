"""Exact finite checks for 16, 48 and 240 congruent pieces. Python 3.10+."""
from dataclasses import dataclass
from itertools import combinations, product


@dataclass(frozen=True)
class Z:
    """a + b*phi, phi^2 = phi + 1."""
    a: int
    b: int = 0

    def __add__(self, other):
        return Z(self.a + other.a, self.b + other.b)

    def __neg__(self):
        return Z(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        return Z(self.a * other.a + self.b * other.b,
                 self.a * other.b + self.b * other.a + self.b * other.b)

    def sign(self):
        # twice the value = u + b*sqrt(5)
        u, b = 2 * self.a + self.b, self.b
        if u * b >= 0:
            return (u + b > 0) - (u + b < 0)
        return (1 if u > 0 else -1) * (1 if u * u > 5 * b * b else -1)

    def half(self):
        assert self.a % 2 == self.b % 2 == 0
        return Z(self.a // 2, self.b // 2)


zero, one, p = Z(0), Z(1), Z(0, 1)
q = p - one
O = (zero,) * 3


def dot(x, y):
    return sum((u * v for u, v in zip(x, y)), zero)


def sub(x, y):
    return tuple(u - v for u, v in zip(x, y))


def plus(x, y):
    return tuple(u + v for u, v in zip(x, y))


def neg(x):
    return tuple(-u for u in x)


def cross(x, y):
    return tuple(x[i - 2] * y[i - 1] - x[i - 1] * y[i - 2] for i in range(3))


def cyc(x, j=1):
    j %= 3
    return x[j:] + x[:j]


def signs(x):
    return set(product(*[(u, -u) for u in x]))


def orbit(x):
    return set().union(*(signs(cyc(x, j)) for j in range(3)))


D = orbit((one, one, one)) | orbit((zero, q, p))
I = orbit((zero, p, one))
d = (one, -p, q)
E = [signs(cyc(d, -j)) for j in range(3)]
roots = orbit(d)
axes = orbit((Z(2), zero, zero))


def reflect(x):
    v = sub(d, (Z(2), zero, zero))
    assert dot(v, v) == Z(4)
    c = dot(x, v)
    return tuple((u + u - c * a).half() for u, a in zip(x, v))


def check_hull(V, N, order, size):
    assert len(V) == size
    faces = {}
    for n in N:
        assert all((p * p - dot(n, x)).sign() >= 0 for x in V)
        F = frozenset(x for x in V if dot(n, x) == p * p)
        assert len(F) == order
        # The vertices lie on a circle. Each has the same two adjacent
        # shortest chords, hence the same step around that circle.
        dist = {dot(sub(x, y), sub(x, y)) for x, y in combinations(F, 2)}
        assert len(dist) == order // 2
        for x in F:
            assert all(sum(dot(sub(x, y), sub(x, y)) == t for y in F) == 2 for t in dist)
        faces[n] = F
    hull = set()
    for x, y, z in combinations(V, 3):
        a = cross(sub(y, x), sub(z, x))
        assert a != O
        t = {w: dot(a, sub(w, x)).sign() for w in V}
        if 1 not in t.values() or -1 not in t.values():
            hull.add(frozenset(w for w in V if t[w] == 0))
    assert len(hull) == len(N) and hull == set(faces.values())
    assert 2 * order * len(hull) == 120
    assert {reflect(x) for x in V} == V


def check_boundary(V, N):
    counts = [0, 0, 0]
    for v in V:
        active = [n for n in N if dot(n, v) == p * p]
        for n in active:
            zero_coord = zero in n
            if zero_coord:
                assert any(all(dot(s, n) != zero for s in F) for F in E)
            for i, layers in enumerate((E, [roots], [roots | axes])):
                for F in layers:
                    # One direction at least strictly inward for n,
                    # weakly inward for every facet through v.
                    assert any(dot(s, n).sign() < 0 and
                               all(dot(s, m).sign() <= 0 for m in active) for s in F)
            counts[0] += 1
        for k in range(1, len(active) + 1):
            for J in combinations(active, k):
                for i, layers in enumerate((E, [roots], [roots | axes])):
                    tangent = i == 0 and any(zero in n for n in J)
                    diffs = set()
                    for F in layers:
                        ok = [s for s in F if all(dot(s, m).sign() <= 0 for m in active)
                              and (tangent or any(dot(s, n).sign() < 0 for n in J))]
                        assert ok
                        diffs.update(sub(s, ok[0]) for s in ok)
                    for n in J:
                        assert any(dot(u, n) != zero for u in diffs)
                        counts[2] += 1
                counts[1] += 1
    return tuple(counts)


def main():
    if not __debug__:
        raise SystemExit("Run without -O, all assertions are required.")
    assert len(roots) == 24 and all(len(F) == 8 for F in E)
    assert len(axes) == 6 and (roots & axes) == set()
    assert all(dot(s, s) == Z(4) for s in roots | axes)
    assert reflect(d) == (Z(2), zero, zero)
    assert {reflect(s) for s in roots | axes} == roots | axes
    assert plus(plus(d, cyc(d)), cyc(d, 2)) == O
    # Every generator 2*e_i or 2*phi*e_i is a same-layer difference.
    differences = {sub(s, t) for F in E for s in F for t in F}
    assert axes | orbit((p + p, zero, zero)) <= differences
    for name, V, N, order, size in (("D", D, I, 5, 20), ("I", I, D, 3, 12)):
        check_hull(V, N, order, size)
        c = check_boundary(V, N)
        print(f"{name}: {len(V)} vertices, {len(N)} facets. "
              f"Incidences, nonempty subsets, directional tests = {c}")
    print("All golden-coordinate checks passed.")


if __name__ == "__main__":
    main()
