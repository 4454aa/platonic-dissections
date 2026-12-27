"""Check the unit-edge assembly and the exceptional frequencies of even.md.

No SAT or floating-point computation is used. A primitive kth root is represented
by the class of t modulo its cyclotomic polynomial. Integers index powers of t.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def add(a, b, t=1):
    return tuple(i + t * j for i, j in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def act(p, a):
    out = [None] * len(a)
    for i, j in enumerate(p):
        out[j] = a[i]
    return tuple(out)


def compose(p, q):
    return tuple(p[j] for j in q)


Z = (0, 0, 0, 0)
V = tuple(tuple((j == i) - (j == (i+1) % 4) for j in range(4)) for i in range(4))
G = tuple(tuple((t + sign*i) % 4 for i in range(4))
          for sign in (1, -1) for t in range(4))
H = G[:4]


def shapes():
    for a in V:
        yield "rod", [(Z, a), (a, neg(a))]
    b = V[2]
    for a in (V[0], V[1], V[3]):
        yield "rectangle", [(Z, a), (b, a), (b, neg(b)), (add(a, b), neg(b))]
    A, B, C, D = V[1], V[0], V[3], V[2]
    P = add(A, B)
    yield "skew", [(Z, A), (P, neg(B)), (P, C), (Z, neg(D))]


def assemble(edges, E):
    """Use the actual maps on atoms in one G-coset, then undo each label."""
    outputs = Counter()
    moves = [(g, t) for g in H for t in (0, 1)] + [(g, f) for g in G for f in E]
    for start, d in edges:
        alpha, = (g for g in G if act(g, d) == V[0])
        origin = act(alpha, start)
        for g, t in moves:
            dest = act(g, add(origin, V[0], t))
            label = compose(g, alpha)
            raw = tuple(dest[j] for j in label)
            outputs[raw, label] += 1
    cells = {x for x, label in outputs}
    require(len(cells) == len(edges) * (len(E)+1), "coincident tails")
    require(all(outputs[w, p] == 1 for w in cells for p in G),
            "some position/order absent or duplicated")
    return cells


def project(w, eps):
    return w[0], -eps * w[3], w[0] + w[1]


def geometry(kind, cells, k, eps):
    S = {project(w, eps) for w in cells}
    require(len(S) == len(cells), "projection")
    for line in zip(*S):
        require(max(line) - min(line) < k, ("span", kind, line))
    rows = defaultdict(set)
    for x, y, z in S:
        rows[z].add((x, y))
    horizontal = []
    if len(rows) > 1:
        for z, row in rows.items():
            if len({x for x, y in row}) > 1:
                require(len({y for x, y in row}) == 1, ("mixed", kind, z))
                horizontal.append(z)
    require(horizontal == ([1] if kind == "skew" else []), "row shape")
    return S


def divmod_monic(p, q):
    rem = list(p)
    out = [0] * max(len(p) + 1 - len(q), 0)
    while len(rem) >= len(q):
        a = rem[-1]
        d = len(rem) - len(q)
        out[d] = a
        for i, b in enumerate(q):
            rem[i+d] -= a*b
        rem.pop()
    return out, rem


@lru_cache(None)
def cyclotomic(k):
    p = [-1] + [0] * (k - 1) + [1]
    for j in range(1, k):
        if k % j == 0:
            p, rem = divmod_monic(p, cyclotomic(j))
            require(not any(rem), "cyclotomic")
    return tuple(p)


def vanishes(k, exps):
    coeff = [0] * k
    for j in exps:
        coeff[j % k] += 1
    return not any(divmod_monic(coeff, cyclotomic(k))[1])


def fourier(k, eps, sets):
    """Classify zeros by direct exact evaluation of *physical* shapes."""
    exceptional = []
    for i, j, t in product(range(1, k), repeat=3):
        if (i + eps*j + t) % k == 0:
            continue  # the fourth straight bar then has nonzero sum
        # sets[4:7] are the planar rings, and sets[7] is the skew ring.
        if not all(vanishes(k, (x*i + y*j + z*t for x, y, z in S)) for S in sets[4:]):
            continue
        exceptional.append((i, j, t))
        for c in (0, 1, 2) if eps == 1 else (0, -1, -2):
            require(vanishes(k, (i*x + j*y + t*z
                                 for z in range(k) for x in range((z+1) % k)
                                 for y in range((c+eps*z) % k))),
                    ("nonzero target", k, eps, i, j, t, c))
    require(all(i == t == (eps*j) % k and 4*i % k == 0 and 2*i % k != 0
                for i, j, t in exceptional), ("unexpected frequency", k, exceptional))
    return len(exceptional)


def port_test(k, row, horizontal, xshift, yshift):
    """Check each cross-collector layer separately as a set of unit sites.

    The receiving chamber is 2k by 2k. The active arm has a port of length
    k beyond it. Other ports and the perpendicular arm are separate tables.
    """
    points = {(x+xshift, y+yshift) for x, y in row}
    if horizontal:
        points = {(y, x) for x, y in points}
    x0, = {x for x, y in points}
    ys = {y for x, y in points}
    require(0 <= min(ys) <= max(ys) < 2*k and 0 <= x0 < 2*k, "port extent")
    p = x0 + 3*k
    available = set(product(range(p), range(2*k))) | {(p, y) for y in ys}
    for x in range(x0):
        for start in (0, k):
            for j in range(k):
                available.remove((x, start+j))
    for y in range(2*k):
        for start in range(x0 + (y in ys), p + (y in ys), k):
            for j in range(k):
                available.remove((start+j, y))
    require(available == points, "collector")


def main():
    tested = 0
    for r in range(2, 17):
        k = 2 * r
        E = tuple(range(1-r, 0)) if not r % 2 else tuple(
            i for i in range(1-r, r, 2) if i)
        require(Counter(E + (0, 1) + tuple(1-f for f in E))
                == Counter(range(1-r, r+1)), "tail partition")
        lifted = [(kind, assemble(edges, E)) for kind, edges in shapes()]
        for eps in (-1, 1):
            sets = [geometry(kind, cells, k, eps) for kind, cells in lifted]
            if r <= 6:
                for S in sets:
                    rows = defaultdict(set)
                    for x, y, z in S:
                        rows[z].add((x, y))
                    if len(rows) < 2:
                        continue
                    for row in rows.values():
                        horizontal = len({x for x, y in row}) > 1
                        for sx, sy in ((r, r), (2*r-1, 2*r-1)):
                            port_test(k, row, horizontal, sx, sy)
                            tested += 1
            if eps == -1:
                count = fourier(k, eps, sets)
            else:
                require(count == fourier(k, eps, sets), "sign mismatch")
        print(f"r={r:2d}, {8*r:3d} parts, surviving frequencies {count} per solid")
    print(f"All unit-edge, assembly, slicing and Fourier checks passed, {tested} port tests")


if __name__ == "__main__":
    main()
