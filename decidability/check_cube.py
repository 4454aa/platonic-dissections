"""Finite checks for cube.md. Run python3 -B check_cube.py (no packages)."""
import json
from itertools import product
from pathlib import Path

SIGNS = (-1, 1)
SHAPES = [[(0, 0)]]
SHAPES += [[(0, 0), (1, s), (2, 0)] for s in SIGNS]
SHAPES += [[(0, 0), (s, 1), (0, 2)] for s in SIGNS]
SHAPES += [[(0, 0), (1, s)] for s in SIGNS]


def patches():
    data = json.loads(Path(__file__).with_name("cube-patches.json").read_text())
    assert (data["w"], data["h"], data["l"], data["t"], data["b"]) == (12, 18, 3, 3, 4)
    assert len(data["rows"]) == 42
    grid = set(product(range(12), range(18)))
    for (i, j, shape), code in zip(product(range(3), range(2), SHAPES), data["rows"]):
        holes = {(3+i+x, 3+j+y+4*z) for x, y in shape for z in range(3)}
        assert len(holes) == 3*len(shape) and holes <= grid
        rest = grid-holes
        assert len(code) == len(rest)
        for k in range(0, len(code), 3):
            pos, mask = divmod(int(code[k:k+3], 16), 4)
            y, x = divmod(pos, 12)
            a, b = 2*(mask & 1)-1, (mask & 2)-1
            tile = {(x, y), (x+a, y+a), (x+b, y-b)}
            assert len(tile) == 3 and tile <= rest
            rest -= tile
        assert not rest
    print("42 background repairs, every remaining site covered once")


def step(p, d):
    return tuple(a+b for a, b in zip(p, d))


def line(p, a, segments):
    """Paired V steps. Segments are given in V coordinates (X,Y)."""
    out = [p]
    for x, y in segments:
        assert (x == 0) ^ (y == 0)
        assert x % 2 == y % 2 == 0
        dx, dy = (x > 0)-(x < 0), (y > 0)-(y < 0)
        for _ in range((abs(x)+abs(y))//2):
            out.append(step(out[-1], (dx+a*dy, dy+a*dx)))
            out.append(step(out[-1], (dx-a*dy, dy-a*dx)))
    return out


def validate(path, alpha):
    assert len(set(path)) == len(path)
    for p, r in zip(path, path[1:]):
        x, y = r[0]-p[0], r[1]-p[1]
        assert abs(x) == abs(y) == 1 and x*y == alpha
        alpha *= -1


def templates():
    # A test size suffices for the local overlaps at elbows.
    L, Y = 60, 36
    anchors = [(-L, Y), (0, Y), (L, Y)]
    eq = [line((0, 0), 1, [(-L, 0), (0, Y)]),
          line((0, 0), 1, [(0, Y)]),
          line((0, 0), -1, [(L, 0), (0, Y)])]
    for p, a, target in zip(eq, (1, 1, -1), anchors):
        validate(p, a)
        assert p[-1] == target and (len(p)-1) % 3 == 0
    assert len(set().union(*eq)) == sum(map(len, eq))-2
    for left, mid, right in product(SIGNS, repeat=3):
        center = [(-1, 1)] + (line((-2, 2), 1, [(2, 0), (0, Y-2)]) if mid == 1
                              else line((0, 2), -1, [(0, Y-2)]))
        routes = [line((-2, 0), left, [(2-L, 0), (0, Y)]), center,
                  line((0, 0), right, [(L, 0), (0, Y)])]
        assert len(set().union(*routes)) == sum(map(len, routes))
        for route, alpha, target in zip(routes, (left, -mid, right), anchors):
            validate(route, alpha)
            assert route[-1] == target
            assert len(route) % 2 == (route is not center)
            assert {(len(route)-1+2*d) % 3 for d in (0, 2, 4)} == {0, 1, 2}
    for a in SIGNS:
        for d in (2, 4):
            validate(line((0, 0), a, [(0, Y), (d, 0), (0, Y), (-d, 0), (0, Y)]), a)
        for sign in SIGNS:
            for swap in (False, True):
                def coords(seq):
                    return [(y, x) if swap else (x, y) for x, y in seq]
                validate(line((0, 0), a, coords([(0, Y), (2*sign, 0), (0, Y)])), a)
                for d in (L, -L):
                    seq = [(0, Y), (d, 0), (0, Y), (-d, 0), (0, Y)]
                    validate(line((0, 0), a, coords(seq)), a)
                    validate(line((0, 0), a, coords([(0, d), (Y, 0), (0, -d)])), a)
    print("All 8 variable templates, equation star, length corrections and bends")


# x=(a+bq,c+dq), z omitted. An element of F acts on the two coordinate
# pairs and reverses z if and only if it swaps those pairs.
F = list(product(SIGNS, SIGNS, (0, 1)))
I = (1, 1, 0)
Z = (0, 0, 0, 0)
v = (1, 0, 0, 1)
def act(g, p):
    s, t, swap = g
    a, b, c, d = p
    if swap:
        a, b, c, d = c, d, a, b
    return s*a, s*b, t*c, t*d


def mul(f, g):
    s, t, w = f
    a, b, u = g
    if w:
        a, b = b, a
    return s*a, t*b, w ^ u


def compose(A, B):
    f, x = A
    g, y = B
    return mul(f, g), step(x, act(f, y))


def switches():
    G = [(g, Z) for g in F if g[0] == g[1]] + [(g, act(g, v)) for g in F]
    U, V = [], []
    for s, t in product(SIGNS, repeat=2):
        U.append(((s, 0, 0, s), (t, 0, 0, -t)))
        V.append(((0, s, s, 0), (0, t, -t, 0)))
    label = {p: [g for g in F if act(g, p) == v] for p in set(sum(U+V, ()))}
    assert len(label) == 8 and all(len(L) == 1 for L in label.values())

    def side(X, Y):
        return [compose((label[e][0], Z), (I, y)) for e in X for y in (Z, *Y)]

    adj = {g: set() for g in G}
    for X, Y in product(U, V):
        assert len({step(x, y) for x in (Z, *X) for y in (Z, *Y)}) == 9
        l, r = side(X, Y), side(Y, X)
        assert len(set(l+r)) == 12
        A = {compose(g, a): g for g in G for a in l}
        B = {compose(g, b): g for g in G for b in r}
        assert len(A) == 72 and A.keys() == B.keys()
        for x in A:
            adj[A[x]].add(B[x])
            adj[B[x]].add(A[x])
    reached = {G[0]}
    while True:
        u = reached.union(*(adj[g] for g in reached))
        if u == reached:
            break
        reached = u
    assert len(reached) == 12
    alt = [g for g in F if g[0]*g[1] == (-1)**g[2]]
    mixed = [label[U[0][0]][0], label[V[0][1]][0]]
    assert {mul(g, mixed[0]) for g in alt} == {mul(g, mixed[1]) for g in alt}
    print("16 switches, 1152 pairings, all 12 placements connected, mixed pair checked")


def gates():
    def times_q(pair):
        a, b = pair
        return b, a-b
    def positive(a, b):
        # sign of 2a-b+b sqrt(5) determined by integer comparisons
        t = 2*a-b
        if b == 0:
            return t > 0
        if b > 0:
            return t >= 0 or 5*b*b > t*t
        return t > 0 and t*t > 5*b*b
    W = (6, 0)
    for _ in range(40):
        W = times_q(W)
    assert positive(*W) and positive(1-10**7*W[0], -10**7*W[1])
    plus = times_q(W)
    minus = tuple(a-b for a, b in zip(plus, W))
    assert positive(*plus) and not positive(*minus)
    assert plus[0]*minus[0] > 0  # reverse the macro order on the second branch
    for a, b in (plus, minus):
        assert a*b < 0 and a % 6 == b % 6 == 0
        assert (abs(a)+abs(b)+1200) % 3 == 0
    print("W = 6q^40 < 10^-7, both gate displacements verified over Z[q]")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions. Run without -O.")
    patches()
    templates()
    gates()
    switches()
