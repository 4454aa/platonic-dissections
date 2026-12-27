"""Recheck the finite certificates for D18, using only Python 3.10+."""
from collections import Counter
from itertools import product, permutations
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "golden"))
from verify import (I, D, zero, one, p, q, Z, neg, cyc, dot, cross, sub, reflect,
                    check_hull)


def vec_key(v):
    return tuple((a.a, a.b) for a in v)


# A permutation represents the action on twelve vertices, then on twenty.
V = tuple(sorted(I, key=vec_key)) + tuple(sorted(D, key=vec_key))


def perm(f):
    a = tuple(V.index(f(v)) for v in V)
    assert sorted(a) == list(range(len(V)))
    return a


def mul(a, b):
    return tuple(a[j] for j in b)


id0 = tuple(range(len(V)))
A = perm(lambda v: (-v[0], v[1], -v[2]))
B = perm(lambda v: (-v[0], -v[1], v[2]))
C = perm(cyc)
R = perm(lambda v: (lambda x: (-x[0], x[1], x[2]))(reflect(v)))
K = {mul(c, k) for c in (id0, C, mul(C, C)) for k in (id0, A, B, mul(A, B))}
H = {mul(c, k) for c in (id0, C, mul(C, C)) for k in (id0, mul(A, B))}
G = sorted({mul(k, r) for k in K for r in (id0, R)})
while True:
    enlarged = set(G) | {mul(g, s) for g in G for s in (C, A, B, R)}
    if len(enlarged) == len(G):
        break
    G = sorted(enlarged)

U, T, W = (one, zero, p), (-one, zero, p), (zero, p, one)
d = neg(U)
D0 = tuple(V.index(v) for v in (U, T, W))
CAP = (3, 5, 7, 9, 11, 14, 16)


def shapes():
    yield "rod", {(i, 0, 0) for i in range(3)}, 1
    yield "corner", {(i, j, 0) for i, j in product(range(8), repeat=2)
                     if i or j}, 1
    for length in (15, 16, 17):
        yield f"strip{length}", {(0, j-w, w) for w in range(3)
                                  for j in range(length)}, 1
    cap = {(-i, j-w, w) for i, n in enumerate(CAP)
           for w in range(3) for j in range(n)}
    for sign in (1, -1):
        yield f"cap{sign:+d}", cap, sign


def cover(name, points, sign, cert, basis=(U,T,W), centres=H, shift=R):
    # Entries [u,t,w,g] mean one prototype atom at g(x), over site x.
    # Test all eighteen images directly, with no sheet solver.
    axes = tuple(V.index(v if sign == 1 else neg(v)) for v in basis)
    occ = Counter()
    for u, t, w, g in cert:
        assert all(type(z) is int for z in (u, t, w, g)) and 0 <= g < len(G)
        x, a = (u, t, w), G[g]
        assert x in points
        for h in centres:
            occ[x, mul(h, a)] += 1
        dv = V[a.index(V.index(d))]
        direction = [(j, e) for j, i in enumerate(axes) for e in (-1, 1)
                     if dv == (V[i] if e == 1 else neg(V[i]))]
        assert len(direction) == 1
        j, e = direction[0]
        y = tuple(a0 + (e if i == j else 0) for i, a0 in enumerate(x))
        for k in K:
            occ[y, mul(k, mul(shift, a))] += 1
    assert occ == Counter(product(points, G)), name
    print(f"{name:9} {len(points):3} sites, {len(cert):3} atoms, "
          f"{len(occ):5} images")


def geometry():
    check_hull(D, I, 5, 20)
    assert len(H) == 6 and len(K) == 12 and len(G) == 60
    assert {mul(h, A) for h in H} == {mul(h, B) for h in H} == K-H
    assert {mul(k, l) for k, l in product(K, K)} == K
    assert {mul(g, h) for g, h in product(G, G)} == set(G)
    assert len({g[D0[0]] for g in G}) == 12
    assert {(g[D0[0]], g[D0[1]]) for g in G} == {
        (i, j) for i, j in permutations(range(12), 2) if dot(V[i], V[j]) == p}
    assert all(dot(a, b) == p for a, b in permutations((U, T, W), 2))

    # Bare coordinates of the flag, including its actual face centre.
    origin = (zero, zero, zero)
    edge, corner = (zero, zero, p), (zero, q, p)
    # 5 times the orthogonal projection of 0 on x+pz=p^2.
    denom = p*p+one
    # 1/(p+2) = (3-p)/5
    assert denom*(Z(3)-p) == Z(5)
    face5 = tuple(p*p*(Z(3)-p)*a for a in U)
    assert dot(face5, U) == Z(5)*p*p
    assert corner in D and (zero, -q, p) in D
    assert dot(corner, U) == dot(edge, U) == p*p
    assert cross(U, face5) == origin

    # Six unoriented axes contain 2 Z[phi]^3 and are independent over Q.
    all_sums = {sub(a, b) for a, b in product(I, repeat=2)}
    for a in (one, p):
        for j in range(3):
            assert cyc((a+a, zero, zero), j) in all_sums
    assert dot(cross(U, T), W) != zero
    # Hinge aperture.  f in (2.01,2.04), with lambda=2 phi - 1.
    Lam = p+p-one
    for f100 in (201, 204):
        for i, length in enumerate((0,)+CAP+(18,), -1):
            v = Z(f100) + Z(100*i)*Lam
            assert (v-Z((length-1)*100)).sign() >= 0
            assert (v-Z(length*100)).sign() < 0


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required; run without -O.")
    geometry()
    cert = json.loads((HERE / "D18.json").read_text())
    assert set(cert) == {n for n, _, _ in shapes()}
    for name, points, sign in shapes():
        cover(name, points, sign, cert[name])
    print("D18 finite checks passed.")
