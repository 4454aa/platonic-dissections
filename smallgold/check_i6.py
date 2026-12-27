"""Exact algebraic checks for the proposed 6n dissections of the icosahedron.

Only Python 3.10+ and check42.py (field arithmetic) are needed. Scaling and
the gluing of large packets are mathematical arguments in I6.md/packets.md.
"""
from __future__ import annotations

from collections import Counter
from itertools import product

from check42 import F, Q, X, Y, Z, L, p, q, implies

a = p*p
s = q*q
c = a/3
D = (a-s-1)*c
b = Q(9, 10)
e = Q(47, 50)
eps = Q(1, 10)
delta = (D-1)/(e-b)
nu = (a-1)/(a+1)
beta = D/(a*a+s)
eta = 2*a/(a*a+s)
H = Q(19, 100)
M = beta/(1-eta)


def cent():
    assert a*s == 1 and a+s == 3 and nu*(a-s) == 1
    assert (a-1)*M == c
    assert beta*(1+eta)/(a-eta*eta) < H < beta/(1-eta*s)
    assert H > beta/(a-eta)
    assert min(a*(H-beta)/eta, beta+eta*H) > s*(beta+eta*H)
    assert a*H > beta+eta*(beta+eta*H)
    assert beta/(1-eta*s*s) < H
    u, v, w = X, Y, Z
    x, y, z = a*u-w, a*v-u, a*w-v
    assert a*x-s*y-z-D == (a*a+s)*u-2*a*w-D
    cen = [x, y, z, beta+eta*w-u, beta+eta*u-v, beta+eta*v-w]
    implies(cen, [u, v, w, M-u, M-v, M-w, c-x, c-y, c-z])
    lo = [H-u, u-v, u-w]
    lo1 = [u, H-u, v-s*u, u-v, w-s*v, eta*w-u+beta, u-w]
    hi = [v-H, u-v, w-v]
    i, j, k = M-v, M-w, M-u
    hi1 = [i, M-H-i, j-eta*i, i-j, k-eta*j, i-k]
    tr = [H-w, u-H]
    tr1 = [u-H, beta+eta*H-u, eta*w-u+beta, H-w, v-s*u, a*w-v, beta+eta*u-v]
    for h, h1 in ((lo, lo1), (hi, hi1), (tr, tr1)):
        assert implies(cen+h, h1) == implies(h1, cen+h)
    assert a*z-s*x-y-D == (a*a+s)*(eta*i-j)
    assert a*eta > 1 and a > 1/eta
    w0 = 2*a/(a*a*a-1)
    v0, u0 = a*w0, a*a*w0-1
    assert (a*u0-w0, a*v0-u0, a*w0-v0) == (a, 1, 0)
    assert u0 > 1 and s < v0/u0 < 1 and w0 == s*v0
    print("I(6n) central coordinates, inequalities and auxiliary direction verified.")


def charts():
    assert F("1.078") < D < F("1.079") and F("1.96") < delta < F("1.97")
    assert F(".447") < nu < F(".448")
    assert c < b < e < 1
    hX, hY, hZ = a*X-s*Y-Z-D, a*Y-s*Z-X-D, a*Z-s*X-Y-D
    assert hX+hY+hZ == (a-s-1)*(X+Y+Z-a)
    faces = [a-X-Y-Z, p-Y-s*X, p-Z-s*Y, p-X-s*Z]
    implies([X,Y,Z,-hX,-hY,-hZ], [c-X,c-Y,c-Z,*faces])
    U, V = (Z+s*Y)/2, (Z-s*Y)/2
    A = p/2
    B = (a-X)/(a+1)
    F1 = (s*X+D)/(2*a)
    E = (a*X-D)/2
    assert faces[0] == (a+1)*(B+nu*V-U)
    assert faces[2] == 2*(A-U)
    assert hX == 2*(E-U) and hZ == 2*a*(V-F1)
    implies([X, 1-X, Y, Z, faces[0], faces[2], a*Z-Y-s*X-1], faces)
    # On b_X <= 0 with X > c, the two wall bounds imply both side signs.
    m1 = (a/2 + 1/(a+1))/nu
    k = a*(m1-a/2)
    assert F("5.85") < k < F("5.86")
    halo = [X-c, c-k*(X-c)-Y, 2*eps*(X-c)-hX, Y, Z, faces[0]]
    implies(halo, [c-Y, Z-c, hZ-2*eps*(Z-c), -hY])
    assert (a-2*eps)*(a-2*eps)-s > 0
    # The four coarse walls in scaled coordinates near x=N.
    upper = (a-X)/(1+a)
    t, w = U-a*X/2-(p-a)/2, V-a*X/2-(p-a)/2
    k1 = ((a*X-1)/2-upper)/nu
    assert t+nu*(-w)-(1-X) == U-upper-nu*V
    assert U-A == t-a*(1-X)/2
    assert V-k1 == w+(1-X)/nu
    assert U-(a*X-1)/2 == t
    assert (a-X)/(1+a) == B
    wk = (A-B)/nu
    assert A-wk == q*(1-X)
    # Slopes of Ebar, W1, W2 and T_F in the two affine pieces.
    for r in (0,delta):
        ev = (a+r)/2
        m1 = (ev+1/(a+1))/nu
        m2 = (s+r/(a+1))/(2*a+(1+nu)*r)
        tf = -1/(a+1)+nu*m2
        assert F("1.30") < ev < F("2.30")
        assert F("3.54") < m1 < F("5.77")
        assert F(".072") < m2 < F(".115") < q
        assert F("-.245") < tf < F("-.224") and tf+m2 < 0
        assert a*(m1-ev) >= k and m1-ev > 2
        assert F("2.9") < ev/nu < F("5.2")
    def at(z,x):
        return L(z)((x,0,0))
    w1 = (E-B)/nu
    assert at(w1,c) == at(F1,c) == (1-s)*c/2
    assert at(E,c) == (1+s)*c/2
    assert at(E,c)+at(F1,c) == c
    assert at(k1,1) == A and at(wk,1) == A
    assert at(wk,0) == 1/(2*a) and A+at(wk,0) == 1
    assert at(E,c) > at(F1,c) and at(E,0) < at(F1,0)
    assert F(".602") < at(E,c) < F(".604")
    assert F(".269") < at(F1,c) < F(".271")
    assert F(".730") < at(wk,c) < F(".731")
    assert A-at(wk,c) > F(".078")
    assert at(F1,c) < F(".27") and at(F1,0) > F(".20")
    print("I(6n) outer half-spaces, sign choice, kink order and slopes verified.")


def apex():
    assert F("1.30") < a/2 < F("1.31")
    assert F(".76") < 2/a < F(".77")
    assert 1-(1-2/a)/nu > F(".47")
    assert (a/2-1)/nu == a/2-q
    # Conservative interiors of the two through windows at V = 1+nu.
    for t, w in product((F("1.17"),F("1.23")), (F(".47"),F(".53"))):
        assert t > 1 and w > -1 and w + F(".5") < t
        assert t < a*(1+nu)/2 and w > (t-1-nu)/nu + F(".5")
    for t, w in product((F("-.43"),F("-.37")), (F("-1.33"),F("-1.27"))):
        assert t < 1 and w < -1 and w + F(".5") < t
        assert w > -(1+nu)/nu and t < 1+nu+nu*w - F(".5")
    print("I(6n) apex shifts, apertures and passage windows verified.")


def labels():
    G = set(range(24))
    J = {8*i+j for i in range(3) for j in (0,4)}
    K = {g for g in G if not (g%8).bit_count()%2}
    def mul(g,h):
        i,b = divmod(g,8)
        j,c = divmod(h,8)
        return 8*((i+j)%3)+((((b<<j)|(b>>(3-j)))&7)^c)
    def ray(g):
        i,b = divmod(g,8)
        return tuple((0,a,1)[(r-i)%3]*(-1 if b>>r&1 else 1) for r in range(3))
    d, f, z = (0,a,1), (0,-a,1), (a,1,0)
    axes = [d,f,z]
    vec = {tuple(t*e for e in ax):tuple(t if j==i else 0 for j in range(3))
           for i,ax in enumerate(axes) for t in (-1,1)}
    arms = [(0,1,6,7),(3,5,16,20),(1,7,16,20)]
    assert len({ray(g) for g in G}) == 12 and len(K)==12 and len(J)==6
    for A in arms:
        assert Counter(mul(j,b) for j in J for b in A) == Counter(G)
    assert {mul(g,h) for g in K for h in K} == K
    for k in (1,2,3,4,5,7,9):
        n = 2*k+1
        def cover(sites, centers):
            c = Counter()
            for x, group in centers.items():
                for b in arms[group]:
                    for j in J:
                        c[x,mul(j,b)] += 1
                    for step in range(1,k+1):
                        y = tuple(t+step*v for t,v in zip(x,vec[ray(b)]))
                        for h in K:
                            c[y,mul(h,b)] += 1
            assert c == Counter(product(sites,G))
        I = range(-k,k+1)
        cover({(i,0,0) for i in I},{(0,0,0):0})
        sites = {(i,j,0) for i,j in product(I,repeat=2) if i or j}
        centers = {x:1 if x[0] else 2 for x in sites if x[0]*x[1]==0}
        sites |= {(i,j,h) for i,j,_ in centers for h in range(1,k+1)}
        assert len(sites)==4*k*n
        cover(sites,centers)
    print("I(6n) multiplication and labels verified for n = 3, 5, 7, 9, 11, 15, 19.")


def prefixes():
    # Direct finite examples. A row grows by zero, one or several cells.
    # Each use of a horizontal rod on one of the rows creates the prefix
    # which the next rows must skip. Check both its interior and its exit.
    count = 0
    for n in (3, 5, 7, 9, 11, 15):
        for num, den in ((2, 5), (9, 20), (1, 1), (9, 4), (4, 1)):
            for offset in range(den):
                length = 2*n+3
                heights = [3*n+offset+(num*i+offset)//den for i in range(length)]
                points = set()
                prefix = 0
                def draw(x, y, dx, dy):
                    for j in range(n):
                        cell = x+dx*j, y+dy*j
                        assert cell not in points
                        points.add(cell)
                for i, height in enumerate(heights):
                    extra = (height-prefix) % n
                    if i:
                        assert extra <= height-heights[i-1]
                    assert prefix+extra <= height
                    for y in range(prefix, prefix+extra):
                        for x in range(i, length, n):
                            draw(x,y,1,0)
                    prefix += extra
                    for y in range(prefix, height, n):
                        draw(i,y,0,1)
                actual = {(x,y) for x,y in points if x < length}
                wanted = {(x,y) for x,h in enumerate(heights) for y in range(h)}
                assert actual == wanted
                assert prefix <= n-1+heights[-1]-heights[0]
                exits = {(x-length,y) for x,y in points if x >= length}
                assert all(0 <= x < n-1 and y < prefix for x,y in exits)
                assert all(x==0 or (x-1,y) in exits for x,y in exits)
                count += 1
    print(f"I(6n) prefix packing and outgoing intervals verified in {count} finite examples.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    labels()
    cent()
    charts()
    apex()
    prefixes()
