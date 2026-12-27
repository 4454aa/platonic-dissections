"""Exact checks supporting I42. Python 3.10+, standard library only."""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from functools import total_ordering


@total_ordering
class F:
    """a + b p, p = (1 + sqrt(5))/2."""

    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        if isinstance(a, F):
            assert not b
            self.a, self.b = a.a, a.b
        else:
            self.a, self.b = Q(a), Q(b)

    def __repr__(self):
        return f"{self.a}+({self.b})p" if self.b else str(self.a)

    def __hash__(self):
        return hash((self.a, self.b)) if self.b else hash(self.a)

    def __eq__(self, other):
        v = F(other)
        return (self.a, self.b) == (v.a, v.b)

    def __lt__(self, other):
        return (self - other).sign() < 0

    def __neg__(self):
        return F(-self.a, -self.b)

    def __add__(self, other):
        if isinstance(other, L):
            return NotImplemented
        z = F(other)
        return F(self.a + z.a, self.b + z.b)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if isinstance(other, L):
            return NotImplemented
        x, y = self.a, self.b
        z = F(other)
        a, b = z.a, z.b
        return F(x*a + y*b, x*b + y*a + y*b)

    __rmul__ = __mul__

    def __truediv__(self, other):
        z = F(other)
        a, b = z.a, z.b
        norm = a*a + a*b - b*b
        return self * F((a + b) / norm, -b / norm)

    def __rtruediv__(self, other):
        return F(other) / self

    def sign(self):
        a, b = 2*self.a + self.b, self.b
        if a*a >= 5*b*b:
            return (a > 0) - (a < 0)
        return (b > 0) - (b < 0)


class L:
    """Affine form in three independent variables. A constraint means L >= 0."""

    def __init__(self, c=0, x=0, y=0, z=0):
        self.a = c.a if isinstance(c, L) else tuple(map(F, (c, x, y, z)))

    def __repr__(self):
        return f"L{self.a}"

    def __call__(self, v):
        return sum(x*y for x, y in zip(self.a, (1, *v)))

    def __neg__(self):
        return L(*(-x for x in self.a))

    def __eq__(self, other):
        return self.a == L(other).a

    def __add__(self, other):
        return L(*(x+y for x, y in zip(self.a, L(other).a)))

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, c):
        return L(*(a*c for a in self.a))

    __rmul__ = __mul__

    def __truediv__(self, c):
        return L(*(a/c for a in self.a))


def intersection(rows):
    a = [list(z.a) for z in rows]
    for i in range(3):
        j = next((k for k in range(i, 3) if a[k][i+1] != 0), None)
        if j is None:
            return None
        a[i], a[j] = a[j], a[i]
        a[i] = [z / a[i][i+1] for z in a[i]]
        for j in range(3):
            if i != j:
                a[j] = [b - a[j][i+1]*c for b, c in zip(a[j], a[i])]
    return tuple(-r[0] for r in a)


def verts(forms):
    forms = tuple(map(L, forms))
    V = {v for t in combinations(forms, 3)
         if (v := intersection(t)) is not None and all(l(v) >= 0 for l in forms)}
    assert V
    return V


def implies(forms, target):
    V = verts(forms)
    for l in map(L, target):
        assert min(l(v) for v in V) >= 0, (l, min(V, key=l))
    return len(V)


X, Y, Z = L(x=1), L(y=1), L(z=1)
p = F(0, 1)
q = p - 1
n = 7
s = q*q + Q(1, n)
a = 1 / s
D = (q - s) / (q*q*q*q)
d = p + D
c0 = p*p / 3
beta = D / (d*a + s)
eta = (d+a) / (d*a + s)
M = beta / (1-eta)
H = Q(9, 40)
mu = (1 - q*q*a) / (1 + q*q*a)
nu = (a - 1) / (a + 1)
rho = (d-a) / (d+a)
ell = (d-a) / 2
c = a / (1 + q*q*a)
m = 7/c
delta = (c-1)/(mu+c*nu)
K = (1+d)/(1-s)
gamma = (1+ell)/nu
kappa = Q(1, 4)


def constants():
    assert p*p == p + 1 and q*p == 1
    assert F("1.905") < a < F("1.906")
    assert F("2.256") < d < F("2.258")
    assert 0 < kappa < d-a
    assert 3*D == (d-s-1)*p*p and D == d-p
    assert F("0.132") < beta < F("0.133")
    assert F("0.862") < eta < F("0.865")
    assert (a-1)*M == c0
    assert beta*(1+eta)/(a-eta*eta) < H < beta/(1-eta*s)
    assert H > beta/(a-eta)
    assert 0 < mu < Q(1, 6) and 0 < rho < Q(1, 6) and 0 < nu < Q(1, 3)
    assert 6 < m < 7 and c == 7*mu and c == (1+mu)*a/2
    assert F("0.20") < delta < F("0.21")
    assert F("3.7") < gamma < F("3.9")
    assert K*(1-c0) == c0
    assert 1 + nu*(-gamma) == -ell
    assert s*K == gamma-ell
    assert c/(1+mu) == a/2
    assert Q(7,2)*(1-3*nu) > Q(227,1000)
    assert 8*nu < Q(5,2) and Q(255,100)*rho < Q(22,100)
    assert 7*(1-6*mu) > Q(38,100) and 1-6*rho > Q(49,100)
    assert 1/nu > 3 and 1/nu < 4
    assert 6 < 1/mu < 7
    assert Q(11,10)*c < Q(7,5) and Q(11,10)*a/2 > 1
    assert Q(1,2) > Q(7,5)*delta
    assert Q(1,2)+Q(2,5)*(7-m) < Q(4,5)
    print("I42 field constants and slopes verified.")


def central():
    u, v, w = X, Y, Z
    xin, yin, zin = a*u-w, a*v-u, a*w-v
    assert d*xin-s*yin-zin-D == (d*a+s)*u-(d+a)*w-D
    cen = [a*u-w, a*v-u, a*w-v,
           beta+eta*w-u, beta+eta*u-v, beta+eta*v-w]
    assert implies(cen, [u, v, w, M-u, M-v, M-w, c0-xin, c0-yin, c0-zin])
    x, z, t = u, v, w
    low = [H-x, x-z, x-t]
    low2 = [x, H-x, z-s*x, x-z, t-s*z, eta*t-x+beta, x-t]
    x1, z1, t1 = M-v, M-w, M-u
    high = [v-H, u-v, w-v]
    high2 = [x1, M-H-x1, z1-eta*x1, x1-z1, t1-eta*z1, x1-t1]
    x2, z2, t2 = u, w, v
    mid = [H-z2, x2-H]
    mid2 = [x2-H, beta+eta*H-x2, eta*z2-x2+beta, H-z2,
            t2-s*x2, a*z2-t2, beta+eta*x2-t2]
    for b, c in ((low, low2), (high, high2), (mid, mid2)):
        assert implies(cen+b, c) == implies(c, cen+b)
    assert min(a*(H-beta)/eta, beta+eta*H) > s*(beta+eta*H)
    assert a*H > beta+eta*(beta+eta*H)
    assert beta/(1-eta*s*s) < H
    w0 = 2*a/(a*a*a-1)
    v0, u0 = a*w0, a*a*w0-1
    assert (a*u0-w0, a*v0-u0, a*w0-v0) == (a, 1, 0)
    assert u0 > 1 and s < v0/u0 < 1 and w0 == s*v0
    # Upper corner: after moving along +e = -V to h_Z=0, both X,Z < c0.
    assert a*eta > 1 and a > 1/eta
    assert d*zin-s*xin-yin-D == (d*a+s)*(eta*x1-z1)
    print("I42 central chart domains and auxiliary step verified.")


def outer():
    hx, hy, hz = d*X-s*Y-Z-D, d*Y-s*Z-X-D, d*Z-s*X-Y-D
    cube = p*p-X-Y-Z
    assert hx+hy+hz == -(d-s-1)*cube
    all_faces = [X, Y, Z, cube, -hx, hz, p*p-q*X-p*Y, p*p-q*Y-p*Z,
                 p*p-q*Z-p*X]
    reduced = [X, Y, cube, -hx, hz, p-q*q*Y-Z]
    assert implies(reduced, all_faces+[1-X]) == implies(all_faces, reduced)
    assert implies([X,Y,Z,-hx,-hy,-hz], [c0-X,c0-Y,c0-Z]+all_faces[6:])
    W, T = (Z-s*Y)/2, (Z+s*Y)/2
    E = (d*X-D)/2
    F0 = (s*X+D)/(d+a)
    A = p/(1+q*q*a)
    B = (p*p-X)/(1+a)
    assert -hx == 2*(T-E)
    assert hz == (d+a)*(W+rho*T-F0)
    assert cube == (1+a)*(B+nu*W-T)
    assert p-q*q*Y-Z == (1+q*q*a)*(A-mu*W-T)
    W1, W2 = (E-B)/nu, (F0-rho*B)/(1+rho*nu)
    Wk = (A-B)/(mu+nu)
    H = F0/(1+rho)
    def val(f, x):
        return f((x, 0, 0))
    assert val(Wk-W2, 0) == 0
    assert val(Wk-W1, 1) == 0
    assert val(W2-W1, c0) == 0
    assert val(W2-W1, 0) > 0 and val(W2-W1, 1) < 0
    assert val(Wk, 1) == A/(1+mu) == p/2
    assert val(Wk, 0) < p/2 and val(Wk, c0) > val(W1, c0)
    assert val(H-E, 0) > 0 and val(H-E, c0) < 0
    assert val(E, 1) == p/2 and val(H, 1) < p/2
    assert val(W2-H, 0) < 0
    assert E-s*K*(1-X) == W1
    # Shifting the cusp threshold affects only the immediate angular neighbor.
    halo = [X-c0, hx, kappa*(X-c0)-hx, K*(1-X)-Y, Y]
    assert implies(halo, [Z, hz, hz-kappa*(Z-c0), -hy, cube,
                           p*p-q*X-p*Y, p*p-q*Y-p*Z, p*p-q*Z-p*X])
    t = T-a*X/2-(p-a)/2
    w = W-a*X/2-(p-a)/2
    r = 1-X
    assert E-T == -ell*r-t
    assert W1-W == -gamma*r-w
    assert B+nu*W-T == r+nu*w-t
    assert A-mu*W-T == c*r-mu*w-t
    print("I42 outer faces, angle changes and neighboring sector verified.")


def group_checks():
    G = set(range(24))
    J = {8*i + j for i in range(3) for j in (0, 4)}
    K = {g for g in G if not (g % 8).bit_count() % 2}
    def mul(g, h):
        i, a = divmod(g, 8)
        j, b = divmod(h, 8)
        return 8*((i+j) % 3) + ((((a << j) | (a >> (3-j))) & 7) ^ b)
    def ray(g):
        i, b = divmod(g, 8)
        return tuple((0,a,1)[(r-i)%3] * (-1 if (b >> r) & 1 else 1)
                     for r in range(3))
    axes = [(0,a,1), (0,-a,1), (a,1,0)]
    vec = {tuple(s*z for z in axis): tuple(s if j == i else 0 for j in range(3))
           for i, axis in enumerate(axes) for s in (-1,1)}
    assert len({ray(g) for g in G}) == 12
    assert {mul(g,h) for g in K for h in K} == K
    assert len(K) == 12 and len(J) == 6
    def check(centres, sites):
        c = Counter()
        for x, table in centres.items():
            for b in table:
                for j in J:
                    c[x, mul(j,b)] += 1
                for step in (1, 2, 3):
                    y = tuple(t+step*d for t, d in zip(x,vec[ray(b)]))
                    for k in K:
                        c[y, mul(k,b)] += 1
        assert c == Counter(product(sites, G))
        return len(c)
    O = (0,0,0)
    assert check({O: (0,1,6,7)}, {(i,0,0) for i in range(-3,4)}) == 168
    elbow = {(i,0,0) for i in range(4)} | {(0,i,0) for i in range(4)}
    assert check({O: (0,1,2,3)}, elbow) == 168
    sites = {(i,j,0) for i,j in product(range(-3,4), repeat=2) if i or j}
    centres = {x: ((3,5,16,20) if x[0] else (1,7,16,20))
               for x in sites if x[0]*x[1] == 0}
    sites |= {(i,j,k) for i,j,_ in centres for k in (1,2,3)}
    assert check(centres, sites) == 2016
    print("I42 rod, elbow and cross checked: 168, 168, 2016 position-label pairs.")


def sweep_checks():
    # Positive-slope right-end discard for a row of raw width w.
    def keep(w):
        r = w % 7
        length = w-r+(4 if r >= 4 else 0)
        elbow = length % 7 == 4
        kept = length - int(elbow)
        assert w-3 <= kept <= w and kept % 7 in (0, 3)
        return kept
    for residue in range(7):
        kept = keep(residue)
        assert keep(kept+3) == kept
        assert keep(kept+4) - kept == (3 if kept == 0 else 4)
    # One layer of the prefix transfer. Heights are translated together
    # by multiples of 7 without affecting these congruences.
    for h1, h2 in product(range(7), repeat=2):
        lag = (h2-h1) % 7
        assert (h2 - (h1+lag)) % 7 == 0
        assert lag <= h2-h1+7*(h2<h1)
    # Bounds for the linear clocks in the proof.
    assert 6 < 1/mu < 7 and 1/rho > 6
    assert 7*(1-6*mu) > Q(30,100) > Q(20,100) > max(mu,rho)
    assert 1-6*rho > Q(30,100)
    print("I42 sweep states and prefix transfer congruences verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    group_checks()
    sweep_checks()
    constants()
    central()
    outer()
