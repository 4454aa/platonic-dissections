"""D32. Exact breakpoints and verification of a tripod patch, stdlib only."""
from dataclasses import dataclass
from functools import total_ordering, lru_cache
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import json, zlib

@total_ordering
@dataclass(frozen=True, eq=False)
class Q:
    """(a + b sqrt(5))/d."""
    a: int
    b: int = 0
    d: int = 1

    def __post_init__(self):
        assert self.d > 0
        g = gcd(self.a, self.b, self.d)
        if g > 1:
            for k in ('a', 'b', 'd'):
                object.__setattr__(self, k, getattr(self, k)//g)

    def __hash__(self):
        return hash(self.a) if self.d == 1 and not self.b else hash((self.a, self.b, self.d))

    def __eq__(self, v):
        if isinstance(v, int):
            return self.d == 1 and not self.b and self.a == v
        if not isinstance(v, Q):
            return NotImplemented
        return (self.a, self.b, self.d) == (v.a, v.b, v.d)

    def __neg__(self):
        return Q(-self.a, -self.b, self.d)

    def __add__(self, v):
        if isinstance(v, int):
            return Q(self.a + self.d*v, self.b, self.d)
        if not isinstance(v, Q):
            return NotImplemented
        return Q(self.a*v.d + self.d*v.a, self.b*v.d + self.d*v.b, self.d*v.d)

    __radd__ = __add__

    def __sub__(self, v):
        return self + (-v)

    def __rsub__(self, v):
        return -self + v

    def __mul__(self, v):
        if isinstance(v, int):
            return Q(self.a*v, self.b*v, self.d)
        if not isinstance(v, Q):
            return NotImplemented
        return Q(self.a*v.a + 5*self.b*v.b, self.a*v.b + self.b*v.a, self.d*v.d)

    __rmul__ = __mul__

    def __truediv__(self, v):
        if isinstance(v, int):
            assert v > 0
            return Q(self.a, self.b, self.d*v)
        if not isinstance(v, Q):
            return NotImplemented
        g = v.a*v.a - 5*v.b*v.b
        sg = 1 if g > 0 else -1
        return self * Q(sg*v.d*v.a, -sg*v.d*v.b, abs(g))

    def __lt__(self, v):
        return (self-v).floor() < 0

    def floor(self):
        n = isqrt(5*self.b*self.b)
        return (self.a + (n if self.b >= 0 else -n-1)) // self.d

    def frac(self):
        return self - self.floor()

A = Q(0,1)
B = A - 1
q = B/2
P = A+1

def split(l, r, cuts):
    """Open intervals. All equalities are excluded by genericity."""
    X = sorted({Q(0)+l, Q(0)+r} | {Q(0)+t for t in cuts if l < t < r})
    return list(zip(X, X[1:]))

def mid(iv):
    return (iv[0]+iv[1])/2

def breaks(l, r, ix, more=()):
    cuts = set(more)
    for i in ix:
        a = A*i
        for n in range((l-a).floor()+1, (r-a).floor()+1):
            cuts.add(a+n)
    return split(l, r, cuts)

def step(v, i, d=1):
    return v[:i] + (v[i]+d,) + v[i+1:]

def port(v, i):
    return (i,) + tuple(t//2 for j,t in enumerate(v) if j != i)

class Tile:
    """Patch. Each allowed exit points in the positive local axis direction.
    One defect per aligned 2-by-2 window on the exit face.
    """
    def __init__(self, points, slot=None):
        self.V = set(points)
        self.holes, self.out = {}, {}
        if slot is not None:
            for v in sorted(self.V):
                i = slot(v)
                if i is None:
                    continue
                assert i in (0,1,2) and v[i]%2 == 1
                w = step(v, i)
                assert w not in self.V and w not in self.out
                g = port(v, i)
                self.holes[v] = self.out[w] = g

    def check(self, s):
        assert isinstance(s, str) and len(s) == len(self.V)
        used = set()
        for v,ch in zip(sorted(self.V), s):
            if ch == '0':
                continue
            h = int(ch)-1
            assert 0 <= h < 8
            T = {v} | {step(v, i, 1 if h & (1 << i) else -1) for i in range(3)}
            assert used.isdisjoint(T)
            used.update(T)
        defects = []
        slots = set()
        for X, D, sign in ((self.V-used, self.holes, -1), (used-self.V, self.out, 1)):
            for v in sorted(X):
                assert v in D and D[v] not in slots
                slots.add(D[v])
                defects.append((v, sign))
        return len(used)//4, defects

HERE = Path(__file__).resolve().parent

class Book:
    """Section of independently checked finite witnesses."""
    def __init__(self, name):
        self.name = name
        self.data = json.loads(zlib.decompress((HERE/(name+'.z')).read_bytes()))
        self.n = self.stars = self.ports = 0

    def read(self, key):
        return self.data[key][0]

    def verify(self, key, tile):
        _, s = self.data.pop(key)
        n, D = tile.check(s)
        self.n += 1
        self.stars += n
        self.ports += len(D)
        return D

    def close(self):
        assert not self.data
        print(f'{self.name}: {self.n} templates, {self.stars} tripods, {self.ports} signed ports', flush=True)

def tag(*a):
    return '_'.join(map(str,a))
