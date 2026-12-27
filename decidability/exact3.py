"""Small exact 3D kernel over Q(phi). No floating point or third-party packages.

Scalars are Fraction/int or a + b*phi with b != 0. A cell is a tuple of
polygonal faces. Its vertices are unique within each face and cyclically
ordered. Full-dimensional cells only. Facet orientation is immaterial.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction
from functools import total_ordering
from itertools import combinations
from math import floor
from bounded import SOLIDS


def scalar(a, b=0):
    return Fraction(a) if b == 0 else Golden(Fraction(a), Fraction(b))


def components(t):
    return (t.a, t.b) if isinstance(t, Golden) else (t,0)


@total_ordering
@dataclass(frozen=True)
class Golden:
    a: Fraction
    b: Fraction

    def __post_init__(self):
        if not self.b:
            raise ValueError("Use scalar(a, b) to simplify a rational value")

    def __neg__(self):
        return Golden(-self.a, -self.b)

    def __add__(self, other):
        c,d = components(other)
        return scalar(self.a+c, self.b+d)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        a,b = self.a, self.b
        c,d = components(other)
        return scalar(a*c+b*d, a*d+b*c+b*d)

    __rmul__ = __mul__

    def inverse(self):
        a,b = self.a, self.b
        v = a*a+a*b-b*b
        return scalar((a+b)/v, -b/v)

    def __truediv__(self, other):
        return self * reciprocal(other)

    def __rtruediv__(self, other):
        return self.inverse() * other

    def __lt__(self, other):
        # Sign of 2*(other-self) = x + y sqrt(5).
        a,y = components(other-self)
        x = 2*a+y
        if x*y >= 0:
            return x+y > 0
        return (x > 0) == (x*x > 5*y*y)

    def __abs__(self):
        return -self if self < 0 else self

    def __floor__(self):
        bound = 2+floor(abs(self.a)+2*abs(self.b))
        lo,hi = -bound,bound
        while hi-lo > 1:
            m = (hi+lo)//2
            if self < m:
                hi = m
            else:
                lo = m
        return lo


def reciprocal(t):
    return t.inverse() if isinstance(t, Golden) else Fraction(1,t)


def decode(t):
    if isinstance(t,(tuple,list)) and len(t)==2 and all(type(u) in (str,int) for u in t):
        return scalar(*t)
    if type(t) in (int,str):
        return Fraction(t)
    raise ValueError("Scalars must be integers, rational strings or [a,b] for a+b*phi")


def encode(t):
    return [str(t.a),str(t.b)] if isinstance(t,Golden) else str(t)


def add(x,y):
    return tuple(a+b for a,b in zip(x,y,strict=True))


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y,strict=True))


def scale(x,c):
    return tuple(c*a for a in x)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def cross(x,y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))


def det(x,y,z):
    return dot(x,cross(y,z))


def mv(A,x):
    return tuple(dot(row,x) for row in A)


def transpose(A):
    return tuple(zip(*A,strict=True))


def mm(A,B):
    BT = transpose(B)
    return tuple(tuple(dot(x,y) for y in BT) for x in A)


def mean(points):
    return tuple(sum(v)*Fraction(1,len(v)) for v in transpose(points))


ZERO = (0,0,0)
IDENT = ((1,0,0),(0,1,0),(0,0,1))
ONE = (IDENT,ZERO)


def compose(f,g):
    a,b = f
    c,d = g
    return mm(a,c),add(mv(a,d),b)


def apply(f,x):
    return add(mv(f[0],x),f[1])


def apply_cell(f,cell):
    vs = {v:apply(f,v) for v in vertices(cell)}
    return tuple(tuple(vs[v] for v in face) for face in cell)


def decode_motion(rows):
    if len(rows)!=3 or any(len(row)!=4 for row in rows):
        raise ValueError("Each motion consists of three rows of length four")
    mat = tuple(tuple(map(decode,row[:3])) for row in rows)
    if mm(mat,transpose(mat)) != IDENT:
        raise ValueError("Non-orthogonal matrix")
    return mat,tuple(decode(row[3]) for row in rows)


def encode_motion(f):
    return [list(map(encode,row+(b,))) for row,b in zip(*f, strict=True)]


def cycle(edges):
    """Assemble one convex face boundary from its undirected edges."""
    adj = {}
    for u,v in edges:
        adj.setdefault(u,set()).add(v)
        adj.setdefault(v,set()).add(u)
    if not adj or any(len(row)!=2 for row in adj.values()):
        raise ArithmeticError("The computed polygon boundary is not a cycle")
    start = min(adj)
    result = [start,min(adj[start])]
    while len(result) < len(adj):
        w, = adj[result[-1]]-{result[-2]}
        if w in result:
            raise ArithmeticError("Disconnected polygon boundary")
        result.append(w)
    if start not in adj[result[-1]]:
        raise ArithmeticError("Open polygon boundary")
    return tuple(result)


def solid(name):
    V,N,h,vol = SOLIDS[name]
    V = tuple(tuple(decode(x) for x in v) for v in sorted(V))
    planes = [(tuple(map(decode,n)), decode(h)) for n in sorted(N)]
    on = {v:{i for i,(n,a) in enumerate(planes) if dot(n,v)==a} for v in V}
    edges = [(u,v,on[u]&on[v]) for u,v in combinations(V,2) if len(on[u]&on[v])==2]
    faces = tuple(cycle((u,v) for u,v,F in edges if i in F) for i in range(len(planes)))
    return faces,planes,decode(vol)


def vertices(cell):
    return sorted({v for face in cell for v in face})


def sides(face):
    return zip(face,face[1:]+face[:1])


def cut(cell,n,c):
    """Partition the open interior by n.x < c and n.x > c. Return closures."""
    values = {v:dot(n,v)-c for v in vertices(cell)}
    if max(values.values()) <= 0:
        if min(values.values()) == 0:
            raise ArithmeticError("Vanishing hyperplane")
        return cell,None
    if min(values.values()) >= 0:
        return None,cell
    cuts = {}
    for face in cell:
        for v,w in sides(face):
            a,b = values[v],values[w]
            if (a<0<b or b<0<a) and (v,w) not in cuts:
                p = add(v,scale(sub(w,v),a*reciprocal(a-b)))
                cuts[v,w] = cuts[w,v] = p
    boundary = {v for v,s in values.items() if s==0} | set(cuts.values())

    def half(sign):
        pieces = []
        for face in cell:
            if not any(sign*values[v] < 0 for v in face):
                continue
            points = []
            for v,w in sides(face):
                if sign*values[v] <= 0:
                    points.append(v)
                if (v,w) in cuts:
                    points.append(cuts[v,w])
            pieces.append(tuple(points))
        return pieces

    left,right = half(1),half(-1)
    new_face = cycle((v,w) for face in left for v,w in sides(face)
                     if v in boundary and w in boundary)
    return tuple(left+[new_face]),tuple(right+[new_face])


def tetrahedra(cell):
    if len(cell)==4:
        yield tuple(vertices(cell))
        return
    center = mean(vertices(cell))
    for face in cell:
        for i in range(2,len(face)):
            yield center,face[0],face[i-1],face[i]


def volume6(cell):
    return sum(abs(det(sub(b,a),sub(c,a),sub(d,a))) for a,b,c,d in tetrahedra(cell))
