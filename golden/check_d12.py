"""Exact arithmetic checks for d12.md. Requires Python 3.10+ only."""
from itertools import combinations, product
from verify import zero, one, Z, q, p, I, neg, plus, sub, cross, dot, orbit
from check_bars import det, flat

z, t = zero, Z(2)
A = (z,q+q,p+p)
B, C = (t,t,t),(-t,t,t)
M, N = (z,p+p,z),(z,z,p+p)
O = (z,z,z)
D, E = (one,p,p),(-one,p,p)
P2 = p+one
S = [
    (q,-one,-one),(q,-one,one),(q,one,-one),(q,one,one),
    (one,-one,-q),(one,-one,q),(one,-q,-one),(one,-q,one),
    (one,q,-one),(one,q,one),(one,one,-q),(one,one,q),
]
V = [v if (v[0]*v[1]*v[2]).sign()==1 else neg(v) for v in S]
# Vertex order is specified in d12.md.
# Each row gives the vertices, three basis indices, and a slab chart.
TABLE = [
    ('core M',(O,D,M,E),(0,1,2),lambda u,v,r:(u+p,r+p,-v)),
    ('core N',(O,D,N,E),(0,1,2),lambda u,v,r:(u+p,v+p,-r)),
    ('middle',(B,C,M,N),(5,7,8),lambda u,v,r:(t*P2-u,r+one,-v-t*p-one)),
    ('upper',(A,B,C,N),(5,7,10),lambda u,v,r:(-v-t*P2,u-t*p-one,one-r)),
    ('wing M',(O,D,M,B),(1,3,7),lambda u,v,r:(-r,u,p-v)),
    ('wing N',(O,D,N,B),(2,3,10),lambda u,v,r:(-r,u,p-v)),
    ('wing side',(D,M,N,B),(1,2,7),lambda u,v,r:(-r-Z(4)*p-t,u-Z(4)*p-Z(3),v-P2)),
]


def mir(v):
    return (-v[0],v[1],v[2])


def volume(P):
    A,B,C,D=P
    a=dot(sub(B,A),cross(sub(C,A),sub(D,A)))
    return a if a.sign()>=0 else -a


def hull():
    # Intersect y,z >= |x| with the three remaining facet bounds.
    H=[((a, -one, z),z) for a in (one,-one)]
    H += [((a,z,-one),z) for a in (one,-one)]
    H += [((z,p,one),t*P2)]
    H += [((a,z,p),t*P2) for a in (one,-one)]
    vertices = set()
    for data in combinations(H,3):
        f=[x for x,r in data]
        den=dot(f[0],cross(f[1],f[2]))
        if den==z:
            continue
        nums=[(r,cross(f[(i+1)%3],f[(i+2)%3])) for i,(x,r) in enumerate(data)]
        y=tuple(sum((r*v[j] for r,v in nums),z) for j in range(3))
        if den.sign()<0:
            y,den=neg(y),-den
        if any((dot(x,y)-r*den).sign()>0 for x,r in H):
            continue
        v,=[v for v in [O,A,B,C,M,N] if tuple(den*a for a in v)==y]
        assert all((t*P2-dot(s,v)).sign()>=0 for s in I)
        vertices.add(v)
    assert vertices=={O,A,B,C,M,N}
    total=sum((volume(P)*(t if j>=4 else one) for j,(_,P,_,_) in enumerate(TABLE)),zero)
    assert total==volume((O,B,C,M))+volume((O,B,C,N))+volume((A,B,C,N))==Z(32,16)


def inverse(basis):
    f=[cross(basis[(i+1)%3],basis[(i+2)%3]) for i in range(3)]
    den=dot(basis[0],f[0])
    assert den!=z
    # (a + b*p)(a + b*(1-p)) is an integer.
    conjugate=Z(den.a+den.b,-den.b)
    norm=den*conjugate
    assert norm.b==0 and norm.a
    def coord(v):
        a=dot(v[0],v[1])*conjugate
        assert a.a%norm.a==a.b%norm.a==0
        return Z(a.a//norm.a,a.b//norm.a)
    return lambda x:tuple(coord((l,x)) for l in f)


def chart_check(j,poly,basis,chart):
    get=inverse(basis)
    actual={chart(*get(v)) for v in poly}
    H=p if j in (0,1,4,5,6) else t
    apex=(H,H,z) if j<3 else (q+q,p,one-q) if j==3 else (t,p,z)
    assert actual=={O,(z,H,z),(z,z,H),apex}
    if j<4:
        assert set(map(mir,poly))==set(poly)
        for v in poly:
            x,y,w=chart(*get(v))
            assert chart(*get(mir(v)))==(x,w+x,y-x)
        for v in basis:
            assert all(r.b==0 for r in get(mir(v)))
        assert any(mir(v) in basis or neg(mir(v)) in basis for v in basis)


def independent(basis):
    n=len(basis)
    return any(det([flat(v) for v in basis+list(W)]) for W in combinations(V,6-n))


def even_labels(j,basis):
    # Each signed permutation maps output position i to a signed input index.
    G = [tuple(sign[i]*((i+k)%3+1) for i in range(3))
         for sign in product((1,-1),repeat=3) for k in range(3)]
    special = (one,one,q)
    def apply(g,v):
        return tuple(v[abs(r)-1] if r>0 else -v[abs(r)-1] for r in g)
    def mul(g,h):
        return tuple(h[abs(r)-1] if r>0 else -h[abs(r)-1] for r in g)
    def same_sign(g):
        return (1 in g)==(2 in g)
    H = {}
    for v in V+list(map(neg,V)):
        h, = [g for g in G if apply(g,v)==special]
        H[v] = {mul(g,h) for g in G if same_sign(g)}
        assert len(H[v])==12
    assert all(H[v]==H[neg(v)] for v in V)
    s,a = (V[0],V[1]) if j in (2,3) else (V[4],V[11])
    assert independent(basis+[s,a])
    assert any(u.b and u==-v for u,v in zip(s,a))
    assert all(H[u]|H[w]==set(G) for u in (s,neg(s)) for w in (a,neg(a)))


def algebra(j,basis):
    ext=[v for v in V if independent(basis+[v])]
    assert len(ext)==(8 if j<4 else 9)
    # Every omitted step lies in the rank-three lattice.
    get=inverse(basis)
    assert all(not x.b for v in set(V)-set(ext) for x in get(v))
    links={(v,w) for v in ext for w in ext if v!=w and independent(basis+[v,w])}
    reached={ext[0]}
    for _ in ext:
        reached |= {w for v,w in links if v in reached}
    assert reached==set(ext)
    quad=next(s for s in combinations(ext,4) if plus(plus(s[0],s[1]),plus(s[2],s[3]))==O)
    if j<2:
        assert all(v[0].b==0 for v in ext)
    rows=[flat(v) if j>=2 else [flat(v)[0],*flat(v)[2:]] for v in ext]
    t=next(abs(det(list(r))) for r in combinations(rows,len(rows[0])) if det(list(r)))
    assert t and 16%t==0
    return len(ext),len(links),tuple(map(V.index,quad)),t


def main():
    if not __debug__:
        raise SystemExit('Run without -O')
    assert len(set(V))==12
    assert set(V)|set(map(neg,V))==orbit((one,one,q))
    hull()
    print('Wedge, vertices and volume passed.')
    for j,(name,P,T,map0) in enumerate(TABLE):
        basis=[V[i] for i in T]
        chart_check(j,P,basis,map0)
        even_labels(j,basis)
        print(name,algebra(j,basis))
    print('All even-cycle and straight-arm labels passed.')


if __name__=='__main__':
    main()
