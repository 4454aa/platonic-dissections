"""Exact finite checks for i12.md. Requires Python 3.10+ only."""
from itertools import combinations, product
from verify import Z, zero, one, p, q, O, D, neg, plus, sub, dot, cross, cyc, orbit
from check_bars import det, flat
from check_d12 import inverse, volume, mir

z, two, three, six, twelve = zero, Z(2), Z(3), Z(6), Z(12)
def scale(t, v):
    return tuple(t*r for r in v)


def mid(v, w):
    return tuple((a+b).half() for a,b in zip(v,w))


h = six*p
l = h*p
g = l*p
M = (z,z,h+h)
N = cyc(M)
U = (z,h+h,twelve)
A = mid(U,cyc(U,2))
B = cyc(A)
C = cyc(B)
P = mid(A,mir(A))
R = (six*q,l,six)
J = mid(A,U)
K = (Z(4)*p*p,)*3
S = [(q,-one,-p), (q,-one,p), (q,one,-p), (q,one,p),
     (one,-p,-q), (one,-p,q), (one,p,-q), (one,p,q),
     (p,-q,-one), (p,-q,one), (p,q,-one), (p,q,one)]
V = [v if (v[0]*v[1]*v[2]).sign()==1 else neg(v) for v in S]
# Vertices, axes, affine coordinates, sigma, H, 2a, 2b, apex x.
TABLE = [
    ((O,N,A,mir(A)),(0,1,2),lambda u,v,r:(u+h,r+h,-v),one,h,two,z,h),
    ((N,U,B,mir(B)),(8,9,10),lambda u,v,r:(-u-l,-v,r+l),one,six,two,z,six),
    ((O,M,C,mir(C)),(8,9,10),lambda u,v,r:(u+h,v+h,-r),one,h,two,z,h),
    ((M,P,C,mir(C)),(8,9,10),lambda u,v,r:(-u-h,-r,v+h),one,h,p*p,q,six),
    ((U,P,R,mir(R)),(0,1,2),lambda u,v,r:(-u-h,-r-three*p,v+three*p),one,six,p*p,q,six*q),
    ((O,A,B,K),(1,2,3),lambda u,v,r:(-u,-v,h-r),p,h,p+p,two*q*q,p+p),
    ((M,C,A,P),(5,8,10),lambda u,v,r:(u+l,-v-g,r+g),p,h,two,p+p,three),
    ((U,A,B,R),(0,2,5),lambda u,v,r:(u+l,-v-h,r+h),one,six,two*q*q,p+p,three),
    ((A,J,R,P),(2,5,6),lambda u,v,r:(l-u,r+l,three-v),one,three,one,z,six),
    ((U,J,R,P),(2,5,6),lambda u,v,r:(l-u,r+l,v-three),one,three,one,z,six),
]


def axes(vs):
    for a,b,c in combinations(vs,3):
        yield cross(sub(b,a),sub(c,a))


def separated(left, right):
    def test(normal):
        if normal == O:
            return False
        values = [(dot(normal,sub(a,b))).sign() for a in left for b in right]
        return min(values)>=0 or max(values)<=0
    if any(map(test,axes(left))) or any(map(test,axes(right))):
        return True
    return any(test(cross(sub(a,b),sub(c,d))) for a,b in combinations(left,2)
               for c,d in combinations(right,2))


def solid():
    pieces = []
    for i,(vs,*_) in enumerate(TABLE,1):
        if i<=5:
            a,b,c,d=vs
            assert mir(a)==a and mir(b)==b and mir(c)==d and c[0].sign()>0
            vs = (a,b,c,mid(c,d))
        assert volume(vs).sign()>0
        for v in vs:
            assert all(x.sign()>=0 for x in v)
            assert all((twelve*p*p-dot(v,d)).sign()>=0 for d in D)
        pieces.extend(tuple(cyc(v,k) for v in vs) for k in range(3))
    assert all(separated(a,b) for a,b in combinations(pieces,2))
    expected = three*volume((O,U,cyc(U,2),M))+volume((O,U,cyc(U),cyc(U,2)))
    assert sum(map(volume,pieces),z)==expected
    return expected


def chart(i):
    vs,tri,fn,sig,H,a,b,t = TABLE[i-1]
    basis = [V[k] for k in tri]
    get = inverse(basis)
    points = {fn(*get(v)) for v in vs}
    assert t*(a*sig+b)==two*H
    assert points=={O,(z,H if sig==one else H*q,z),(z,z,H),(t,(a*t).half(),(b*t).half())}
    if i<=5:
        assert a-b==two and sig==one
        for v in vs:
            x,y,w = fn(*get(v))
            assert fn(*get(mir(v)))==(x,w+x,y-x)
        assert all(r.b==0 for v in basis for r in get(mir(v)))
    return basis


def indep(vs):
    return any(det([flat(v) for v in vs+list(t)]) for t in combinations(V,6-len(vs)))


def labels():
    group = {tuple(s[i]*((i+k)%3+1) for i in range(3))
             for s in product((1,-1),repeat=3) for k in range(3)}
    def mul(g,h):
        return tuple(h[abs(r)-1] if r>0 else -h[abs(r)-1] for r in g)
    def apply(g,v):
        return tuple(v[abs(r)-1] if r>0 else -v[abs(r)-1] for r in g)
    half = {g for g in group if (1 in g)==(2 in g)}
    data = {}
    for v in V+list(map(neg,V)):
        h, = [g for g in group if apply(g,v)==(one,p,q)]
        data[v] = {mul(g,h) for g in half}
        assert len(data[v])==12
    assert all(data[v]==data[neg(v)] for v in V)
    for i,j in [(0,1),(4,6)]:
        assert data[V[i]]|data[V[j]]==group


def algebra(i,basis):
    ext = [j for j,v in enumerate(V) if indep(basis+[v])]
    assert len(ext)==8
    link = {(j,k) for j,k in combinations(ext,2) if indep(basis+[V[j],V[k]])}
    reach = {ext[0]}
    for _ in ext:
        for j,k in link:
            if j in reach or k in reach:
                reach.update((j,k))
    assert reach==set(ext)
    assert len(link)==(24 if i<=6 else 26)
    assert any(abs(det([flat(V[t]) for t in r]))==16 for r in combinations(ext,6))
    # One auxiliary horizontal positive step completes the four-term relation.
    local = {7:5, 8:5, 9:2, 10:2}.get(i)
    augmented = list(ext)
    if local is not None:
        assert V[local] in basis
        coord = inverse(basis)(V[local])
        fn = TABLE[i-1][2]
        x,y,w = sub(fn(*coord),fn(*O))
        assert y==z and (x*x+w*w)==one
        augmented.append(local)
    base = 4 if i in (1,5,6,7,8) else 0
    assert set(range(base,base+4))<=set(augmented)
    assert plus(plus(V[base],V[base+1]),plus(V[base+2],V[base+3]))==O
    pair = (4,6) if i in (1,5,6,8) else (0,1)
    assert pair in link
    return ext,len(link),local,pair


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    assert len(set(V))==12 and set(V)|set(map(neg,V))==orbit((one,p,q))
    print('30 tetrahedra, 435 separated pairs, sixfold octant volume',solid())
    labels()
    for i in range(1,11):
        print(i,algebra(i,chart(i)))
    print('All charts, labels, lattices and auxiliary steps passed.')
