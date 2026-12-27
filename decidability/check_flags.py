"""Independent finite checks for the translation-rank proof. Python >=3.10.
No external solver. In Z[phi] we write a+b*phi as (a,b).
"""
from itertools import combinations, product
from fractions import Fraction
from math import comb

Z, U, P, Q = (0, 0), (1, 0), (0, 1), (-1, 1)
def add(x, y): return x[0]+y[0], x[1]+y[1]
def neg(x): return -x[0], -x[1]
def mul(x, y):
    a,b=x; c,d=y
    return a*c+b*d, a*d+b*c+b*d
def sign(x):
    a,b=x; t=2*a+b
    if t*b>=0: return int(t+b>0)-int(t+b<0)
    return (1 if t>0 else -1)*(1 if t*t>5*b*b else -1)
def vecneg(x): return tuple(map(neg,x))
def sub(x,y): return tuple(map(add,x,vecneg(y)))
def dot(x,y):
    a,b,c=map(mul,x,y)
    return add(add(a,b),c)
def cross(x,y):
    return tuple(add(mul(x[i-2],y[i-1]),neg(mul(x[i-1],y[i-2]))) for i in range(3))
def cyc(x):
    return {x[j:]+x[:j] for j in range(3)}
def orbit(x):
    return {u for v in cyc(x) for u in product(*[(t,neg(t)) for t in v])}
def lines(x): return sorted({min(v,vecneg(v)) for v in x})
def rank(rows):
    A=[list(map(Fraction,row)) for row in rows]; r=0
    for i in range(len(A[0])):
        j=next((j for j in range(r,len(A)) if A[j][i]),None)
        if j is None: continue
        A[j],A[r]=A[r],A[j]
        for j in range(r+1,len(A)):
            m=A[j][i]/A[r][i]
            A[j]=[a-m*b for a,b in zip(A[j],A[r])]
        r+=1
    return r
def integral_mod(n,d):
    a,b=n
    if d=='D': return (a-2*b)%5==0
    return a%3==b%3==0
def check(name,vs,ns,p,h,len2,group_size):
    # Recover all facets from all triples, including planes not supplied.
    true_faces=set()
    for x,y,z in combinations(vs,3):
        n=cross(sub(x,y),sub(x,z))
        assert n!=(Z,Z,Z)
        sides={w:sign(dot(n,sub(x,w))) for w in vs}
        if len(set(sides.values()))==2:
            true_faces.add(frozenset(w for w,s in sides.items() if s==0))
    faces={n:frozenset(x for x in vs if dot(n,x)==h) for n in ns}
    assert all(sign(add(h,neg(dot(n,x))))>=0 for n in ns for x in vs)
    assert all(len(f)==p for f in faces.values())
    assert true_faces==set(faces.values()) and len(faces)==len(true_faces)
    assert 2*p*len(faces)==group_size
    adj={}
    for x,y in combinations(sorted(vs),2):
        flags={n for n,f in faces.items() if x in f and y in f}
        d=sub(x,y)
        if len(flags)==2:
            assert dot(d,d)==len2
            adj[(x,y)]={min(n,vecneg(n)) for n in flags}
        else: assert len(flags)<=1 and sign(add(dot(d,d),neg(len2)))>0
    assert len(adj)==group_size//4
    # Every edge direction has exactly one occurrence in a face.
    for f in faces.values():
        E=[sub(x,y) for x,y in adj if x in f and y in f]
        assert len(E)==len(lines(E))==p
        if p==5:
            for x,y in combinations(E,2):
                a,b=dot(x,y); c,d=len2
                assert a*d!=b*c
    axes=lines(ns)
    for x in axes: assert integral_mod(dot(x,x),name)
    for x,y in combinations(axes,2): assert not integral_mod(dot(x,y),name)
    for x,y,z in combinations(axes,3): assert not integral_mod(dot(x,cross(y,z)),name)
    for a,b in combinations(axes,2):
        rem=set(vs)
        q=[rem.pop()]
        for x in q:
            for (u,v),pair in adj.items():
                if x not in (u,v) or pair=={a,b}: continue
                y=v if x==u else u
                if y in rem: rem.remove(y); q.append(y)
        assert not rem
    r=rank([tuple(j for w in v for j in w) for v in vs])
    assert r==(3 if name=='O' else 6)
    print(name,'vertices',len(vs),'edges',len(adj),'faces',len(faces),
          'normal triples',comb(len(axes),3),'deletions',comb(len(axes),2),'Q-rank',r)
    if name=='O': return
    assert all(any(v[j]==Z for v in vs) for j in range(3))
    # The ratio of squared apothem to squared side is irrational.
    for n in ns:
        a,b=mul(h,h); c,d=mul(dot(n,n),len2)
        assert a*d!=b*c
    dirs=lines(sub(x,y) for x,y in adj)
    assert len(dirs)==15
    assert len(lines(orbit(((2,0),Z,Z))|orbit((U,P,Q))))==15
    assert all(any(cross(x,y)==(Z,Z,Z) for y in orbit(((2,0),Z,Z))|orbit((U,P,Q))) for x in dirs)
    def rational_pair(x,y):
        a,b=dot(x,y); c,d=len2
        return a*d==b*c
    def rational_group(n):
        return sum(all(rational_pair(x,y) for x,y in combinations(V,2)) for V in combinations(dirs,n))
    assert rational_group(4)==0
    print('   triples with rational mutual cosines',rational_group(3),'quadruples',0)
    # The additional symmetry in H3 has a matrix over Z[phi,1/2].
    v=(neg(U),neg(P),Q)
    assert dot(v,v)==(4,0)
    for x in vs:
        y=sub(tuple(add(t,t) for t in x),tuple(mul(dot(x,v),t) for t in v))
        assert y in {tuple(add(t,t) for t in w) for w in vs}
if __name__=='__main__':
    assert __debug__, 'Run with assertions enabled.'
    O=orbit((U,Z,Z)); N=orbit((U,U,U))
    D=N|orbit((Z,Q,P)); I=orbit((Z,P,U))
    check('O',O,N,3,U,(2,0),48)
    check('D',D,I,5,mul(P,P),mul((4,0),mul(Q,Q)),120)
    check('I',I,D,3,mul(P,P),(4,0),120)
