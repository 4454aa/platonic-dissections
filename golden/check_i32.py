"""Exact finite checks for i32.md and route32.md. Python 3.10+."""
from collections import Counter
from itertools import product, combinations
from pathlib import Path
from zlib import decompress

from verify import Z, zero, one, p, q, I, D, neg, plus, dot, cross, sub, axes
from check_proper import G, U, ix, action
from check_bars import det, flat
from check_d12 import inverse

F=sorted(G+[tuple(ix[neg(U[i])] for i in g) for g in G])
M=[[F.index(tuple(a[i] for i in g)) for g in F] for a in F]
N=range(120)
K=[g for g in N if action(F[g],(Z(2),zero,zero)) in axes]
J=(0,3,8,12,107,111,116,119)
d=(zero,p,one)
A=[(zero,p,one),(zero,p,-one),(p,one,zero)]
E=[(-one,zero,p),(-one,zero,-p),(p,-one,zero)]
V=A+E


def geometry():
    assert len(K)==24 and set(M[a][b] for a,b in product(K,repeat=2))==set(K)
    assert len(set(V)|set(map(neg,V)))==12
    assert set(V)|set(map(neg,V))==I
    assert abs(det(list(map(flat,V))))>0
    assert abs(dot(A[0],cross(A[1],A[2])).sign())==1
    assert axes | {tuple(p*u for u in v) for v in axes} <= {sub(a,b) for a,b in product(I,repeat=2)}
    get=inverse(A)
    assert [get(v) for v in E]==[(one,-q,-q),(-q,one,-q),(-q,-q,one)]
    normals=[v for v in D if all(dot(a,v)==p*p for a in A)]
    assert len(normals)==1
    assert sum({action(g,a) for a in A}==set(A) for g in F)==6
    assert len({frozenset(action(g,a) for a in A) for g in F})==20
    def ok(v):
        a,b,c=v
        return (dot(a,b)*dot(a,c)*dot(b,c)).sign()==1
    # The graph connects the alternative third axes available for a fixed pair.
    triples=[set(s) for s in combinations(range(6),3) if ok([V[k] for k in s])]
    assert len(triples)==10
    edges={tuple(sorted(a^b)) for a,b in combinations(triples,2) if len(a&b)==2}
    seen={0}
    for _ in range(6):
        seen.update(j for i,j in edges if i in seen)
        seen.update(i for i,j in edges if j in seen)
    assert len(seen)==6
    # For every signed leaf direction cover its full F orbit with five K translates.
    opts={}
    for v in I:
        blocks={}
        for h in N:
            if action(F[h],v)==d:
                key=frozenset(M[k][h] for k in K)
                blocks.setdefault(key,[]).append(h)
        assert len(blocks)==5 and all(len(t)==2 for t in blocks.values())
        assert Counter(u for z in blocks for u in z)==Counter(N)
        opts[v]={}
        for pack in product(*blocks.values()):
            center=frozenset(M[j][h] for h in pack for j in J)
            if len(center)==40:
                opts[v][center]=pack
    count=0
    for x,y,z in combinations(I,3):
        if neg(x) in (y,z) or neg(y)==z or not ok((x,y,z)):
            continue
        a,b,c=(opts[v] for v in (x,y,z))
        allg=frozenset(N)
        i,j,k=next((i,j,allg-i-j) for i in a for j in b if not i&j and allg-i-j in c)
        assert Counter(k0 for g0 in a[i]+b[j]+c[k] for k0 in (M[t][g0] for t in J))==Counter(N)
        count+=1
    assert count==80
    print('Positive triples, signed direction sets, F labels and dual coordinates:',len(triples),count)


def grid(a,b,c):
    return set(product(range(a),range(b),range(c)))


def simplex(m):
    return {(x,y,z) for x in range(m+1) for y in range(m+1-x)
            for z in range(m+1-x-y)}


def slab(m):
    return {(x,y,z) for z in range(2) for x in range(m+1-z)
            for y in range(m+1-z-x)}


def collar(m):
    return {(x,y,z) for z in range(8) for x in range(m+9-z) for y in range(m+9-z-x)
            if (x//2+y//2)*2>=m}


def portal(B,e,face,incoming):
    # face = signed outward coordinate. Centre of each 4 by 4 patch is (3.5,3.5).
    i=abs(face)-1
    s=1 if face>0 else -1
    x=7 if s>0 else 0
    if not incoming:
        x+=s
    if (x-e[i])%2:
        patch={tuple(x if j==i else v[j] for j in range(3))
               for v in product(range(2,6),repeat=3)}
        if incoming:
            assert patch<=B
            B-=patch
            x-=s
        else:
            assert not B&patch
            B|=patch
            x+=s
    p=[4-u for u in e]
    p[i]=x
    if incoming:
        B.remove(tuple(p))
    else:
        assert tuple(p) not in B
        B.add(tuple(p))


def cell(spec):
    B=grid(8,8,8)
    for e,f,inc in spec:
        portal(B,e,f,inc)
    return B


def terminal(e,i):
    B=grid(8,8,max(8,i+2))
    portal(B,(e,e,e),-1,True)
    if e:
        B|=set(product([8],range(2,6),range(i,i+2)))
    B.add((8+e,4-e,i+e))
    return B


def cases():
    seed={(0,2,0),(0,6,0),(2,0,0),(4,2,0),(6,0,0)}
    yield 'tip',simplex(8)-seed
    yield 'collar',collar(4)-set(product((2,4),(2,4),(0,)))
    yield 'collar strip',{v for v in collar(2) if v[0]<2}
    yield 'slide right',(grid(6,2,6)|{(0,0,6)})-{(2,0,0)}
    yield 'slide left',(grid(4,2,6)|{(2,0,6)})-{(0,0,0)}
    yield 'width eight',{v for v in slab(8) if v[0]<8}
    yield 'diagonal strip',{(x,y,z) for x,z in product(range(2),repeat=2)
                            for y in range(3-x-z,11-x-z)}
    yield 'diagonal end',slab(10)-slab(2)
    for m in (12,14,16,18):
        e=m//2%2
        B=slab(m)
        if e:
            B-=set(product([0],range(2,6),range(2)))
        B.remove((e,4-e,e))
        yield f'exterior {m}',B
    for i,e in product(range(0,14,2),range(2)):
        yield f'terminal {i} {e}',terminal(e,i)
    # The third coordinate can be reflected while the first two stay fixed.
    for f,e in product([1,2],product(range(2),range(2),[0])):
        B=cell([(e,-1,True),(e,f,False)])
        yield f'route {f} {e}',{v for v in B if 2<=v[2]<6}
    # Symmetry of the two transverse coordinates permits 0 <= y <= z <= 3.
    for x,y,z in product(range(8),range(4),range(4)):
        if y>z:
            continue
        p=(x,y,z)
        B=grid(8,8,8)-{p}
        portal(B,tuple(u%2 for u in p),1,False)
        yield f'source {p}',B
    merge=[((0,0,0),-1),((1,0,0),1),((0,1,0),2),((0,0,1),3)]
    yield 'merge',cell([(e,f,True) for e,f in merge])
    yield 'birth',cell([(e,-f,False) for e,f in merge])
    yield 'twist',cell([((0,0,0),i,True) for i in (-1,-2)]+
                       [((1,1,1),i,False) for i in (1,2)])


def directions(v,i):
    return [
        v[:j]+(v[j]+(1 if i>>j&1 else -1),)+v[j+1:] for j in range(3)]


def verify_table():
    data=decompress(Path(__file__).with_name('i32.z').read_bytes())
    pos=0
    stars=0
    for n,(name,V0) in enumerate(cases(),1):
        used=set()
        for c in sorted(V0):
            a=data[pos]
            pos+=1
            if not a:
                continue
            assert 1<=a<=8
            pts={c,*directions(c,a-1)}
            assert len(pts)==4 and not pts&used and pts<=V0,name
            used.update(pts)
            stars+=1
        assert used==V0,name
    assert pos==len(data)
    print(f'{n} finite templates, {stars} tripods, {pos} sites passed.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    geometry()
    verify_table()
