"""Independent finite verification for i14.md and the common seven-site library."""
from collections import Counter
from itertools import product
from pathlib import Path
from zlib import decompress
import json
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from verify import Z, zero, one, p, q, I, D, roots, axes, plus, sub, neg, dot, cross
from check_bars import flat,det
from check_proper import G as group,action,pre

G=sorted(group)
d=(zero,p,one)
n=(Z(-2),zero,zero)
U={(-one,p,q),(-p,-q,one),(zero,Z(-2),zero),
   (p,-q,-one),(-q,one,-p),(one,p,-q)}
J=[g for g in G if pre(g,n)==n]
K=[g for g in G if pre(g,n) in U]
A=[d,(zero,p,-one),(p,one,zero)]
E=[(-one,zero,p),(-one,zero,-p),(p,-one,zero)]
CUBE=set(product(range(2),repeat=3))

def data(name):
    return json.loads(decompress((HERE/(name+'.z')).read_bytes()))

def geometry():
    assert len(G)==60 and len(set(G))==60
    assert len(U)==6 and U<=roots|axes and n in axes
    assert len(K)==12 and len(J)==2
    assert {action(g,n) for g in G}==roots|axes
    assert set(A+E)|set(map(neg,A+E))==I
    assert det(list(map(flat,A+E))) and dot(A[0],cross(*A[1:])).sign()
    assert axes|{tuple(p*u for u in a) for a in axes}<={sub(a,b) for a,b in product(I,repeat=2)}
    for i,v in enumerate(E):
        assert v==tuple(a-q*(b+c) for a,b,c in zip(A[i],A[i-1],A[i-2]))
    assert any({v for v in I if dot(v,b)==p*p}==set(A) for b in D)
    assert len({frozenset(action(g,v) for v in A) for g in G})==20
    assert any([action(g,v) for v in A]==A[1:]+A[:1] for g in G)
    print('Proper group, 12+2 placements, cone and integral directions passed.')

def images(h,L):
    g=G[h]
    inv=[g.index(i) for i in range(len(g))]
    return [G.index(tuple(a[i] for i in inv)) for a in L]

def check_library():
    outgoing=[images(t,K) for t in range(60)]
    incoming=[images(t,J) for t in range(60)]
    library=data('seven')
    assert len(library)==2
    output=[]
    for base,table,count in zip((A,E),library,(600,214)):
        assert len(table)==count
        steps={v:tuple((1 if u==v else -1)*int(i==j) for i in range(3))
               for j,u in enumerate(base) for v in (u,neg(u))}
        tiles=[]
        for sites,labels in table:
            pts=list(map(tuple,sites))
            assert len(pts)==len(set(pts))==len(labels)==7
            assert all(len(v)==3 and all(type(i)==int for i in v) for v in pts)
            assert list(map(min,zip(*pts)))==[0,0,0] and pts==sorted(pts)
            ledger={v:Counter() for v in pts}
            assert sum(map(len,labels))==30
            for v,row in zip(pts,labels):
                for h in row:
                    assert type(h)==int and 0<=h<60
                    w=plus(v,steps[action(G[h],d)])
                    ledger[v].update(outgoing[h])
                    ledger[w].update(incoming[h])
            assert all(u==Counter(range(60)) for u in ledger.values())
            tiles.append(tuple(pts))
        assert tiles==sorted(set(tiles))
        assert {tuple(sorted(CUBE-{p})) for p in CUBE}<=set(tiles)
        output.append(tiles)
    print('Seven-site library: 600 A, 214 E. Directly checked all 341880 group labels.')
    return output[0]

def tube(a,b=0,j=1,s=1):
    return {(s*x,y,z) if j==1 else (s*x,z,y)
            for y in range(4) for z in range(2) for x in range(a if y<2 else b)}

def pillar():
    yield 'rod',tube(7)
    V=tube(9)
    for x,y,z in V:
        yield f'hole {x} {y} {z}',V-{(x,y,z)}
    for t,j,s in product(range(7),(1,2),(-1,1)):
        yield f'pair {t} {j} {s}',tube(t*2,14-t*2,j,s)

def simplex(h):
    return {v for v in product(range(h),repeat=3) if sum(v)<h}

def ico():
    for name,h,ymax,zmax in [('C',8,2,2),('S',12,12,12),('T',14,14,2),
                 ('R',8,2,7),('R',9,2,7),('W',9,9,7),('W',10,10,7)]:
        yield name+str(h),{v for v in simplex(h) if v[1]<ymax and v[2]<zmax}

def check_table(name,cases,tiles):
    table=data(name)
    total=0
    for i,(key,V) in enumerate(cases,1):
        seen=set()
        for idx,*offset in table.pop(key):
            assert all(type(x)==int for x in (idx,*offset))
            assert 0<=idx<len(tiles) and len(offset)==3
            tile={plus(v,offset) for v in tiles[idx]}
            assert not seen&tile and tile<=V,key
            seen.update(tile)
            total+=1
        assert seen==V,key
    assert not table
    print(f'{name}: {i} templates, {total} seven-site tiles, {total*7} points.')

def main():
    if not __debug__:
        raise SystemExit('Run without -O')
    geometry()
    tiles=check_library()
    check_table('pillar',pillar(),tiles)
    check_table('ico',ico(),tiles)

if __name__=='__main__':
    main()
