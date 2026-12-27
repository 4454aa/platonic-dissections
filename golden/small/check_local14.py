"""Check 383 local D14 templates only. No claim about all boards or the whole solid."""
from itertools import product
from pathlib import Path
import sys,json,zlib
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'fourteen'))
from check import check_library

def cells(u,v,t):
    return set(product(range(u),range(v),range(t)))

def patch(q,x):
    a=(0,0,0)
    b=(0,0,1)
    c=(0,1,0)
    d=(0,1,1)
    e=(1,0,0)
    f=(1,0,1)
    P=[[],[b],[a,b],[a,b,f],[a,b,c,d],[a,b,c,d,e],[a,b,c,d,e,f]]
    return {(i+x,j+x,k) for i,j,k in P[q]}

def local(tiles):
    table=json.loads(zlib.decompress((HERE/'local14.z').read_bytes()))
    count=len(table)
    assert count==383
    n=0
    def verify(V,records):
        nonlocal n
        used=set()
        for idx,x,y,z in records:
            assert all(type(v)==int for v in (idx,x,y,z)) and 0<=idx<len(tiles)
            t={(x+a,y+b,z+c) for a,b,c in tiles[idx]}
            assert not used&t and t<=V
            used.update(t)
            n+=1
        assert used==V

    for u,v,q in product(range(4,11),range(4,11),range(7)):
        V=cells(u,2,2)|cells(2,v,2)|patch(q,2)
        verify(V-patch(len(V)%7,0),table.pop(f'L {u} {v} {q}'))

    patterns=[(0,1,1,2,2),(0,1,1,1,2),(0,0,1,1,2),(0,0,1,1,1),(0,0,0,1,1)]
    for j,d in enumerate(patterns):
        for i in range(7):
            a,b,sol=table.pop(f'join {j} {i}')
            assert type(a)==type(b)==int and d[2]<=a<=11 and d[4]<=b<=11 and a%7==i
            H=max(a,b)
            S={(x,y,z) for y,z in product(range(2),range(4))
               for x in range(H-(a if z<2 else b),H-d[y+z])}
            verify(S,sol)

    for j,(a,b,c) in enumerate(((0,0,0),(0,0,1),(0,1,1),(1,0,1),(1,1,1))):
        h,sol=table.pop(f'cap {j}')
        assert type(h)==int and max(a,b,c)<h<=7
        T={(x,y,z)for y,z in product(range(2),repeat=2)for x in range(h-(0,a,b,c)[y+2*z])}
        verify(T,sol)
    assert not table
    print(f'D14 finite experiments only: {count} templates, {n} tiles, {7*n} points.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Do not use -O.')
    local(check_library())
