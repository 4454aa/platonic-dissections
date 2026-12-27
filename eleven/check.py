"""Integer verification of a path-connected 11-dissection of the octahedron."""
from pathlib import Path
from itertools import product
from collections import Counter
import zlib

ROOT = Path(__file__).resolve().parent
N = 22

def catalogue():
    # Cartesian, in doubled coordinates.
    r = range(-2*N+1,2*N)
    for x,y,z in product(r,repeat=3):
        if abs(x)+abs(y)+abs(z) >= 2*N:
            continue
        if x%2 == y%2 == z%2 and (x%2 or (x+y+z)%4 == 2):
            yield (x,y,z)

def transforms():
    for a,b in product((-1,1),repeat=2):
        yield ((a,b*2,a*b*3),(0,0,0))
        yield ((3*a,2*b,-a*b),(0,0,0))
    yield ((-3,-2,-1),(0,1,1))
    yield ((-1,3,2),(1,0,-1))
    yield ((2,1,-3),(-1,-1,0))

def images(u):
    for p,t in transforms():
        yield tuple((1 if j>0 else -1)*u[abs(j)-1]+2*r for j,r in zip(p,t))

def vertices(u):
    if u[0]%2:
        for d in product((-1,1),repeat=3):
            v=tuple((x+i)//2 for x,i in zip(u,d))
            if sum(v)%2==0:yield v
    else:
        for j,d in product(range(3),(-1,1)):
            yield tuple(x//2+(d if i==j else 0) for i,x in enumerate(u))

def connected(cells):
    todo=set(cells)
    V={}
    for u in todo:
        for v in vertices(u):V.setdefault(v,[]).append(u)
    queue=[todo.pop()]
    for u in queue:
        for v in vertices(u):
            for a in V.pop(v,()):
                if a in todo:
                    todo.remove(a);queue.append(a)
    if todo:raise ValueError(f'unreachable cells: {len(todo)}')
    return len(queue)

def check(data=ROOT/'sets.z'):
    for p,t in transforms():
        inv=sum(abs(a)>abs(b) for j,a in enumerate(p)for b in p[j+1:])
        if sorted(map(abs,p))!=[1,2,3] or (inv+sum(x<0 for x in p))%2 or sum(t)%2:
            raise ValueError('invalid motion')
    good=list(catalogue())
    want=Counter(good)
    raw=zlib.decompress(Path(data).read_bytes())
    nbytes=(len(good)+7)//8
    n,r=divmod(len(raw),nbytes)
    if not n or r:raise ValueError('wrong table length')
    B=set()
    for s in range(n):
        tab=raw[s*nbytes:(s+1)*nbytes]
        rows=[p for j,p in enumerate(good)if tab[j//8]>>(j%8)&1]
        if sum(x.bit_count()for x in tab)!=len(rows):raise ValueError('padding')
        if Counter(x for r in rows for x in images(r))!=want:raise ValueError('cover')
        print(f'PASS layer {s+1}: {len(rows)} × 11 = {len(good)} cells')
        B.update(rows)
    print(f'PASS {n} layers, {connected(B)} cells connected at vertices')

if __name__=='__main__':check()
