"""Build 22 positions, recheck all three seeds and the oriented flags.
Coordinates in this file are Cartesian. Each tuple u is twice a cell centre.
"""
from itertools import permutations,product
from pathlib import Path
from collections import Counter
import zlib, sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import check as base

def mat(x,p):
    return tuple(x[abs(i)-1]*(1 if i>0 else -1)for i in p)

def det(v):
    x,y,z=v
    return sum(x[i]*(y[i-2]*z[i-1]-y[i-1]*z[i-2])for i in range(3))

def flags(u):
    # Each edge is in two triangular faces. A tetrahedron has 24 flags,
    # an octahedron 48. Return the sign of each incident ordered triple.
    vertices=list(base.vertices(u))
    for x,y,z in permutations(vertices,3):
        if all(sum((a-b)**2 for a,b in zip(j,k))==2 for j,k in ((x,y),(y,z),(z,x))):
            v=det([tuple(2*a-b for a,b in zip(p,u))for p in (x,y,z)])
            if v==0:raise ValueError("degenerate flag")
            yield x,1 if v>0 else -1

def main():
    if not __debug__:raise RuntimeError("Run with assertions")
    base.check()
    poses=list(base.transforms())
    poses += [(tuple(-x for x in p),tuple(-x for x in t))for p,t in poses]
    assert len(set(poses))==22
    for j,(p,t) in enumerate(poses):
        assert det([mat(e,p)for e in ((1,0,0),(0,1,0),(0,0,1))])==(1 if j<11 else -1)
    for u in [(1,1,1),(-1,1,1),(0,2,0)]:
        a=list(flags(u))
        assert len(a)==(24 if u[0]%2 else 48)
        assert 2*sum(s==1 for _,s in a)==len(a)
        assert {x for x,s in a if s==1}==set(base.vertices(u))
    good=list(base.catalogue())
    target=Counter(product(good,(-1,1)))
    data=zlib.decompress((base.ROOT/"sets.z").read_bytes())
    w=(len(good)+7)//8
    assert len(data)==3*w
    for j in range(3):
        picked=[u for i,u in enumerate(good)if data[j*w+i//8]>>(i%8)&1]
        images=Counter()
        for u in picked:
            for i,(p,t)in enumerate(poses):
                v=tuple(a+2*b for a,b in zip(mat(u,p),t))
                images[(v,1 if i<11 else -1)]+=1
        assert images==target
        nf=sum(12 if u[0]%2 else 24 for u in picked)
        assert nf*22==sum(24 if u[0]%2 else 48 for u in good)
        print(f"PASS {j+1}   {nf} x 22 = {22*nf} flags   {len(images)} oriented cells")
if __name__=="__main__":main()
