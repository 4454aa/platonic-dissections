"""Integer verification of the octahedron 15-dissection certificate."""
from collections import Counter
from itertools import permutations,product
import json
from pathlib import Path

def all_cells():
    for i,j,k in product(range(-9,10),repeat=3):
        if abs(i)+abs(j)+abs(k)>=10 or not (i%2==j%2==k%2):continue
        if i%2==0 and (i+j+k)%4:continue
        for p in permutations(range(3)):
            for s in [+1,-1]:
                yield (i,j,k),p,s

def images(c,p,s):
    for perm in permutations(range(3)):
        for sig in [1,-1]:
            yield tuple(sig*c[j] for j in perm),tuple(p[j] for j in perm),s*sig
    x,y,z=c
    a,b,d=p
    yield (x+2,2-y,z),(a,b,d),-s
    yield (2-y,z,x+2),(b,d,a),-s
    yield (z,x+2,2-y),(d,a,b),-s

def verify(src=Path(__file__).with_name("octa15star.json")):
    data=json.loads(Path(src).read_text())
    if (data["n"],data["t"],data["s"]) != (5,[1,-1,0],[1,-1,1]):
        raise ValueError('invalid metadata')
    rows=data["rows"]
    for c,p,s in rows:
        if len(c)!=3 or sorted(p)!=[0,1,2] or abs(s)!=1:
            raise ValueError('invalid label')
        if not all(type(v) is int for v in [*c,*p,s]):
            raise ValueError('integer data required')
    actual=Counter(img for c,p,s in rows for img in images(c,p,s))
    expected=Counter(all_cells())
    if actual!=expected:
        raise ValueError((list((actual-expected).items())[:3],list((expected-actual).items())[:3]))
    print("PASS",len(rows),"x 15 =",len(actual),"regions")
    print(Counter(c[0]%2 for c,p,s in rows))

if __name__=='__main__':verify()
