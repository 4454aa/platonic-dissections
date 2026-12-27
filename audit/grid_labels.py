"""Check actual D8 actions and grid seeds from grid.md independently of two-class tile()."""
import sys
if not __debug__:
    raise SystemExit("Use Python without -O")
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'connected'))
from check_grid import CASES
from check_grid_family import U,OUTER,CENTRE
from collections import defaultdict
from itertools import product, permutations
def add(x,v,s=1):
    return tuple(a+b*s for a,b in zip(x,v))
def act(g,x):
    return tuple(x[g.index(i)] for i in range(4))
def mul(g,h):
    return tuple(g[x] for x in h)
def parity(g):
    return sum(g[i]>g[j] for i in range(4) for j in range(i+1,4))%2
zero=(0,0,0,0)
e=[tuple(int(i==j) for i in range(4)) for j in range(4)]
v=[add(e[i],e[(i+1)%4],-1) for i in range(4)]
rev=lambda x: add(zero,x,-1)
dirs=v+[rev(u) for u in v]
G=[g for g in permutations(range(4)) if all(act(g,x) in dirs for x in v)]
assert len(G)==8
gamma={d:next(g for g in G if act(g,d)==v[0]) for d in dirs}
assert all(parity(gamma[d])==i%2 for i,d in enumerate(dirs))
total=0
def check(L,U,A,B):
    global total
    transforms=[(g,s) for g in G for s in (B if parity(g) else A)]
    D=set(A)|set(B)
    outside=set(range(L))-D
    def grid(d,d2,swap):
        nonlocal L
        global total
        seeds=[]
        for k,(a,b) in enumerate(((d,d2),(d2,d))):
            same=parity(gamma[d])==parity(gamma[d2])
            for p in D:
                begin=add(zero,b,p)
                if (p in A)^bool(k and same)^swap:
                    seeds.append((begin,a))
                else:
                    seeds.extend((add(begin,a,u),a) for u in U if u)
                    seeds.extend((add(begin,a,L-1-u),rev(a)) for u in U)
        targets=defaultdict(set)
        for w,axis in seeds:
            z=act(gamma[axis],w)
            for g,s in transforms:
                h=mul(g,gamma[axis])
                image=act(g,add(z,v[0],s))
                key=tuple(image[t] for t in h)
                assert h not in targets[key]
                targets[key].add(h)
                total+=1
        assert len(targets)==L*len(D) and all(len(labels)==8 for labels in targets.values())
        if not swap:
            assert all((add(zero,d,j) in targets)==(j in D) for j in range(L))
        if not same:
            for i in D:
                assert ((add(zero,d,i),d2) in seeds)==((i in A)^swap)
                assert ((add(zero,d2,i),d) in seeds)==((i in A)^swap)
            if not swap:
                expected={(x,y) for x,y in product(D,D)}|set(product(outside,B))|set(product(B,outside))
                assert set(targets)=={add(add(zero,d,x),d2,y) for x,y in expected}
    for i,j in [(0,5),(0,7),(0,6),(5,2),(7,2),(0,1),(1,2)]:
        for swap in [False,True]:
            grid(dirs[i],dirs[j],swap)
for case in CASES:check(*case)
for s,(A,B) in CENTRE.items():check(6*s,U,A,B)
print('PASS 13 sets, 7 direction pairs, 2 signs, actual D8 action hits',total)
