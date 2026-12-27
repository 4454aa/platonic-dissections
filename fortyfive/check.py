"""Finite checks for the straight triomino argument. Uses only Python 3.10+."""
from pathlib import Path
from itertools import product
from collections import Counter
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'golden'))
from verify import roots, axes, Z, p, q, one, zero, dot, neg
from check_bars import flat, det, check_geometry

def require(p, name):
    if not p:
        raise ValueError(name)

def coordinates(rows, v):
    d = det(rows)
    out = []
    for i in range(6):
        n = det(rows[:i]+[v]+rows[i+1:])
        require(n%d==0,'a direction is not in the six-vector lattice')
        out.append(n//d)
    return tuple(out)

def check(ico):
    V = roots | axes
    if ico:
        V = {(x,z,y) for x,y,z in V}
        A = (one,-q,p)
        extra = [(q,-p,-one),(q,p,-one),(p,-one,-q)]
    else:
        A = (p,-q,one)
        extra = [(q,-one,-p),(q,-one,p),(p,q,-one)]
    B,C = (zero,Z(2),zero),(zero,zero,Z(-2))
    basic = [A,B,C]
    rows = list(map(flat,basic+extra))
    require(abs(det(rows))==16,'determinant')
    require(set(basic+extra)<=V and len(V)==30,'steps')
    dirs = [v for v in V if next(x.sign() for x in v if x.sign())>0]
    coords = [coordinates(rows,flat(v)) for v in dirs]
    require(len(dirs)==15,'direction count')
    local = [v for v in coords if not any(v[3:])]
    require(len(local)==(3 if ico else 4),'unexpected count of within-sheet moves')
    for v in local:
        require(sum(map(abs,v))==1 or v==(1,0,1,0,0,0), 'unexpected within-sheet step')
    # Every character of (Z/3)^6 is trivial on at least one of the 15 axes.
    freq = Counter()
    for a in product(range(3), repeat=6):
        r=sum(sum(x*y for x,y in zip(a,v))%3==0 for v in coords)
        require(r>0, ('missing annihilator',a))
        freq[r]+=1
    require(sum(freq.values())==729,'frequency count')
    # Exact coordinate bounds for a one-step change in the lattice basis.
    from verify import cross
    den = dot(A,cross(B,C))
    for v in dirs:
        for i in range(3):
            num = dot(v,cross(basic[(i+1)%3],basic[(i+2)%3]))
            require((Z(9)*den*den-num*num).sign()>=0,'large step')
    print('I' if ico else 'D', 'axes',len(coords), 'local',local,
          'multiplicities of annihilating directions',dict(sorted(freq.items())))
    return coords

def residue(p):
    out=[]
    for u in product(range(2),repeat=3):
        x=1
        for i,t in zip(u,p):
            x*=(-1 if t%3==2 else int(t%3==i))
        out.append(x)
    return tuple(out)

def check_carry():
    # Prefix length r=1/2 on the low x side of an upper slab.
    def via(r,y,w):
        return tuple(map(sum,zip(*[residue((i,y,w)) for i in range(r)])))
    for y,w in product(range(2),repeat=2):
        e0,e1 = via(1,y,w),via(2,y,w)
        require(e0==residue((0,y,w)),'first prefix')
        require(tuple(b-a for a,b in zip(e0,e1))==residue((1,y,w)),'second prefix')
        for r in (1,2):
            require(not any(map(sum,zip(*[residue((i,y,w)) for i in range(r-3,r)]))),
                    'crossing rod')
    print('All eight residue coordinates and both interface prefixes verified.')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    for ico in (False,True):
        check_geometry(ico)
        check(ico)
    check_carry()
