"""D32. Mixed vertex (N/2,N/2,0) and transfer between its arms."""
from edge import *
from functools import lru_cache

# -a = sqrt(5)*xi + eta + zeta.  The clip index in arm() is 3 or 4.
# The central cap level changes at max(a,b) + 4*(1+sqrt(5)) = 2j.
CUTS = breaks(-A-2,Q(0),range(-4,20),[2*j-4*P for j in range(3,8)])

def arm(a,ey,ez,C):
    n0 = 2*C
    m0 = 2*((a-A*n0-20)/2).floor()
    assert -44 <= m0 <= -34
    V = set()
    for n in range(-2,20):
        u = (a-A*n).floor()
        if n < 0:
            g = gtype(a,n)
            for m in range(m0,-10):
                h = 8 if m < -18 else u-m+1-WALL[g-1][n%2][(m+10+n%2*ey)%8]
                for k in range(h):
                    V.add((-1-n,m,k))
        else:
            for m,k in product(range(m0,-10),range(8)):
                if m+k+prefix(n,k,ez,n<2) <= u:
                    V.add((-1-n,m,k))
    return V,m0

def arm_slots(v):
    x,m,k = v
    if x == 1 and m < -28 and k < 8:
        return 0

def arm_instances():
    # Use the full intervals, so even a change of the optional clip cannot
    # introduce a dependence on the chosen sample in an interval.
    for ey,ez in product(range(2),repeat=2):
        l = -A-phase(ey)[1]-phase(ez)[1]
        r = -phase(ey)[0]-phase(ez)[0]
        for j,(a,b) in enumerate(CUTS):
            if a < r and b > l:
                yield tag(j,ey,ez), (mid((a,b)),ey,ez)

def arm_data(v,aux):
    C,P = aux
    assert C in (3,4)
    A,m0 = arm(*v,C)
    T = frozenset(tuple(t) for t in P)
    assert len(T) == len(P)
    for x,m,k in T:
        assert m in (-11,-10) and ((x,m,k) in A) == (m == -11)
    return Tile(A^T,arm_slots),T,m0

def shift(P,w,h=10):
    # P = incoming exception sites with second coordinate -1 (missing)
    # or 0 (excess already covered). The new signature is translated by (h,8).
    V = set(product(range(w),range(h),range(16)))
    assert all(0 <= x < w and y in (-1,0) and 0 <= z < 8 for x,y,z in P)
    return Tile(V^P^{(x,y+h,z+8) for x,y,z in P})

def shift_tile(D,w,m0):
    P = {(m-m0,-1 if sign < 0 else 0,k) for (_,m,k),sign in D}
    assert len(P) == len(D)
    return shift(P,w)

def phase_pairs():
    # No relation between the cyclic choice of outlet and the order of xi,eta.
    neg = [(-r,-l) for l,r in CUTS]
    for ex,ey in ((0,0),(0,1),(1,1)):
        for ez in range(2):
            for i,u in enumerate(neg):
                for j in range(i+1):
                    if possible(u,neg[j],ex,ey,phase(ez)):
                        yield i,j,ex,ey,ez
                        if (i,ex)!=(j,ey):
                            yield j,i,ey,ex,ez

def arm_ids(i,j,ex,ey,ez):
    return tag(i,ey,ez),tag(j,ex,ez)

def core_parts(a,b,ex,ey,ez,R=22):
    K = 2*((max(a,b)+4*P)/2).floor()
    assert 8 <= K <= 12
    # n,m denote integer positions relative to N/2
    for n in range(-R,5):
        lo = max(-R,2*(n//2-4)) if n<0 else -10
        hi = min(5,2*(n//2+5)) if n < -10 else 5
        for m in range(lo,hi):
            if n < 0 and m < 0:
                h = min(K, (a-A*n).floor()-m+1-endcut(n,m,ey),
                        (b-A*m).floor()-n+1-endcut(m,n,ex))
                for k in range(h):
                    yield n,m,k
            elif n >= 0 > m:
                for k in range(8):
                    if m+k+prefix(n,k,ez,n<2) <= (a-A*n).floor():
                        yield n,m,k
            elif m >= 0 > n:
                for k in range(8):
                    if n+k+prefix(m,k,ez,m<2) <= (b-A*m).floor():
                        yield n,m,k

def central_tile(v,xfer,R=22):
    i,j,ex,ey,ez = v
    a,b = mid(CUTS[i]),mid(CUTS[j])
    V = set(core_parts(a,b,ex,ey,ez,R))
    for ax,key in enumerate(arm_ids(*v)):
        for x,m,k in xfer[key]:
            t = (-1-x,m,k) if ax == 0 else (m,-1-x,k)
            if m == -10:
                V.remove(t)
            else:
                assert t not in V
                V.add(t)
    def slots(p):
        n,m,k = p
        if n == R-1 and m >= 12 and k < 8:
            return 0
    return Tile(((-1-n,-1-m,k) for n,m,k in V),slots)

def elbow(v,xfer,R,width,released=()):
    assert R in (12,14,16) and R < width <= 28 and width%2 == 0
    t = central_tile(v,xfer,R)
    extension = set(product(range(4,R),range(R,width),range(8)))
    assert not extension & t.V
    V = t.V | extension
    for q in released:
        assert q not in V
        V.add(q)
    def slots(p):
        n,m,k = p
        if n == R-1 and 12<=m<width and k<8:
            return 0
    return Tile(V,slots)


def verify_arms(w):
    xfer = {}
    for key,v in arm_instances():
        tile,T,m0 = arm_data(v,w.read(key))
        xfer[key] = T
        D = w.verify(key,tile)
        w.verify('s'+key,shift_tile(D,-28-m0,m0))
    return xfer

def verify_minor(w):
    for key,tile in minor_cases():
        D = w.verify(key,tile)
        w.verify('s'+key,shift_tile(D,int(key.split('_')[1]),0))

def collect_releases(arms):
    result = {}
    for key,v in arm_instances():
        aux,s = arms.data[key]
        tile,T,m0 = arm_data(v,aux)
        stars = []
        for p,c in zip(sorted(tile.V),s):
            if c == '0' or p[1] < -24:
                continue
            h = int(c)-1
            W = {p}|{step(p,i,1 if h&(1<<i) else -1) for i in range(3)}
            assert W <= tile.V
            assert min(q[1] for q in W) > -28
            stars.append((p[1],frozenset((x,-1-y,z) for x,y,z in W)))
        result[key] = stars
    return result

def released_sites(stars,v,d):
    assert len(d)==2 and all(10<=t<=24 for t in d)
    for j,key in enumerate(arm_ids(*v)):
        for m,P in stars[key]:
            if m >= -d[j]:
                for x,y,z in P:
                    yield (y,x,z) if j else (x,y,z)

# Deduplicate by the pair of integer profiles and the full transfer masks.
def phase_groups(xfer):
    groups = {}
    @lru_cache(None)
    def cuts(i):
        a = mid(CUTS[i])
        return tuple((a-A*n).floor() for n in range(-4,5))
    for s in phase_pairs():
        i,j,ex,ey,ez = s
        K = 2*((max(mid(CUTS[i]),mid(CUTS[j]))+4*P)/2).floor()
        x,y = arm_ids(*s)
        sig = cuts(i),cuts(j),ex,ey,ez,K,xfer[x],xfer[y]
        groups.setdefault(sig,[]).append(s)
    for j,V in enumerate(groups.values(),1):
        yield tag(j),V

def verify_elbow(main,alt,xfer,stars):
    count = 0
    for key,V in phase_groups(xfer):
        count += len(V)
        if key in main.data:
            R,width = main.read(key)
            main.verify(key,elbow(V[0],xfer,R,width))
            continue
        for v in V:
            k = tag(key,*v)
            R,width,d = alt.read(k)
            tile = elbow(v,xfer,R,width,released_sites(stars,v,d))
            alt.verify(k,tile)
    print('central interval pairs:',count,flush=True)
