"""D32. Endcaps, ordinary inclined edges, coordinate edges, central corner."""
from face import *
from functools import lru_cache
from itertools import combinations_with_replacement

AL = Q(18)-A-2
AH = Q(1801,0,100)

def phase(e):
    return (1-q,Q(1)) if e else (Q(0),1-q)

def d_range(I,lows,highs):
    """Intersect I with c + u*t < d + v*t for every lower and upper term."""
    a,b = I
    for (c,u),(d,v) in product(lows,highs):
        z = Q(0)+v-u
        if z > 0:
            a = max(a, (Q(0)+c-d)/z)
        elif z < 0:
            b = min(b, (Q(0)+d-c)/(-z))
        elif c >= d:
            return Q(0),Q(0)
        if a >= b:
            break
    return a,b

def possible(aa,bb,ex,ey,lam):
    """Open feasibility of x in phase(ex), y=x+d in phase(ey), x<y,
    a = lambda + (1+sqrt(5))*x+d,  b = a+(sqrt(5)-1)*d.
    """
    la,ra = aa
    lb,rb = bb
    lx,rx = phase(ex)
    ly,ry = phase(ey)
    start,end = max(Q(0),ly-rx),min(Q(1),ry-lx)
    if start >= end or la+B*start >= rb or lb >= ra+B*end:
        return False
    l,r = lam
    if l+P*lx+start >= ra or r+P*rx+end <= la:
        return False
    L = [(la,0),(lb,-B),(l+P*lx,1),(l+P*ly,-A)]
    R = [(ra,0),(rb,-B),(r+P*rx,1),(r+P*ry,-A)]
    a,b = d_range((start,end),L,R)
    return a < b

def endcut(x,y,e):
    t = y-2*(x//2-4)+x%2*e
    return END[x%2][t] if 0 <= t < 4 else 0

def gtype(a,i):
    return (a-A*i).floor()-(a-A*(i+1)).floor()-1

def minor_cases():
    cases = set()
    for e in (0,1):
        for iv in breaks(Q(20),Q(22),[*range(10),-2]):
            a = mid(iv)
            h = 4 if a < 26-2*A else 6
            X = [(a-A*i).floor() for i in range(10)]
            V = frozenset((-1-i,j,t) for i in range(10) for j,t in product(range(h),range(8))
                          if j+t+prefix(i,t,e) <= X[i])
            if (h,V) in cases:
                continue
            n = len(cases)
            cases.add((h,V))
            def slot(p):
                return 0 if p[0] == -1 else None
            yield tag(n,h), Tile(V,slot)

def double_profiles(R=16):
    S = [(x,y) for x,y in product(range(-R,8),repeat=2) if abs(x//2-y//2) <= 4]
    cuts = breaks(-B,Q(2),range(-R,8),(Q(0),8-2*P))
    @lru_cache(None)
    def levels(iv,e,rev):
        a = mid(iv)
        X = {i:(a-A*i).floor() for i in range(-R,8)}
        return [X[x]-y-endcut(x,y,e)+1 for x,y in
                ((t[::-1] for t in S) if rev else S)]
    profiles = set()
    for ex,ey in ((0,0),(0,1),(1,1)):
        maxd = phase(ey)[1]-phase(ex)[0]
        for aa,bb in product(cuts,repeat=2):
            if aa[0]<0 or bb[0]>=aa[1] or aa[0]>=bb[1]+maxd*B:
                continue
            h = 6 if aa[1] <= 8-2*P else 8
            for a,b,x,y in ((aa,bb,ex,ey),(bb,aa,ey,ex)):
                H = bytes(max(0,min(h,u,v)) for u,v in zip(levels(a,y,False),levels(b,x,True)))
                if (h,H) in profiles:
                    continue
                n = len(profiles)
                profiles.add((h,H))
                yield tag(n,h), [(x,y,z) for (x,y),z in zip(S,H) if z]

def double_cases(width=10,R=16):
    def slot(p):
        k,x,y = p
        if x == -1 and -10 <= y < -10+width:
            return 1
    for key,T in double_profiles(R):
        yield key, Tile(((k,-R-1-x,-R-1-y) for x,y,h in T for k in range(h)),slot)

def tri_core_profiles(R=14):
    # Rotate the coordinates cyclically so a is the smallest threshold.
    # When a coordinate i is minimal, the other coordinate coefficients
    # are 1, hence only breakpoints at integers plus sqrt(5)*i matter.
    cuts = breaks(AL,AH,range(5))
    S = [(u,v,w) for u,v,w in product(range(R),repeat=3)]
    profiles = set()
    orders = ((0,1,2),(0,2,1))
    @lru_cache(None)
    def active(iv,axis):
        x = mid(iv)
        T = [(-x+A*i).floor() for i in range(R)]
        return frozenset(v for v in S if T[v[axis]]+sum(v)-v[axis] < 0)
    for a,b,c in combinations_with_replacement(cuts,3):
        if c[0] >= a[1]+B:
            continue
        for j,k in ((1,2),(2,1)):
            Z = active(a,0) | active(b,j) | active(c,k)
            if Z in profiles:
                continue
            n = len(profiles)
            profiles.add(Z)
            yield tag(n), (v for v in S if v not in Z)

def tri_core_cases(R=14):
    def slot(p):
        for i in range(3):
            if p[i] == -1 and p[(i+2)%3] >= 10-R:
                return i
        for i in range(3):
            if p[i] == -1 and min(p[(i+1)%3],p[(i+2)%3]) >= 6-R:
                return i
    for key,S in tri_core_profiles(R):
        yield key, Tile((tuple(t-R for t in v) for v in S),slot)

def tri_arm_profiles(o=4,r=10,R=14):
    # min(u,v) <= 1 has a variable lower bound.  At the other sites
    # the whole [R,H) is available.
    S = [(u,v) for u,v in product(range(-14,r),repeat=2)
         if min(u,v) >= 0 or abs(u//2-v//2) <= 4]
    cuts = breaks(AL,AH,[*range(-14,2),-o-1])
    @lru_cache(None)
    def levels(iv,e,rev):
        a = mid(iv)
        X = {i:-(-a+A*i).floor() for i in range(-14,r)}
        return [X[u]-v+(endcut(-1-u,-1-v,e) if u<0 else 0)
                for u,v in ((t[::-1] for t in S) if rev else S)]
    profiles = set()
    for ex,ey in ((0,0),(0,1),(1,1)):
        for aa,bb in product(cuts,repeat=2):
            if not possible(aa,bb,ex,ey,(AL,AH-A-1)):
                continue
            H = -2*((-mid(aa)-A-2-P*o)/2).floor()
            for a,b,x,y in ((aa,bb,ex,ey),(bb,aa,ey,ex)):
                L = bytes(min(H,max(R,u,v)) for u,v in zip(levels(a,y,False),levels(b,x,True)))
                if (H,L) in profiles:
                    continue
                n = len(profiles)
                profiles.add((H,L))
                yield tag(n,H), [(u,v,w) for (u,v),w in zip(S,L) if w<H],H

def tri_arm_cases(o=4,width=6):
    def slot(p):
        if p[0] == -1 and -10 <= p[1] < -10+width:
            return 0
    for key,T,H in tri_arm_profiles(o):
        yield key, Tile(((u-10,v-10,j-14) for u,v,w in T for j in range(w,H)),slot)

def cases(kind):
    if kind == 'minor':
        yield from minor_cases()
    elif kind.startswith('double'):
        yield from double_cases(int(kind[6:]))
    elif kind == 'tricore':
        yield from tri_core_cases()
    elif kind.startswith('triarm'):
        yield from tri_arm_cases(int(kind[6:]))
    else:
        raise ValueError(kind)

if __name__ == '__main__':
    from find import Writer,trials
    import sys
    for kind in sys.argv[1:]:
        if kind == 'sizes':
            print('sizes', [sum(1 for t in it) for it in
                    (minor_cases(),double_profiles(),tri_core_profiles(),*(tri_arm_profiles(o) for o in (2,4,6,8)))],flush=True)
            continue
        w = Writer(kind)
        for i,(key,tile) in enumerate(cases(kind)):
            w.store(key,tile)
            if i%50 == 49:
                print(kind,i+1,flush=True)
        w.close()
