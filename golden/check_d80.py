"""Standard-library proof checker for d80.md. Python 3.10+."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from zlib import decompress

from verify import Z, zero, one, p, q, D, I, dot, cross, neg, sub, axes, orbit
from check_bars import flat, det
from check_paths import floor_ratio, remainder
from check_star80 import charge, neighbours, check, geometry as check_groups


a = p+p-one  # sqrt(5)


def geometry():
    check_groups()
    U,T,W = (one,zero,p),(-one,zero,p),(zero,p,one)
    basis = [U,T,W]
    assert dot(U,cross(T,W)) != zero
    forms = [(one,zero,zero),(zero,one,zero),(-p,-p-one,one),(q,zero,one)]
    assert [[dot(f,v) for v in basis] for f in forms] == [
        [one,-one,zero], [zero,zero,p], [zero,p+p,-p-p], [a,one,one]]
    extras = [(zero,p,-one),(p,one,zero),(-p,one,zero)]
    V = basis+extras
    assert set(V)|{neg(v) for v in V} == I
    assert det([flat(v) for v in V])
    assert axes | orbit((p+p,zero,zero)) <= {sub(x,y) for x in I for y in I}
    for c,v in zip([(-q,-q,one),(q,-one,q),(-one,q,q)],extras):
        assert tuple(dot(c,row) for row in zip(*basis)) == v
        u,t,w = c
        assert all((Z(4)-x*x).sign() >= 0 for x in [w+w,t-w,u-t])
    assert a-q-q == one and a*a == Z(5)


def palette(A,B,C,D,E):
    L = [set(),{A},{A,B},{A,B,C},{A,B,D,E},{D},{A,D},{A,B,D}]
    assert all(charge(v) == i for i,v in enumerate(L))
    return L


# All coordinates here are (j,t,w), z=t-w.
P = palette((0,3,-1),(3,0,-1),(2,5,-1),(0,6,-1),(0,0,-1))
Q = palette((1,1,2),(3,0,1),(3,1,2),(0,2,3),(0,0,1))
R = palette((-1,3,2),(-1,2,1),(-1,4,1),(-1,7,3),(-1,5,3))


def shift(V,x=0,y=0,z=0):
    return {(i+x,j+y,k+z) for i,j,k in V}


def combine(*groups):
    V = set()
    for G in groups:
        assert G.isdisjoint(V)
        V |= G
    return V


def slopes():
    # All d_j = ceil(sqrt(5) j - f), 0<=f<1, 0<=j<=5.
    jumps = {remainder(a*Z(j),one) for j in range(6)}
    return sorted({tuple(-floor_ratio(f-a*Z(i),one) for i in range(6))
                   for f in jumps})


def outer_caps():
    # Remainder at maximum u. The (h,r) cases represent received stars.
    base = {remainder(-a*Z(j),one)+Z(i) for j in range(17) for i in range(3)}
    seen = set()
    for rec in [None,(0,0),(0,1),(1,1),(1,2)]:
        low,high = zero,a
        if rec is not None:
            h,r = rec
            low = Z(2+2*h)-a*Z(r)
            high = low+one
            if low.sign() < 0:
                low = zero
            if (high-a).sign() > 0:
                high = a
        for f in sorted(base|{low},key=lambda t:(t.a,t.b)):
            if (f-low).sign() < 0 or (f-high).sign() >= 0:
                continue
            row = [floor_ratio(f+a*Z(j),one) for j in range(17)]
            lengths = [k for k in range(10,17) if row[k]%2 == 0]
            first = lengths[0]
            second = next(k for k in lengths if (k-first)%4)
            for k in (first,second):
                ns = tuple(row[k::-1])
                assert floor_ratio(f+a*Z(k+4),one) >= 31
                assert 22 <= ns[0] <= 38
                sig = ns,rec
                if sig in seen:
                    continue
                seen.add(sig)
                V = {(j,t,w) for j,n in enumerate(ns) for t in range(n+1)
                     for w in range(min(t,n-t)+1)}
                H = {(0,ns[0]-2,1)}  # outgoing star at the far end of the t-axis
                if ns[-1] == 1:
                    H.add((k,0,0))  # donor at the u-axis
                C = None if rec is None else (k-rec[1],rec[0],rec[0])
                yield ('upper',ns,rec),V,H,R,C


def seam(x,c):
    # Current and preceding slab occupation. c is min(P,M), or min(P,M)-Z.
    if x >= 0:
        A = {(0,-2,1)}
        B = {(2,-2,1),(3,-3,1),(3,-2,1)}
        center = (-1,-2,1)
    else:
        return set(),set()
    assert A | shift(B,x=-4) <= {center} | set(neighbours(center))
    assert len(A)+len(B) == 4
    return shift(A,y=c),shift(B,y=c)


def zcaps():
    seen = set()
    for A in range(7,30):
        for B in range(22,2*A+18):
            if (A>=15 and B>=30) or A>B or (2*A>B and B%2):
                continue
            x = A-B
            if x in (-1,-2):
                continue
            for d in slopes():
                if x+4+d[4] in (-1,-2):
                    continue
                H1,_ = seam(x,min(A,B))
                _,H2 = seam(x+4+d[4],min(A+4,B-d[4]))
                H = combine(H1,H2)
                dims = tuple((min(A+j,B-d[j]),min(2*(A+j),B-d[j]))
                             for j in range(4))
                sig = dims,frozenset(H)
                if sig in seen:
                    continue
                seen.add(sig)
                V = {(j,t,w) for j in range(4) for t in range(A+j+1)
                     for w in range(min(t,B-d[j]-t)+1)}
                yield ('zcap',A,B,d),V,H,Q,None


def block(b,h):
    return {(j,z+w,w) for j,z,w in product(range(4),range(b),range(h))}


def action(delta,d1):
    if delta == 1 or (delta == 5 and d1 == 2):
        return 3  # the current slab contains three points
    if delta == 5 or (delta >= 9 and delta%2):
        return 1
    return 0


def tops():
    seen = set()
    for first in [False,True]:
        deltas = range(-17,11) if first else range(-13,9)
        for d,delta,k in product(slopes(),deltas,range(3,7)):
            if not first and delta in (1,5):
                continue
            b = 9 if first and delta >= 9 and delta%2 else 8
            L = {(j,z):min(j-z,(-delta-d[j]-z)//2)
                 for j,z in product(range(4),range(b))}
            g = k-1-min(L.values())
            heights = tuple(x+g+1 for x in L.values())
            assert min(heights) == k
            H = set()
            C = None
            if first:
                cur = action(delta,d[1])
                if cur:
                    v = g-(delta+1)//2
                    H = {(0,v,v)}
                    if cur == 3:
                        H |= {(0,v+1,v),(0,v,v-1)}
                        assert H <= {(0,v,v)}|set(neighbours((0,v,v)))
                higher = delta+8+d[4]
                rec = action(higher,d[5]-d[4])
                if rec:
                    v = g+4-(higher+1)//2
                    if rec == 1:
                        C = (3,v,v)
                    else:
                        H.add((3,v,v))
            sig = b,heights,frozenset(H),C
            if sig in seen:
                continue
            seen.add(sig)
            V = {(j,z+w,w) for (j,z),m in L.items() for w in range(m+g+1)}
            yield ('top',b,d,delta,k,first),V,H,P,C


def cases():
    yield from outer_caps()
    for m in range(16,20):
        V = {(j,t,w) for j in range(m) for t in range(j+1) for w in range(t+1)}
        H = shift(R[(charge(V)*(-3 if m%2 else 1))%8],x=m)
        assert H <= V and charge(H) == charge(V)
        yield ('lower',m),V,H,None,None
    yield from zcaps()
    yield from tops()
    for b in [8,9]:
        for i in range(8):
            yield ('relay',b,i),block(b,4),shift(P[i],y=4,z=4),P,None
        V = block(b,6)
        for i,j in product(range(8),repeat=2):
            H = combine(shift(P[i],y=6,z=6),shift(Q[j],y=b))
            yield ('bottom',b,i,j),V,H,Q,None
            for l in range(8):
                H2 = combine(H,shift(R[l],x=4))
                yield ('turn',b,i,j,l),V,H2,R,None
    # In one reserved relay stack a puncture is either a singleton
    # or the center and two adjacent cells of an actual cross-lattice star.
    V = block(8,16)
    holes = [{(j,z+w,w)} for j,z,w in product(range(4),range(1,7),range(6,9))]
    for z in [3,4]:
        center = (1,z+7,7)
        holes.extend({center,x,y} for x,y in combinations(neighbours(center),2))
    for i,H in product(range(8),holes):
        K = combine(shift(P[i],y=16,z=16),H)
        yield ('puncture',i,tuple(sorted(H))),V,K,P,None


def options(key,V,H,output,C):
    assert H <= V
    if C is None:
        choices = [(0,H)]
    else:
        N = list(neighbours(C))
        assert C in V-H
        choices = [((1<<i)|(1<<j), H|{C,N[i],N[j]})
                   for i,j in combinations(range(6),2) if {N[i],N[j]} <= V-H]
    for code,occupied in choices:
        rho = (charge(occupied)-charge(V))%8
        if output is None:
            assert rho == 0
            leaf = set()
        else:
            leaf = output[rho]
        assert V.isdisjoint(leaf)
        yield code,(V-occupied)|leaf,leaf


CERT = Path(__file__).with_name('d80.z')


def main():
    if not __debug__:
        raise SystemExit('Run without -O, all assertions are required.')
    geometry()
    proof = decompress(CERT.read_bytes())
    count = Counter()
    pos = n = 0
    for case in cases():
        key = case[0]
        code = proof[pos]
        pos += 1
        (_,V,leaf), = [x for x in options(*case) if x[0] == code]
        n += check(V,leaf,proof[pos:pos+len(V)])
        pos += len(V)
        count[key[0]] += 1
    assert len(proof) == pos
    print('D80 groups, geometry and certificates passed.')
    print(dict(count), 'Total:',sum(count.values()),'cases,',n,'ordinary stars.')


if __name__ == '__main__':
    main()
