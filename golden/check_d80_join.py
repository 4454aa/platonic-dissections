"""Optional end-to-end checks of the D80 layer joins on complete integer grids."""
from itertools import product
from zlib import decompress

from check_d80 import (CERT,Z,p,a,one,floor_ratio,P as DOWN,Q as LEFT,R as BACK,
                       cases,options,action,neighbours,charge)


def signature(V,H,output,C):
    return (tuple(sorted(V)),tuple(sorted(H)),id(output),C)


def load():
    data = decompress(CERT.read_bytes())
    offset = 0
    table = {}
    for case in cases():
        key,V,H,output,C = case
        code = data[offset]
        offset += 1
        (_,domain,leaves), = [option for option in options(*case) if option[0] == code]
        extra = (V-H)-domain
        table[signature(V,H,output,C)] = (extra,leaves,data[offset:offset+len(domain)])
        offset += len(domain)
    assert len(data) == offset
    return table


def board(N,table):
    # A fibre with no actual upper cross-lattice star. Put isolated punctures
    # in ordinary layers to force the total charge of the remainder to zero.
    f = Z(2)-p
    M = lambda u: floor_ratio(f+a*Z(N-u),one)
    m = [M(u) for u in range(N+1)]
    lengths = [k for k in range(10,17) if m[N-k]%2 == 0]
    k0 = lengths[0]
    lengths = [k0,next(k for k in lengths if (k-k0)%4)]
    k = next(k for k in lengths if all(u-m[u] not in (-1,-2)
                                      for u in range(N-k,0,-4)))
    U = N-k
    start = 16+U%4
    assert 0 <= m[N] < 1
    used,occupied,pending = set(),set(),{}
    nstars = npieces = 0

    def cells(u):
        return {(u,t,w) for t in range(min(u,m[u])+1) for w in range(min(t,m[u]-t)+1)}

    def emit(c,leaves):
        nonlocal nstars
        assert len(leaves) == 3 and set(leaves) <= set(neighbours(c))
        for u,t,w in [c]+list(leaves):
            assert 0 <= w <= t <= u <= N and t+w <= m[u]
            assert (u,t,w) not in used
            occupied.add((u,t,w))
            used.add((u,t,w))
        nstars += 1

    def match(points,origin,output):
        nonlocal npieces
        u,t,w = origin
        local = lambda x: (x[0]-u,x[1]-t,x[2]-w)
        glob = lambda x: (x[0]+u,x[1]+t,x[2]+w)
        H = {local(x) for x in points & occupied}
        V = {local(x) for x in points}
        centers = points.intersection(pending)
        assert len(centers) <= 1
        C = local(next(iter(centers))) if centers else None
        extra,leaves,masks = table[signature(V,H,output,C)]
        if C is not None:
            center = glob(C)
            other = pending.pop(center)
            emit(center,{other}|{glob(x) for x in extra-{C}})
        domain = (V-H-extra)|leaves
        assert len(domain) == len(masks)
        for c,mask in zip(sorted(domain),masks):
            if mask:
                y = glob(c)
                emit(y,{x for i,x in enumerate(neighbours(y)) if mask & (1<<i)})
        npieces += 1

    # Install all actual stars (or their pending single leaves) at both seams.
    for u in range(U,start-1,-4):
        if u >= m[u]:
            t = m[u]-2
            emit((u-1,t,1),{(u,t,1),(u-2,t,1),(u-1,t-1,1)})
        d = action(2*u-m[u],m[u]-m[u+1])
        y = m[u]//2
        if d == 3:
            emit((u,y,y),{(u-1,y,y),(u,y+1,y),(u,y,y-1)})
        if d == 1:
            pending[(u-1,y,y)] = (u,y,y)
            assert (u,y,y) not in occupied
            occupied.add((u,y,y))

    total = sum(charge(cells(u)) for u in range(N+1)) % 8
    ne,no = min(((x,y) for x,y in product(range(4),repeat=2) if (x-3*y)%8 == total),
                key=sum)
    reserved = set()
    for i in range(ne+no):
        u = start+4*(12+i)
        z = 3 if (u+1+3)%2 == int(i>=ne) else 4
        hole = (u+1,z+13,13)
        assert u>=64 and 2*u-m[u] < -17 and hole not in occupied
        reserved.add(u)
        occupied.add(hole)
        used.add(hole)

    match(set().union(*(cells(u) for u in range(U,N+1))),(U,0,0),BACK)
    for u in range(U-4,start-1,-4):
        slab = set().union(*(cells(j) for j in range(u,u+4)))
        delta = 2*u-m[u]
        first = 9 if delta>=9 and delta%2 else 8
        bands = [(0,first)]
        Z0 = first
        while u-Z0 >= 15 and m[u]-Z0 >= 30:
            bands.append((Z0,8))
            Z0 += 8
        match({x for x in slab if x[1]-x[2]>=Z0},(u,Z0,0),LEFT)
        for z,b in reversed(bands):
            band = {x for x in slab if z<=x[1]-x[2]<z+b}
            h = 1+min(min(u+j-z-i,(m[u+j]-z-i)//2)
                    for j,i in product(range(4),range(b)))
            top = h-3-(h-9)%4
            match({x for x in band if x[2]>=top},(u,z+top,top),DOWN)
            high = top
            while high > 6:
                low = 6 if (high == 22 and z == 0 and u in reserved) else high-4
                match({x for x in band if low<=x[2]<high},(u,z+low,low),DOWN)
                high = low
            assert high == 6
            match({x for x in band if x[2]<6},(u,z,0),BACK if z==0 else LEFT)
    match(set().union(*(cells(u) for u in range(start))),(0,0,0),None)
    assert not pending
    assert len(used) == 4*nstars+ne+no == sum(len(cells(u)) for u in range(N+1))
    print(f'N={N}, k={k}: {npieces} templates, {ne+no} punctures, '
          f'{nstars} stars, {len(used)} cells. Exact coverage passed.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O, assertions are required.')
    table = load()
    for N in [173,176,191,193]:
        board(N,table)
