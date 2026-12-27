"""Integer-coordinate certificate checker for star80.md. Python 3.10+."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from zlib import decompress

from verify import Z, zero, one, p, q, I, neg, reflect, cyc, dot, cross, sub, axes, orbit
from check_bars import det, flat


def geometry():
    # Use the original coordinates here, then swap y and z.
    d = (zero, p, one)
    b = (zero, p, -one)
    V = list(I)
    ix = {v:i for i,v in enumerate(V)}
    G = [(lambda v: (-v[0], v[1], v[2]), -1), (cyc, 1), (reflect, -1)]
    gen = [(tuple(ix[f(v)] for v in V),s) for f,s in G]
    todo = [(tuple(range(12)), 1)]
    group = set(todo)
    while todo:
        a,s = todo.pop()
        for t,z in gen:
            h = (tuple(t[i] for i in a), s*z)
            if h not in group:
                group.add(h)
                todo.append(h)
    assert len(group) == len({a for a,s in group}) == 120
    assert sum(s == 1 for _,s in group) == 60
    line = lambda v: frozenset((ix[v],ix[neg(v)]))
    lines = {line(v) for v in V}
    assert len(lines) == 6
    assert sum(a[ix[b]] in line(b) for a,_ in group) == 20
    for v in V:
        for l in lines-{line(v)}:
            for e in (1,-1):
                assert any(s == e and a[ix[v]] == ix[d] and a[next(iter(l))] in line(b)
                           for a,s in group)
    for S in combinations(V,3):
        for k in (1,2,3):
            for A in combinations(S,k):
                assert len(set.union(*(lines-{line(v)} for v in A))) >= 2*k

    U = (zero,one,p)
    T = (zero,-one,p)
    W = (p,zero,one)
    basis = [U,T,W]
    E = [(p,zero,-one),(one,p,zero),(one,-p,zero)]
    coords = [(-q,-q,one),(q,-one,q),(-one,q,q)]
    assert set(basis+E) | {neg(v) for v in basis+E} == {(x,z,y) for x,y,z in I}
    assert det([flat(u) for u in basis+E])
    assert axes | orbit((p+p,zero,zero)) <= {sub(u,v) for u in I for v in I}
    for c,v in zip(coords,E):
        assert tuple(dot(c,row) for row in zip(*basis)) == v
        assert all((one-u*u).sign() >= 0 for u in c)
    assert dot(U,cross(T,W)) != zero
    # x, y, z-p^2 x-p y, z+q^2 x in the flag basis.
    assert [[dot(f,v) for v in basis] for f in
            [(one,zero,zero),(zero,one,zero),(-p-one,-p,one),(one-q,zero,one)]] == [
            [zero,zero,p], [one,-one,zero], [zero,p+p,-p-p], [p,p,p]]


def weight(c):
    return 1 if sum(c)%2 == 0 else -3


def charge(V):
    return sum(map(weight,V)) % 8


def neighbours(c):
    for j in range(3):
        for a in (-1,1):
            yield c[:j]+(c[j]+a,)+c[j+1:]


A, B, C, D, E = (-3,2), (-3,-2), (-7,0), (-5,1), (-5,-3)
PALETTE = [[], [A], [A,B], [A,B,C], [A,B,D,E], [D], [A,D], [A,B,D]]


def port(m,r,incoming=False):
    h = (m-1)//2 - (2 if incoming else 0)
    return {(h+j,h+i,3 if incoming else -1) for i,j in PALETTE[r]}


def box(h=0):
    return {(h+j,h+i,k) for i in range(-15,-9) for j in range(-8,-2) for k in range(4)}


def connector(h,c):
    return (h-5,h-9,c)


def slab(m,r,puncture=None,cap=False):
    V = {(u,t,w) for w in range(m if cap else 4)
         for t in range(w,m) for u in range(t,m-t-w)}
    H = port(m,r,True)
    assert charge(H) == r
    assert H == {(u+4,t+4,w+4) for u,t,w in port(m-12,r)}
    if puncture is not None:
        h = (m-1)//2
        K = box(h) | {connector(h,puncture)}
        assert K.isdisjoint(H)
        H |= K
    assert H <= V
    out = (charge(H)-charge(V))%8
    leaves = port(m,out)
    assert charge(leaves) == out and V.isdisjoint(leaves)
    return (V-H)|leaves, leaves


def cases():
    yield ('left',), {(u,t,w) for w in range(4) for t in range(w,w+4)
                      for u in range(t,7)}, set()
    yield ('middle',), {(u,t,w) for w in range(4) for t in range(w,w+4)
                        for u in range(4)}, set()
    for r in range(10,14):
        yield ('right',r), {(u,t,w) for w in range(4) for t in range(w,w+4)
                            for u in range(r-t-w)}, set()
    for m in range(15,27):
        yield ('cap',m), *slab(m,0,cap=True)
    for m,r in product(range(27,35),range(8)):
        yield ('slab',m,r), *slab(m,r)
    for point in sorted(box()):
        c = sum(point)%2
        e = connector(0,c)
        assert weight(point) == weight(e)
        yield ('box',*point), (box()-{point})|{e}, {e}
    for m,r,c in product(range(37,45), range(8), range(2)):
        yield ('punctured',m,r,c), *slab(m,r,c)


CERT = Path(__file__).with_name('star80.z')


def check(V,leaves,sol):
    assert len(sol) == len(V) and charge(V) == 0
    covered = Counter()
    for c,mask in zip(sorted(V),sol):
        if mask:
            assert 0 < mask < 64 and mask.bit_count() == 3 and c not in leaves
            covered[c] += 1
            covered.update(v for i,v in enumerate(neighbours(c)) if mask & (1<<i))
    assert covered == Counter(V)
    return len(V)//4


def main():
    if not __debug__:
        raise SystemExit('Run without -O, all assertions are required.')
    geometry()
    proof = decompress(CERT.read_bytes())
    count = Counter()
    pos = n = 0
    for key,V,leaf in cases():
        n += check(V,leaf,proof[pos:pos+len(V)])
        pos += len(V)
        count[key[0]] += 1
    assert len(proof) == pos
    print('Geometry and all star certificates passed.')
    print(dict(count), 'Total:',sum(count.values()),'cases,',n,'stars.')


if __name__ == '__main__':
    main()
