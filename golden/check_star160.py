"""Independent template checks for star160.md. Python 3.10+, standard library."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from zlib import decompress

from check_bars import det, flat
from check_paths import floor_ratio, remainder
from check_star80 import port, box, connector, charge, check, neighbours
from verify import Z, zero, one, p, q, D, I, neg, sub, dot, cross, reflect, cyc


def groups():
    V = list(I) + list(D)
    idx = {v:i for i,v in enumerate(V)}
    generators = [lambda v: (-v[0],v[1],v[2]), cyc, reflect]
    G = [tuple(idx[f(v)] for v in V) for f in generators]
    todo = [tuple(range(32))]
    group = set(todo)
    while todo:
        x = todo.pop()
        for t in G:
            h = tuple(t[i] for i in x)
            if h not in group:
                group.add(h)
                todo.append(h)
    assert len(group) == 120
    axis = lambda v: frozenset([idx[v],idx[neg(v)]])
    lines = {axis(v) for v in I}
    for S,d in [(I,(zero,p,one)),(D,(zero,q,p))]:
        # Select two target axes from the six, then check exact matching.
        target = {axis((p,one,zero)),axis((zero,p,one))}
        if S == I:
            target = {axis((p,one,zero)),axis((one,zero,p))}
        allowed = set().union(*target)
        assert sum(g[idx[(zero,p,one)]] in allowed for g in group) == 40
        pairs = {}
        for s in S:
            pairs[s] = {frozenset(l for l in lines if g[next(iter(l))] in allowed)
                        for g in group if g[idx[s]] == idx[d]}
            assert all(len(a) == 2 for a in pairs[s])
        for x,y,z in combinations(S,3):
            assert any(len(a|b|c) == 6 for a,b,c in product(pairs[x],pairs[y],pairs[z]))


def geometry():
    U,T,W = (zero,q,p),(zero,-q,p),(p,zero,q)
    basis = [U,T,W]
    assert dot(U,cross(T,W)) != zero
    forms = [(one,zero,zero),(zero,one,zero),(-p,-p-one,one),(q,zero,one)]
    assert [[dot(f,v) for v in basis] for f in forms] == [
        [zero,zero,p], [q,-q,zero], [zero,p+p,Z(-2)], [p,p,p]]
    s = (-p,zero,q)
    e = (-one,one,-one)
    r = (one,one,one)
    f = (q,p,zero)
    assert set(basis+[s,e,r,f]) <= D
    assert abs(det([flat(v) for v in basis+[s,e,r]])) == 8
    assert sub(s,U) == sub(e,f)
    coords = [(q*q,q*q,-one),(q,-one,-q),(one,-q,q),(q+q,-one-q*q,q*q)]
    for c,v in zip(coords,[s,e,r,f]):
        assert tuple(dot(c,row) for row in zip(*basis)) == v
    assert all((one-t*t).sign() >= 0 for c in coords[:3] for t in c)
    assert all(any(z.b for z in sub(a,b))
               for a,b in combinations(coords[:2]+[coords[3],tuple(-t for t in coords[0])],2))
    assert any(t.b for t in coords[3])
    assert all((one-z).sign()>0 and z.sign()>0 for z in (q,q*q,q*q*q))
    # Changes of the two fractional coordinates at a step f.
    u,t,w = coords[3]
    assert u-t == p+one and w == q*q
    for a,b in product([q,q-one],[q*q,q*q-one]):
        da = t+t+a+b
        db = u+u-a+b
        assert (Z(16)-da*da).sign() >= 0 and (Z(16)-db*db).sign() >= 0


def floors(n):
    # f(w)=ceil(q*w-tau), tau in [0,1). Include every threshold exactly.
    values = {remainder(Z(i)*q,one) for i in range(n)}
    return sorted({tuple(-floor_ratio(tau-Z(i)*q,one) for i in range(n))
                   for tau in values})


def grid(m,f):
    return {(u,t,w) for w,a in enumerate(f)
            for t in range(a,m) for u in range(t,m-t-w)}


def caps():
    for m in range(16,26):
        seen = set()
        for f in floors(15):
            assert 2*f[-1]+14 >= m
            V = grid(m,f)
            k = max(w for u,t,w in V)
            if f[:k+1] in seen:
                continue
            seen.add(f[:k+1])
            key = (m,f[:k+1])
            if f[k-1] == f[k] and m-2*f[k]-k == 2:
                hole = (f[k]+1,f[k],k)
                assert hole in V
                yield ('donor',*key), V-{hole}, None
            else:
                yield ('cap',*key), V, None
                for w in (k-2,k-1):
                    y = f[w]+1
                    if m-2*y-w in (2,3) and f[w+1] == y:
                        center = y+1,y,w
                        assert center in V
                        yield ('recipient',*key,w), V, center


def masked(m,V,H):
    assert H <= V
    leaves = port(m,(charge(H)-charge(V))%8)
    assert V.isdisjoint(leaves)
    return (V-H)|leaves, leaves


def cases():
    yield ('middle',), {(u,t,0) for u,t in product(range(4),repeat=2)}, set(), None
    for f in floors(4):
        delta = [sum(f)%2,0,0,0]
        left = {(u,t,w) for w,e in enumerate(f) for t in range(e,e+4)
                for u in range(t,7+delta[w])}
        yield ('left',f), left, set(), None
        for a in range(10,14):
            right = {(u,t,w) for w,e in enumerate(f) for t in range(e,e+4)
                     for u in range(delta[w],a-t-w)}
            yield ('right',f,a), right, set(), None
    for key,V,center in caps():
        if center is None:
            yield key, *masked(key[1],V,set()), None
        else:
            yield key, V, None, center
    for f in floors(4):
        for m,r in product(range(24,32),range(8)):
            yield ('slab',f,m,r), *masked(m,grid(m,f),port(m,r,True)), None
        for m,r,c in product(range(37,45),range(8),range(2)):
            h = (m-1)//2
            R = box(h)|{connector(h,c)}
            H = port(m,r,True)
            assert R.isdisjoint(H)
            yield ('punctured',f,m,r,c), *masked(m,grid(m,f),R|H), None


def options(key,V,leaves,center):
    if center is None:
        yield 0,V,leaves
        return
    N = list(neighbours(center))
    for i,j in combinations(range(6),2):
        H = {center,N[i],N[j]}
        if H <= V:
            yield (1<<i)|(1<<j), *masked(key[1],V,H)


CERT = Path(__file__).with_name('star160.z')


def main():
    if not __debug__:
        raise SystemExit('Run without -O, all assertions are required.')
    groups()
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
    print('Groups, geometry and all additional star certificates passed.')
    print(dict(count), 'Total:',sum(count.values()),'cases,',n,'ordinary stars.')


if __name__ == '__main__':
    main()
