"""Check the rotation labels and integral projections in proper.md."""
from itertools import combinations, product
from verify import I, axes, roots, Z, p, q, one, zero, neg, sub, plus, cross, reflect, cyc
from check_bars import det, flat

V = roots | axes
U = sorted(V | I, key=flat)
ix = {v:i for i,v in enumerate(U)}


def group():
    gens = [(lambda v: (-v[0],v[1],v[2]), -1), (cyc,1), (reflect,-1)]
    gen = [(tuple(ix[f(v)] for v in U),sign) for f,sign in gens]
    todo = [(tuple(range(len(U))),1)]
    found = set(todo)
    while todo:
        a,s = todo.pop()
        for g,t in gen:
            h = (tuple(g[i] for i in a),s*t)
            if h not in found:
                found.add(h)
                todo.append(h)
    assert len(found) == len({a for a,s in found}) == 120
    assert sum(s == 1 for a,s in found) == 60
    return [a for a,s in found if s == 1]


G = group()


def action(g,v):
    return U[g[ix[v]]]


def pre(g,v):
    return U[g.index(ix[v])]


def proper_stars():
    d = (zero,p,one)
    for m in [2,3]:
        if m == 2:
            J = {v for v in I if v[2].sign() > 0 or (v[2] == zero and v[0].sign() > 0)}
        else:
            J = {v for x in [(p,one,zero),(one,zero,p)] for v in (x,neg(x))}
        assert len(J) == 12//m
        B = [g for g in G if pre(g,d) in J]
        assert len(B) == 60//m
        R = {s: [{pre(h,v) for v in J} for h in G if action(h,s) == d] for s in I}
        count = 0
        for S in combinations(I,m):
            assert any(set.union(*a) == I for a in product(*(R[s] for s in S)))
            count += 1
        print(f'{m}-leaf stars: {count} direction sets, {len(B)+60} proper copies.')


def coordinates(ico):
    if ico:
        swap = lambda x:(x[0],x[2],x[1])
        a = (one,-q,p)
        extra = [(q,-p,-one),(q,p,-one),(p,-one,-q)]
    else:
        swap = lambda x:x
        a = (p,-q,one)
        extra = [(q,-one,-p),(q,-one,p),(p,q,-one)]
    basis = [a, (zero,Z(2),zero), (zero,zero,Z(-2))] + extra
    rows = list(map(flat,basis))
    assert abs(det(rows)) == 16
    coords = {}
    for v in V:
        vec = flat(swap(v))
        c = []
        for i in range(6):
            n = det(rows[:i]+[vec]+rows[i+1:])
            assert n % det(rows) == 0
            c.append(n//det(rows))
        coords[v] = tuple(c)
    return coords


d = (Z(2),zero,zero)
b = (one,zero,p)


def odd_pairs(coords):
    images = {s: {pre(h,b) for h in G if action(h,s) == d} for s in V}
    E = {s for s in V if any(coords[s][3:])}
    pi = {s:coords[s][3:] for s in E}
    def allowed(s,t):
        return bool(images[s] & {neg(v) for v in images[t]})
    assert all(allowed(s,neg(s)) for s in V)
    edges = [(s,neg(t)) for s,t in product(E,repeat=2) if allowed(s,t) and any(cross(pi[s],pi[t]))]
    reached = {next(iter(E))}
    for _ in E:
        reached |= {t for s,t in edges if s in reached}
    assert reached == E
    assert any(abs(det([list(coords[s]) for s in T])) == 1 for T in combinations(E,6))
    print(f'Odd arms: {len(E)} external steps, {len(edges)} directed pairs. Connected, spanning.')


def on_ray(x,v):
    # x is displacement from the ray origin. Only integer, positive multiples.
    i = next(i for i,y in enumerate(v) if y)
    return not any(cross(x,v)) and x[i] % v[i] == 0 and x[i]//v[i] > 0


def rays_disjoint(P,Q):
    a,u = P
    b,v = Q
    # a + i u = b + j v with i,j positive integers.
    delta = sub(b,a)
    w = cross(u,v)
    if not any(w):
        # A stronger sufficient test is enough for these particular loops.
        return any(cross(delta,u))
    k = next(k for k,x in enumerate(w) if x)
    i,r = divmod(cross(delta,v)[k],w[k])
    j,t = divmod(cross(delta,u)[k],w[k])
    if r or t or i <= 0 or j <= 0:
        return True
    return any(i*x-j*y != z for x,y,z in zip(u,v,delta))


def even_cycles(coords,ico):
    B,C = (zero,p,one),(zero,p,-one)
    a,f,g,l = (p,q,-one),(q,one,-p),(q,one,p),(-p,-q,one)
    w,z = (-one,-p,q),(-p,q,one)
    steps = ([a,f,g,neg(d),l,z,neg(g),neg(f),d,neg(z)] if ico else
             [a,f,g,neg(d),l,w,neg(f),d,neg(g),neg(w)])
    assert all(s in V and any(coords[s][3:]) for s in steps)
    assert not any(map(sum,zip(*(coords[s] for s in steps))))
    v = start = (-one,zero,-p)
    P = []
    pos = (0,0,0)
    for s in steps:
        h, = [g for g in G if pre(g,B) == v and pre(g,d) == s]
        v = neg(pre(h,C))
        P.append(pos)
        pos = plus(pos,coords[s][3:])
    assert v == start and len(set(P)) == 10
    i,j = (1,9) if ico else (3,9)
    u = sub(steps[i],steps[j]) if ico else plus(steps[i],steps[j])
    assert u == (-one,p,-q) and any(coords[u][3:])
    for rev_i,rev_j in product([False,True],repeat=2):
        mask = [False]*10
        mask[5],mask[i],mask[j] = ico,rev_i,rev_j
        rays = []
        for k,s in enumerate(steps):
            direction = coords[s][3:]
            ray = (P[(k+1)%10],direction) if mask[k] else (P[k],neg(direction))
            assert not any(on_ray(sub(x,ray[0]),ray[1]) for x in P)
            assert all(rays_disjoint(ray,other) for other in rays)
            rays.append(ray)
    print('Even loop: labels, closure, sum step and 4 infinite-ray arrangements passed.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    proper_stars()
    for ico in [False,True]:
        coords = coordinates(ico)
        odd_pairs(coords)
        even_cycles(coords,ico)
