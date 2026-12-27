"""Exact finite checks for fifteen.md. Standard library, Python 3.10+."""
from collections import Counter
from itertools import product

from verify import p, q, zero, one, Z, neg, cyc
from check_bars import det
from check_proper import G, U, ix, V, action, pre, coordinates


def mul(g,h):
    return tuple(g[i] for i in h)


def images(A,h):
    return {mul(a,h) for a in A}


D = ((Z(2),zero,zero), (zero,Z(2),zero), (zero,zero,Z(2)))
TRIPLE = ((one,-p,-q), (p,q,one), (-q,-one,p))
SIGNS = {(i,j,i*j) for i,j in product((-1,1),repeat=2)}
EDGES = (1,2,-1,-2)
LABELS = [
    ((1,-1,-1),(-1,1,-1),(-1,-1,1),(-1,-1,1)),
]
TAILS = [(-1,1,2,2)]


def group_data():
    C = {tuple(ix[cyc(v,i)] for v in U) for i in range(3)}
    H = {s:tuple(ix[tuple(x if t==1 else -x for x,t in zip(v,s))] for v in U)
         for s in SIGNS}
    K = {mul(c,h) for c in C for h in H.values()}
    assert len(K) == 12 and K <= set(G)
    cosets = {frozenset(mul(g,k) for k in K) for g in G}
    assert len(cosets) == 5
    R = {mul(min(coset),c) for coset in cosets for c in C}
    assert len(R) == 15 and all(images(R,c) == R for c in C)
    J = {g for g in G if next(x.sign() for x in action(g,D[2]) if x.sign()) > 0}
    assert len(J) == 30
    return R,J


def labels(R,J,frame):
    # For every sign label and axis there is exactly one permitted rotation.
    center = {}
    arm = {}
    for i in range(3):
        for s in SIGNS:
            h, = [g for g in G if all(action(g,frame[(i+j)%3]) ==
                                      (D[j] if s[(i+j)%3] == 1 else neg(D[j]))
                                      for j in range(3))]
            assert pre(h,D[0]) == (frame[i] if s[i] == 1 else neg(frame[i]))
            a = images(R,h)
            assert center.setdefault(s,a) == a
            arm[i,s] = images(J,h)
            w = frame[(i-1)%3]
            assert arm[i,s] == {g for g in G if
                next(x.sign() for x in action(g,w) if x.sign()) == s[(i-1)%3]}
    assert Counter(g for a in center.values() for g in a) == Counter(G)
    for i in range(3):
        for e in (1,-1):
            assert Counter(g for s in SIGNS if s[i] == e for g in arm[i,s]) == Counter(G)
    for t,tail in zip(LABELS,TAILS):
        used = [set() for _ in range(4)]
        for j,(a,s) in enumerate(zip(EDGES,t)):
            i = abs(a)-1
            assert s[i] == (1 if a>0 else -1)
            z = tuple(u if k == (i+1)%3 else -u for k,u in enumerate(s))
            used[j].add(s)
            used[(j+1)%4].add(z)
            assert Counter(arm[i,s])+Counter(arm[i,z]) == Counter(G)
        for j,a in enumerate(tail):
            i = abs(a)-1
            rest = SIGNS-used[j]
            assert len(rest) == 2 and all(s[i] == (1 if a>0 else -1) for s in rest)
            assert Counter(g for s in rest for g in arm[i,s]) == Counter(G)


def check():
    if not __debug__:
        raise SystemExit('Run without -O')
    R,J = group_data()
    assert {pre(g,D[0]) for g in G} == V
    assert {pre(g,D[0]) for g in G if tuple(pre(g,d) for d in D) == TRIPLE}
    labels(R,J,TRIPLE)
    print('All labels for the square and straight bars passed.')
    for ico in [False,True]:
        coords = coordinates(ico)
        cols = [list(coords[v][3:]) for v in TRIPLE]
        assert abs(det(cols)) == 1
        print('I' if ico else 'D', 'projected roots:',cols, 'determinant:',det(cols))


if __name__ == '__main__':
    check()
