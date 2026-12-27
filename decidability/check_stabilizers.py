"""Enumerate actual symmetry permutations over Z[phi] and count axis stabilizers."""
from itertools import combinations, product
from collections import Counter
from bounded import SOLIDS
from check_flags import Z, U, dot, cross, sign, vecneg, add


def triple(a,b,c):
    return dot(a,cross(b,c))


def group(V):
    basis = next(B for B in combinations(V,3) if triple(*B)!=Z)
    gram = tuple(dot(a,b) for a,b in combinations(basis,2))
    vals = [tuple(dot(x,b) for b in basis) for x in V]
    assert len(set(vals))==len(V)
    G = []
    for frame in product(V,repeat=3):
        if tuple(dot(a,b) for a,b in combinations(frame,2))!=gram:
            continue
        inverse = {tuple(dot(x,b) for b in frame):i for i,x in enumerate(V)}
        if inverse.keys()!=set(vals):
            continue
        perm = tuple(inverse[v] for v in vals)
        det = sign(triple(*frame))*sign(triple(*basis))
        G.append((perm,det))
    return G


def sizes(G, positions, reverse):
    cnt = Counter()
    for P in positions:
        neg = frozenset(reverse[i] for i in P)
        s = [d for g,d in G if frozenset(g[i] for i in P) in (P,neg)]
        cnt[(len(s),s.count(1))] += 1
    return cnt


def check():
    for name,expected in zip("TCODI",[24,48,48,120,120]):
        points, normals, h, _ = SOLIDS[name]
        V=sorted(points)
        G=group(V)
        assert len(G)==expected and sum(det for _,det in G)==0
        assert len(set(g for g,d in G))==len(G)
        assert len({g for g,d in G if d==1})==expected//2
        if name not in 'DI':
            print(name, "symmetries",len(G))
            continue
        negative=[V.index(vecneg(v)) for v in V]
        front=[frozenset(i for i,v in enumerate(V) if dot(n,v)==h) for n in normals]
        E=[frozenset(edge) for edge in combinations(range(len(V)),2)
           if sum(set(edge)<=f for f in front)==2]
        assert len(E)==30
        single = [frozenset([i]) for i in range(len(V))]
        cnt = sum([sizes(G,L,negative) for L in (single,E,front)],Counter())
        assert cnt==Counter({(12,6):20,(20,10):12,(8,4):30})
        # The directed axes have been counted both ways here.
        print(name,len(G),"symmetries, (all,proper) by axis",dict(cnt))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    check()
