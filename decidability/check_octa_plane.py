"""Exact constructions on every normalized level of the octahedron.
Verify incidence of all motion labels. Python standard library only.
"""
from collections import Counter, defaultdict
from itertools import permutations, product


S3 = tuple(permutations(range(3)))
ID = (0,1,2)
Z = (0,0,0)
T = (-1,1,0)
J = (1,0,2)
R = (0,2,1)


def sign(p):
    return (-1)**sum(p[i]>p[j] for j in range(3) for i in range(j))


def mul(g,h):
    """p sends axis e_i to e_{p[i]}. Composition g after h."""
    s,p = g
    t,q = h
    return s*t,tuple(p[j] for j in q)


def move(u,g,v):
    """u + g^{-1} v."""
    s,p = g
    return tuple(u[i]+s*v[p[i]] for i in range(3))


def level(n,m):
    return sorted((x,y,m-x-y) for x in range(n) for y in range(n) if 0<=m-x-y<n)


def check_labels(D,G,A,B):
    actual = Counter()
    for u,g in B:
        assert u in D and g in G
        for a,t in A:
            actual[move(u,g,t),mul(a,g)] += 1
    assert actual==Counter(product(D,G))


def shift(u,i,d):
    return tuple(x+d*(i==j) for j,x in enumerate(u))


def adjacent_pairs(D):
    """Pair the edges (u,i) by assigning each to one of its two ends."""
    graph = defaultdict(list)
    for u in D:
        for i in range(3):
            a,b = shift(u,i,-1),shift(u,i,1)
            graph[a].append((b,(u,i)))
            graph[b].append((a,(u,i)))
    seen = set()
    result = []
    classes = set()
    for root in sorted(graph):
        if root in seen:
            continue
        parent = {root:None}
        order = [root]
        for v in order:
            for w,e in graph[v]:
                if w not in parent:
                    parent[w] = (v,e)
                    order.append(w)
        color = tuple(x%2 for x in root)
        assert color not in classes
        classes.add(color)
        assert all(tuple(x%2 for x in v)==color for v in order)
        seen.update(order)
        assigned = defaultdict(list)
        for v in order:
            for w,e in graph[v]:
                if v<w and parent[v]!=(w,e) and parent[w]!=(v,e):
                    assigned[v].append(e)
        for v in reversed(order):
            if parent[v] is not None:
                w,e = parent[v]
                assigned[v if len(assigned[v])%2 else w].append(e)
            labels = assigned[v]
            assert len(labels)%2==0
            for j in range(0,len(labels),2):
                result.append((labels[j],labels[j+1]))
    assert Counter(e for pair in result for e in pair)==Counter(product(D,range(3)))
    return result


def four(D):
    G = [(sign(p),p) for p in S3]
    H = [(1,ID),(-1,R)]
    A = [(h,Z) for h in H]+[(mul(h,(-1,J)),T) for h in H]
    B = []
    for (x,i),(y,j) in adjacent_pairs(D):
        assert i!=j
        for u,v,a,b in [(x,y,i,j),(y,x,j,i)]:
            p = next(p for p in S3 if p[a]==0 and p[b]==1)
            g = (sign(p),p)
            if move(u,g,T)==v:
                B.append((u,g))
                break
        else:
            raise ArithmeticError("No direction for the matched pair")
    check_labels(D,G,A,B)
    bigger = [(s,p) for p in S3 for s in (1,-1)]
    twice = [((s*a[0],a[1]),t) for a,t in A for s in (1,-1)]
    check_labels(D,bigger,twice,B)
    return len(B)


def snake(D):
    path = []
    for i,z in enumerate(sorted({v[2] for v in D})):
        path.extend(sorted((v for v in D if v[2]==z), reverse=bool(i%2)))
    assert sorted(path)==D and len(path)%2==0
    assert all(sorted(x-y for x,y in zip(u,v))==[-1,0,1] for u,v in zip(path,path[1:]))
    return list(zip(path[::2],path[1::2]))


def domino(D):
    for G in [[(1,p) for p in S3 if sign(p)==1],
              [(sign(p),p) for p in S3],
              [(1,p) for p in S3],
              [(s,p) for p in S3 for s in (1,-1)]]:
        A = [(h,t) for h in G for t in (Z,T)]
        B = []
        for x,y in snake(D):
            B.append(next((u,g) for u,v in [(x,y),(y,x)] for g in G if move(u,g,T)==v))
        check_labels(D,G,A,B)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    for n in (4,8):
        totals = []
        for m in range(n-2,2*n):
            D = level(n,m)
            if n==4:
                domino(D)
                totals.append(len(D)//2)
            else:
                totals.append(four(D))
        print("N",n,"source labels by level",totals)
    print("All levels and labels passed for k = 4,6,8,12,24")


if __name__=="__main__":
    main()
