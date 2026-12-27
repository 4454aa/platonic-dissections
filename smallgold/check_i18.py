"""Recheck the I18 finite certificates using only Python 3.10+."""
from check18 import (HERE, perm, mul, id0, A, C, V, K, G, p, q, one, zero,
                     d, I, D, Z, check_hull, cover, permutations, product, json,
                     reflect, dot, cross, sub, neg, cyc)

B = perm(lambda v: (v[0], -v[1], -v[2]))
H = {mul(c, k) for c in (id0, C, mul(C, C)) for k in (id0, mul(A, B))}
R = perm(lambda v: reflect((-v[0], v[1], v[2])))
U, T, W = (zero, p, one), (p, -one, zero), (-one, zero, -p)
LAM = p*p*p
CAP = 3, 8, 12, 16


def shapes():
    yield "rod", {(i, 0, 0) for i in range(3)}, 1
    yield "corner", {(i,j,0) for i,j in product(range(8),repeat=2) if i or j}, 1
    for length in (15,16,17):
        yield f"strip{length}", {(0,w-j,-w) for w in range(3)
                                  for j in range(length)}, 1
    cap = {(-i,w-j,-w) for i,n in enumerate(CAP)
           for w in range(3) for j in range(n)}
    for sign in (1,-1):
        yield f"cap{sign:+d}", cap, sign


def geometry():
    check_hull(I, D, 3, 12)
    assert len(H)==6 and len(K)==12 and len(G)==60 and R in G and d in I
    assert {mul(h,A) for h in H} == {mul(h,B) for h in H} == K-H
    assert {mul(g,h) for g,h in product(G,repeat=2)} == set(G)
    assert {mul(g,h) for g,h in product(K,repeat=2)} == K
    i,j = map(V.index,(U,T))
    assert {(g[i],g[j]) for g in G} == {
        (i,j) for i,j in permutations(range(12),2) if dot(V[i],V[j])==-p}
    assert all(dot(v,w)==-p for v,w in permutations((U,T,W),2))
    assert dot(cross(U,T),W) != zero
    s = tuple(a+p*b+p*c for a,b,c in zip(U,T,W))
    assert s in I and s==(one,zero,-p)
    assert LAM==p+p+one and LAM+q==p+p+p
    assert LAM*p-p-one==LAM and LAM*q-Z(2)==q
    all_sums = {sub(a,b) for a,b in product(I,repeat=2)}
    for a in (one,p):
        for i in range(3):
            assert cyc((a+a,zero,zero),i) in all_sums
    for f100 in (282,288):
        for i,length in enumerate((0,)+CAP+(20,),-1):
            v = Z(f100)+Z(100*i)*LAM
            if length:
                assert (v-Z(100*(length-1))).sign()>=0
            assert (v-Z(100*length)).sign()<0


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    geometry()
    data=json.loads((HERE/"I18.json").read_text())
    assert set(data)=={n for n,_,_ in shapes()}
    for name,points,sign in shapes():
        cover(name,points,sign,data[name],(U,T,W),H,R)
    print("I18 finite checks passed.")
