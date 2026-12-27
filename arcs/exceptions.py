"""The six rotated cubic cases that require more than orbit tests."""
from tangent import *
from lines import empty
SPECIAL={(0,8,3),(0,8,21),(1,4,6),(1,4,7),(1,4,16),(1,4,17)}
def exceptional():
    h,r,s=17,8,3
    a,b=iv[M[h][r]],iv[M[h][s]]
    assert (a,b)==(21,14)
    H=[0]
    for i in H:
        for w in (M[i][a],M[i][b]):
            if w not in H:H.append(w)
    H.sort()
    assert len(H)==6
    terms=Counter()
    for p in permutations(H):
        if not all(j in (i,M[i][a],M[i][b])for i,j in zip(H,p)):continue
        k=sum(x>y for i,x in enumerate(p)for y in p[i+1:])+sum(i!=j for i,j in zip(H,p))
        C=tuple(tuple(sum(G[i][l][t]for i,j in zip(H,p)if j==M[i][v])
                 for v in (a,b)for t in range(3))for l in range(3))
        terms[C]+=(-1)**k
    assert sum(bool(t)for t in terms.values())==19
    # Each proposed solution must satisfy all three rows in target.
    # tau=(x,y,x-y), sigma=(z,y-x,z+x-y).
    target=((1,-1,-1,0,0,0),(0,0,1,0,1,0),(0,0,0,1,-1,-1))
    leaves=set()
    @lru_cache(None)
    def rec(basis):
        count=Counter()
        for T,k in terms.items():
            mat=matmul(T,tr(basis))
            count[mat]+=k
        if not any(count.values()):
            assert not any(z for x in target for z in prod(basis,x))
            leaves.add(basis);return
        A=next(x for x,y in count.items()if y>0)
        for B,k in count.items():
            if k>=0:continue
            w=tuple(sub(x,y)for x,y in zip(A,B))
            K=kernels(w)
            if not K:continue
            T=matmul(K,basis)
            assert len(T)<len(basis)
            # Canonical rational basis of the generated subspace
            rec(kernels(kernels(T)))
    rec(identity(6))
    basis=kernels(target)
    assert len(basis)==3
    assert empty(0,r,s,basis)
    print('Six by six determinant: 19 terms,',rec.cache_info().misses,'subspaces,',len(leaves),'zero subspaces, common space excluded.',file=sys.stderr)
def process(stream,output):
    found=set()
    count=Counter()
    sides=Counter()
    for l in stream:
        m,r,s,n,*vs=l.split()
        m,r,s,n=map(int,(m,r,s,n))
        assert m in(0,1)and len(vs)==n and n>0
        key=(m,r,s)
        assert key not in found
        found.add(key)
        count[m]+=1
        if key not in SPECIAL:
            print(m,r,s,file=output)
            continue
        if key==(0,8,3):exceptional();continue
        for v in vs:
            basis=tangent(m,r,s,list(map(int,v)))
            assert len(basis)<=1
            sides[len(basis)]+=1
            assert empty(m,r,s,basis)
    assert SPECIAL<=found and count=={0:792,1:528} and sides=={0:2,1:5}
    print('First derivatives:',dict(sides),'dimensions, all excluded.',file=sys.stderr)
if __name__=='__main__':
    process(sys.stdin,sys.stdout)
