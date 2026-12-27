"""Check the reduction of repeated-anchor permutations in S4."""
from itertools import permutations,product
P=list(permutations(range(4)))
def compose(h,k):
    return P.index(tuple(P[h][j] for j in P[k]))
def inv(h):
    return P.index(tuple(P[h].index(i)for i in range(4)))
def gen(*s):
    L=[0]
    for x in L:
        for y in s:
            z=compose(x,y)
            if z not in L:L.append(z)
    return sorted(L)
def changes(a,p,q):
    if a==3:
        for h in range(24):
            if P[h][3]!=3:continue
            X=sorted([compose(h,v)for v in (0,p,q)],key=lambda g:P[g][0])
            yield compose(X[1],inv(X[0])),compose(X[2],inv(X[0]))
    else:
        for i in (0,6):
            for j in (0,1):
                h=compose(i,j)
                x=compose(compose(h,p if not i else inv(p)),h)
                y=compose(compose(h,q if not j else inv(q)),h)
                yield x,y
                yield compose(compose(23,y),23),compose(compose(23,x),23)
def classify(a,p,q):
    K=gen(p,q)
    def typ():
        if len(K)==4:
            if any(len(gen(v))==4 for v in K):return "C4"
            if K==[0,7,16,23]:return "normal V4"
            return "other V4"
        return {2:"C2",3:"C3",6:"D3",8:"D8",12:"A4",24:"S4"}[len(K)]
    return typ(),K
if __name__=='__main__':
    for a in (3,2):
        S={}
        for p,q in product(range(24),repeat=2):
            if P[p][0]!=1 or P[q][0 if a==3 else 3]!=2:continue
            key=min(changes(a,p,q))
            assert classify(a,p,q)[0]==classify(a,*key)[0]
            S[key]=S.get(key,0)+1
        assert sum(S.values())==36
        for key,n in sorted(S.items()):print(a,key,n,classify(a,*key)[0])
    M={}
    for p,q,r in product(*(tuple(x for x in range(24)if P[x][0]==j)for j in range(1,4))):
        K=gen(p,q,r)
        if len(K)==4:assert set(K)=={0,p,q,r}
        M[len(K)]=M.get(len(K),0)+1
    assert sum(M.values())==216 and set(M)<=set([4,8,12,24])
    print(4,M)
