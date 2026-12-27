"""Conjugated cubic and icosahedral group matrices, over Z[phi][s].
The output matrices act on barycentric differences.
"""
from pathlib import Path
import sys
from itertools import permutations
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'finite'))
import field as f

# Vertex permutations of T in lexicographic order.
V=f.V; Z=f.Z
P=list(permutations(range(4)))
F=[f.divide(f.matmul(f.transpose(tuple(V[i]for i in p)),V),4)for p in P]
def axial(u):
    x,y,z=u;n=x*x+y*y+z*z
    K=f.asint(((0,-z,y),(z,0,-x),(-y,x,0)))
    uu=f.asint([[i*j for j in u]for i in u])
    I=f.diag(3)
    return I,f.times(K,2),f.matsub(f.times(uu,2),f.times(I,n))
def rotate(M,u):
    U=axial(u)
    r=[f.times(f.diag(3),0)]*5
    for j,A in enumerate(U):
        for k,B in enumerate(U):
            r[j+k]=f.matadd(r[j+k],f.matmul(f.matmul(A,M),f.transpose(B)))
    return [f.divide(f.matmul(f.matmul(V,X),f.transpose(V)),2)for X in r]
def build(mode):
    w=[(3,7,17,(1,0,0)),(2,9,18,(0,1,0)),(3,8,12,(-1,-1,1)),(3,8,12,(-1,-1,1))]
    a,p,q,u=w[mode]
    X=[f.M[g]for g in f.G] if mode==3 else [f.times(g,2)for g in F]
    X+= [f.times(g,-1)for g in X]
    n=sum(t*t for t in u)
    y=tuple((v,0)for v in u)
    j=X.index(f.times(F[p],2))
    assert f.times(F[q],2)in X
    print(mode,a,p,q,n,len(X))
    for index,M in enumerate(X):
        t=tuple(f.dot(r,y)for r in M)
        keep=t==tuple(f.scale(v,2)for v in y) or t==tuple(f.scale(v,-2)for v in y)
        least=True
        if mode>=2:
            left=f.matmul(F[p],M)
            least=min(index,X.index(left),X.index(f.matmul(F[p],left)))==index
        z=rotate(M,u)
        print(int(keep),int(least),*(x for A in z for row in A for pair in row for x in pair))
    assert j>=0
if __name__=='__main__':
    for i in range(4):build(i)
