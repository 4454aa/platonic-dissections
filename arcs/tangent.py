"""First derivative obstructions for rotated cubic orientation sets.
All linear algebra is rational. No numerical rank decisions are needed.
"""
from itertools import permutations,product,combinations
from math import gcd,lcm,comb
from collections import Counter
from functools import lru_cache
import sys
V=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
def prod(A,x):return tuple(sum(i*j for i,j in zip(row,x))for row in A)
def tr(A):return tuple(zip(*A))
def matmul(A,B):return tr([prod(A,v)for v in tr(B)])
def sub(x,y):return tuple(i-j for i,j in zip(x,y))
def add(x,y):return tuple(i+j for i,j in zip(x,y))
def scale(a,x):return tuple(a*i for i in x)
def dot(x,y):return sum(i*j for i,j in zip(x,y))
P=list(permutations(range(4)))
F=[tuple(tuple(t//4 for t in row)for row in matmul(tr([V[j] for j in p]),V))for p in P]
G=F+[tuple(scale(-1,r)for r in m)for m in F]
assert all([prod(M,v)for v in V]==[V[j]for j in p]for p,M in zip(P,F))
M=[[G.index(matmul(g,h))for h in G]for g in G]
iv=[t.index(0)for t in M]

def identity(k):
    return tuple(tuple(int(i==j)for j in range(k))for i in range(k))
def primitive(row):
    g=gcd(*row)
    if g==0:return tuple(row)
    g*=1 if next(x for x in row if x)>0 else -1
    return tuple(v//g for v in row)
def kernels(A,left=False):
    """Return bases of right and (optionally) left nullspaces."""
    n=len(A);m=len(A[0])
    B=[list(a)+list(b)for a,b in zip(A,identity(n))]if left else [list(a)for a in A]
    piv=[]
    for i in range(m):
        r=len(piv)
        k=next((j for j in range(r,n)if B[j][i]),None)
        if k is None:continue
        B[k],B[r]=B[r],B[k]
        v=B[r]
        for j,u in enumerate(B):
            if j==r or not u[i]:continue
            a,b=v[i],u[i]
            B[j]=primitive([a*x-b*y for x,y in zip(u,v)])
        piv.append(i)
        if r+1==n:break
    R=[]
    for i in range(m):
        if i in piv:continue
        v=[0]*m
        v[i]=lcm(*(u[j]for u,j in zip(B,piv)))
        for u,j in zip(B,piv):v[j]=-u[i]*(v[i]//u[j])
        R.append(primitive(v))
    if not left:return tuple(R)
    return R,[tuple(u[m:])for u in B[len(piv):]]

# Integral representation of 1, omega, omega^2 in the basis 1,omega.
W=(((1,0),(0,1)),((0,-1),(1,-1)),((-1,1),(-1,0)))
def derivative(mode,r,s,residue,z):
    n=24 if r<24 and s<24 else 48
    a,h=(3,17)if mode==0 else (2,9)
    movers=(0,7,17,r,s)if not mode else (0,9,M[18][r],r,s)
    L=(0,h,M[h][h],iv[h])
    tag=[min(M[i][j]for j in L)for i in range(n)]
    tags=sorted(set(tag))
    assert len(tags)==n//4
    rows=[[0]*(2*(n+len(tags)))for _ in range(2*n)]
    terms=[]
    for i in range(n):
        c=n+tags.index(tag[i])
        for l in range(2):rows[2*i+l][2*c+l]=1
        for t,y in enumerate(movers):
            j=M[i][y]
            assert j<n
            h0=3 if t==4 else 0
            e=dot(z,prod(G[j],residue[h0:h0+3]))%3 if t>=a else 0
            for l,u in enumerate(W[e]):
                for k,v in enumerate(u):
                    if not v:continue
                    rows[2*i+l][2*j+k]+=v
                    if t>=a:terms.append((2*i+l,2*j+k,v,h0,G[j]))
    right,left=kernels(rows,True)
    assert len(left)%2==0
    if not left:return list(identity(6))
    if len(left)!=2:return []
    out=[]
    for x,y in product(left,right):
        vec=[[0]*6 for _ in range(3)]
        for i,j,c,h0,g in terms:
            d=x[i]*y[j]*c
            if not d:continue
            for k,row in enumerate(g):
                for b,t in enumerate(row):vec[k][h0+b]+=t*d
        out.extend(primitive(t)for t in vec if any(t))
    return out
def tangent(mode,r,s,v):
    rules=[]
    for z in ((1,1,1),(0,1,1),(0,0,1)):
        rules.extend(derivative(mode,r,s,v,z))
        if rules:
            K=kernels(rules)
            if len(K)<=1:return K
    return kernels(rules) if rules else identity(6)
if __name__=='__main__':
    for l in sys.stdin:
        a,r,s,n,*v=l.split()
        a,r,s,n=map(int,(a,r,s,n));assert n==len(v)
        if (a,r)not in ((1,4),(1,43),(1,44),(0,8)):continue
        for x in v:
            H=tangent(a,r,s,list(map(int,x)))
            print(a,r,s,x,len(H),*(v for row in H for v in row),flush=True)
