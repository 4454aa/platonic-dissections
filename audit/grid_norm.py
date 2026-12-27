import sys
if not __debug__:
    raise SystemExit("Use Python without -O")
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'connected'))
from check_grid import CASES
from check_grid_family import U,OUTER,CENTRE
from math import gcd
from functools import cache
from collections import Counter
from itertools import product

@cache
def divs(n): return [m for m in range(1,n+1) if n%m==0]
@cache
def mu(n): return -sum(mu(m) for m in divs(n) if m<n) if n>1 else 1
def norm(P,d):
    ans=0
    for m in divs(d):
        sign=mu(d//m)
        if not sign:continue
        V=Counter()
        for t,c in P.items():V[t%m]+=c
        ans+=m*sign*sum(c*c for c in V.values())
    assert ans>=0
    return ans
def f(X,Y,sign):
    P=Counter(X)
    if sign==1:P.update(Y)
    else:P.subtract(Y)
    return P
def verifyBlock(L,A,B,U):
    assert L==2*len(A)*len(U) and len(A)==len(B) and min(A)==0 and min(B)>0 and not(set(A)&set(B))
    for C in A,B:
        assert sorted(w for t,u in product(C,U) for w in [t+u,L-1-(t+u)])==list(range(L))
for L,V,A,B in CASES:
    verifyBlock(L,A,B,V)
    P=f([a-b for a,b in product(A,A)],[a-b for a,b in product(B,B)],-1)
    vec=[norm(P,d) for d in divs(L)[1:]]
    assert min(vec)>0
    print('r',len(A),'primitive powers',vec)
H=24
verifyBlock(H,*OUTER,U)
n=2*(H+6*max(CENTRE))**2
from math import isqrt
# independently obtain candidate orders by totient multiplicativity
phi=[]
for d in range(1,n+1):
    t=d;a=d
    for p in range(2,isqrt(d)+1):
        if t%p:continue
        a-=a//p
        while t%p==0:t//=p
    if t>1:a-=a//t
    phi.append(a)
# Check the candidate polynomial identity and use primitive power sums
for s,(A,B) in CENTRE.items():
    J=6*s
    verifyBlock(J,A,B,U)
    for sign in [-1,1]:
        F=f(*OUTER,sign);G=f(A,B,sign)
        D=G.copy();D.subtract(F)
        D.subtract({t+H:c for t,c in G.items()});D.update({t+J:c for t,c in F.items()})
        assert any(D.values()) and max(D)<=H+J
        spec=non=0
        for d in range(2,2*(H+J)**2+1):
            if J%gcd(2*H,d) or phi[d-1]>H+J: continue
            if H%d:
                non+=1
                assert norm(D,d)>0
            else:
                spec+=1
                a=norm(F,d);c=norm(G,d)
                FG=F.copy();FG.update(G)
                b=norm(FG,d)-a-c
                # 4a m^2 + 2b m + c
                lo=max(0,-b//(4*a)) if a else 0
                assert a or b==0
                assert min(4*a*m*m+2*b*m+c for m in (lo,lo+1))>0
        print(s,sign,non,spec)
print('PASS total 5 individual cases and 16 families with signs')
