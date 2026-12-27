"""Exact tilted octahedral and icosahedral orientation sets.
Each integer tuple (a,b,c,d) represents a+b*phi+(c+d*phi)*sqrt(2).
All matrix entries below have common denominator 144.
"""
from itertools import permutations
from math import gcd
from functools import reduce
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"finite"))
import field

def add(x,y):return tuple(a+b for a,b in zip(x,y))
def scale(k,x):return tuple(k*a for a in x)
def sub(x,y):return add(x,scale(-1,y))
def mul(x,y):
    ab=field.add(field.mul(x[:2],y[:2]),field.scale(field.mul(x[2:],y[2:]),2))
    cd=field.add(field.mul(x[:2],y[2:]),field.mul(x[2:],y[:2]))
    return ab+cd
def div(x,n):
    assert all(a%n==0 for a in x)
    return tuple(a//n for a in x)
D=144
def q(a=0,b=0,c=0,d=0,t=1):return div(scale(D,(a,b,c,d)),t)
Z=q()
def tr(x):return tuple(zip(*x))
def mat(u):return tuple(tuple(q(x)if isinstance(x,int)else x for x in r)for r in u)
def dot(x,y):return div(reduce(add,map(mul,x,y)),D)
def prod(x,*args):
    for y in args:x=tuple(tuple(dot(r,c)for c in tr(y))for r in x)
    return x
def neg(A):return tuple(tuple(scale(-1,x)for x in r)for r in A)
def st(v):return tuple((x,)for x in v)
def lin(a,b,X,Y):return tuple(tuple(div(add(scale(a,x),scale(b,y)),D)for x,y in zip(r,s))for r,s in zip(X,Y))
def cross(u,v):return tuple(div(sub(mul(u[i-2],v[i-1]),mul(u[i-1],v[i-2])),D) for i in range(3))
def outer(u,v):return tuple(tuple(div(mul(x,y),D)for y in v) for x in u)
def addmat(X,Y):return lin(D,D,X,Y)
V=mat(((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)))
E=mat(((1,0,0),(0,1,0),(0,0,1)))
P=list(permutations(range(4)))
def matper(p):
    X=prod(tr(tuple(V[t]for t in p)),V)
    return tuple(tuple(div(x,4)for x in r)for r in X)
F=tuple(matper(p)for p in P)
wide=set(F)|{neg(A)for A in F}
O=F
I=tuple(tuple(tuple(q(a,b,t=2)for a,b in row)for row in field.M[g])for g in field.G)
def rot45(k):
    U=[list(r)for r in E]
    i,j=(k+1)%3,(k+2)%3
    U[i][i]=U[j][j]=U[j][i]=q(c=1,t=2);U[i][j]=q(c=-1,t=2)
    return mat(U)
def maps():
    yield 'D3O',3,6,12,O,lin(2*D//3,-D,outer(V[3],V[3]),E)
    b=(q(b=1,t=2),q(1,-1,t=2),q(1,t=2))
    a=(Z,q(c=1,t=2),q(c=1,t=2))
    for j in (0,1):
        u=V[3]
        U=addmat(outer(a,b),lin(D//3,D//3,outer(u,u),outer(cross(u,a),cross(u,b))))
        yield 'D3I'+str(j),3,6,12,I,U
        b=tuple(scale(-1,x)for x in b)
    yield 'D8a',3,6,16,O,rot45(0)
    yield 'D8b',2,7,10,O,rot45(2)
    for j in range(3):yield 'V4'+str(j),3,7,16,O,rot45(j)
    for r in (1,7):
        for j in range(3):
            U=rot45(0)
            if j:U=prod(U,rot45(j))
            yield 'BO'+str(r)+str(j),2,6,r,O,U
        for j in (0,1):
            yield 'BI'+str(r)+str(j),2,6,r,I,prod(rot45(0),E if not j else (E[1],E[0],E[2]))

def quarter():
    yield 'C4a',3,7,17,O,rot45(0)
    yield 'C4b',2,9,18,O,rot45(1)

def describe(name,n,p,r,X,U):
    assert prod(U,tr(U))==E
    A=tuple(prod(U,L,tr(U))for L in X)
    H=A+tuple(map(neg,A))
    assert len(set(H))==len(H)
    assert F[p]in H and F[r]in H
    B=[prod(V,Y,tr(V)) for Y in H]
    # Entries are still scaled by 4*144.
    g=gcd(*(z for b in B for row in b for x in row for z in x),4*D)
    flags=[]
    axes=(*E,*V,*(tuple(map(sub,V[i],V[j]))for i in range(4)for j in range(i)))
    def keep(T,v):
        s=st(v)
        return prod(T,s)in(s,neg(s))
    common=[v for v in axes if keep(F[p],v) and keep(F[r],v)]
    for Y in H:
        flags.append( (int(Y in wide),int(Y in F),sum(1<<j for j,v in enumerate(common) if keep(Y,v))) )
    return (name,n,p,r,len(H),4*D//g),[(w,tuple(z//g for row in b for x in row for z in x)) for b,w in zip(B,flags)]
if __name__=='__main__':
    assert sys.argv[1:]in ([],['--quarter'])
    for case in (maps()if len(sys.argv)==1 else quarter()):
        header,rows=describe(*case)
        print(*header)
        for w,row in rows:print(*w,*row)
