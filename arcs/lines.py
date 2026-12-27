"""Exact univariate Farkas tests on tangent subspaces.
A polynomial is its tuple of coefficients in increasing powers.
"""
from tangent import *
from functools import reduce

def norm(u):
    u=list(u)
    while u and not u[-1]:u.pop()
    return tuple(u)
O=()
I=(1,)
def minus(p):return tuple(-x for x in p)
def sm(p,q):
    if not p:return q
    if not q:return p
    if len(q)>len(p):return sm(q,p)
    return norm(add(p,q)+p[len(q):])
def times(p,q):
    if not p or not q:return O
    r=[0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):r[i+j]+=x*y
    return norm(r)
def op(k,p):return scale(k,p)if k else O
def apply(A,x):return tuple(reduce(sm,[op(k,p)for k,p in zip(row,x)],O)for row in A)
def vecdot(x,y):return reduce(sm,[times(p,q)for p,q in zip(x,y)],O)
def turned(mode):
    a=(1,0,0)if not mode else (0,1,0)
    x,y,z=a
    # U(s)^T v * (1+s^2)
    K=((0,-z,y),(z,0,-x),(-y,x,0))
    return tuple(tuple((p,b,c)for p,b,c in zip(v,scale(-2,prod(K,v)),sub(scale(2*dot(a,v),a),v)))for v in V)
def inequalities(mode,r,s,basis):
    V0=turned(mode)
    A,T=V0[0],V0[3]
    R,S=G[r],G[s]
    B=apply(tr(R),T);C=apply(R,A);W=apply(S,A);Z=apply(S,B)
    data=[]
    D=(1,0,1)
    D2=times(D,D)
    const=op(4,D2)
    for k,Y in enumerate((B,C,W,Z)):
        for i,X in enumerate(V0):
            z=[sm(D2,vecdot(X,Y))]
            for t in basis:
                a,b=t[:3],t[3:]
                dy=(scale(-1,a),prod(R,a),prod(S,b),prod(S,sub(b,a)))[k]
                z.append(reduce(sm,[op(v,x)for x,v in zip(X,dy)],O))
            data.append(tuple(z))
            if (k,i)in ((0,0),(1,3)):
                # bary <= 5/12 so 4*bary <= 5/3
                data.append((sm(op(5,D2),op(-3,z[0])),)+tuple(op(-3,f)for f in z[1:]))
    return data

def sign_at(p,t):
    s,h=t;v=0
    for i,x in enumerate(reversed(p)):v=v*s+(x<<(h*i))
    return (v>0)-(v<0)

def positive(p,h,x,weak=False):
    # Bernstein signs on [x/2^h,(x+1)/2^h], except possibly at 0.
    if not p:return weak
    v=[p[-1]]
    for i,c in enumerate(reversed(p[:-1]),1):
        u=[c*comb(i,j)<<(h*i)for j in range(i+1)]
        for j,k in enumerate(v):
            u[j]+=x*k;u[j+1]+=(x+1)*k
        v=u
    return min(v)>=0 and (weak or ((not x or v[0])and v[-1]))
def deter(M):
    if not M:return I
    a=M[-1]
    y=O
    for j,u in enumerate(a):
        if u:
            z=deter(tuple(w[:j]+w[j+1:]for w in M[:-1]))
            y=sm(y,times(z,u if (j+len(a))%2 else minus(u)))
    return y
def blocks(mode,r,s,basis):
    li=inequalities(mode,r,s,basis)
    out=[]
    for M in combinations(li,len(basis)+1):
        side=tuple(a[1:]for a in M)
        cof=tuple(op((-1)**j,deter(side[:j]+side[j+1:]))for j in range(len(M)))
        bad=minus(vecdot(cof,tuple(x[0]for x in M)))
        if bad:out.append((bad,cof))
    return out
def empty(mode,r,s,basis,depth=12):
    if not basis:return True
    if not any(t for w in basis for t in w[:3]):return True
    if not any(t for w in basis for t in w[3:]):return True
    if len(basis)>3:return False
    B=blocks(mode,r,s,basis)
    def eliminate(h,x):
        mid=(2*x+1,h+1)
        for bad,cof in B:
            sign=sign_at(bad,mid)
            if sign and all(sign*sign_at(t,mid)>=0 for t in cof):
                if positive(op(sign,bad),h,x) and all(positive(op(sign,t),h,x,True)for t in cof):
                    return True
        if h>=depth:return False
        return eliminate(h+1,2*x)and eliminate(h+1,2*x+1)
    return eliminate(2,0) and eliminate(3,2) and eliminate(4,6)

def main():
    info=Counter()
    for l in sys.stdin:
        a,r,s,v,k,*z=l.split()
        b=tuple(tuple(map(int,z[j:j+6])) for j in range(0,len(z),6))
        assert len(b)==int(k)
        ok=empty(int(a),int(r),int(s),b)
        info[(int(a),int(r),int(k),int(ok))]+=1
        if not ok:print(a,r,s,v,k,*z)
    print(sorted(info.items()),file=sys.stderr)
if __name__=='__main__':main()
