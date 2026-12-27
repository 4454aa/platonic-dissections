"""Exact linear terms at the 22 reference frames in interval.md. Python 3.10+."""
from fractions import Fraction as F
from itertools import permutations

def unit(n, j):
    return [int(i==j) for i in range(n)]

def plus(x,y):
    return [a+b for a,b in zip(x,y)]

def minus(x,y):
    return [a-b for a,b in zip(x,y)]

def scale(a,x):
    return [a*v for v in x]

def mv(M,x):
    return [sum(a*b for a,b in zip(row,x)) for row in M]

def tr(M):
    return list(zip(*M))

def mm(M,N):
    return tr([mv(M,col) for col in tr(N)])

def add(M,N,c=1):
    return [plus(x,scale(c,y)) for x,y in zip(M,N)]

I=[unit(4,i) for i in range(4)]
p=[I[j] for j in [2,0,1,3]]
O=add(p,tr(p),-1)
generators=[[[O[(i-k)%4][(j-k)%4] for j in range(4)] for i in range(4)]
            for k in range(3)]

def forms(x,J,S):
    """Zero residuals and half-space values with E at the origin."""
    s,v,w,a=x
    b=F(a,3)
    X=[1+b,b,b,-1-a]
    Y=[b-s,b+v,b+w,s-a-v-w]
    C=mv(J,minus(X,Y))
    r=[s,v,w,a,1+s-v-w,1+a+C[3]]+[c-b for c in C[:3]]
    for u in [X,Y,C]:
        r+=mv(S,u)[:3]
    for q in [p,tr(p)]:
        G=mv(J,minus(mv(q,X),Y))
        D=plus(Y,mv(tr(J),mv(q,Y)))
        U=mv(J,minus(mv(q,C),Y))
        r+=mv(S,G)[:3]+[D[1]-b,D[2]-b,1+a+D[3]]+mv(S,D)[:3]+mv(S,U)[:3]
    assert len(r)==42
    return r

def systems():
    """J is given by column images. The mirror flips the 3-axis."""
    n=[1,1,1,-3]
    R=add(I,[scale(a,n) for a in n],F(-1,6))
    for j in [3,1,2]:
        x=[0,int(j==1),int(j==2),0]
        for perm in permutations(range(4)):
            if perm[j]!=3: continue
            P=tr([I[i] for i in perm])
            for mirror in [False,True]:
                J=mm(P,R) if mirror else P
                rows=forms(x,J,I)
                if min(rows)<0: continue
                deriv=[minus(forms(plus(x,u),J,I),rows) for u in I]
                for G in generators:
                    rhs=forms(x,mm(add(I,G),J),I)
                    lhs=forms(x,mm(add(I,G,-1),J),I)
                    # Degree at most two in J.
                    deriv.append(scale(F(1,2),minus(rhs,lhs)))
                deriv.append(minus(forms(x,J,add(I,O)),rows))
                A=[list(d) for d,r in zip(tr(deriv),rows) if r==0]
                yield j,''.join(map(str,perm)),mirror,A

def bound(A,j,sgn):
    """Find and then independently check y>=0 with y^t A=sgn e_j^t."""
    m,n=len(A),len(A[0])
    # Maximize -sgn*x[j] for A x>=-1, with x=x^+-x^-.
    # Dictionary of variables: basic = RHS + sum coeff * nonbasic.
    B=list(range(2*n,2*n+m))
    N=list(range(2*n))
    mat=[[F(1)]+row+scale(-1,row) for row in A]
    cost=[F(0)]+scale(-sgn,unit(n,j))+scale(sgn,unit(n,j))
    def eliminate(r,p,k):
        return plus(r,scale(r[k],minus(p,unit(2*n+1,k)))) if r[k] else r
    for _ in range(2000):
        pool=[(idx,k) for k,idx in enumerate(N,1) if cost[k]>0]
        if not pool: break
        _,k=min(pool)
        _,_,i=min((F(r[0],-r[k]),B[i],i) for i,r in enumerate(mat) if r[k]<0)
        N[k-1],B[i]=B[i],N[k-1]
        p=mat[i][:]
        z=p[k]
        p[k]=-1
        p=scale(F(-1,z),p)
        mat=[p if l==i else eliminate(r,p,k) for l,r in enumerate(mat)]
        cost=eliminate(cost,p,k)
    else:
        raise ArithmeticError("pivot limit")
    y=[F(0)]*m
    for k,idx in enumerate(N,1):
        if idx>=2*n:
            y[idx-2*n]=-cost[k]
    assert min(y)>=0
    assert mv(tr(A),y)==scale(sgn,unit(n,j))
    assert sum(y)==cost[0]<=22
    return sum(y)

def main():
    number=0
    maximum=0
    for j,perm,mirror,A in systems():
        number+=1
        answer=[max(bound(A,i,sgn) for sgn in [1,-1]) for i in range(8)]
        print(j,perm,int(mirror),len(A),*answer)
        maximum=max(maximum,*answer)
    assert number==22 and maximum==F(87,4)
    print("PASS frames",number,"dual certificates",number*16,"maximum",maximum)
if __name__=="__main__":
    main()
