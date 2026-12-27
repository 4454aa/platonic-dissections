"""Independent finite overlap smoke tests. These are samples, not the proof.

Each test intersects the local patches with an even-aligned window, then
checks that every unassigned part of the solid consists of whole 2^3 boxes.
"""
from collections import Counter
from itertools import permutations
from lib import *
from face import WALL,END,PRE,ALT,prefix
from edge import endcut,gtype
from vertex import arm, core_parts
from apex import offset,bounds,gate,gap

def f2(x):
    return 2*(x/2).floor()

def phase3(X):
    return tuple((x+q).floor() for x in X)

def pair(n):
    return 2*(n//2)

def xyz(v,swap):
    return (v[1],v[0],v[2]) if swap else v

def check_shell(name,box,upper,work):
    # Valid points of the solid, in each column [lo, upper(i,j)].
    X,Y,Z = box
    original = {(n,m,j) for n in X for m in Y
                for j in range(Z.start,min(Z.stop,upper(n,m)+1))}
    V = set(original)
    seen = {}
    for patch,(n,m,j) in work:
        if n in X and m in Y and j in Z:
            p = n,m,j
            if p not in V:
                raise ValueError(name,p,patch,seen.get(p,'outside'))
            V.remove(p)
            seen[p] = patch
    K = Counter((x//2,y//2,z//2) for x,y,z in V)
    for (x,y,z),v in K.items():
        if v != 8:
            P = {(i,j,k):seen.get((i,j,k),'outside' if (i,j,k) not in original else '.')
                 for i,j,k in product(range(2*x,2*x+2),range(2*y,2*y+2),range(2*z,2*z+2))}
            raise ValueError(name,'partly filled',P)
    print(name,len(original),'solid sites,',len(K),'default boxes',flush=True)

def double_work(a,b,dx,dy,L,amin,third,R=16):
    d = max(a,b)
    l,r = f2(d-P*L),f2(d-P*(L-2))
    for n,m in product(range(L-R,L+4),repeat=2):
        if abs(n//2-m//2)>4:
            continue
        h = min((a-A*n).floor()-m - (endcut(n,m,dy) if n>=amin else 0),
                (b-A*m).floor()-n - (endcut(m,n,dx) if m>=amin else 0))
        for j in range(l,min(h+1,r)):
            yield 'double'+str(L),(n,m,j)

def mixed(X,cx,cy):
    DX = phase3(X)
    a,b = [-sum(X)-(A-1)*v for v in X[:2]]
    K = f2(max(a,b)+4*P)
    M = range(-58,26)
    W = range(28)
    ax = {n:(a-A*n).floor() for n in M}
    by = {m:(b-A*m).floor() for m in M}
    def work():
        for i in range(2):
            h,g,dy,dz,C = (b,by,DX[0],DX[2],cy) if i else (a,ax,DX[1],DX[2],cx)
            V,_ = arm(h,dy,dz,C)
            for v,m,j in V:
                yield 'arm'+str(i),xyz((-1-v,m,j),i)
            for n0 in range(2*C+2,36,2):
                l,r = f2(h-A*n0-20),f2(h-A*(n0-2)-20)
                if r <= M.start:
                    break
                for n in range(n0,n0+10):
                    if n not in M:
                        continue
                    for m,j in product(range(l,r),range(8)):
                        if m+j+prefix(n,j,dz) <= g[n]:
                            yield 'minor'+str(i),xyz((n,m,j),i)
            for n in M:
                if n < 0:
                    B = pair(n)-8
                    for m in M:
                        hi = g[n]-m
                        if m < B and not (n>=-2 and m>=-18):
                            t0 = B+8*((m-B)//8)
                            lo = pair(g[pair(n)]-t0-18)
                            for j in range(lo,min(W.stop,hi+1)):
                                yield 'wall'+str(i),xyz((n,m,j),i)
                        else:
                            c = endcut(n,m,dy) if m>=B else WALL[gtype(h,n)-1][n%2][(m-B+dy*(n%2))%8]
                            for j in range(hi+1-c,hi+1):
                                yield 'E'+str(i),xyz((n,m,j),i)
                else:
                    for j in W:
                        hi = g[n]-j
                        if j < 8:
                            lo = hi+1-prefix(n,j,dz,n<2)
                        else:
                            lo = pair(g[pair(n)]-8*(j//8)-18)
                        for m in range(lo,hi+1):
                            yield 'wall2'+str(i),xyz((n,m,j),i)
        for L in range(-4,-20,-2):
            yield from double_work(a,b,DX[0],DX[1],L,-100,2)
        for v in core_parts(a,b,*DX,12):
            yield 'core',v
        for u,v,j in product(range(4,12),range(12,26),range(8)):
            yield 'extension',(-1-u,-1-v,j)
    check_shell('mixed',(M,M,W),lambda n,m:min(ax[n]-m,by[m]-n),work())

def canonical(u,v):
    return (u-v).frac() < Q(1,0,2)

def upper_data(T,order):
    l = 18+(T-18)%8
    y = 8*((T-l)//16)
    z = T-l-y
    return (y-8,z-8,2*((T-14)//4)) if order else (z-8,y-8,2*((T-14)//4))

def lower_data(n,T,order):
    l = 1+(2*n-T-3)%8
    y = n+8*((T+2+l-2*n)//16)
    z = T+2+l-y
    return (y,z) if order else (z,y)

def upper_sector(t,w,ay,az,Y,M):
    if t>=ay and w>=az:
        return max(t,w)>=Y
    return (t<ay and w>=pair(M-8*(t//8)-18)) or (w<az and t>=pair(M-8*(w//8)-18))

def lower_sector(t,w,ay,az,M,Rx,Ry,Ystar=None):
    if t>=ay:
        return w>=pair(M-ay-8*((t-ay)//8)-18)
    if w>=az:
        return t>=pair(M-az-8*((w-az)//8)-18)
    return ay-t<=Rx and az-w<=Ry and (Ystar is None or max(t,w)>=Ystar)

def middle(X):
    a = -sum(X)-B*X[0]
    t = -A*X[0]
    N = range(-32,32)
    M = range(-68,68)
    cuts = {n:(a-A*n).floor() for n in N}
    Ystar = 2*((t.floor()-14)//4)+2
    order = canonical(*X[1:])
    def work():
        for n in N:
            j = pair(n)
            T = (t-A*j).floor()
            if n>=0:
                y,z,Y = upper_data(T,order)
            else:
                y,z = lower_data(j,T,order)
                r = min(y,z)-Ystar
                R = max(22,max(y,z)-Ystar) if r<30 else None
            for i in M:
                for k in range(M.start,min(M.stop,cuts[n]-i+1)):
                    if n>=0:
                        if upper_sector(i,k,y,z,Y,cuts[j]):
                            yield 'upper',(n,i,k)
                    elif lower_sector(i,k,y,z,cuts[j],R or 30,R or 22,Ystar if R else None):
                        yield 'lower',(n,i,k)
    check_shell('middle',(N,M,M),lambda n,m:cuts[n]-m,work())

def point(X,D):
    P0 = offset(D)
    a = P0-sum(X)-B*X[0]
    t = P0-A*X[0]
    order = canonical(*X[1:])
    dx,dy,dz = phase3(X)
    K,L,R = bounds(a)
    N = range(-36,24)
    M = range(96)
    cuts = {n:(a-A*n).floor() for n in N}
    def work():
        for n in N:
            # Reverse the phase translation in (5) directly in physical coordinates.
            if n>=0:
                r = (n+1)//2
                h = (a-A*(n//2)-2*q*r).floor()-r
                assert h == cuts[n]
                for i in M:
                    for k in range(min(M.stop,h-i+1)):
                        if n or max(i,k)<K:
                            yield 'chart',(n,i,k)
                continue
            j = pair(n)
            T = (t-A*j).floor()
            y,z,Y = upper_data(T,order)
            for i in M:
                for k in range(min(M.stop,cuts[n]-i+1)):
                    if min(i,k)<8:
                        if i+k+prefix(n,min(i,k),dy if i<k else dz)>cuts[n]:
                            yield 'E',(n,i,k)
                    elif upper_sector(i,k,y,z,Y,cuts[j]):
                        yield 'upper',(n,i,k)
        for i in range(2):
            e = dz if i else dy
            for u,s,w in gate(a,e).V:
                yield 'gate'+str(i),(-11-u,w+L,s) if i else (-11-u,s,w+L)
            for j in range(-10,-50,-2):
                l,r = f2(a-A*j-20),f2(a-A*(j-2)-20)
                for n in range(j,j+10):
                    if n not in N:
                        continue
                    for s,w in product(range(8),range(l,r)):
                        if s+w+prefix(n,s,e)<=cuts[n]:
                            yield 'minor'+str(i),(n,w,s) if i else (n,s,w)
    check_shell('point',(N,M,M),lambda n,m:cuts[n]-m,work())

def rotate(v,i):
    return v[-i:]+v[:-i]

def triple(X,D):
    M = range(-52,24)
    d = phase3(X)
    h = [-D-sum(X)-B*v for v in X]
    cut = [{n:(a-A*n).floor() for n in M} for a in h]
    zlim = {(n+m):((h[2]-n-m)/A).floor() for n,m in product(M,M)}
    def upper(n,m):
        return min(cut[0][n]-m,cut[1][m]-n,zlim[n+m])
    def work():
        for i in range(3):
            j,k = (i+1)%3,(i+2)%3
            x,y,z = X[i],X[j],X[k]
            order = canonical(y,z)
            for n in range(M.stop):
                n0 = pair(n)
                B0 = n0-8
                T = (-D-A*(x+n0)).floor()
                ay,az = lower_data(n0,T,order)
                for m in range(M.start,min(B0,M.stop)):
                    for w in range(M.start,min(B0,cut[i][n]-m+1,M.stop)):
                        if lower_sector(m,w,ay,az,cut[i][n0],30,22):
                            yield 'lower'+str(i),rotate((n,m,w),i)
                for a0 in (j,k):
                    for m in range(B0,B0+4):
                        t = endcut(n,m,d[a0])
                        lim = cut[i][n]-m
                        for w in range(lim-t+1,lim+1):
                            yield 'cap'+str(i),rotate((n,m,w) if a0==j else (n,w,m),i)
            for L in range(6,20,2):
                for label,p in double_work(h[i],h[j],d[i],d[j],L,0,2):
                    yield label+str(i),rotate(p,i)
            bot = f2(max(h[i],h[j])-P*4)
            for n,m in product(range(-10,14),repeat=2):
                if max(n,m)>=0 and abs(n//2-m//2)>4:
                    continue
                lim = min(cut[i][n]-m-(endcut(n,m,d[j]) if n>=0 else 0),
                          cut[j][m]-n-(endcut(m,n,d[i]) if m>=0 else 0))
                for t in range(bot,min(-14,lim+1)):
                    yield 'arm'+str(i),rotate((n,m,t),i)
        for n,m in product(range(-14,0),repeat=2):
            for j in range(-14,min(0,upper(n,m)+1)):
                yield 'core',(n,m,j)
    check_shell('triple',(M,M,M),upper,work())

if __name__ == '__main__':
    D = Q(18003,0,1000)
    for X in (tuple(Q(t,0,100) for t in v) for v in ((11,57,93),(91,87,79),(31,14,5))):
        mixed(X,3,4)
        middle(X)
        point(X,D)
        triple(X,D)
