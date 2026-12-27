"""Exact finite checks for the infinite interior code. Not a boundary check."""
from pathlib import Path
from itertools import product
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from check_i32 import V, A as ordinary, E as extra
from verify import dot, p, one, Z
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'d32'))
from lib import A as alpha, Q, mid, split

beta=alpha-2
l,m=1-4*beta,17*beta-4
w=(1,-5,3)
c=tuple((a-sum(w))//2 for a in w)
assert c==(1,-2,2)
assert all(dot(extra[i],ordinary[j])==p*(one if i==j else -one)
           and dot(extra[i],extra[j])==(p+Z(2) if i==j else -p)
           for i,j in product(range(3),repeat=2))
assert 0<m<l and 17*(l-m)+21*m==1

def b(i,t):
    return c[i]*(t+alpha).floor()+c[i]-sum(c)

def build(i):
    D=[]
    for a,z,h in ((Q(0),l-m,17),(l-m,l,21)):
        F=lambda j:(a+j*beta).frac()
        B=[b(i,F(j)) for j in range(h)]
        pos=next(n for n in range(7) if ((2*n-h)*w[i]-sum(B))%7==0)
        color=0
        for j,v in enumerate(B):
            t=F(j)
            u=t+z-a
            assert u<=1 and (u<=l if not j else t>=l)
            d=1 if j<pos else -1
            D.append((t,u,color,d))
            color=(color+d*w[i]-v)%7
        assert color==0 and F(h)+z-a<=l
    D.sort()
    assert D[0][0]==0 and D[-1][1]==1
    assert all(r==s for (_,r,_,_),(s,_,_,_) in zip(D,D[1:]))
    return D

def data(i,t):
    v=t.frac()
    return next((d,g) for a,z,g,d in maps[i] if a<=v<z)

def check(i):
    D=maps[i]
    cuts={Q(0),1-beta}|{a for a,*_ in D}|{(a-beta).frac() for a,*_ in D}
    for iv in split(Q(0),Q(1),cuts):
        for t in (iv[0],mid(iv)):
            d,g=data(i,t)
            h=data(i,t+beta)[1]
            assert (h-g+b(i,t)-d*w[i])%7==0
            assert 2*c[i]-sum(c)==w[i]
    # Every binary word of 9 transitions is checked. Endpoint defects
    # are counted with signs; the extra point already had multiplicity one.
    from collections import Counter
    for bits in product((-1,1),repeat=9):
        D=lambda j:bits[j+1]
        post=Counter()
        for k in range(8):
            post[k,-D(k-1)]+=1
            post[k+1,D(k)]+=1
        pre=post.copy()
        for k in range(1,8,2):
            post[k+1,D(k)]-=1
            post[k-1,-D(k-1)]+=1
        for k in range(2,8,2):
            post[k,-D(k-1)]-=1
            post[k,D(k)]+=1
        assert post-pre==Counter({(0,-D(0)):1})
        assert pre-post==Counter({(8,D(7)):1})

maps=[build(i) for i in range(3)]
if __name__=='__main__':
    assert __debug__
    for i in range(3):
        check(i)
    print('Interior only: six directions, 17+21 levels, three finite colour tables, 1536 signed transfers passed.')
