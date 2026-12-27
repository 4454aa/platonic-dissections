"""Check Theorem AP using exact interval corners affine in d. Python 3.10+.

Write a+b*d as (a,b). For 0<d<1 the input boxes have positive
widths. Identical signed endpoint measures imply identical coverage a.e.
"""
from collections import Counter
from itertools import product

def plus(u,v):
    return u[0]+v[0], u[1]+v[1]

def neg(u):
    return -u[0], -u[1]

def const(n):
    return n,0

def shift(a=0,b=0,c=0):
    return (1,2,3),(const(a),const(b),const(c))

def compose(g,h):
    a,t=g
    b,u=h
    return (tuple(b[abs(i)-1]*(1 if i>0 else -1) for i in a),
            tuple(plus(v,u[i-1] if i>0 else neg(u[-i-1])) for i,v in zip(a,t)))

def img(g,box):
    for j,w in zip(*g):
        l,h=box[abs(j)-1]
        if j < 0:
            l,h=neg(h),neg(l)
        yield plus(l,w),plus(h,w)

def endpoint(M,box,sign=1):
    for vertex in product([0,1],repeat=3):
        p=tuple(b[k] for b,k in zip(box,vertex))
        M[p]+=(-1)**sum(vertex)*sign

F=(((0,0),(0,1)),((1,1),(2,0)))
def check(table,rev):
    # table lists the left half of the x-columns only
    n=len(table[0])
    assert n%3==0 and all(len(s)==n for s in table)
    table=table+[''.join(str(1-int(i)) for i in s) for s in reversed(table)]
    rev=rev+list(reversed(rev))
    m=len(table)
    L=n*m
    I=shift()
    g=(-1,2,3),((L,0),(0,0),(0,0))
    H=(1,2,-3),((0,0),(0,0),(L+2,1))
    W0,W1=[],[]
    for b,a in product(range(2*m),range(0,L,3)):
        v=shift(0,b*n,a)
        for op in (I,shift(0,0,1),H):
            W0.extend(compose(v,compose(op,h)) for h in (I,g))
            W1.append(compose(v,compose(g,op) if op==H else op))
    R=[]
    for i,j in product(range(m),range(n)):
        start=j//3*3
        s,t=((1,(0,0)),(1,(1,0)),(-1,(2,1)))[j%3]
        if rev[i][j//3]:
            s=-s
            t=plus((3,0),neg(t))
        t=plus(t,(start,0))
        h=(1,s*2,3),((i*n,0),t,(L*(1-int(table[i][j])),0))
        for z,y in product(F,F):
            R.append(tuple(img(h,(((0,0),(n,0)),y,z))))
        for b in range(m):
            v=plus(t,(b*n+(L if s<0 else 0),0))
            K=(2,s*3,1),((i*n,0),v,(L*int(table[i][j]),0))
            W1.extend((K,compose(K,g)))
    for ops in (W0,W1):
        assert len(ops)==len(set(ops))==4*m*L
        M=Counter()
        for op in ops:
            for box in R:
                endpoint(M,tuple(img(op,box)))
        endpoint(M,tuple(((0,0),(u,0)) for u in (L,2*L,2*L)),-1)
        assert not any(M.values())
    assert I in W0 and shift(0,2*L-n,L-2) in W0

if __name__=='__main__':
    for bits,direction in product(product('01',repeat=3),[True,False]):
        check([''.join(bits)],[[direction]])
    check(['110001'],[[True,False]])
    check(['110','001'],[[False],[True]])
    print('fractional forcing: 18 tables, signed endpoint measures match identically in d')
