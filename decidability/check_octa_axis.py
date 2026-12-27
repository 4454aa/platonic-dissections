"""Exact verifications for octa-axis.md. Python 3.10+, only standard library."""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt


def certificate(u, v, r, t, lam, square=None):
    d, e = u-v, v-r
    t2 = t*t if square is None else square
    D = d*(u+v+r) + lam*t*(u+v-2*r)
    b0 = 2*lam*t2*d
    bm = lam*t*(d*d+d*e+e*e)
    bp = lam*(t*(u*v-r*r)+(2-lam)*t2*d)
    N = d*(v*(d-2)-d+r*(d+e-1)) + lam*t*(e*(d-2)-d)
    # After multiplication by D, denominators t^2 and t in J n_+ cancel.
    for x, crossing, minus in zip((u,v,r), (v-r,r-u,u-v), (1,1,-1)):
        rotated = lam*d*((lam-2)*t2 + F(4-lam,3)*(u+v+r)*x + t*crossing)
        assert x*D == rotated + bp + minus*bm
    assert (u-1)*D - b0 - bm - bp == N
    return D, N, (b0,bm,bp)


def pell():
    t, n = 1, 0
    while True:
        t, n = 5*t+12*n, 2*t+5*n
        assert t*t - 6*n*n == 1
        yield 3*n-1, t


def candidates(k, angle120=False):
    assert k>3 and k%2
    for v,t in pell():
        if v >= k:
            break
        angles = []
        for lam in ((1,) if angle120 else (3,1)):
            D,N,weights = certificate(v+2,v,1,t,lam)
            assert min(weights) >= 0 and D>0
            if k*(-N) >= D:
                angles.append(60 if lam==3 else 120)
        if angles:
            yield (v+2, v, 1), angles


def check():
    # Remainder after t^2 = M/3 has degree <=3 in each coordinate and <=1 in t.
    # Interpolating on this entire product grid proves the two identities.
    for u,v,r,t,lam in product(range(4),range(4),range(4),(0,1),(1,3)):
        certificate(u,v,r,t,lam,F(u*u+v*v+r*r,3))
    print('dual identities: zero polynomial remainders for both rotations')
    tested = 0
    expected = {1: [], 3: []}
    for v in range(1,620):
        for r in range(1,v):
            for d in (2,4,6):
                u = v+d
                m = u*u+v*v+r*r
                if d*d*(v*v+r*r)>=8*m or gcd(u,v,r)!=1:
                    continue
                t = isqrt(m//3)
                if 3*t*t!=m:
                    continue
                assert min(u%2,v%2,r%2,u%3,v%3,r%3)>0
                for lam in (3,1):
                    D,N,weights = certificate(u,v,r,t,lam)
                    assert D>0 and min(weights)>=0
                    if N<0:
                        assert d==2 and r==1
                        expected[lam].append(v)
                    tested += 1
    assert expected=={1:[5],3:[5,59,593]}
    print('finite dual checks:',tested,'negative numerator cases by lambda:',expected)
    assert not list(candidates(5)) and not list(candidates(7))
    assert list(candidates(9)) == [((7,5,1),[60])]
    assert list(candidates(19,True)) == [((7,5,1),[120])]
    assert len(list(candidates(97)))==1 and len(list(candidates(99)))==2
    print('Pell cutoffs for odd k = 5, 7, 9, 19, 97, 99 passed')


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('k', type=int, nargs='*', help='odd sizes greater than three')
    parser.add_argument('--angle120',action='store_true')
    args = parser.parse_args()
    if not args.k:
        check()
    for k in args.k:
        if k<=3 or k%2==0:
            parser.error('k must be odd and greater than three')
        print('k =',k,'necessary candidates and angles:',list(candidates(k,args.angle120)))
