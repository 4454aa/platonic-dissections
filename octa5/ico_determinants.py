"""Exact verification of the finite icosahedral three-orientation test.

Run python3 -B octa5/ico_determinants.py. No dependencies.
See 有限朝向与素数.md in this directory for the argument.
"""
from itertools import permutations, product
from math import factorial


def compose(g,h):
    return tuple(g[j] for j in h)


def inverse(g):
    return tuple(g.index(i) for i in range(5))


def even(g):
    return not sum(g[i] > g[j] for i in range(5) for j in range(i+1,5)) % 2


S5 = list(permutations(range(5)))
A5 = [g for g in S5 if even(g)]
M = [[A5.index(compose(g,h)) for h in A5] for g in A5]
INV = [r.index(0) for r in M]
AUT = [[A5.index(compose(t,compose(g,inverse(t)))) for g in A5] for t in S5]


def closure(a,b):
    elements = [0]
    for x in elements:
        for t in (a,b):
            if M[x][t] not in elements:
                elements.append(M[x][t])
    return elements


def classes():
    covered = set()
    for a,b in product(range(1,60),repeat=2):
        if (a,b) in covered or len(closure(a,b)) < 60:
            continue
        for x,y,z in permutations((0,a,b)):
            c,d = M[INV[x]][y],M[INV[x]][z]
            covered.update((g[c],g[d]) for g in AUT)
        yield a,b


def action():
    t = next(a for a in range(1,60) if M[a][a] == 0)
    cosets = [(g,M[t][g]) for g in range(60) if g < M[t][g]]
    index = {g:i for i,C in enumerate(cosets) for g in C}
    return [[index[M[C[0]][g]] for C in cosets] for g in range(60)]


def determinant(X):
    # Bareiss elimination. Inputs and all intermediate entries are integers.
    n = len(X)
    sign,den = 1,1
    for k in range(n-1):
        if not X[k][k]:
            j = next((h for h in range(k+1,n) if X[h][k]),None)
            if j is None:
                return 0
            X[k],X[j] = X[j],X[k]
            sign = -sign
        top = X[k]
        num = top[k]
        for i in range(k+1,n):
            row,r = X[i],X[i][k]
            if not r and num == den:
                continue
            for j in range(k+1,n):
                row[j] = (num*row[j]-r*top[j])//den
        den = num
    return sign*X[-1][-1]


def weighted(P,Q,x,y):
    X = [[0]*30 for _ in range(30)]
    for i,row in enumerate(X):
        row[i] += 1
        row[P[i]] += x
        row[Q[i]] += y
    return determinant(X)


def coefficients(values):
    # Newton interpolation at 0,1,... . Return ordinary coefficients.
    s = [0]*len(values)
    basis = [1]
    for j in range(len(values)):
        a,r = divmod(values[0],factorial(j))
        if r:
            raise ValueError("noninteger coefficient")
        for i,q in enumerate(basis):
            s[i] += a*q
        basis = [u-j*v for u,v in zip([0]+basis,basis+[0])]
        values = [b-a for a,b in zip(values,values[1:])]
    return s


# A homogeneous polynomial in a,b,c of degree n is recovered from a=1.
# Coefficient (i,j) denotes a**(n-i-j) * b**i * c**j.
def interpolate(f,degree):
    rows = [coefficients([f(x,y) for y in range(degree+1)]) for x in range(degree+1)]
    p = {}
    for j,row in enumerate(zip(*rows)):
        for i,v in enumerate(coefficients(row)):
            if v:
                if i+j > degree:
                    raise ValueError("wrong degree")
                p[i,j] = v
    return p


def factors(i,a,b,c):
    # (degree, value, exponent). Unit leading coefficient in a.
    def exact(v,q):
        s,r = divmod(v,q)
        if r:
            raise ValueError("fraction")
        return s

    def quartic(k,t,u,v):
        return 5*v**4+2*(5*u*u+k*6*u*t-k*4*t*t)*v*v+(u+k*2*t)**2*(u*u+4*t*t)

    if i == 0:
        return [(4,exact(quartic(1,a,b+c,b-c),16),2)]
    if i == 1:
        u,v = a+b,a-b
        return [(4,exact((u-2*c)*(u**3-u*u*c+u*c*c-2*c**3)+(3*u*u-u*c+c*c)*v*v,4),2)]
    if i == 2:
        t = a-c
        return [(4,(a+c)**2*t*(t+b)+b*b*(c*c+t*b+b*b),2)]
    if i == 3:
        u,v,q = a+b,a-b,a*b
        m = u*u-3*q
        h,k = a**3+b**3+c**3+a*b*c,c*(a*a+b*b+u*c)
        return [(5,u*m*m+c**5-q*c*m-q*u*c*c,3),(6,h*h+h*k-k*k,1)]
    if i == 4:
        u,v = a+b,a-b
        p = (2*u-c)*(2*u*u+u*c+c*c)*v*v-c*c*(u-2*c)*(u*u+u*c+2*c*c)
        h = (2*u+c)*v*v+c*c*(u+2*c)
        k = c*v*(u+c)
        return [(5,exact(p,4),3),(6,exact(h*h-5*k*k,4),1)]
    if i == 5:
        return [(4,exact(quartic(-1,c,a+b,a-b),16),2)]
    raise ValueError(i)


# Division in descending order of the exponent of a.
def divide(p,d,total_degree):
    if d.get((0,0)) != 1:
        raise ValueError("not monic")
    r = dict(p)
    q = {}
    for t in range(total_degree+1):
        for i in range(t+1):
            j = t-i
            v = r.get((i,j),0)
            if v:
                q[i,j] = v
                for (k,l),h in d.items():
                    r[i+k,j+l] = r.get((i+k,j+l),0)-h*v
    if any(r.values()):
        raise ValueError("not divisible")
    return q


def check():
    V = action()
    L = list(classes())
    if L != [(1,15),(1,17),(1,30),(1,32),(3,20),(16,26)]:
        raise ValueError("class list")
    for i,(a,b) in enumerate(L):
        T = 30
        d = interpolate(lambda x,y: weighted(V[a],V[b],x,y), T)
        for j,(size,_,m) in enumerate(factors(i,1,0,0)):
            D = interpolate(lambda x,y: factors(i,1,x,y)[j][1], size)
            for _ in range(m):
                T -= size
                d = divide(d,D,T)
        if not sum(d.values()) % 2:
            raise ValueError("wrong parity")
        print("PASS",i,a,b,"residual",T,sum(d.values()),flush=True)


if __name__ == "__main__":
    check()
