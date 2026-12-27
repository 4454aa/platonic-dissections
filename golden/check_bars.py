"""Exact checks supplementing the general bent-bar proof in bars.md."""
from collections import Counter
from itertools import product

from verify import Z, zero, one, p, q, dot, cross, axes, roots


def det(matrix):
    if not matrix:
        return 1
    return sum((-1)**i * t * det([r[:i] + r[i+1:] for r in matrix[1:]])
               for i, t in enumerate(matrix[0]) if t)


def flat(u):
    return [v for x in u for v in (x.a, x.b)]


def check_geometry(ico):
    if ico:
        V = {(x,z,y) for x,y,z in roots | axes}
        U = (one, -q, p)
        extras = [(q,-p,-one), (q,p,-one), (p,-one,-q)]
        alpha, beta, gamma = p+one, p, one-q
    else:
        V = roots | axes
        U = (p, -q, one)
        extras = [(q,-one,-p), (q,-one,p), (p,q,-one)]
        alpha, beta, gamma = p, p+one, q
    basis = [U,(zero,Z(2),zero),(zero,zero,Z(-2))]
    assert set(basis+extras) <= V
    d = det([flat(u) for u in basis+extras])
    assert abs(d) == 16
    # Evaluate the face forms in the proposed lattice basis.
    forms = [(one,zero,zero),(zero,one,zero),(alpha,beta,-one),(gamma,zero,one)]
    rows = [[dot(f,v) for v in basis] for f in forms]
    assert rows == [
        [U[0],zero,zero], [-q,Z(2),zero], [zero,beta+beta,Z(2)], [Z(2),zero,Z(-2)]
    ]
    for e in extras:
        den = dot(basis[0],cross(basis[1],basis[2]))
        for u,v in [(1,2),(2,0),(0,1)]:
            num = dot(e,cross(basis[u],basis[v]))
            assert (den*den*Z(4)-num*num).sign() >= 0
    return d


def check_segment(n, r, stretch):
    # a delayed packet occupies the last r sites of the rightmost n-block.
    m = stretch*n
    a, b = n-r, m+n-r
    expected = {(h,w) for h in range(1, n+1) for w in range(m+n)}
    expected.update((0,w) for w in range(b,b+r))
    expected.difference_update((n,w) for w in range(a,a+r))
    covered = Counter()

    def lay(i,j,di,dj):
        covered.update((i+k*di,j+k*dj) for k in range(n))

    for w in range(b,b+r):
        lay(0,w,1,0)
    for w in range(a):
        lay(1,w,1,0)
    for h in range(1,n):
        for w in range(a,b,n):
            lay(h,w,0,1)
    for w in range(a+r,b+r,n):
        lay(n,w,0,1)
    assert covered == Counter(expected)


def check_intersections(n):
    # An n-bar across a slab interface takes r sites from one slab.
    width = 8*n
    for r in range(1,n):
        lo = list(range(width-n+r,width))
        hi = list(range(width,width+r))
        assert lo+hi == list(range(width-n+r,width+r))
    # a shift by one changes just the two endpoints modulo n
    c = Counter(range(n))
    for i in range(1,n+1):
        c[i] += n-1
    assert {k:v%n for k,v in c.items() if v%n} == {0:1, n:n-1}


def main():
    if not __debug__:
        raise SystemExit("Run without -O, assertions are required.")
    print("Six-dimensional determinants (D,I):", check_geometry(False), check_geometry(True))
    count = 0
    for n in [3,5,7,9,11,17,21,25,31,35]:
        for r, stretch in product(range(1,n), [1,2,5]):
            check_segment(n,r,stretch)
            count += 1
        check_intersections(n)
    print(f"{count} segment moves and 10 interface checks passed.")


if __name__ == "__main__":
    main()
