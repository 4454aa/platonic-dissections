"""Finite certificates for the infinite grid families in grid-family.md."""
from collections import Counter
from math import gcd

from check_grid import cyclotomic, need, remainder

U = (0, 1, 7)
OUTER = ((0, 3, 5, 14), (1, 4, 13, 16))
CENTRE = {
    12: ((0, 2, 5, 17, 25, 29, 33, 43, 48, 51, 56, 60),
         (1, 4, 12, 14, 16, 31, 34, 42, 44, 46, 61, 64)),
    13: ((0, 3, 5, 13, 15, 23, 31, 33, 41, 49, 51, 59, 68),
         (1, 4, 12, 14, 17, 29, 37, 42, 45, 50, 54, 67, 70)),
    16: ((0, 2, 5, 16, 21, 26, 30, 43, 46, 54, 56, 59, 70, 75, 80, 84),
         (1, 4, 12, 14, 17, 29, 37, 41, 45, 55, 60, 63, 68, 72, 85, 88)),
    17: ((0, 3, 5, 14, 24, 26, 29, 41, 49, 54, 57, 62, 66, 78, 81, 83, 92),
         (1, 4, 12, 15, 17, 25, 27, 35, 43, 45, 53, 61, 63, 71, 80, 91, 94)),
    18: ((0, 2, 5, 16, 21, 26, 30, 42, 45, 47, 56, 66, 68, 71, 82, 87, 92, 96),
         (1, 4, 12, 14, 17, 29, 37, 41, 46, 55, 57, 67, 72, 75, 80, 84, 97, 100)),
    19: ((0, 3, 5, 13, 15, 23, 31, 33, 41, 49, 51, 59, 67, 69, 77, 85, 87, 95, 104),
         (1, 4, 12, 14, 16, 30, 32, 35, 47, 55, 60, 63, 68, 72, 84, 86, 88, 103, 106)),
    22: ((0, 2, 5, 16, 21, 26, 30, 42, 44, 46, 61, 64, 72, 74, 76, 90, 92, 95, 106, 111, 116, 120),
         (1, 4, 12, 14, 17, 29, 37, 41, 45, 55, 59, 63, 73, 77, 81, 91, 96, 99, 104, 108, 121, 124)),
    23: ((0, 2, 5, 16, 21, 26, 30, 42, 44, 47, 59, 67, 72, 75, 80, 84, 96, 98, 101, 112, 117, 122, 126),
         (1, 4, 12, 15, 17, 25, 27, 35, 43, 45, 53, 61, 63, 71, 79, 81, 89, 97, 99, 107, 116, 127, 130)),
}


def block(k, pair):
    """Check a single palindromic block."""
    L = 6*k
    A, B = pair
    need(len(A) == len(B) == k and not set(A) & set(B), ('shift lists', k))
    need(min(A) == 0 and min(B) > 0, ('origin', k))
    for F in pair:
        p = Counter(a+u for a in F for u in U)
        q = Counter(L-1-a-u for a in F for u in U)
        need(p+q == Counter(range(L)), ('straight rod', k))


def polynomial(pair, sign):
    A, B = pair
    out = [0]*(max(max(A), max(B))+1)
    for t in A:
        out[t] += 1
    for t in B:
        out[t] += sign
    return out


def totients(n):
    out = list(range(n+1))
    for p in range(2, n+1):
        if out[p] == p:
            for j in range(p, n+1, p):
                out[j] -= out[j]//p
    return out


def roots(f, g, H, J, phi):
    # D(z) = (1-z^H)g(z) - (1-z^J)f(z)
    D = [0]*(H+J+1)
    for i, v in enumerate(g):
        D[i] += v
        D[i+H] -= v
    for i, v in enumerate(f):
        D[i] -= v
        D[i+J] += v
    need(any(D), ('zero polynomial', J))
    tested = special = 0
    for d in range(2, 2*(H+J)**2+1):
        if H % d == 0:
            if J % d:
                continue
            special += 1
            a = remainder(f, cyclotomic(d))[1]
            b = remainder(g, cyclotomic(d))[1]
            # Can 2m*a + b be zero for a nonnegative integer m?
            if not any(a):
                need(any(b), ('common root', d, J))
                continue
            i = next(j for j, v in enumerate(a) if v)
            m, rem = divmod(-b[i], 2*a[i])
            if rem == 0 and m >= 0:
                need(any(2*m*x+y for x, y in zip(a, b)), ('root', J, d, m))
        elif phi[d] <= H+J and J % gcd(d, 2*H) == 0:
            tested += 1
            need(any(remainder(D, cyclotomic(d))[1]), ('root of D', J, d))
    return tested, special


def main():
    H = 6*len(OUTER[0])
    block(H//6, OUTER)
    need(set(CENTRE) == {12, 13, 16, 17, 18, 19, 22, 23}, 's values')
    need({s % 8 for s in CENTRE} == set(range(8)), 'residues')
    phi = totients(2*(H+6*max(CENTRE))**2)
    for s, pair in CENTRE.items():
        J = 6*s
        block(s, pair)
        counts = []
        for sign in (-1, 1):
            counts.append(roots(polynomial(OUTER, sign), polynomial(pair, sign),
                                H, J, phi))
        print(f'PASS r={s}+8m  orders per sign={counts[0]}')
        need(counts[0] == counts[1], 'same bound for each sign')


if __name__ == '__main__':
    main()
