"""Integer checks for grid.md and grid-link.md. Only Python's standard library."""
from collections import Counter
from functools import cache
from itertools import product


T32 = (24, (0, 2, 7), (0, 3, 12, 15), (1, 2, 10, 16))
T64 = (48, (0, 1, 6),
       (0, 2, 4, 18, 21, 30, 32, 34),
       (1, 3, 10, 22, 26, 29, 33, 41))
T80 = (60, (0, 1, 5),
       (0, 2, 12, 14, 24, 26, 36, 38, 48, 50),
       (1, 9, 11, 22, 30, 33, 39, 41, 51, 54))
T88 = (66, (0, 1, 5),
       (0, 2, 12, 14, 25, 33, 36, 42, 44, 54, 56),
       (1, 10, 18, 21, 27, 29, 40, 48, 51, 57, 60))
T112 = (84, (0, 1, 10),
        (0, 2, 5, 7, 22, 27, 29, 35, 42, 49, 57, 62, 64, 69),
        (1, 3, 6, 19, 23, 26, 31, 43, 45, 48, 61, 65, 68, 73))
CASES = (T32, T64, T80, T88, T112)


def need(flag, detail):
    if not flag:
        raise ValueError(detail)


def remainder(a, b):
    """Polynomial long division by a monic polynomial, low power first."""
    a = list(a)
    need(b and b[-1] == 1, 'nonmonic divisor')
    quotient = [0] * max(0, len(a) - len(b) + 1)
    for h in reversed(range(len(quotient))):
        c = quotient[h] = a[h + len(b) - 1]
        if c:
            for i, v in enumerate(b):
                a[h+i] -= c * v
    return tuple(quotient), tuple(a[:len(b)-1])


@cache
def cyclotomic(m):
    p = (-1,) + (0,)*(m-1) + (1,)
    for d in range(1, m):
        if m % d == 0:
            p, extra = remainder(p, cyclotomic(d))
            need(not any(extra), ('cyclotomic division', m, d))
    return p


def frequencies(L, A, B):
    """Compare |A(u)|² and |B(u)|² for Lth roots u other than 1."""
    a = [0]*L
    for T, h in ((A, 1), (B, -1)):
        for x in T:
            for y in T:
                a[(x-y) % L] += h
    for d in range(2, L+1):
        if L % d == 0:
            need(any(remainder(a, cyclotomic(d))[1]), ('vanishing character', d))


def tile(L, A, B, same=False, sign=1):
    """Check every label on both the one-seed arms and their complements."""
    D = [int(t in A)-int(t in B) for t in range(L)]
    slots = Counter()
    for h in (0, 1):
        for t, phase in enumerate(D):
            if not phase:
                continue
            complement = sign * phase * (-1 if h and same else 1) == -1
            for label, direct in enumerate((A, B)):
                for x in range(L):
                    if (x in direct) == complement:
                        continue
                    i, j = (x, t) if not h else (t, x)
                    slots[i, j, label ^ int(h and not same)] += 1
    points = {(i, j) for i, j, label in slots}
    full = Counter((i, j, b) for i, j in points for b in (0, 1))
    need(slots == full, 'missing or repeated grid label')
    need(len(points) == L*len(A | B), 'grid area')
    return points


def check_case(case):
    L, U, A, B = case
    need(len(A) == len(B) and not set(A) & set(B), 'shift lists')
    need(min(U) == 0 and min(A) == 0 and min(B) > 0, 'origin')
    for group in (A, B):
        x = Counter(i+j for i, j in product(group, U))
        y = Counter(L-1-i-j for i, j in product(group, U))
        need(x+y == Counter(range(L)), 'straight rod')
    A, B = set(A), set(B)
    D = A | B
    for same, sign in product((False, True), (-1, 1)):
        T = tile(L, A, B, same, sign)
        if sign == 1:
            need({x for x, y in T if not y} == D, 'grid base')
        if sign == 1 and not same:
            E = set(range(L))-D
            expected = set(product(D, D)) | set(product(E, B)) | set(product(B, E))
            need(T == expected, 'character shape')
    frequencies(L, A, B)
    print('PASS T%d  L=%d  direct=%d  roots=%d  extra bridges=%d' %
          (8*len(A), L, len(D), L-1, L-len(D)))


if __name__ == '__main__':
    for case in CASES:
        check_case(case)
