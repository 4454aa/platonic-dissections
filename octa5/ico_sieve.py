"""Finite projective sieve for the signed order-(3,5,5) case.

Run python3 -B octa5/ico_sieve.py. No dependencies.
See 有限朝向与素数.md for the proof and the scope of this computation.
"""
from math import gcd, isqrt


LIMIT = 1_000_000
PRIMES = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
          53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107,
          109, 113, 127, 131, 137, 139, 149, 151, 157, 163]


def coefficients(u, d):
    return (3*(d-3*u),
            -2*u*(3*u*u+u*d+2*d*d),
            (u+2*d)**2*(2*d-u)*(u*u-u*d+2*d*d))


def admissible(u, d, p):
    # Include the possible point at infinity when the leading coefficient vanishes.
    a, b, c = coefficients(u, d)
    if a % p == 0:
        return True
    return any(((a*t*t+b)*t*t+c) % p == 0 for t in range(p))


def masks(p, width):
    repeats = (width + p - 1) // p
    period = ((1 << (repeats*p)) - 1) // ((1 << p) - 1)
    good = [u for u in range(p) if admissible(u, 1, p)]
    rows = []
    for d in range(p):
        if d == 0:
            bits = (1 << p)-1 if admissible(1, 0, p) else 1
        else:
            bits = sum(1 << (u*d % p) for u in good)
        # Independently check the residue classes before repeating the mask.
        for u in range(p):
            if bool((bits >> u) & 1) != admissible(u, d, p):
                raise ValueError("residue class", u, d, p)
        rows.append(bits * period)
    return rows


def verify():
    width = LIMIT//2
    if any(p % d == 0 for p in PRIMES for d in range(2, isqrt(p)+1)):
        raise ValueError("primality")
    # Use the most selective primes first. The ordering has no mathematical effect.
    primes = sorted(PRIMES, key=lambda p: sum(
        admissible(u, 1, p) for u in range(p))/p)
    tables = [masks(p, width) for p in primes]
    # Bits 2,6,10,... select possible values of u.
    even = 4 * (((1 << (4*((width+3)//4))) - 1) // 15)
    for d in range(1, width, 2):
        possible = ((1 << d)-1) & even
        for p, table in zip(primes, tables):
            possible &= table[d % p]
            if not possible:
                break
        while possible:
            u = (possible & -possible).bit_length()-1
            possible &= possible-1
            if gcd(d, u) == 1:
                raise ValueError("unresolved primitive pair", u, d)
    print("PASS signed (3,5,5) case:", len(primes), "primes, 0 < u < d <", width)


if __name__ == '__main__':
    verify()
