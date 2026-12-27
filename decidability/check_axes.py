"""Exact necessary-condition filter in axis-finite.md, standard library only."""
import argparse
from math import gcd


def inequalities(k, left, right, c):
    # left=v, right=u-v, c=g*sqrt(M), where h<g.
    m = (left+right)**2 + left**2
    return (left**2 * right**2 < 2*c**2*k*k*m
            and m < (3*k*k*(2*left+c))**2
            and m < (3*k*k*(2*right+26*c))**2)


def allowed(k, left, right, no_inversion=False):
    c = 2 if no_inversion or right % 2 else 4
    return gcd(left, right) == 1 and inequalities(k, left, right, c)


def ranges(k, no_inversion):
    # Enumerate the smaller variable exactly, find a range for the larger one.
    # For fixed small a, b^2/M strictly increases and the bound involving
    # 2b+c or 2b+26c holds automatically (sqrt(M)<=sqrt(5)*b for b>=a).
    for a in range(1, 16*k):
        for swap in (False, True):
            first = a+int(swap)
            for parity in (0, 1):
                if parity == 0 and a % 2 == 0:
                    continue
                even_right = (a if swap else parity) % 2 == 0
                c = 4 if even_right and not no_inversion else 2
                low, high = first-1, 256*k**3
                while high > low+1:
                    b = (low+high)//2
                    left, right = (b, a) if swap else (a, b)
                    if inequalities(k, left, right, c):
                        low = b
                    else:
                        high = b
                start = first+((first-parity) % 2)
                if start <= low:
                    yield a, start, low, swap


def candidates(k, no_inversion):
    for a, start, end, swap in ranges(k, no_inversion):
        for b in range(start, end+1, 2):
            if gcd(a, b) == 1:
                yield a+b, b if swap else a


def odd_squarefree_divisors(n):
    div = [(1, 1)]
    while n % 2 == 0:
        n //= 2
    p = 3
    while p*p <= n:
        if n % p == 0:
            div += [(p*d, -m) for d, m in div]
            while n % p == 0:
                n //= p
        p += 2
    if n > 1:
        div += [(n*d, -m) for d, m in div]
    return div


def count(k, no_inversion):
    n = 0
    for a, start, end, _ in ranges(k, no_inversion):
        for d, mu in odd_squarefree_divisors(a):
            # Coprime by inclusion/exclusion over odd primes. The parity
            # restriction has already excluded all common factors of 2.
            s, t = (start+d-1)//d, end//d
            s += (start-s) % 2
            n += mu*((t-s+2)//2)
    return n


def check():
    for k in (5, 7, 9, 11):
        for mode in (False, True):
            n = count(k, mode)
            assert n == sum(1 for _ in candidates(k, mode))
            ranges_saved = list(ranges(k, mode))
            for a, start, end, swap in ranges_saved:
                assert a <= start <= end
                parity_even = (a if swap else start) % 2 == 0
                c = 4 if parity_even and not mode else 2
                for j in {start, end, end+1, end+2}:
                    left, right = (j, a) if swap else (a, j)
                    assert inequalities(k, left, right, c) == (j <= end)
            # A second direct loop over both variables for small axes.
            short = {(v+r, v) for v in range(1, 260) for r in range(1, 260)
                     if allowed(k, v, r, mode)}
            result = {(a+b, b if swap else a) for a, start, end, swap in ranges_saved
                      for b in range(start, min(end+1, 260), 2)
                      if gcd(a, b) == 1}
            assert result == short
        print("cross-checked", k)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("k", nargs="*", type=int)
    parser.add_argument("--no-inversion", action="store_true",
                        help="only for groups excluding central inversion, e.g. proper rotations")
    parser.add_argument("--list", action="store_true",
                        help="print all reduced axis pairs (can produce a large output)")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        if not __debug__:
            parser.error("--check requires assertions")
        check()
    for k in args.k:
        if k < 5 or k % 2 == 0:
            parser.error("the filter is only for odd k>3")
        if args.list:
            for u, v in candidates(k, args.no_inversion):
                print(k, u, v)
        else:
            print("k =", k, "candidate pairs =", count(k, args.no_inversion))


if __name__ == "__main__":
    main()
