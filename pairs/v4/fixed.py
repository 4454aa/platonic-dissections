"""Two transverse mirror planes. Rational interval proof from fixed.md."""
from fractions import Fraction as F
from math import isqrt

UNIT = 1 << 36


def down(x):
    assert x >= 0
    y = isqrt((x.numerator * UNIT * UNIT) // x.denominator)
    q = F(y, UNIT)
    assert q*q <= x < (q+F(1, UNIT))**2
    return q


def up(x):
    return down(x) + F(1, UNIT)


def cube(a, b):
    assert 0 <= a <= b <= F(1, 8)
    side = up((1-a)**2/2 + a*a/4)
    assert F(3, 5) < side < F(3, 4)
    shift = 2*up(2)*b / (3*(1-side))
    second = 2*up(6)*b / (3*(1-side))
    assert 0 <= shift <= F(1, 3) and 0 <= second <= F(3, 5)
    lower = max(F(0), (down(1-second**2) - 2*up(2)*second)/3)
    upper = ((1-2*a)*up(1-shift**2) + (2-a)*shift/down(2))
    upper /= down(3*((1-a)**2 + a*a/2))
    assert 0 <= lower <= upper < F(4, 5)
    err = b*b / (2*(1-b)**2)

    def four_c(s):
        first = (down(1-s*s)+down(2)*s)/up(3)
        last = 3*(1-err)*(1-s*s)-err
        assert first > 0 and last > 0
        return down(1-err) * first * last

    return min(four_c(lower), four_c(upper)) - 5*side**3


def main():
    assert __debug__
    n = 64
    values = [cube(F(i, 8*n), F(i+1, 8*n)) for i in range(n)]
    print("intervals", len(values))
    print("lower margin times 1000000", min(values)*10**6//1)
    assert min(values) > 0
    print("PASS")


if __name__ == "__main__":
    main()
