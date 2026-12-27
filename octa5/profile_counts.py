"""Arithmetic of inverse center counts. Exact integer tests, standard library."""
from itertools import combinations, combinations_with_replacement


ORDERS = (12, 24, 48, 60, 120)
FOUR = {12: set(), 24: set(), 48: {47}, 60: {59},
        120: {97, 107, 109, 111, 113, 117, 119}}


def require(condition, *info):
    if not condition:
        raise ArithmeticError(info)


def pair(f, a, b):
    """Can a X + b Y = f have E(X) = E(Y)?"""
    gaps = [x - (f-a*x)//b for x in range(f//a+1) if (f-a*x) % b == 0]
    return bool(gaps) and min(gaps) <= 0 <= max(gaps)


def cross(p, q):
    return p[0]*q[1] - p[1]*q[0]


def triple(f, a, b, c):
    """Convex hull test after projecting onto the first two coordinates."""
    k = a+b+c
    points = [(x*k-f, y*k-f) for x in range(f//a+1)
              for y in range((f-a*x)//b+1) if (f-a*x-b*y) % c == 0]
    if (0, 0) in points:
        return True
    for p, q in combinations(points, 2):
        if cross(p, q) == 0 and p[0]*q[0] + p[1]*q[1] < 0:
            return True
    for p, q, r in combinations(points, 3):
        signs = (cross(p, q), cross(q, r), cross(r, p))
        if min(signs) > 0 or max(signs) < 0:
            return True
    return False


def costs(f):
    odds = set(range(1, f, 2))
    coins = [i for i in range(1, f) if f % i == 0]
    sums = {n: odds & {sum(t) for t in combinations_with_replacement(coins, n)}
            for n in range(1, 5)}
    if f == 48:
        sums[2].add(21)
        sums[3].update(odds & {21 + t for t in coins})
        sums[4].update(odds & {21 + t + u for t in coins for u in coins})
    require(set.union(*sums.values()) == odds, f, sums)
    return {r: min(n for n in sums if r in sums[n]) for r in sorted(odds)}


def check(f):
    cost = costs(f)
    half = f//2
    for a in range(1, half+1):
        for b in range(1, a+1):
            if (a+b) % 2 and pair(f, a, b):
                require(cost[a+b] <= 2, f, a, b)
            for c in range(1, b+1):
                k = a+b+c
                if k % 2 and k > f and triple(f, a, b, c):
                    require(cost[k-f] <= 2, f, a, b, c)
    missing = {r for r in cost if cost[r] == 4}
    require(missing == FOUR[f], f, missing)
    for r in missing:
        require(4*r > 3*f, f, r)
        for a in range(1, half+1):
            for b in range(1, a+1):
                c = r-a-b
                if 1 <= c <= b:
                    require(not triple(f, a, b, c), f, a, b, c)
    for n in range(1, 5):
        print(f, n, [r for r in cost if cost[r] == n])


if __name__ == "__main__":
    require(pair(48, 12, 9))
    for order in ORDERS:
        check(order)
