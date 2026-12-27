"""Independent checks for the bar construction.  Only the standard library is used.

Each local gadget is checked as a finite set of lattice sites. The large
polynomial upper bound is not expanded into a whole tetrahedral board.
"""
from collections import Counter
from itertools import permutations, product
import json
from math import comb
from pathlib import Path


def require(cond, message):
    if not cond:
        raise ValueError(message)


def apply(p, x):
    """Permutation p sends coordinate i to p[i]."""
    z = [None] * len(x)
    for i, j in enumerate(p):
        z[j] = x[i]
    return tuple(z)


def compose(p, q):
    return tuple(p[i] for i in q)


def even(p):
    return sum(b < a for i, a in enumerate(p) for b in p[i + 1:]) % 2 == 0


def check_tribones():
    """Recover the prototype, then check its images, independent of the search."""
    data = json.loads(Path(__file__).with_name("k3.json").read_text())
    require(set(data) == {"25", "26", "27"}, "wrong board sizes")
    group = list(permutations(range(4)))
    reps = {frozenset(p[:2]): p for p in group if even(p)}
    H = [p for p in group if set(p[:2]) == {0, 1}]
    require(len(reps) == 6 and len(H) == 4, "coset sizes")
    n = 27
    total = 0
    for name, rods in data.items():
        N = int(name) - 1
        s = n - N
        covered = set()
        prototype = []
        for record in rods:
            require(len(record) == 6 and all(type(i) is int for i in record),
                    "bad rod")
            *v, i, j = record
            require(0 <= i < 4 and 0 <= j < 4 and i != j, "bad direction")
            direction = tuple((d == i) - (d == j) for d in range(4))
            cells = [tuple(x + t * a for x, a in zip(v, direction))
                     for t in range(3)]
            for w in cells:
                require(min(w) >= 0 and sum(w) == N and w not in covered,
                        ("rod outside or repeated", w))
                covered.add(w)
            g = next(p for p in group if p[i] == 0 and p[j] == 1)
            for h in H:
                p = compose(h, g)
                b = min((apply(p, w) for w in cells), key=lambda v: v[0])
                prototype.append((b, p))
        require(len(covered) == comb(N + 3, 3), "not a full board")
        # bits at a fixed physical floor position encode all 24 fractional orders
        masks = {w: 0 for w in covered}
        bit = {p: 1 << i for i, p in enumerate(group)}
        for a in reps.values():
            require(even(a), "orientation")
            for j in range(3):
                for (x, y, z, w), p in prototype:
                    dest = apply(a, (x + j, y - j, z, w))
                    order = compose(a, p)
                    require(dest in masks and not masks[dest] & bit[order],
                            ("outside or repeated atom", dest, order))
                    masks[dest] |= bit[order]
        require(all(m == (1 << 24) - 1 for m in masks.values()), "missing atom")
        total += len(prototype)
        print(f"n=27, s={s}: {len(rods)} rods, {len(covered)} lattice points, "
              f"{24 * len(covered)} labeled cells")
    print(f"All {total} prototype atoms x 18 direct isometries checked")


def relations(k, eps, c):
    """Build two nonnegative multisets of residue lines in equation (2).

    Positive counts go on the right.  Negative counts on the left are
    necessarily horizontal x-lines. Opposite terms are not cancelled.
    A line is encoded as (base, direction) with base a point of (Z/k)^3.
    """
    ex, ey = (1, 0, 0), (0, 1, 0)
    R = Counter((x, y, t) for t in range(k)
                for x in range((t + 1) % k)
                for y in range((c + eps * t) % k))
    pos, neg = Counter(), Counter()
    for (x, y, t), count in R.items():
        pos[((0, y, t), ex)] += k * count
        pos[((x, 0, t), ey)] += k * count
        for j in range(k):
            neg[((0, j, t), ex)] += count
    # Terms A(X) A(Y) G after rewriting -A(X).
    for dx, dy, tx, ty, sign in ((0, 0, 0, 0, 1), (1, eps, 1, c, 1),
                                 (1, 0, 1, 0, -1), (0, eps, 0, c, -1)):
        direction = (dx, dy, 1)
        for y in range(k):
            b = (y + ty) % k
            for x in range(k):
                a = (x + tx) % k
                cx = k - 1 - x if sign > 0 else x
                pos[((a, b, 0), direction)] += cx * (k - 1 - y)
            if sign < 0:
                for t in range(k):
                    neg[((0, (b + dy * t) % k, t), ex)] += (k - 1) * (k - 1 - y)
    left = Counter({pt: mult * k**2 for pt, mult in R.items()})
    right = Counter()
    for lines, out in ((pos, right), (neg, left)):
        for (base, d), mult in lines.items():
            require(mult >= 0, "negative line")
            for t in range(k):
                out[tuple((x + t * a) % k for x, a in zip(base, d))] += mult
    require(+left == +right, ("incorrect signed decomposition", k, eps, c))
    f, a0 = sum(R.values()), k * (k - 1) // 2
    u, v = sum(neg.values()), sum(pos.values())
    require(u == k * f + 4 * a0**2 <= 2 * k**4 and
            v == 2 * k * f + 4 * a0**2 <= 3 * k**4, "bad count")
    return u, v


def bounds(k, u, v):
    M, W, H = k**3, 8 * k**6, 64 * k**6
    C, L, n = 66 * k**3, 1100 * k**9, 50000 * k**12
    m = k * v
    require(1 + u + m + 3 * k + 10 <= W // k, "board width")
    require(M + 1 <= W // k and 2*k + 12*k*m + 6*k*v <= H, "board height")
    require(C*M > M + H + k and L > (2*C + 3)*W + M, "slot timing")
    require(n % (2*M) == 0 and L % M == 0, "period")
    require(L + H + k < n // 2, "end time")
    require(n // 2 - M - H - 2 > max((L // M) * W, (2*C+2) * W), "fit")


def check_shift(k):
    """Check a horizontal move through k new layers, plus mirror/axis symmetry."""
    for q in range(k, 5*k, k):
        cells = set(product(range(q + 1), range(1, k + 1)))
        cells.add((0, 0))
        for z in range(k):
            cells.remove((0, z))
        for z in range(1, k + 1):
            start = int(z < k)
            for p in range(start, start + q, k):
                for i in range(k):
                    cells.remove((p + i, z))
        require(cells == {(q, k)}, "shift")


def check_sink(k, dx, dy, x0, y0):
    """Tilted sink in local coordinates. The k incoming ports have distinct phases.

    Each incoming active column has x-interval [p_i,p_i+k). Its part through
    layer i was already handled by vertical transport, except for the point
    (p_i, y_i, i). All other points in the strip must be filled here.
    """
    p = [k * (4 + 3*i) + (x0 + i * dx) % k for i in range(k)]
    width = p[-1] + k
    for i in range(k):
        x, y = x0 + i * dx, y0 + i * dy
        # Exactly the planar region at height i yet to be tiled.
        reserved = {u for j in range(i, k) for u in range(p[j], p[j] + k)}
        open_cells = {(u, v) for u in range(width) if u not in reserved
                      for v in range(k)}
        open_cells.add((p[i], y))
        for u in range(width):
            if u < x or (u >= p[i] and u not in reserved):
                for v in range(k):
                    open_cells.remove((u, v))
        for v in range(k):
            for u in range(x + (v == y), p[i] + (v == y), k):
                for j in range(k):
                    open_cells.remove((u+j, v))
        require(open_cells == {(x, y)}, ("slope", k, dx, dy, x, y))
        # The remaining point belongs to one actual bar with direction
        # (dx,dy,1), using the successively checked layers i=0,...,k-1.


def main():
    check_tribones()
    tests = 0
    for k in range(2, 13):
        for eps, c in ((-1, 0), (-1, -1), (-1, -2), (1, 0), (1, 1), (1, 2)):
            bounds(k, *relations(k, eps, c))
        check_shift(k)
        # For k <= 7 check every non-horizontal line type in both coordinate
        # conventions, ignoring common translations in the vertical direction.
        if k <= 7:
            for dx, dy in product((0, 1), (-1, 0, 1)):
                ys = [k - 1] if dy < 0 else [0] if dy else range(k)
                for x0, y0 in product(range(k), ys):
                    check_sink(k, dx, dy, x0, y0)
                    tests += 1
    print(f"Residue identities, shifts and bounds for k=2..12, {tests} sink tests passed")


if __name__ == "__main__":
    main()
