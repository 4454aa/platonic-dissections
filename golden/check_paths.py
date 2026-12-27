"""Check the finite three-vertex path templates in paths.md. Standard library."""
from functools import cache
from itertools import combinations, product
from collections import Counter
from verify import Z, zero, one, p, q, plus, sub, cyc, dot, cross, O, I, D, roots, axes


counts = Counter()
r5 = p + p - one


def floor_ratio(x, y):
    """Exact floor(x/y) in Z[phi] with y>0."""
    low, high = -1, 1
    while (x - Z(low)*y).sign() < 0:
        low *= 2
    while (x - Z(high)*y).sign() >= 0:
        high *= 2
    while high - low > 1:
        a = (low + high)//2
        if (x - Z(a)*y).sign() >= 0:
            low = a
        else:
            high = a
    return low


def remainder(x, y):
    return x - Z(floor_ratio(x, y))*y


def tiles(cells):
    """Find and check a partition into simple two-edge paths."""
    lookup = {c: i for i, c in enumerate(cells)}
    assert len(lookup) == len(cells)
    assert len(cells) % 3 == 0
    choices = [[] for _ in cells]
    witnesses = {}
    for j, c in enumerate(cells):
        nb = []
        for i in range(len(c)):
            for s in (-1, 1):
                y = c[:i] + (c[i] + s,) + c[i+1:]
                if y in lookup:
                    nb.append(lookup[y])
        for a, b in combinations(nb, 2):
            mask = (1 << a) | (1 << j) | (1 << b)
            witnesses[mask] = (a, j, b)
            for k in (a, j, b):
                choices[k].append(mask)
    chosen = []

    @cache
    def solve(x):
        if not x:
            return True
        k = (x & -x).bit_length() - 1
        for m in choices[k]:
            if x & m == m and solve(x ^ m):
                chosen.append(m)
                return True
        return False

    ok = solve((1 << len(cells)) - 1)
    solve.cache_clear()
    if ok:
        used = []
        for m in chosen:
            a, j, b = witnesses[m]
            used.extend([a, j, b])
            for i in (a, b):
                assert sum(abs(u-v) for u,v in zip(cells[i], cells[j])) == 1
        assert sorted(used) == list(range(len(cells)))
    return ok


def interval(row, start, size):
    return [(row, i) for i in range(start, start + size)]


def strip(label, ordered, lengths, incoming, starts):
    """Rows have indices 0..r-1. All marked offsets are relative to row starts."""
    counts[label] += 1
    assert len(set(incoming)) == len(incoming)
    assert all(0 <= j < len(lengths) and 0 <= i < lengths[j] for j,i in incoming)
    k = (sum(lengths)-len(incoming)) % 3
    for a in starts:
        leave = interval(0, a, k)
        if a+k > lengths[0] or set(leave).intersection(incoming):
            continue
        holes = set(incoming + leave)
        domain = [(j, i + ordered*j) for i in range(max(lengths))
                  for j, n in enumerate(lengths) if i < n and (j, i) not in holes]
        if tiles(domain):
            return
    raise AssertionError((label, lengths, incoming, starts))


def slices(n, b5):
    """All positive row lengths n + floor(f - b*j), 0<=f<1 and b=b5/5."""
    assert (b5 - Z(5)).sign() > 0
    cuts = {remainder(Z(j)*b5, Z(5)) for j in range(n+1)}
    return {tuple(k for k in (n+floor_ratio(f-Z(j)*b5, Z(5)) for j in range(n+1)) if k > 0)
            for f in cuts}


def check_strips(ordered, slopes):
    group = "O" if ordered else "R"
    width, threshold, busrows = (7, 17, 4) if ordered else (4, 16, 3)
    begin = 7 if ordered else 5
    ymax = 10
    ys = range(3) if ordered else [0]
    xs = [3] if ordered else range(4)
    for b5 in slopes:
        # Test the whole small slice before the general strip decomposition applies.
        for n in range(9, threshold):
            for ns in slices(n, b5):
                for h in range(3):
                    for a in ([3] if ordered else range(5)):
                        strip(group + ' small', ordered, ns, interval(ordered, a, h), xs)
        # The tip in the high-j direction is cut after the first or second
        # row reaching length 'begin'. The longest tip row has length <= 10.
        for n in range(begin, ymax+1):
            for ns in slices(n, b5):
                if len(ns) < 3 or ns[2] < begin:
                    strip(group + ' row tip', ordered, ns, [], ys)
        for ns in slices(threshold, b5):
            assert ns[busrows+1] >= begin
            assert ns[busrows-1] >= 8
    # Any pair of ordinary rows, with arbitrary lengths >= width.
    for h in range(3):
        for a in ([1, 2, 3] if ordered else [0]):
            if h == 0 and a != ordered:
                continue
            received = interval(1, a, h)
            for ns in product(range(width, width+3), repeat=2):
                strip(group + ' pair', ordered, ns, received, ys)
            # An optional hole left by a path between two different lattice classes.
            for j, size, z in product(range(2), (1,2), range(8,17)):
                for ns in product(range(22, 25), repeat=2):
                    strip(group + ' punctured pair', ordered, ns,
                          received+interval(j, z, size), ys)
            # Final 3 or 4 rows combine one signal from each direction.
            for size in range(3):
                for z in ([3] if ordered else range(5)):
                    if not size and z != (3 if ordered else 0):
                        continue
                    for ns in product(range(8, 11), repeat=busrows):
                        strip(group + ' terminal', ordered, ns,
                              interval(busrows-1, a, h)+interval(ordered, z, size), xs)


def root_caps(alpha, beta, gamma):
    # a=0 is the last nonempty slice. Increase a towards the interior.
    # The cap stops before the first slice of length at least 9.
    ss = {remainder(-Z(a)*gamma, one) for a in range(-1,10)}
    ts = {remainder(Z(j)*beta-Z(a)*alpha, one) for a in range(-1,10) for j in range(10)}
    ut = {tuple(floor_ratio(s + Z(a)*gamma, one) for a in range(-1,10)) for s in ss}
    lt = {tuple(tuple(floor_ratio(t+Z(a)*alpha-Z(j)*beta, one)
                      for j in range(10)) for a in range(-1,10)) for t in ts}
    caps = set()
    for u, l, r in product(ut, lt, range(1,5)):
        if r + u[0] + l[0][0] > 0:
            continue
        cap = []
        for k in range(1,11):
            ns = tuple(z for z in (r + u[k] + t for t in l[k]) if z > 0)
            if ns[0] >= 9:
                break
            cap.append((u[k], ns))
        assert ns[0] >= 9
        caps.add(tuple(cap))
    for cap in caps:
        cells = [(a,j,u-z) for a,(u,ns) in enumerate(cap)
                 for j,n in enumerate(ns) for z in range(n)]
        k = len(cells) % 3
        u, ns = cap[-1]
        assert ns[0] >= 5
        for start in range(4):
            leave = {(len(cap)-1,0,u-z) for z in range(start, start+k)}
            if tiles([c for c in cells if c not in leave]):
                break
        else:
            raise AssertionError(cap)
    counts["R initial cap"] += len(caps)


def ordered_caps(lam):
    B = lam + Z(2)
    cuts = {remainder(lam*Z(i)+Z(j), B) for i in range(9) for j in range(i+1)}
    caps = set()
    for t in cuts:
        cap = []
        for k in range(10):
            lim = t+B*Z(k)
            ns = tuple(z for z in (1+floor_ratio(lim-Z(j), lam)-j for j in range(9)) if z>0)
            if ns[0] >= 9:
                break
            cap.append(ns)
        assert ns[0] >= 9
        caps.add(tuple(cap))
    for cap in caps:
        cells = [(k,j-k,i-k) for k,ns in enumerate(cap)
                 for j,n in enumerate(ns) for i in range(j,n+j)]
        k = len(cells) % 3
        a = len(cap)-1
        assert cap[-1][0] >= 5
        leave = {(a,-a,i-a) for i in range(3,3+k)}
        assert tiles([c for c in cells if c not in leave])
    counts["O initial cap"] += len(caps)


def check_steps():
    for dirs in [roots | axes, I]:
        deltas = {sub(s,t) for s,t in product(dirs, repeat=2)}
        for c in [one, p]:
            assert all(cyc((c+c,zero,zero),i) in deltas for i in range(3))
    for ico in (False, True):
        # Use physical x,y,z with y,z interchanged for I.
        S = {(x,z,y) if ico else (x,y,z) for x,y,z in I}
        u = (zero,one,p) if ico else (one,zero,p)
        t = (zero,-one,p) if ico else (-one,zero,p)
        w = (p,zero,one) if ico else (zero,p,one)
        assert {u,t,w} <= S
        det = dot(u,cross(t,w))
        assert det.sign() != 0
        for v in S:
            a,b,c = [dot(v,cross(x,y)) for x,y in [(t,w),(w,u),(u,t)]]
            for r, limit in [(c,1),(b-c,3),(a-b,4)]:
                assert (Z(limit*limit)*det*det-r*r).sign() >= 0


def main():
    if not __debug__:
        raise SystemExit("Run without -O, all assertions are required.")
    check_steps()
    root_caps(p,p+one,q)
    root_caps(p+one,p,one-q)
    ordered_caps(one)
    ordered_caps(r5)
    check_strips(0, [Z(5)*p, Z(5)*(p+one)])
    check_strips(1, [Z(10), Z(5)+r5])
    for k,v in sorted(counts.items()):
        print(f"{k}: {v}")
    print(f"All {sum(counts.values())} path checks passed.")


if __name__ == "__main__":
    main()
