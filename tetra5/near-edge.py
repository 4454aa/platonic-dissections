"""Finite propagation near an edge translation. See near-edge.md.
All radii and offsets other than the lattice indices use thousandths.
The value -1 marks the distinguished (non-low) coordinate.
"""
from itertools import permutations
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions are required.")

I = tuple(range(4))
H = [p for p in permutations(I) if not p[0]]


def grid(P, p, n, r, t, depth):
    b = (-1, 1, 0, 0)

    def inside(y, d):
        assert min(y) == -1 and y.count(-1) == 1
        return (t > d*r and
                (sum(y)+1)*1000 + 3*t + d*r < 5000 - 8*r)

    def preimage(y):
        k = y.index(-1)
        z = tuple(-1 if j == k else y[j]-b[j] for j in I)
        if z.count(-1) > 1:
            return None  # The first low coordinate shifted below zero.
        return tuple(z[i] for i in p)

    rows = []
    for i in I:
        for a in range(n+1):
            for l in range(n+1-a):
                for c in range(n+1-a-l):
                    v = [a, l, c]
                    v.insert(i, -1)
                    y = tuple(v)
                    row = tuple(tuple(y[k] for k in h) for h in P) + (preimage(y),)
                    for d in range(depth+1):
                        if inside(y, d):
                            rows.append((d, row))

    # state[x] = (indicator of Q, greatest radius already justified)
    state = {}

    def known(x, d):
        if x is None:
            return 0 if d*r+t < 1000 else None
        if x[0] == 0 and d*r+t < 1000-r:
            return 0
        z = state.get(x)
        return z[0] if z is not None and z[1] >= d else None

    for step in range(100):
        progress = False
        for d, row in rows:
            values = [known(x, d+(j == 4)) for j, x in enumerate(row)]
            ones = values.count(1)
            unknown = values.count(None)
            if ones >= 2 or ones + unknown == 0:
                return step
            if ones == 0 and unknown > 1:
                continue
            for j, x in enumerate(row):
                if values[j] is not None:
                    continue
                u = d - (j == 4)
                if x is None or u < 0 or not inside(x, u):
                    continue
                if known(x, 0) == ones:
                    return step
                if x in state and state[x][1] >= u:
                    continue
                state[x] = 1-ones, u
                progress = True
        if not progress:
            break
    return None


def main():
    counts = Counter()
    for a in ('1203', '1230', '1302', '1320'):
        for c in ('3102', '3120'):
            P = [I, tuple(map(int, a)), (2, 1, 3, 0), tuple(map(int, c))]
            for p in H:
                if c == '3102' and p[1] == 1:
                    counts['thin'] += 1
                    continue
                n = grid(P, p, 1, 120, 500, 3)
                if n is not None:
                    counts['short'] += 1
                    continue
                n = grid(P, p, 4, 30, 241, 8)
                assert n is not None
                print('long', a, c, ''.join(map(str, p)), n)
                counts['long'] += 1
    print('thin', counts['thin'], 'short', counts['short'], 'long', counts['long'])
    assert counts == {'thin': 8, 'short': 36, 'long': 4}
    print("PASS")


if __name__ == '__main__':
    main()
