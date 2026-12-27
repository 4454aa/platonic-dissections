"""Propagation of forced open balls for the exceptional unit translations."""
from itertools import product
from listing import I, S, classes, inverse


def samples(q, p, shift, limit):
    # y[j] is a placeholder. Coordinates away from the large one are n+1/8.
    for j in I:
        for h in product(range(limit + 1), repeat=3):
            if sum(h) > limit:
                continue
            y = (*h[:j], 0, *h[j:])
            options = []
            for i, pull in enumerate((*q, inverse(p))):
                r = i if i < 4 else shift
                if r != j and y[r] == 0:
                    continue
                x = [0]*4
                for k in I:
                    if k != j:
                        x[pull[k]] = y[k] - int(k == r)
                assert min(x) >= 0 and sum(x) <= limit
                options.append((pull[j], tuple(x)))
            yield (j, y), options


def propagate(rows):
    on, off = set(), set()
    for depth in range(8):
        a, b = set(), set()
        for target, options in rows:
            free = [i for i in options if i not in on | off]
            used = sum(i in on for i in options)
            if used > 1 or used + len(free) == 0:
                return depth, target
            if used == 1:
                b.update(free)
            elif len(free) == 1:
                a.update(free)
        if depth < 7 and a & b:
            return depth + 1, 'opposite'
        on.update(a)
        off.update(b)
    raise AssertionError('No conflict')


def check():
    count = 0
    for iq, q in enumerate(classes()['one']):
        for p in S:
            if set(p[:2]) == {0, 1}:
                shift, limit = 2, 4
            elif set(p[:2]) == {2, 3}:
                shift, limit = q[2].index(3), 2
            else:
                continue
            rows = list(samples(q, p, shift, limit))
            assert len(rows) == (140 if limit == 4 else 40)
            depth, why = propagate(rows)
            print(iq, ''.join(map(str, p)), shift, len(rows), depth, why)
            count += 1
    assert count == 32
    print('PASS', count, 'unit translations')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    check()
