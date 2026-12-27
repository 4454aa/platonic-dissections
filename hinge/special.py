"""Orthant samples for the two exceptional orderings in local.md."""
from itertools import product

ID = (0, 1, 2, 3)
TABLE = (
    (1, 2, 1, 0),
    (0, 1, 2, 1),
    (1, 0, 1, 2),
    (0, -1, -2, -1),
)


def samples(p):
    """A sample uses the high-coordinate index followed by four integer slots.
    Slot of the high coordinate is a dummy zero. All low coordinates are
    (integer slot)/2 + 1/4. Potential preimages with a negative slot, or
    whose fifth image has a negative low slot, are absent on a ball.
    """
    perm = [(1, 0, 3, 2)] + [tuple((i+r) % 4 for i in ID) for r in (1, 2, 3)] + [p]
    for k in ID:
        for small in product(range(5), repeat=3):
            if sum(small) > 4:
                continue
            y = (*small[:k], 0, *small[k:])
            candidates = []
            for a, s in enumerate(perm):
                j = s.index(k)
                delta = [TABLE[i][k] if a == 4 else 2*(i == a) for i in ID]
                x = tuple(0 if t == j else y[s[t]]-delta[s[t]] for t in ID)
                assert max(map(abs, x)) <= 6
                if min(x) < 0:
                    continue
                if any(x[t]+TABLE[p[t]][p[j]] < 0 for t in ID if t != j):
                    continue
                candidates.append((j, x))
            yield (k, y), candidates


def check(p):
    rows = list(samples(p))
    assert len(rows) == 140
    on, off = set(), set()
    for depth in range(5):
        new_on, new_off = set(), set()
        for target, variables in rows:
            ones = [x for x in variables if x in on]
            free = [x for x in variables if x not in on | off]
            if len(ones) > 1 or not (ones or free):
                print('order', p, 'depth', depth, 'conflict at', target)
                return
            if ones:
                new_off.update(free)
            elif len(free) == 1:
                new_on.update(free)
        if depth < 4 and new_on & new_off:
            print('order', p, 'depth', depth+1, 'opposite requirements')
            return
        on.update(new_on)
        off.update(new_off)
    raise AssertionError("conflict missing")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    for order in [(0, 3, 1, 2), (3, 0, 1, 2), (0, 3, 2, 1), (3, 0, 2, 1)]:
        check(order)
    print('PASS special')
