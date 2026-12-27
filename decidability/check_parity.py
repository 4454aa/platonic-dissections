"""Exhaust the two finite F_2[S_3] tests of finite-quotient.md.

A group algebra element is the mask of its odd coefficients, with permutations
acting on column vectors. The two rank tests use independent representations.
Python 3.10+, standard library only.
"""
from itertools import permutations, product

PERMS = tuple(permutations(range(3)))
MASKS = range(1 << len(PERMS))


def selected(mask):
    return [p for i, p in enumerate(PERMS) if (mask >> i) & 1]


def rank(columns):
    """Gaussian elimination on bit columns over the field with two elements."""
    pivots = {}
    for x in columns:
        while x:
            b = x.bit_length() - 1
            if b not in pivots:
                pivots[b] = x
                break
            x ^= pivots[b]
    return len(pivots)


def regular(mask):
    # Basis vector [q] goes to sum_p [p q]. Products here are distinct.
    return tuple(sum(1 << PERMS.index(tuple(p[q[i]] for i in range(3)))
                     for p in selected(mask)) for q in PERMS)


def natural(mask):
    out = [0, 0, 0]
    for p in selected(mask):
        for i in range(3):
            out[i] ^= 1 << p[i]
    return tuple(out)


def transpose(columns):
    return tuple(sum(((columns[i] >> j) & 1) << i for i in range(3))
                 for j in range(3))


def left_kernel(columns):
    return {v for v in range(1, 8)
            if all((v & c).bit_count() % 2 == 0 for c in columns)}


def main():
    if not __debug__:
        raise SystemExit("Run without -O.")
    reg = {m: regular(m) for m in MASKS}
    nat = {m: natural(m) for m in MASKS}
    assert [m for m in MASKS if not any(nat[m])] == [0, 63]
    assert len(set(nat.values())) == 32
    assert all(c == 63 for c in reg[63]) and len(PERMS) % 2 == 0
    odd_singular = 0
    for m in MASKS:
        p = nat[m]
        assert (rank(reg[m]) == 6) == (rank(p) == 3)
        if m.bit_count() % 2:
            failure = rank(p) < 3
            odd_singular += failure
            assert failure == (7 in p) == (7 in transpose(p))
    pairs = common = special = 0
    for m, n in product(MASKS, repeat=2):
        pairs += 1
        common_vectors = left_kernel(nat[m] + nat[n])
        deficient = rank(reg[m] + reg[n]) < 6
        assert deficient == bool(common_vectors)
        assert deficient == (rank(nat[m] + nat[n]) < 3)
        common += deficient
        # If S = {1, t} and t exchanges two coordinates, the only possible
        # nonzero common annihilator for an odd sum is e_i + e_j.
        if m.bit_count() % 2 and n.bit_count() == 2 and n & 1:
            t = selected(n)[1]
            moved = [i for i in range(3) if i != t[i]]
            if len(moved) == 2:
                i, j = moved
                r = transpose(nat[m])
                assert deficient == (r[i] == r[j])
                if deficient:
                    assert common_vectors == {(1 << i) | (1 << j)}
                special += 1
    assert pairs == 4096 and special == 96
    print("F2[S3]: 64 sums, 32 odd,", odd_singular, "odd singular")
    print("pairs", pairs, "with common left kernel", common,
          "odd sum / transposition cases", special)


if __name__ == "__main__":
    main()
