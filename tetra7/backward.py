"""Inverse, coordinate-based check of the three T7 tables, independent of check.py.

Build the target flags from the face lattice, never from the seed. Pull each
flag back through all seven motions. One flag in the domain is selected per
band. Use physical edge endpoints to join bands of the resulting prototype.
"""
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path

D = range(4)
PERMS = list(permutations(D))
H = PERMS[0], (1, 2, 0, 3), (2, 0, 1, 3)
K = PERMS[0], (1, 0, 3, 2), (2, 3, 1, 0), (3, 2, 0, 1)
RHO = PERMS[0], (0, 1, 3, 2), (0, 2, 3, 1)


def parts(total):
    for a in range(total + 1):
        for b in range(total - a + 1):
            for c in range(total - a - b + 1):
                yield a, b, c, total - a - b - c


def flags(s):
    # The cells are hypersimplices. Triangular facets lie on x_i = 0 or 1.
    corners = [v for v in product((0, 1), repeat=4) if sum(v) == s]

    def center(vv):
        return tuple(12 * sum(xs) // len(vv) for xs in zip(*vv))

    for i, bit in product(D, (0, 1)):
        face = [v for v in corners if v[i] == bit]
        if len(face) != 3:
            continue
        for edge in combinations(face, 2):
            for v in edge:
                flag = (center([v]), center(edge), center(face), center(corners))
                # Read the order at the interior point given by the centroid.
                key = tuple(map(sum, zip(*flag)))
                assert len(set(key)) == 4
                yield tuple(sorted(D, key=key.__getitem__)), flag


def bit_index(p, order, rho):
    # Undo left action by p, then right action by rho. Rotate until 0 is first.
    q = [p.index(order[rho.index(i)]) for i in D]
    i = q.index(0)
    bit = PERMS.index(tuple(q[i:] + q[:i]))
    assert bit < 6
    return bit


def check(blob):
    lines = blob.splitlines()
    assert len(lines) == 3
    masks = {}
    for s, line in enumerate(lines, 1):
        data = bytes.fromhex(line)
        assert max(data) < 64
        masks.update(zip(parts(13 - s), data, strict=True))
    # Destination translations in grid units. Only the flag vertices are scaled by 12.
    moves = [(p, (0, 0, 0, 0)) for p in H]
    for p in K:
        t = tuple(int(i == 3) - int(i == p[0]) for i in D)
        moves.append((p, t))
    assert len(set(moves)) == 7
    table = {(p, order, j): 1 << bit_index(p, order, rho)
             for p in H + K for order in PERMS for j, rho in enumerate(RHO)}

    bands = set()
    counts = Counter()
    for s in (1, 2, 3):
        local = list(flags(s))
        assert len(local) == (48 if s == 2 else 24)
        for cell in parts(14 - s):
            candidates = []
            for pos, (p, t) in enumerate(moves):
                source = tuple(cell[p[i]] - t[p[i]] for i in D)
                mask = masks.get((source[0] - 1, *source[1:]), 0)
                if mask:
                    candidates.append((pos, p, source, mask))
            for order, vertices in local:
                for j in range(3):
                    winners = [(pos, p, src) for pos, p, src, mask in candidates
                               if mask & table[p, order, j]]
                    assert len(winners) == 1, (s, cell, order, j, winners)
                    pos, p, src = winners[0]
                    counts[j, pos] += 1
                    # Recover the actual prototype only once, via the identity.
                    if pos == 0:
                        vv = tuple(tuple(12 * src[i] + v[i] for i in D)
                                   for v in vertices)
                        bands.add((j, vv))
    assert len(counts) == 21 and set(counts.values()) == {6288}
    assert len(bands) == 18864

    # Two bands are joined along any full cross-edge they have in common.
    owners = {}
    parent = list(range(len(bands)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for k, (_, vv) in enumerate(bands):
        for a, b in product((0, 2), (1, 3)):
            edge = tuple(sorted((vv[a], vv[b])))
            parent[root(k)] = root(owners.setdefault(edge, k))
    assert len({root(k) for k in range(len(bands))}) == 1
    print(f"PASS {sum(counts.values())} target flag/band pairs, "
          f"{len(bands)} prototype bands, one cross-edge component")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    check(Path(__file__).with_name("t7.hex").read_text(encoding="ascii"))
