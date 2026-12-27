"""Small group and cone checks for the two-position restriction. Standard Python."""
from itertools import combinations, permutations, product


I = (1, 2, 3)
G = [tuple(i*s for i, s in zip(p, signs))
     for p in permutations(I) for signs in product((1, -1), repeat=3)]
# v = r*(1,0,0) + s*(1,1,0) + t*(2,1,1), with r,s,t nonnegative.
RAYS = ((1, 0, 0), (1, 1, 0), (2, 1, 1))


def mul(g, h):
    return tuple(g[j-1] if j > 0 else -g[-1-j] for j in h)


def inverse_image(h, v):
    return tuple(v[j-1] if j > 0 else -v[-1-j] for j in h)


def cone_form(h, v, i, j):
    a, b, c = v
    x, y, z = inverse_image(h, v)
    return -a-x + i*(b-y) + j*(c-z)


def allowed(h, rays):
    # For coefficients strictly positive on exactly these rays, decide the
    # four cone inequalities for the full relatively open parameter face.
    rows = [[cone_form(h, v, i, j) for v in rays]
            for i, j in product((1, -1), repeat=2)]
    if all(max(q) <= 0 for q in rows):
        return True
    if any(min(q) >= 0 and max(q) > 0 for q in rows):
        return False
    raise ValueError("ambiguous cell", h, rays)


def splits():
    for k in range(5, 97, 2):
        pairs = []
        for a in range((k+1)//2, min(k, 49)):
            b = k-a
            if b > 48:
                continue
            gaps = [x-(48-a*x)//b for x in range(48//a + 1) if (48-a*x) % b == 0]
            if gaps and min(gaps) < 0 < max(gaps):
                pairs.append((a, b))
        if pairs:
            print(k, pairs)


def covers(B, pool):
    # Is there a Y in the pool containing h0, with B Y = G disjoint?
    h0 = (-1, 2, 3)
    blocks = {h: frozenset(mul(b, h) for b in B) for h in pool}
    options = {g: [s for s in blocks.values() if g in s] for g in G}

    def rec(rest):
        if not rest:
            return True
        return any(rec(rest-s) for s in options[min(rest)] if s <= rest)

    return rec(frozenset(G) - blocks[h0])


def main():
    splits()
    pools = []
    for bits in product((0, 1), repeat=3):
        if not any(bits):
            continue
        rays = [v for v, bit in zip(RAYS, bits) if bit]
        pool = [h for h in G if allowed(h, rays)]
        v = tuple(map(sum, zip(*rays)))
        K = [h for h in G if inverse_image(h, v) == v]
        size = len({inverse_image(h, v) for h in pool})
        print("rays", bits, "stabilizer", len(K), "labels", len(pool), "directions", size)
        if size >= 16:
            pools.append(pool)
    if pools[0] != pools[1]:
        raise ValueError("generic cone pools differ")
    pairs = [(u, v) for u, v in combinations(G[1:], 2) if covers((I, u, v), pools[0])]
    print("possible normalized triples for 51", [(I, u, v) for u, v in pairs])


if __name__ == "__main__":
    main()
