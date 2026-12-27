"""Exact local checks for connected_odd.md and the paired seeds in arms.md.

Run with python3 -B unbounded/check_connected.py. No packages are required.
These tests do not construct the very large complete layered tiling.
"""
from collections import Counter, defaultdict
from itertools import product

from check_even import G, H, V, Z, act, add, compose, neg, require


S13 = (2, 1, 0, 3)
S24 = (0, 3, 2, 1)


def arm(endpoint, step, a):
    p = add(endpoint, step, -a)
    return [(p, step), (add(p, step), step), (add(endpoint, step, -1), neg(step))]


def labels(seeds, r):
    """Evaluate the physical image of each seed and undo the order label."""
    labels = defaultdict(Counter)
    moves = [(g, j*3) for g in H for j in range(r+1)]
    moves += [(g, j*3+1) for g in G if g not in H for j in range(r)]
    require(len(moves) == 4*(2*r+1), "number of actions")
    for p, step in seeds:
        alpha, = (g for g in G if act(g, step) == V[0])
        prototype = act(alpha, p)
        for h, j in moves:
            dest = act(h, add(prototype, V[0], j))
            label = compose(h, alpha)
            canonical = tuple(dest[i] for i in label)
            labels[canonical][label] += 1
    return labels


def full(seeds, r, expected):
    outputs = labels(seeds, r)
    require(set(outputs) == expected, "wrong cells")
    require(all(hist == Counter(G) for hist in outputs.values()), "wrong labels")


def elbows(r):
    a = 3*r+1
    for v, w in product(V, repeat=2):
        seeds = arm(Z, v, a) + arm(Z, neg(w), a)
        target = {add(Z, v, -j) for j in range(a+1)}
        target.update(add(Z, w, j) for j in range(a+1))
        full(seeds, r, target)
        if v == w:
            first = add(Z, v, -a)
            last = add(Z, v, a)
            for j in (0, 1, a+1):
                require((add(first, v, j), v) in seeds, "positive start")
                require((add(last, v, -j), neg(v)) in seeds, "negative start")


def pair(r, swap, t):
    """Complete the two prescribed seeds with a third, independent axis."""
    a = 3*r+1
    v, w = V[0], act(swap, V[0])
    h = next(d for d in V if d != v and d != neg(w))
    u = add(Z, v, -t)
    seeds = [(u, v), (act(swap, u), w)]
    initial = labels(seeds, r)
    target = set(initial)
    for p, hist in initial.items():
        if hist == Counter(G):
            require(p == Z, "noncentral intersection")
            continue
        require(hist == Counter(H) or hist == Counter(G[4:]), "not one half")
        step = neg(h) if hist == Counter(H) else h
        seeds.extend(arm(p, step, a))
        target.update(add(p, step, -j) for j in range(1, a+1))
    full(seeds, r, target)


def two_bars(r):
    """Check all seed offsets, both mirror types and both rod orderings."""
    a = 3*r+1
    k = 2*a+1
    edge_cases = (0, 1, k-1, k, k+1)
    total = 0
    for swap, delta, larger, h, w, small in product(
            (S13, S24), (0, 1, a+1), (0, 1), edge_cases, edge_cases, edge_cases):
        perm = (0, 1, 2, 3) if swap == S13 else (1, 0, 3, 2)
        L = small + 20*k
        i, j = (L, small) if larger else (small, L)
        raw = [(i+b, h+2*a-b, j, w) for b in range(k)]
        rod = {act(perm, p) for p in raw}
        other = {act(swap, p) for p in rod}
        require(rod.isdisjoint(other), "rods overlap")
        b = act(perm, raw[delta if swap == S13 else 2*a-delta])
        require({add(b, V[0], i-delta) for i in range(k)} == rod, "wrong offset")
        intended = [set(), set()]
        for p in rod | other:
            c1, c2, c3, c4 = (p[t] for t in perm)
            N = sum(p)
            x, y, z = c1, c4, c1+c2
            X, Y, Z2 = c3, c2, c3+c4
            require((X, Y, Z2) == (N-z-y, z-x, N-z), "seam coordinates")
            if z < small+h+10*k:
                intended[0].add((x, y, z))
            else:
                intended[1].add((X, Y, Z2))
        if larger:
            require(intended[0] == {(small, w, small+h+t) for t in range(k)},
                    "bottom vertical rod")
            require(intended[1] == {(small, h+t, small+w) for t in range(k)},
                    "top horizontal rod")
        else:
            require(intended[0] == {(small+t, w, small+h+2*a) for t in range(k)},
                    "bottom horizontal rod")
            require(intended[1] == {(small+t, h+2*a-t, small+w+t) for t in range(k)},
                    "top oblique rod")
            high_y = (h+k-1)//k*k+k-1
            high_z = small+w+2*(k-1)
            require(N-high_y-high_z >= L-3*k, "box extension")
        total += 1
    return total


def oblique_box(r):
    """Enumerate the entire local c2,c3,c4 box, including the rounded sides."""
    k = 6*r+3
    for h in (0, 1, k-1):
        rows = range((h//k)*k, ((h+k-1)//k+1)*k)
        sites = set(product(rows, range(k), range(k)))
        for c4 in range(k):
            for j in range(k):
                sites.remove((h+k-1-j, j, c4))
        for c2, c3 in product(rows, range(k)):
            if c2+c3 != h+k-1:
                for c4 in range(k):
                    sites.remove((c2, c3, c4))
        require(not sites, "box gap")


def main():
    pairs = rods = 0
    for r in range(1, 7):
        elbows(r)
        for swap in (S13, S24):
            for t in range(-2, 3*r+4):
                pair(r, swap, t)
                pairs += 1
        rods += two_bars(r)
        oblique_box(r)
    print(f"Passed 96 elbow assemblies, {pairs} paired-seed gadgets, "
          f"{rods} two-rod placements.")


if __name__ == "__main__":
    main()
