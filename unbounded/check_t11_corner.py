"""Exact checks for the equal positive shifts in t11_reduction.md."""

from itertools import combinations, permutations, product


def motions(mate):
    # Labels are (site, slot); slots 0..2 at A sites and 3..10 at B sites.
    pair = [mate, 0, 0, 0]
    a, b = sorted({1, 2, 3} - {mate})
    pair[a], pair[b] = b, a
    for g in permutations(range(4)):
        delta = tuple(-3 if i == 0 else 1 for i in g[1:])
        parity = sum(i > j for i, j in combinations(g, 2)) % 2
        left = g.index(pair[g[0]]) - 1
        right = 3 + g.index(1) * 2 + parity
        yield delta, left, right


def add(x, d, sign=1):
    return tuple(i + sign * j for i, j in zip(x, d))


def graph(n, mate):
    edges = list(motions(mate))
    pts = {(0, 1, 1)}
    for _ in range(4):
        pts |= {
            y
            for x in pts
            for d in set(v for v, _, _ in edges)
            for sign in (-1, 1)
            if min(y := add(x, d, sign)) >= 0
        }
    pts = sorted(x for x in pts if sum(x) <= n)
    adj = {(x, i): [] for x in pts for i in range(11)}
    for x in pts:
        for d, a, b in edges:
            y, z = add(x, d), add(x, d, -1)
            if min(y) >= 0 and sum(y) <= n:
                adj[x, a].append((y, b))
            if min(z) >= 0 and sum(z) <= n:
                adj[x, b].append((z, a))
    return pts, adj


def possible(active, adj):
    # An outside slot can be used without further tests.
    # Each side's internal slots without outside options must admit distinct
    # representatives among the active slots on the other side.
    need = [[], []]
    for v in active:
        if any(w not in adj for w in adj[v]):
            continue
        neighbors = [w for w in adj[v] if w in active]
        if not neighbors:
            return False
        need[v[1] >= 3].append(neighbors)

    def augment(choices, seen):
        for v in choices:
            if v not in seen:
                seen.add(v)
                if v not in match or augment(match[v], seen):
                    match[v] = choices
                    return True
        return False

    for side in need:
        match = {}
        for choices in sorted(side, key=len):
            if not augment(choices, set()):
                return False
    return True


def check(n, mate):
    pts, adj = graph(n, mate)
    options = []
    for x in pts:
        ends = [[(x, i) for i in side] for side in (range(3), range(3, 11))]
        options.append([end for end in ends if all(adj[v] for v in end)])
    count = 0
    for selection in product(*options):
        active = {v for end in selection for v in end}
        count += 1
        if possible(active, adj):
            raise RuntimeError("unresolved")
    print(f"N={n} mate={mate} sites={len(pts)} choices={count} survivors=0")


if __name__ == "__main__":
    for n in (10, 21):
        for mate in (1, 2):
            check(n, mate)
