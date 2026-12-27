"""Unknown placement tables for odd numbers of parts. See vertex_large.md.

Uses python-sat's CardEnc and CaDiCaL 1.9.5. All calls are unrestricted.
"""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from check_vertex_counts import first, parent_rows, possible
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

E = tuple(range(4))
G = list(permutations(E))
INDEX = {g: j for j, g in enumerate(G)}


def mul(g, h):
    return tuple(g[i] for i in h)


def inv(g):
    return tuple(g.index(i) for i in E)


def reachable(d):
    # All totals that other packets can supply, ignoring their locations.
    reps = {0}
    for a in range(24):
        if a in reps:
            reps.update(a+b for b in d if a+b <= 24)
    return reps


def apex_choices(d):
    # Relabel equal sizes, and choose any of the selected labels as identity.
    sym = [v for v in G if tuple(d[i] for i in v) == d]
    reps = reachable(d)
    cap = 96 // sum(d)
    for size in range(1, cap+1):
        for rest in combinations(G[1:], size-1):
            labels = (E,)+rest
            w = [sum(d[g[i]] for g in labels) for i in E]
            if 24 not in w or any(24-a not in reps for a in w):
                continue
            if cap == 2 and any(mul(g, g) == inv(g) for g in rest):
                continue
            for i in E:
                if w[i] != 24:
                    continue
                equiv = []
                for t, g in product(sym, labels):
                    h = mul(inv(g), inv(t))
                    images = tuple(sorted(mul(t, mul(f, h)) for f in labels))
                    equiv.append((t[g[i]], images))
                if (i, labels) == min(equiv):
                    yield i, labels


def sites_at(i, radius):
    result = []
    for t in range(radius+1):
        for x in product(range(t+1), repeat=3):
            if sum(x) == t:
                result.append(x[:i] + (0,) + x[i:])
    return result


def feasible(d, i, labels, radius, tau=None):
    """Test the indicated apex and optional neighboring label."""
    cap = 96 // sum(d)
    reps = reachable(d)
    sites = sites_at(i, radius)
    lookup = {x: t for t, x in enumerate(sites)}

    def child(y, k):
        z = list(y)
        z[k] += i != k
        return lookup.get(tuple(z))

    def row(t, g):
        return 24*t + INDEX[g] + 1

    with Solver("cadical195") as sat:
        top = 24 * len(sites)

        def new():
            nonlocal top
            top += 1
            return top

        def cardinality(literals, n, exact=True):
            nonlocal top
            if exact and n == 1 and len(literals) < 16:
                sat.add_clause(literals)
                for x, y in combinations(literals, 2):
                    sat.add_clause([-x, -y])
                return
            encoder = CardEnc.equals if exact else CardEnc.atmost
            cnf = encoder(lits=literals, bound=n, top_id=top,
                          encoding=EncType.seqcounter)
            top = max(top, cnf.nv)
            sat.append_formula(cnf.clauses)

        # A[k][j] means that G[j] belongs to the k-th placement set.
        A = [[new() for g in G] for k in E]

        def member(k, g):
            return A[k][INDEX[g]]

        for n, variables in zip(d, A):
            cardinality(variables, n)
        nonempty = next(k for k in E if d[k])
        sat.add_clause([A[nonempty][0]])  # common left translation
        for g in G:
            sat.add_clause([row(0, g) if g in labels else -row(0, g)])
            sat.add_clause([member(h[i], mul(g, inv(h))) for h in labels])

        if tau is not None and d == (2, 7, 8, 8):
            # Neighbor along the 0-axis needs a single packet of size 7.
            sat.add_clause([row(lookup[(1, 0, 0, 0)], tau)])
        elif tau is not None:
            r = labels[1]
            # A2, A2*r and A_{tau(3)}*tau tile the neighboring orbit.
            sat.add_clause([row(lookup[(0, 0, 1, 0)], tau)])
            for g in G:
                x = member(tau[3], mul(g, inv(tau)))
                y = member(2, g)
                z = member(2, mul(g, inv(r)))
                sat.add_clause([x, y, z])
                sat.add_clause([-x, -y])
                sat.add_clause([-x, -z])

        @lru_cache(None)
        def disjoint(a, b, g):
            # If this literal is true, A_a and A_b*g must be disjoint.
            if a > b or (a == b and g > inv(g)):
                return disjoint(b, a, inv(g))
            flag = new()
            for t in G:
                x = member(a, t)
                y = member(b, mul(t, inv(g)))
                sat.add_clause([-flag, -x, -y])
                if d[a]+d[b] == 24:
                    sat.add_clause([-flag, x, y])
            return flag

        @lru_cache(None)
        def together(g):
            # Two rows of one parent with relative permutation g.
            if g > inv(g):
                return together(inv(g))
            flag = new()
            if ((cap == 2 and mul(g, g) == inv(g)) or
                    any(24-d[k]-d[g[k]] not in reps for k in E)):
                sat.add_clause([-flag])
            else:
                for k in E:
                    sat.add_clause([-flag, disjoint(k, g[k], g)])
            return flag

        for x, y in combinations(G[1:], 2):
            # A triple of pairwise disjoint rows cannot overflow. It may
            # be purely hypothetical, so do not insist on completable deficits.
            if any(d[k]+d[x[k]]+d[y[k]] > 24 for k in E):
                sat.add_clause([-together(x), -together(y),
                                -together(mul(x, inv(y)))])

        incoming = [[] for x in sites]
        for t, y in enumerate(sites):
            cardinality([row(t, g) for g in G], cap, exact=False)
            for g, h in combinations(G, 2):
                sat.add_clause([-row(t, g), -row(t, h), together(mul(h, inv(g)))])
            for g, k in product(G, E):
                q = child(y, k)
                if q is not None:
                    incoming[q].append((t, g, g[k]))

        # A profile is the number of incoming packets of each of the four
        # types at one child. The zero packet, when present, is ignored.
        bounds = [min(4*cap, 24//n) if n else 0 for n in d]
        profiles = [v for v in product(*(range(b+1) for b in bounds))
                    if sum(v) <= 4*cap and sum(a*b for a, b in zip(v, d)) == 24]
        for pool in incoming:
            options = [v for v in profiles if sum(v) <= cap*(len(pool)//24)]
            if not options:
                return False
            selectors = [new() for v in options]
            cardinality(selectors, 1)
            for k in E:
                if not d[k]:
                    continue
                terms = [row(t, g) for t, g, a in pool if a == k]
                high = max(v[k] for v in options)
                if not high:
                    for lit in terms:
                        sat.add_clause([-lit])
                    continue
                # For a chosen v exactly high-v[k] padding bits are true.
                padding = []
                for q in range(1, high+1):
                    bit = new()
                    padding.append(bit)
                    for v, selector in zip(options, selectors):
                        sat.add_clause([-selector, bit if v[k] < q else -bit])
                cardinality(terms + padding, high)

            for (t, g, a), (u, h, b) in combinations(pool, 2):
                if t == u:
                    continue
                clause = [-row(t, g), -row(u, h)]
                if 24-d[a]-d[b] in reps:
                    clause.append(disjoint(a, b, mul(h, inv(g))))
                sat.add_clause(clause)
        return sat.solve()


def test(m):
    count = apices = tests = 0
    for d in combinations_with_replacement(range(25), 4):
        if sum(d) != m:
            continue
        rows = parent_rows(d)
        if not first(rows) or not possible(rows, 4 if m < 33 else 5):
            continue
        if d[0] == 0 and m in (27, 29, 31, 33):
            continue  # hand arguments in vertex_large.md
        count += 1
        cases = list(apex_choices(d))
        apices += len(cases)
        print(m, d, len(cases), flush=True)
        for i, labels in cases:
            extra = [None]
            if d == (6, 6, 9, 12) and labels[1] == (1, 0, 2, 3):
                extra = [t for t in G if t[3] in (0, 1)]
            if d == (2, 7, 8, 8) and labels == (E, (1, 3, 2, 0), (3, 0, 2, 1)):
                extra = [t for t in G if t[2] == 1]
                assert i == 2
            radius = 3
            if (d in ((3, 3, 9, 12), (3, 6, 6, 12)) and
                    labels == (E, (1, 0, 2, 3))):
                radius = 4
            for tau in extra:
                tests += 1
                if feasible(d, i, labels, radius, tau):
                    raise RuntimeError(("unresolved", d, i, labels, tau))
    print("m", m, "sizes", count, "apices", apices,
          "tests", tests, "survivors 0", flush=True)


if __name__ == "__main__":
    for parts in (33, 31, 29, 27, 25):
        test(parts)
