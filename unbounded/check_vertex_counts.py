"""Necessary packet counts in vertex_large.md. Python 3 standard library."""
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product


def parent_rows(d):
    # Same parent, at most floor(96/m) labels. Repetitions are harmless.
    terms = [(0, 0, 0, 0)] + sorted(set(permutations(d)))
    sums = set(terms)
    for k in range(1, 96//sum(d)):
        sums = {tuple(i+j for i, j in zip(a, b)) for a in sums for b in terms
                if max(a[0]+b[0], a[1]+b[1], a[2]+b[2], a[3]+b[3]) <= 24}
    return sorted(sums)


def first(rows):
    # The apex parent is responsible for all 24 labels at the apex.
    # Each of its other children has just one further possible parent.
    available = {a[0] for a in rows}
    return any(a == 24 and all(24 - x in available for x in rest)
               for a, *rest in rows)


def possible(rows, radius):
    values = sorted({a[0] for a in rows})
    index = {q: i for i, q in enumerate(values)}
    size = len(values)
    # Relations 0, 1..4 and 5 are, respectively, parent totals, child
    # equations of each arity, and the apex parent up to symmetry.
    tables = [[tuple(index[t] for t in row) for row in rows]]
    for arity in range(1, 5):
        tables.append([v + (index[r],) for v in product(range(size), repeat=arity-1)
                       if (r := 24-sum(values[i] for i in v)) in index])
    tables.append([u for u in tables[0] if u[1] <= u[2] <= u[3]])

    # In each relation, masks[j][v] records rows having value v in column j.
    masks = []
    for table in tables:
        if not table:
            return False
        relation = [[0] * size for _ in table[0]]
        for k, row in enumerate(table):
            for j, v in enumerate(row):
                relation[j][v] |= 1 << k
        masks.append(relation)

    @lru_cache(maxsize=20000)
    def restrict(t, current):
        live = (1 << len(tables[t])) - 1
        for domain, column in zip(current, masks[t]):
            allowed = 0
            while domain:
                bit = domain & -domain
                domain -= bit
                allowed |= column[bit.bit_length()-1]
            live &= allowed
            if not live:
                return ()
        return tuple(sum(1 << i for i, rows in enumerate(column) if rows & live)
                     for column in masks[t])

    # Each variable appears at one parent and, unless cut off, one child.
    sites = {}
    for t in range(radius+1):
        for i in range(t+1):
            for j in range(t-i+1):
                sites[i, j, t-i-j] = 4 * len(sites)
    constraints = []
    affected = [[] for _ in range(4 * len(sites))]

    def add(t, variables):
        for i in variables:
            affected[i].append(len(constraints))
        constraints.append((t, variables))

    for x, base in sites.items():
        add(0 if base else 5, tuple(base+i for i in range(4)))
        contributions = [base]
        for k in range(3):
            if x[k]:
                y = tuple(a - (j == k) for j, a in enumerate(x))
                contributions.append(sites[y]+k+1)
        add(len(contributions), tuple(contributions))

    def solve(domains, todo):
        todo = set(todo)
        while todo:
            c = todo.pop()
            t, indices = constraints[c]
            out = restrict(t, tuple(domains[i] for i in indices))
            if not out:
                return False
            for i, subset in zip(indices, out):
                if subset != domains[i]:
                    domains[i] = subset
                    todo.update(q for q in affected[i] if q != c)
        # Variables belonging to only one constraint need no branching.
        best = size+1
        chosen = None
        for i, d in enumerate(domains):
            if len(affected[i]) == 2 and 1 < d.bit_count() < best:
                chosen, best = i, d.bit_count()
        if chosen is None:
            return True
        options = domains[chosen]
        while options:
            bit = options & -options
            options -= bit
            new = domains[:]
            new[chosen] = bit
            if solve(new, affected[chosen]):
                return True
        return False

    result = solve([(1 << size)-1] * len(affected), range(len(constraints)))
    restrict.cache_clear()
    return result


def main():
    for m in range(25, 48, 2):
        count = passed = 0
        left = []
        for d in combinations_with_replacement(range(25), 4):
            if sum(d) != m:
                continue
            count += 1
            rows = parent_rows(d)
            if first(rows):
                passed += 1
                if possible(rows, 4 if m < 33 else 5):
                    left.append(d)
        print(m, count, passed, len(left), left, flush=True)
    if possible(parent_rows((6, 8, 9, 12)), 6):
        raise RuntimeError("extra pattern unresolved")
    print("35, (6, 8, 9, 12) fails at radius 6")


if __name__ == "__main__":
    main()
