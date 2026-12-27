"""有限置换归约，并核对 3 到 30 的各个三角形实例。只需 Python 标准库。"""
from collections import Counter
from itertools import combinations, permutations, product

S = list(permutations(range(3)))
I, c, b = (0, 1, 2), (1, 2, 0), (0, 2, 1)


def comp(p, q):
    return tuple(p[i] for i in q)


def inverse(g):
    return tuple(g.index(i) for i in range(3))


def parity(g):
    return sum(g[i] > g[j] for i, j in combinations(range(3), 2)) % 2


def rank_test(P, x):
    M = [[0, 0, 0, 1] for _ in range(3)]
    for u, p in enumerate(P):
        for j, i in enumerate(p):
            M[i][j] += x if i == u else 1
    for J in combinations(range(4), 3):
        det = 0
        for g in S:
            term = (-1) ** parity(g)
            for i in range(3):
                term *= M[i][J[g[i]]]
            det += term
        if det:
            return False
    return True


def digits(p):
    return ''.join(map(str, p))


def classify():
    found = []
    for p, q in product(S, repeat=2):
        P = I, p, q
        if all(g[0] == i for i, g in enumerate(P)):
            continue
        if not all(rank_test(P, x) for x in range(3)):
            continue
        source, target = next((s, t) for s, t in product(S, repeat=2)
                              if all(comp(t, comp(P[i], inverse(s))) == (I, c, b)[t[i]]
                                     for i in range(3)))
        found.append((digits(p), digits(q)))
        print(digits(p), digits(q), 'source', digits(source), 'target', digits(target))
    assert found == [('021', '102'), ('021', '201'), ('120', '021'),
                     ('120', '102'), ('210', '021'), ('210', '201')]


def all_points(n):
    return [(i, j, n - i - j) for i in range(n + 1) for j in range(n + 1 - i)]


def move(x, i, d):
    return tuple(z + d * (j == i) for j, z in enumerate(x))


def check(n):
    cells, seen = set(), Counter()
    for r in range(n // 3 + 1):
        x = (n - 2 * r, r, r)
        for i in range(3):
            g = next(g for g in S if g[i] == 0 and parity(g) == 0)
            for _ in range(n - 3 * r):
                z = move(x, i, -1)
                assert min(z) >= 0
                for h in (g, comp((1, 0, 2), g)):
                    assert (z, h) not in cells
                    cells.add((z, h))
                    for j, q in enumerate((I, c, b)):
                        label = comp(q, h)
                        seen[move(z, label.index(j), 1), label] += 1
                x = move(z, (i + 1) % 3, 1)
    assert seen == Counter(product(all_points(n), S))
    return len(seen)


if __name__ == '__main__':
    classify()
    for a in range(3, 31, 3):
        print(a, sum(check(n) for n in (a - 2, a - 1)), 'chambers')


def pair_map(n):
    D = all_points(n)
    adj = {}
    for x in D:
        choices = []
        for i in range(3):
            for step in [1, -1]:
                y = tuple(x[j] + step * (1 - 3 * (j == i)) for j in range(3))
                if min(y) >= 0:
                    choices.append(y)
        adj[x] = choices
    prev = {}

    def aug(x):
        if x in seen:
            return False
        seen.add(x)
        for y in adj[x]:
            if y not in prev or aug(prev[y]):
                prev[y] = x
                return True
        return False

    for x in D:
        seen = set()
        if not aug(x):
            neighbors = {y for z in seen for y in adj[z]}
            assert len(neighbors) < len(seen)
            return None
    return {x: y for y, x in prev.items()}


def check_matching(n, f):
    D = set(all_points(n))
    assert set(f) == D == set(f.values())
    for x, y in f.items():
        assert sorted(a - b for a, b in zip(y, x)) in ([-2, 1, 1], [-1, -1, 2])


def cyclic(n):
    if n <= 18:
        f = pair_map(n)
        assert f is not None
        return f
    result = {}

    def add(cycle):
        for j, x in enumerate(cycle):
            assert x not in result
            result[x] = cycle[(j + 1) % len(cycle)]

    for k in range(3):
        def rotate(p):
            return p[k:] + p[:k]

        for j in range(5, n - 4):
            add([rotate((j, n-j, 0)), rotate((j+1, n-j-2, 1)), rotate((j-1, n-j-1, 2))])
        for short in ['00 11', '02 10', '21 40', '32 13', '03 14', '22 30',
                      '01 20 12', '04 23 15']:
            add([rotate((n - int(a) - int(b), int(a), int(b))) for a, b in short.split()])
    for x, y in cyclic(n-9).items():
        p = tuple(i + 3 for i in x)
        assert p not in result
        result[p] = tuple(i + 3 for i in y)
    return result


if __name__ == '__main__':
    small = []
    for n in range(19):
        f = pair_map(n)
        if f is not None:
            small.append(n)
            check_matching(n, f)
    assert small == [2, 5, 7, 8] + list(range(10, 19))
    print('six placements, feasible layers through 18', small)
    for n in range(19, 81):
        check_matching(n, cyclic(n))
    print('boundary shells through 80 verified')
