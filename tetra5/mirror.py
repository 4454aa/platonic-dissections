"""Finite verification in mirror.md. A,B,C,M are labelled 0,1,2,3."""
from itertools import combinations, permutations, product

A = range(4)
GROUP = tuple(permutations(A))
MIRROR = (0, 2, 1, 3)


def compose(p, q):
    return tuple(p[i] for i in q)


def inverse(p):
    return tuple(p.index(i) for i in A)


def canonical(p):
    return min(p, compose(p, MIRROR))


def maps(m):
    out = []
    for i, j in enumerate(m):
        p = [None] * 4
        p[i], p[j] = 0, 3
        p[p.index(None)] = 1
        p[p.index(None)] = 2
        out.append(tuple(p))
    # The single copy using B is anchored at 3. The other target vertices
    # are numbered so A, C, M correspond to 0, 1, 2 in this copy.
    return out + [(0, 2, 3, 1)]


def edge_compatible(p, bad):
    status = {}
    for i, j in permutations(A, 2):
        if i not in bad and j not in bad:
            continue
        a, b = p[i][i], p[i][j]
        source = min((a, b), (MIRROR[a], MIRROR[b]))
        missing = p[j][i] == 3
        if status.setdefault(source, missing) != missing:
            return False
    return True


def face_compatible(p, bad):
    counts = []
    for i in A:
        w = [0] * 4
        for j in A:
            if i != j:
                w[p[j][i]] += 1
        counts.append((w[0], w[1] + w[2], w[3]))
    good = {counts[j] for j in A if j not in bad}

    # Vertices of the graph are the twelve possible source labellings
    # modulo the mirror. Arc (a,b) imposes value[a] - value[b] = 1.
    edges = []
    for d in GROUP:
        if counts[d.index(3)] not in good:
            continue
        a, b = (canonical(compose(d, inverse(p[d.index(i)]))) for i in (0, 1))
        edges.append((a, b))

    values = {}
    for a, _ in edges:
        if a in values:
            continue
        values[a] = 0
        pending = [a]
        while pending:
            s = pending.pop()
            for i, j in edges:
                if s not in (i, j):
                    continue
                k, w = (j, -1) if s == i else (i, 1)
                v = values[s] + w
                if k not in values:
                    values[k] = v
                    pending.append(k)
                elif values[k] != v:
                    return False
    return True


for count in (1, 2):
    total = edges = remain = 0
    for m in product(A, repeat=3):
        if any(m[i] == i for i in range(3)):
            continue
        p = maps(m)
        assert all(sorted(q) == list(A) for q in p)
        for bad in combinations(A, count):
            total += 1
            if count == 2 and not edge_compatible(p, bad):
                continue
            edges += 1
            if face_compatible(p, bad):
                remain += 1
                print("Remaining layout", m, bad)
    print("Exceptional faces", count, "layouts", total,
          "after edge conditions", edges, "remaining", remain)
    if remain or total != (108 if count == 1 else 162):
        raise SystemExit(1)
print("PASS")
