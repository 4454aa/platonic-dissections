"""Exact verification of the connected dissections. Python 3, standard library."""
from collections import defaultdict
from itertools import permutations, combinations
from pathlib import Path
import json
import sys

BASE = Path(__file__).resolve().parent
ID = (0, 1, 2, 3)
PERMS = tuple(permutations(ID))
ZERO = (0, 0, 0, 0)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def vector(v):
    require(len(v) == 4 and all(type(x) is int for x in v), 'expected four integers')
    return tuple(v)


def perm(v):
    v = vector(v)
    require(sorted(v) == list(ID), 'expected permutation')
    return v


def times(a, b):
    return tuple(a[i] for i in b)


def parity(p):
    return (-1) ** sum(i > j for i, j in combinations(p, 2))


# Vectors are multiplied by 12. Vertex order is the chain of flags:
# lattice vertex, edge midpoint, face centroid, cell centre.
V1 = ((0, 0, 0, 12), (0, 0, 6, 6), (0, 4, 4, 4), (3, 3, 3, 3))
V2 = ((0, 0, 12, 12), (0, 6, 6, 12), (0, 8, 8, 8), (6, 6, 6, 6))


def reflect(vertices):
    return tuple(tuple(12 - x for x in reversed(v)) for v in vertices)


FLAG = {(1, -1): V1, (2, -1): V2, (2, 1): reflect(V2), (3, 1): reflect(V1)}


def vertices(total, atom):
    b, p, sign = atom
    ranks = tuple(p.index(i) for i in ID)
    return tuple(tuple(12 * b[i] + v[ranks[i]] for i in ID)
                 for v in FLAG[total - sum(b), sign])


def det(vertices):
    a, b, c = [[v[i] - vertices[0][i] for i in range(3)] for v in vertices[1:]]
    return sum(a[i] * (b[(i+1) % 3] * c[(i+2) % 3] -
                       b[(i+2) % 3] * c[(i+1) % 3]) for i in range(3))


def target(n, total):
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for r, sign in FLAG:
                    l = total - i - j - k - r
                    if 0 <= l < n:
                        for p in PERMS:
                            yield (i, j, k, l), p, sign


def expand(total, rows):
    """Expand a certificate row into one or two full-dimensional flags."""
    for row in rows:
        b, p = vector(row[0]), perm(row[1])
        r = total - sum(b)
        require(len(row) in (2, 3) and r in (1, 2, 3), 'invalid atom')
        f = row[2] if len(row) == 3 else 0
        require(type(f) is int and abs(f) <= 1 and (r == 2 or f == 0), 'invalid side')
        for sign in ((r - 2,) if r != 2 else ((f,) if f else (-1, 1))):
            yield b, p, sign


def image(n, move, atom):
    s, u, t = move
    b, p, sign = atom
    dest = list(t)
    for i, j in enumerate(u):
        dest[j] += b[i] if s == 1 else n - 1 - b[i]
    return tuple(dest), times(u, p if s == 1 else p[::-1]), s * sign


def rank_move(total, atom, rho, flip):
    b, p, sign = atom
    canonical = p if sign < 0 else p[::-1]
    shifted = times(canonical, rho)
    sign2 = flip * sign if total - sum(b) == 2 else sign
    return b, (shifted if sign2 < 0 else shifted[::-1]), sign2


def neighbours(total, block):
    """Use only common triangles. Check flag colours and opposite signs."""
    owner, adjacency = {}, [set() for _ in block]
    for i, atom in enumerate(block):
        vv = vertices(total, atom)
        signed = det(vv)
        require(abs(signed) == (144 if total - sum(atom[0]) == 2 else 72),
                'bad flag volume')
        for missing in ID:
            face = vv[:missing] + vv[missing+1:]
            key = tuple(sorted(face))
            if key not in owner:
                owner[key] = (i, face, missing, signed)
                continue
            item = owner[key]
            require(item is not None, 'a triangle has more than two incident cells')
            j, triangle, other, d = item
            require(face == triangle and missing == other and signed * d < 0,
                    'mismatched flag colours or orientations')
            owner[key] = None
            adjacency[i].add(j)
            adjacency[j].add(i)
    return adjacency


def connected(edges):
    if not edges:
        return False
    seen, todo = {0}, [0]
    for u in todo:
        for v in edges[u]:
            if v not in seen:
                seen.add(v)
                todo.append(v)
    return len(seen) == len(edges)


def read(data):
    poly, n, k = data['poly'], data['N'], data['k']
    require(poly in ('T', 'O') and type(n) is int and n > 0 and type(k) is int, 'domain')
    total = n if poly == 'T' else 2 * n
    common = data.get("mixing") == "cooccurrence"
    moves = []
    for s, u, t in data['maps']:
        u, t = perm(u), vector(t)
        require(type(s) is int and abs(s) == 1 and sum(t) == 0, 'invalid isometry')
        require(common or s == parity(u), 'not a proper motion')
        require(poly == 'O' or s == 1, 'inversion requires octahedron')
        moves.append((s, u, t))
    require(len(moves) == len(set(moves)) == k and (1, ID, ZERO) in moves, 'map count')
    seeds = [list(expand(total, rows)) for rows in data['seeds']]
    return n, total, moves, seeds


def verify(path, verbose=True, thorough=False):
    data = json.loads(Path(path).read_text())
    n, total, moves, seeds = read(data)
    wanted = set(target(n, total))
    require(len(seeds) > 0 and len(wanted) % len(moves) == 0, 'size')
    nf = len(wanted) // len(moves)

    def check_cover(cover):
        require(len(cover) == nf, 'wrong number of flags')
        used = {image(n, move, atom) for move in moves for atom in cover}
        require(used == wanted, 'uncovered, duplicate or outside flag')

    for seed in seeds:
        check_cover(seed)
    common = data.get("mixing") == "cooccurrence"
    support = set()
    masks = defaultdict(int)
    for j, (idx, rho, flip) in enumerate(data['bands']):
        require(type(idx) is int and 0 <= idx < len(seeds), 'bad seed index')
        require(type(flip) is int and abs(flip) == 1, 'bad flip')
        rho = perm(rho)
        layer = [rank_move(total, atom, rho, flip) for atom in seeds[idx]]
        if thorough or common:
            check_cover(layer)
        if common:
            for atom in layer:
                masks[atom] |= 1 << j
        support.update(layer)
    require(support <= wanted, 'a flag leaves the solid')
    ordered = sorted(support)
    graph = neighbours(total, ordered)
    if common:
        bits = [masks[atom] for atom in ordered]
        graph = [{j for j in row if bits[i] & bits[j]} for i, row in enumerate(graph)]
    require(connected(graph), 'disconnected graph of seed transforms')
    m = len(data['bands'])
    if verbose:
        print(f"PASS {data['poly']}{len(moves)}   N={n}   seeds={len(seeds)}   "
              f"bands={m}   flags/seed={nf}   graph={len(graph)}   "
              f"convex parts/copy={2*m*nf}" +
              (f"   cooccurrence edges={sum(map(len, graph))//2}" if common else ""))
    return n, len(moves), len(seeds), m, nf, len(graph)


if __name__ == '__main__':
    paths = [Path(x) for x in sys.argv[1:] if x != '--full']
    paths = paths or sorted((BASE / 'proofs').glob('*.json'))
    require(paths, 'no certificate')
    for src in paths:
        verify(src, thorough='--full' in sys.argv)
    print('Checked', len(paths), 'connected dissections.')
