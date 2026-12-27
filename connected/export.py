"""Write one connected dissection as exact 3D coordinates, or audit its volume."""
import argparse
import json
import sys
from pathlib import Path

from check import BASE, ID, det, rank_move, read, require, verify, vertices

# Orthogonal coordinates on the affine plane sum x_i = L use H / 2.
H = ((1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1))
TRIANGULATION = ((0, 1, 2, 5), (0, 1, 4, 5), (0, 3, 4, 5))
NORMALS = ((-1, -1, -1), (-1, 1, 1), (1, -1, 1), (1, 1, -1))


def project(v):
    return tuple(sum(a * b for a, b in zip(row, v)) for row in H)


def motion(move, common=False):
    """Convert a 4D coordinate permutation and translation to a 3D affine map."""
    s, p, t = move
    matrix = []
    for u in H:
        row = [s * sum(u[p[i]] * v[i] for i in ID) for v in H]
        require(sorted(map(abs, row)) == [0, 0, 4], 'unexpected linear map')
        matrix.append([x // 4 for x in row])
    sign = det([(0, 0, 0)] + matrix)
    require(sign == 1 or (common and sign == -1), 'orientation mismatch')
    q = project(t)
    require(all(x % 2 == 0 for x in q), 'unexpected half translation')
    return [matrix, [x // 2 for x in q]]


def endpoint(a, b, c, d, u, scale):
    """Three vertices for a fixed endpoint of a fractional ratio interval."""
    edge = tuple(u * x + (scale-u) * y for x, y in zip(a, b))
    yield tuple(2*x for x in edge)
    yield tuple(x + scale*y for x, y in zip(edge, c))
    yield tuple(x + scale*y for x, y in zip(edge, d))


def cells(total, seeds, bands, common=False):
    """Each half-band is the convex hull of six points in scaled 3D coordinates."""
    m = len(bands)
    scale = m if common else 100*m
    boundaries = (list(range(m+1)) if common else
                  [0] + [49*m + 2*j for j in range(1, m)] + [scale])
    for j, (idx, rho, flip) in enumerate(bands):
        for atom in seeds[idx]:
            vv = vertices(total, rank_move(total, atom, rho, flip))
            v = [project(w) for w in vv]
            if not common and det(vv) < 0:
                v[1], v[2] = v[2], v[1]
            for ordered in (v, v[2:] + v[:2]):
                yield [point for u in boundaries[j:j+2]
                       for point in endpoint(*ordered, u, scale)]


def check_containment(poly, n, denominator, maps, support):
    """Test every transformed vertex by exact support values in the face normals."""
    bound = n * denominator
    if poly == 'T':
        bound //= 2
    for matrix, offset in maps:
        for u in support:
            pulled = tuple(sum(a*b for a, b in zip(u, col)) for col in zip(*matrix))
            require(pulled in support, 'unexpected normal under rotation')
            shift = denominator * sum(a*b for a, b in zip(u, offset))
            require(support[pulled] + shift <= bound, 'vertex outside the solid')


def run(path, write):
    verify(path, verbose=False)
    doc = json.loads(path.read_text())
    n, total, moves, seeds = read(doc)
    bands = doc['bands']
    common = doc.get('mixing') == 'cooccurrence'
    # project() is twice the isometry, flag vertices store twelfths, and
    # endpoint() takes the sum of two vectors, both scaled by m or 100m.
    denominator = 2 * 12 * 2 * (1 if common else 100) * len(bands)
    rotations = [motion(g, common) for g in moves]
    if write:
        header = dict(poly=doc['poly'], N=n, k=len(moves), denominator=denominator,
                      maps=rotations, tetrahedra=TRIANGULATION)
        sys.stdout.write(json.dumps(header)[:-1] + ', "cells":[\n')
    volume6 = count = 0
    maxima = [-10*n*denominator] * 8
    for hull in cells(total, seeds, bands, common):
        require(len(set(hull)) == 6, 'degenerate half-band')
        for x, y, z in hull:
            for i, h in enumerate((-x-y-z, -x+y+z, x-y+z, x+y-z)):
                if h > maxima[i]:
                    maxima[i] = h
                if -h > maxima[i+4]:
                    maxima[i+4] = -h
        for quad in TRIANGULATION:
            d = det([hull[i] for i in quad])
            require(d != 0, 'degenerate tetrahedron')
            volume6 += abs(d)
        if write:
            if count:
                sys.stdout.write(',\n')
            sys.stdout.write(json.dumps(hull, separators=(',', ':')))
        count += 1
    require(count == 2 * len(bands) * len(seeds[0]), 'wrong cell count')
    factor = 2 if doc['poly'] == 'T' else 8
    require(volume6 * len(moves) == factor * (n * denominator)**3, 'volume mismatch')
    normals = NORMALS
    if doc['poly'] == 'O':
        normals += tuple(tuple(-v for v in row) for row in NORMALS)
    check_containment(doc['poly'], n, denominator, rotations, dict(zip(normals, maxima)))
    if write:
        sys.stdout.write('\n]}\n')
    else:
        print(f'PASS {path.stem}   cells={count}   denominator={denominator}   '
              f'6 * volume * copies={factor*n**3}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', nargs='*', help='case name such as O96, or a JSON path')
    parser.add_argument('--audit', action='store_true', help='check volumes only, defaults to all cases')
    args = parser.parse_args()
    if not args.audit and len(args.case) != 1:
        parser.error('export requires exactly one case')
    paths = [Path(name) if name.endswith('.json') else BASE / 'proofs' / (name + '.json')
             for name in args.case]
    for path in paths or sorted((BASE / 'proofs').glob('*.json')):
        run(path, not args.audit)
