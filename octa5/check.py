"""Independent verification of the octahedron constructions.

python3 -B octa5/check.py             # standard library only
python3 -B octa5/check.py --models    # also needs C++17 and python-sat
"""
import argparse
import json
import subprocess
import sys
from collections import defaultdict
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
CASES = {5: (20, 'octa5connected'), 7: (14, 'octa7short'), 9: (9, 'octa9'),
         11: (22, 'octa11'), 15: (5, 'octa15star'), 21: (7, 'octa21'),
         27: (27, 'octa27'), 51: (34, 'octa51')}
ID = (1, 2, 3)
FLAGS = sorted(tuple(a*b for a,b in zip(f,s))
               for f in permutations(ID) for s in product([1,-1], repeat=3))
INDEX = {f:i for i,f in enumerate(FLAGS)}
FULL = (1 << 48)-1


def check(condition, *message):
    if not condition:
        raise ValueError(*message)


def times(g, p):
    return tuple(p[i-1] if i > 0 else -p[-i-1] for i in g)


def maps(k):
    """Orthogonal parts in signed row notation, translations in original units."""
    R = (2, 3, 1)
    zero = (0, 0, 0)
    if k in (5,9):
        for g in (ID, R, times(R,R)):
            yield g, zero
            if k == 9:
                yield tuple(-x for x in g), zero
                yield times(g,(1,-2,3)), times(g,(2,0,0))
        if k == 5:
            yield (-1,-2,3), (-1,1,0)
            yield (1,-3,2), (1,0,-1)
    elif k in (7,11):
        if k == 7:
            for g in (ID, (3,2,1), (-1,-2,-3), (-3,-2,-1)):
                yield g, zero
            sign = 1
        else:
            for a,b in product([1,-1], repeat=2):
                yield (a, 2*b, 3*a*b), zero
                yield (3*a, 2*b, -a*b), zero
            sign = -1
        yield (3*sign,-2,-1), (0,1,1)
        yield (-1,-3*sign,2), (1,0,-1)
        yield (2,1,3*sign), (-1,-1,0)
    elif k in (15,21):
        for g in permutations(ID):
            yield g, zero
            yield tuple(-x for x in g), zero
        for g in (ID, R, times(R,R)):
            if k == 15:
                yield times(g, (1,-2,3)), times(g, (1,1,0))
            else:
                for h in (ID, (-1,-2,3), (-1,2,-3)):
                    L = times(g,h)
                    yield L, times(L,(1,0,-1))
    elif k == 27:
        for g in FLAGS:
            if orientation(g) == 1:
                yield g, zero
        for g in (ID, R, times(R,R)):
            yield g, times(g,(3,0,-1))
    elif k == 51:
        for g in FLAGS:
            yield g, zero
        R = (-2,3,-1)
        for g in (ID, R, times(R,R)):
            yield g, times(g,(5,2,1))
    else:
        raise ValueError(k)


def mask(flags):
    out = 0
    for f in flags:
        check(f in INDEX, 'invalid flag', f)
        bit = 1 << INDEX[f]
        check(not out & bit, 'repeated flag', f)
        out |= bit
    return out


def records(k, data):
    if k in (5,11):
        for p in data:
            yield p, FULL
    elif k == 7:
        masks = [int(m,16) for m in data['masks']]
        for x,y,z,h in data['cells']:
            check(type(h) is int and 0 <= h < len(masks), 'bad mask index')
            yield (x,y,z), masks[h]
    elif k == 9:
        for x,y,z,j in data:
            check(j in (0,1,2) and type(j) is int, 'axis index')
            yield (x,y,z), mask(f for f in FLAGS if abs(f[j]) == 1)
    elif k == 15:
        for p,t,s in data['rows']:
            yield p, mask(f for f in FLAGS if [abs(i)-1 for i in f] == t
                          and f[0]*f[1]*f[2] == 6*s)
    elif k == 21:
        def group(p,f):
            for _ in range(4):
                yield f
                if p[0] % 2:
                    yield times(f,(-1,2,3))
                f = times(f,(3,-2,-1))
        for p,f in data:
            yield p, mask(group(p,tuple(f)))
    elif k == 27:
        rotations = [g for g in FLAGS if orientation(g) == 1]
        blocks = sorted({tuple(sorted(times(r,g) for r in (ID,(2,3,1),(3,1,2))))
                         for g in rotations})
        check(len(blocks) == 8, 'O27 angular blocks')
        for *q,code in data:
            check(type(code) is int and 0 <= code < 3**8, 'O27 code')
            check(len(q) == 3 and all(type(x) is int for x in q), 'O27 site')
            for block in blocks:
                h = block[code % 3]
                code //= 3
                # Prototype cell is at h(q/2) - (3,0,-1).
                x,y,z = times(h,q)
                yield (x-6,y,z+2), mask([h,times(h,(1,3,2))])
    elif k == 51:
        R = (-2,3,-1)
        blocks = sorted({tuple(sorted(times(r,g) for r in (ID,R,times(R,R))))
                         for g in FLAGS})
        check(len(blocks) == 16, 'O51 angular blocks')
        for *q,code in data:
            check(type(code) is int and 0 <= code < 3**16, 'O51 code')
            check(len(q) == 3 and all(type(x) is int for x in q), 'O51 site')
            for block in blocks:
                h = block[code % 3]
                code //= 3
                x,y,z = times(h,q)
                yield (x-10,y-4,z-2), mask([h])


def read(k, name):
    data = json.loads((HERE / (name+'.json')).read_text())
    centers = defaultdict(int)
    for p,m in records(k,data):
        p = tuple(p)
        check(len(p) == 3 and all(type(x) is int for x in p), 'invalid center', p)
        check(0 < m <= FULL and not centers[p] & m, 'bad mask', p)
        centers[p] |= m
    if k == 7:
        raw = json.loads((HERE / 'octa7.json').read_text())
        check(raw == [[list(p),list(f)] for p,m in sorted(centers.items())
                      for j,f in enumerate(FLAGS) if (m >> j) & 1], 'O7 encoding')
    return centers


@lru_cache(None)
def rotate(g, m):
    return mask(times(g,f) for j,f in enumerate(FLAGS) if (m >> j) & 1)


def orientation(g):
    v = list(map(abs,g))
    check(sorted(v) == list(ID), 'nonorthogonal part', g)
    inversions = sum(v[i] > v[j] for i in range(3) for j in range(i+1,3))
    return (-1)**inversions * (g[0]*g[1]*g[2] // 6)


def touching_vertices(n, p, m):
    if p[0] % 2:
        candidates = product([-1,1],repeat=3)
    else:
        candidates = (tuple(s*int(i==j) for i in range(3))
                      for s in (2,-2) for j in range(3))
    for d in candidates:
        w = tuple((x+y)//2 for x,y in zip(p,d))
        if (sum(w)-n) % 2:
            continue
        for j,f in enumerate(FLAGS):
            if not ((m >> j) & 1):
                continue
            if any(x*y < 0 for x,y in zip(d,f)):
                continue
            by_rank = sorted(zip(map(abs,f),map(abs,d)))
            if by_rank[0][1] >= by_rank[1][1] >= by_rank[2][1]:
                yield w
                break


def component_count(n, centers):
    representative = {}
    parent = {p:p for p in centers}

    def root(p):
        while p != parent[p]:
            parent[p] = parent[parent[p]]
            p = parent[p]
        return p
    for p,m in centers.items():
        for v in touching_vertices(n,p,m):
            parent[root(p)] = root(representative.setdefault(v,p))
    return len({root(p) for p in parent})


def verify(k):
    n,name = CASES[k]
    positions = list(maps(k))
    check(len(positions) == len(set(positions)) == k, 'placement count')
    centers = read(k,name)
    reversed_count = 0
    target = defaultdict(int)
    for g,t in positions:
        reversed_count += orientation(g) < 0
        check(sum(t) % 2 == 0, 'lattice parity')
        for p,m in centers.items():
            q = tuple(x+2*y for x,y in zip(times(g,p),t))
            bits = rotate(g,m)
            check(all((x-q[0]) % 2 == 0 for x in q)
                  and (q[0] % 2 or (sum(q)//2-n) % 2)
                  and sum(map(abs,q)) < 2*n, 'outside', q)
            check(target[q] & bits == 0, 'overlap', q)
            target[q] |= bits
    # Every target cell is full. The numbers of octahedra and tetrahedra
    # in the whole octahedron are respectively (2n^3+n)/3 and 4(n^3-n)/3.
    check(all(m == FULL for m in target.values()), 'incomplete cells')
    check(sum(p[0] % 2 == 0 for p in target) == (2*n**3+n)//3, 'octahedra')
    check(sum(p[0] % 2 != 0 for p in target) == 4*(n**3-n)//3, 'tetrahedra')
    components = component_count(n,centers)
    if k in (5,7,21):
        check(components == 1, 'vertex contacts', components)
    print('PASS O%d n=%d prototype_centers=%d flags=%d x %d = %d '
          'reversing=%d vertex_components=%d' %
          (k,n,len(centers),sum(bin(m).count('1') for m in centers.values()),
           k,48*len(target),reversed_count,components),flush=True)


def models():
    with TemporaryDirectory(dir=HERE) as td:
        for stem,files in [('classify5',['families5.txt','counts5.txt']),
                           ('sieve17',['sieve17.txt'])]:
            binary = str(Path(td)/stem)
            subprocess.run(['c++','-std=c++17','-O3',stem+'.cpp','-o',binary],
                           cwd=HERE,check=True)
            result = subprocess.run([binary],cwd=HERE,capture_output=True,check=True)
            for data,filename in zip((result.stdout,result.stderr),files):
                check(data == (HERE/filename).read_bytes(), 'output mismatch',filename)
                print('PASS',stem,filename,flush=True)
    for command in (['verify13.py'],['verify_weights5.py'],['pair_filter.py'],
                    ['check25.py'],['check17.py','g4'],['check17.py','cadical195']):
        subprocess.run([sys.executable,'-B'] + command, cwd=HERE,check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--models',action='store_true',
                        help='also repeat the restricted-model computations')
    args = parser.parse_args()
    for size in CASES:
        verify(size)
    if args.models:
        models()
