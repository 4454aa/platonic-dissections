"""Check O27/O51 by counting preimages of target sectors and by matching actual faces."""
from itertools import combinations, permutations, product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads((ROOT / path).read_text())


def board(n):
    # Enumerate unit cubes and integer lattice points. Keep whole cells only.
    inside = {p for p in product(range(-n, n+1), repeat=3)
              if sum(map(abs, p)) <= n and (sum(p)-n) % 2 == 0}
    vertices = {}
    steps = list(set(permutations((1,0,0))) | set(permutations((-1,0,0))))
    for x, y, z in product(range(-n, n+1), repeat=3):
        if (x+y+z-n) % 2 and abs(x)+abs(y)+abs(z) < n:
            vs = tuple((x+a,y+b,z+c) for a,b,c in steps)
            assert set(vs) <= inside
            vertices[2*x,2*y,2*z] = vs
        # Each cube has four possible vertices of the required parity.
        u = [(x+a,y+b,z+c) for a,b,c in product((0,1),repeat=3)
             if (x+a,y+b,z+c) in inside]
        if len(u) == 4:
            vertices[2*x+1,2*y+1,2*z+1] = tuple(u)
    assert sum(len(v) == 6 for v in vertices.values()) == (2*n**3+n)//3
    assert sum(len(v) == 4 for v in vertices.values()) == 4*(n**3-n)//3
    return vertices


def graph(vertices, support):
    triangles = {}
    parent = {p:p for p in support}
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    pairs = 0
    for p in support:
        for face in combinations(sorted(vertices[p]), 3):
            if not all(sum((a-b)**2 for a,b in zip(u,v)) == 2
                       for u,v in combinations(face, 2)):
                continue
            if face in triangles:
                a,b = find(p), find(triangles[face])
                parent[a] = b
                pairs += 1
            else:
                triangles[face] = p
    assert len({find(x) for x in support}) == 1
    assert (len(support), pairs) == (23099, 50859)
    print("PASS O27 actual shared faces:", pairs, "on", len(support), "cells")


def check(k):
    n, V = (27, (6,0,-2)) if k == 27 else (34, (10,4,2))
    vertices = board(n)
    points = sorted(vertices)
    def coset(a,b,c):
        shift = (b,c,a) if k == 27 else (-b,c,-a)
        twice = (c,a,b) if k == 27 else (-c,-a,b)
        return tuple(sorted(((a,b,c), shift, twice)))
    blocks = set()
    for p in permutations((1,2,3)):
        orient = (p[1]-p[0])*(p[2]-p[0])*(p[2]-p[1])
        for a,b,c in product([-1,1],repeat=3):
            if k == 51 or orient*a*b*c > 0:
                blocks.add(coset(a*p[0], b*p[1], c*p[2]))
    blocks = sorted(blocks)
    assert 3*len(blocks) == k-3
    # Codes are decoded directly as (prototype center, orientation) pairs.
    def apply(h, p):
        return tuple(p[a-1] if a>0 else -p[-1-a] for a in h)
    def source(h, q):
        x,y,z = apply(h,q)
        return x-V[0], y-V[1], z-V[2]
    def test(stars):
        pieces = {h:set() for block in blocks for h in block}
        for center, code in stars:
            assert center in vertices and type(code) is int
            for block in blocks:
                code, index = divmod(code,3)
                h = block[index]
                p = source(h,center)
                assert p in vertices and p not in pieces[h]
                pieces[h].add(p)
            assert code == 0
        assert sum(map(len,pieces.values()))*k == len(points)*(k-3)
        # For target (g q, g), the unshifted preimages are (h q, h)
        # for every h. Translated preimages use exactly the block containing g.
        for q in points:
            ordinary = 0
            counts = []
            for block in blocks:
                shifted = 0
                for h in block:
                    x,y,z = apply(h,q)
                    ordinary += (x,y,z) in pieces[h]
                    shifted += (x-V[0],y-V[1],z-V[2]) in pieces[h]
                counts.append(shifted)
            assert all(ordinary+c == 1 for c in counts)
        return set().union(*pieces.values())

    base = test(((x,y,z),m) for x,y,z,m in read(f"octa5/octa{k}.json"))
    assert len(base) == (11240 if k == 27 else 13185)
    print(f"PASS O{k} single table:", len(points)*(k-3), "targets", flush=True)
    if k == 27:
        groups = read('connected/O27.json')
        assert list(map(len,groups)) == [9,3,2]
        support = set()
        for j in range(9):
            stars = []
            for residue,rows in zip([0,1,3],groups):
                for word in rows[j % len(rows)]:
                    index,m = divmod(word,3**8)
                    assert 0 <= index < len(points) and sum(points[index])%4 == residue
                    stars.append((points[index],m))
            support.update(test(stars))
        print("PASS O27 mixed construction: 9 x", 24*len(points), "targets")
        graph(vertices, support)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Use Python without -O")
    check(27)
    check(51)
