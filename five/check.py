"""Integer verifier for the internally path-connected octahedron five-dissection.

Standard library only. Neither the SAT search nor the octa5 implementation is used.
All ranks are evaluated by comparing signed differences of fractional ranks.
"""
from itertools import permutations, product
from pathlib import Path
from collections import Counter
import zlib

ROOT = Path(__file__).resolve().parent
N = 20
RANKS = tuple(permutations(range(3)))
ORDERS = tuple(permutations(range(4)))
# Images of the three Cartesian unit vectors, followed by the translation.
POSES = (((1, 2, 3), (0, 0, 0)), ((3, 1, 2), (0, 0, 0)),
         ((2, 3, 1), (0, 0, 0)), ((-1, -2, 3), (-1, 1, 0)),
         ((1, 3, -2), (1, 0, -1)))

def require(truth, message):
    if not truth:
        raise ValueError(message)

def signed(p, v):
    w = [0, 0, 0]
    for i, j in enumerate(p):
        w[abs(j)-1] = v[i] if j > 0 else -v[i]
    return tuple(w)

def cells(n):
    # Enumerate integer parts and compute their Cartesian double centres.
    M = {}
    for i,j,k in product(range(n), repeat=3):
        for s in [1,2,3]:
            h = 2*n-s-i-j-k
            if 0 <= h < n:
                key = tuple(2*(i+x-n)+s for x in (j,k,h))
                require(key not in M, 'double centre used twice')
                M[key] = (i,j,k,h)
    return M

def order_rank(order):
    idx = tuple(order.index(i) for i in range(4))
    # Compare the squares. The index of y_i in the tuple is i-1.
    result = []
    for i in [1,2,3]:
        r = 0
        for j in [1,2,3]:
            if i == j:
                continue
            k = 6-i-j
            r += (idx[i]-idx[j])*(idx[0]-idx[k]) < 0
        result.append(r)
    return RANKS.index(tuple(result))

def tables():
    diag = ((1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1))
    rows = []
    for p,t in POSES:
        inv = sum(abs(x)>abs(y) for i,x in enumerate(p) for y in p[i+1:])
        require(sorted(map(abs,p)) == [1,2,3] and
                (inv+sum(x<0 for x in p))%2==0, 'motion is not proper')
        s = (-1)**sum(x<0 for x in p)
        sigma = tuple(diag.index(tuple(s*x for x in signed(p,v))) for v in diag)
        twot = tuple(sum(x*y for x,y in zip(d,t)) for d in diag)
        require(all(x%2==0 for x in twot), 'not a cell translation')
        ranks = tuple(RANKS.index(signed(tuple(map(abs,p)),r)) for r in RANKS)
        require(Counter(order_rank(q) for q in ORDERS) == Counter({i:4 for i in range(6)}),
                'rank classes')
        for q in ORDERS:
            image = tuple(sigma[j] for j in (q if s>0 else q[::-1]))
            require(order_rank(image)==ranks[order_rank(q)], 'bad rank transport')
        code = tuple(sum(1<<ranks[j] for j in range(6) if a>>j&1) for a in range(64))
        rows.append((p,t,s,sigma,tuple(x//2 for x in twot),code))
    return rows

def decode(path, count):
    raw=zlib.decompress(Path(path).read_bytes())
    require(raw and len(raw)%count==0 and max(raw)<64, 'seed size or mask')
    return [raw[i:i+count] for i in range(0,len(raw),count)]

def connected(B):
    todo = set(B)
    queue = [todo.pop()]
    for b in queue:
        for j,d in product(range(4), (-1,1)):
            q = list(b)
            q[j]+=d
            q = tuple(q)
            if q in todo:
                todo.remove(q)
                queue.append(q)
    require(not todo, f'disconnected, {len(todo)} cells outside the first component')
    return len(queue)

def verify(path=ROOT/'seed5.z'):
    M = cells(N)
    centers = sorted(M)
    records = decode(path,len(M))
    group = tables()
    B=set()
    for i,base in enumerate(records,1):
        used = {b:0 for b in M.values()}
        size = flags = 0
        for u,mask in zip(centers,base):
            if not mask:
                continue
            b = M[u]
            B.add(b)
            size += mask.bit_count()
            flags += mask.bit_count()*(8 if 2*N-sum(b)==2 else 4)
            for p,t,s,sigma,off,code in group:
                dest = list(off)
                for a,j in enumerate(sigma):
                    dest[j]+=b[a] if s==1 else N-1-b[a]
                z = tuple(dest)
                u1 = tuple(x+2*d for x,d in zip(signed(p,u),t))
                require(M.get(u1)==z,'coordinate disagreement or out of bounds')
                require(used[z]&code[mask]==0,'overlapping flags')
                used[z]|=code[mask]
        require(all(v==63 for v in used.values()),'missing ranks')
        print(f'PASS seed {i}: {size} rank regions = {flags} flags, multiplied by 5')
    # Every bit occurring in one seed can be relabelled to every rank.
    # Rank relabelling commutes with the coordinate actions and is transitive.
    for j in RANKS:
        require({tuple(h[x] for x in j) for h in RANKS}==set(RANKS),'transitivity')
    for p,t,s,sigma,off,code in group:
        for j,h in product(RANKS,repeat=2):
            p0 = tuple(map(abs,p))
            require(signed(p0,tuple(h[x] for x in j))==tuple(h[x] for x in signed(p0,j)),
                    'rank relabelling')
    print(f'PASS support: {connected(B)} face-connected whole cells. '
          f'Use {6*len(records)} bands, at most {2*6*len(records)*flags} convex blocks per part.')
    return B
if __name__=='__main__':
    verify()
