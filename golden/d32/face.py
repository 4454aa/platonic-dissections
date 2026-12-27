"""D32. The three planar walls, the auxiliary middle seams and E-prefixes."""
from lib import *

WALL = (((6,6,7,7,7,7,6,6), (5,5,6,6,6,7,5,4)),
        ((7,7,8,8,8,8,7,7), (5,5,6,6,6,6,5,5)))
END = ((5,3,2,1), (5,3,1,0))
PRE = ((2,3,3,3), (1,2,3,3))
ALT = ((2,4,5,5), (2,4,5,5))
def prefix(n, t, e, special=False):
    i = n%2
    return ((0,)*4 + (ALT if special else PRE)[i] + (5,))[t+e*i]

def strip(C):
    return Tile((i,t,-i-t-w) for i,row in enumerate(C) for t,d in enumerate(row)
                for w in range(d))

def wall(g, k, dy, D):
    return Tile((i,t,w) for i,t in product(range(2),range(8))
                for w in range(-D,1-t-i*(g+1)-WALL[(k if i else g)-1][i][(t+i*dy)%8]))

def states():
    for r,g,k,dy,dz in product(range(3), (1,2), (1,2), range(2), range(2)):
        h = r+g-dy-dz
        if 0 <= h <= 2 and g+k <= 3:
            yield (r,g,h,k,dy,dz)

def base():
    for i,C in enumerate((*WALL, END, PRE, ALT)):
        yield tag('strip', i), strip(C)
    for (g,k),e,D in product(((1,1),(1,2),(2,1)), range(2), (18,19)):
        yield tag('wall',g,k,e,D), wall(g,k,e,D)
    for kind,ls in [('m',range(1,9)), ('c',range(18,26))]:
        for l,r,g in product(ls,range(3),(1,2)):
            S = mask(kind,l,r,g)
            # The masks must be on the correct side of every slanted facet.
            for i,u,v in S:
                d = u+v-l-r-i if kind == 'm' else l-r-i-u-v
                assert 0 <= i <= 1 and 0 <= d <= 10
                if kind == 'm':
                    assert max(u,v)+i < 22
            if kind == 'c':
                for j in (0,1):
                    assert {l-r-1-u-v for i,u,v in S if i and (u,v)[j] == 0} == set(range(5))
            yield tag('E',kind,l,r,g), Tile(S)

Z = json.loads(zlib.decompress((HERE/'masks.z').read_bytes()))
@lru_cache(None)
def mask(kind,l,r,g):
    L = Z[tag(kind,l,r,g)]
    return frozenset((t//4096, t//64%64, t%64) for t in L)

def lower(l,e,axis,Rx=30,Ry=22,off=8):
    # u=A_y-1-y, v=A_z-1-z.  Axis is either the primary exit
    # (1/2), or the two projected cutoffs for the transition part.
    r,g,h,k,dy,dz = e
    if axis == 1:
        Rx,Ry = Ry,Rx
    V = set()
    corners = isinstance(axis,tuple)
    for i,u,v in product(range(2),range(Rx),range(Ry)):
        if corners and u>=axis[0] and v>=axis[1]:
            continue
        d = u+v-l-r-i*(g+1)
        if d < 0:
            continue
        if not i:
            if (0,u,v) in mask('m',l,r,g):
                continue
        elif u < dy or v < dz:
            if d < 5:
                continue
        elif (1,u-dy,v-dz) in mask('m',l,h,k):
            continue
        V.add((i,u-Rx,v-Ry))
    def slots(p):
        i,u,v = p
        if corners:
            if u == -1 and v+Ry < axis[1]:
                return 1
            if v == -1 and u+Rx < axis[0]:
                return 2
        elif p[axis] == -1 and (v+Ry if axis == 1 else u+Rx) >= off:
            return axis
    return Tile(V,slots)

def upper(l,e,bias):
    r,g,h,k,dy,dz = e
    a = 2*((l-14)//4) + 8 + bias*4
    b = a - bias*8
    V = set()
    for i in range(2):
        for u in range(-8,l+9):
            for v in range(-8,l-r-i*(g+1)-u+1):
                t,w = u+dy*i,v+dz*i
                d = l-r-i*(g+1)-u-v
                if min(t,w) < 0:
                    if d < WALL[(k if i else g)-1][i][min(t,w)%8]:
                        continue
                elif (i,t,w) in (mask('c',l,h,k) if i else mask('c',l,r,g)):
                    continue
                V.add((1-i,u+8,v+8))
    leave = set(product(range(2),range(a),range(b)))
    assert leave <= V
    def slots(p):
        i,u,v = p
        if i == 1 and u < a+2 and v < b+2:
            return 0
    return Tile(V-leave,slots)

def transition():
    # p0 = -sqrt(5) * xi.  Only need to consider j up to 15
    # because A_y or A_z >= (T+3-8)/2 >= j*sqrt(5)-4 afterwards.
    cases = set()
    for j in range(1,16):
        n = -2*j
        for iv in breaks(-A,Q(0),(0,n)):
            p0 = mid(iv)
            Y = 2*((p0.floor()-14)//4)+2
            T = (p0-A*n).floor()
            l = 1+(2*n-T-3)%8
            S = T+2+l
            C = n+8*((S-2*n)//16)
            D = S-C
            assert 0 <= D-C <= 8
            if C-Y < 30:
                cases.add((l,C-Y,D-Y))
    return sorted(cases)

def cases(kind):
    if kind == 'base':
        yield from base()
    elif kind == 'upper':
        for l,bias,(j,e) in product(range(18,26),range(2),enumerate(states())):
            yield tag(l,bias,j), upper(l,e,bias)
    elif kind == 'lower':
        for l,axis,(j,e) in product(range(1,9),(1,2),enumerate(states())):
            d = 30 if l==8 and axis==1 and j in (10,22,27) else 22
            yield tag(l,axis,j), lower(l,e,axis,Ry=d)
    elif kind == 'transition':
        for (l,a,b),(j,e) in product(transition(),enumerate(states())):
            if l == 8 and a == b == 12 and j == 25:
                # r=2, g=1, k=2 forces eta+zeta>2-2*(sqrt(5)-2).
                # But dz=0 gives eta+zeta<2-q.
                assert e == (2,1,2,2,1,0) and q > 2*(A-2)
                continue
            R = max(22,b)
            yield tag(l,a,b,j), lower(l,e,(a,b),R,R)
    else:
        raise ValueError(kind)

if __name__ == '__main__':
    import sys
    from find import Writer
    print('transition',transition(),len(list(states())),flush=True)
    for kind in sys.argv[1:]:
        w = Writer(kind)
        for i,(key,tile) in enumerate(cases(kind)):
            w.store(key,tile)
            if i%100 == 99:
                print(kind,i+1,flush=True)
        w.close()
