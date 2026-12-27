"""Exact local checks for D32. Python 3.10+, no solver required."""
import sys
from itertools import product
import apex, edge, face, vertex
from lib import A, Q, Tile, Book

SLIDES = {
    (-1,0): '800808000200000000002001003800000001000000506002030030000000003003500500000000020202707070000000',
    (-1,1): '000000026060700707000000000700060006070003000100000000020202707070000000000000020202707070000000',
    (1,0):  '004046000000400000001010400000000202007070010000000000020202707070000000000000020202707070000000',
    (1,1):  '004800600002000000600207000040002000403040000000000000016001000304600000070000000010700700001001',
}

def check_slides():
    for sign,r in product((-1,1),range(2)):
        V = set(product(range(8),range(2),range(6)))
        V ^= {(r,0,6 if sign<0 else 5),(r+2,0,0 if sign<0 else -1)}
        assert Tile(V).check(SLIDES[sign,r]) == (24,[])
    print('signed slides: 4 templates, 96 tripods',flush=True)

def constants():
    p = (A+1)/2
    assert (A+2)*(4-A*p) == p
    assert (A+2)*A*A == 5*(A+2)
    assert Q(48410,0,1000) < apex.PL < apex.PH < Q(48412,0,1000)
    assert 44 < apex.UL < apex.UH < 49 and apex.PH < 22*A
    assert len(list(face.states())) == 28
    assert len(face.transition()) == 39
    for l,a,b in face.transition():
        assert a%2 == b%2 == 0 and min(a,b) >= 10
        assert a+b > l+2+1+10+2
    # Initial coordinate offsets for the middle seams at the triple point.
    for n,answer in [(0,(8,8)),(2,(14,6)),(4,(12,12))]:
        for T in range((-edge.AH-A*(n+1)).floor(),-(Q(18)+A*n).floor()):
            l = 1+(2*n-T-3)%8
            S = T+2+l
            Y = n+8*((S-2*n)//16)
            assert (-Y,Y-S) == answer

def verify():
    if not __debug__:
        raise SystemExit('Run without -O')
    constants()
    check_slides()
    families = {
        face: ('base','upper','lower','transition'),
        edge: ('double6','tricore','triarm4'),
        apex: ('gate','low','pure'),
    }
    names = ['base','upper','lower','transition','double6','tricore','triarm4',
             'minor','arms','central','gate','low','pure','end']
    want = sys.argv[1:] or names
    if 'central' in want and 'arms' not in want:
        want = ['arms'] + want
    assert all(k in names for k in want)
    total = [4,96,0]
    for kind in names:
        if kind not in want:
            continue
        if kind == 'central':
            w = Book('elbow')
            extra = Book('refit')
        else:
            w = Book(kind)
        if kind == 'minor':
            vertex.verify_minor(w)
        elif kind == 'arms':
            stars = vertex.collect_releases(w)
            xfer = vertex.verify_arms(w)
        elif kind == 'central':
            vertex.verify_elbow(w,extra,xfer,stars)
            extra.close()
            total = [a+b for a,b in zip(total,(extra.n,extra.stars,extra.ports))]
        elif kind == 'end':
            apex.verify_end(w)
        elif kind == 'low':
            apex.verify_low(w)
        else:
            module, = [p for p,keys in families.items() if kind in keys]
            for key,tile in module.cases(kind):
                w.verify(key,tile)
        w.close()
        total = [a+b for a,b in zip(total,(w.n,w.stars,w.ports))]
    print(('all' if not sys.argv[1:] else 'selected')+
          ' checks passed: {} templates, {} tripods, {} signed ports'.format(*total))

if __name__ == '__main__':
    verify()
