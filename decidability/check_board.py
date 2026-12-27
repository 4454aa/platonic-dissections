"""Finite checks for rational-board.md. Python 3.10+, standard library."""
from itertools import product
from collections import Counter

LIFT = [
 ((1,1),(0,0),(2,0)),
 ((3,1),(4,2),(2,2)),
 ((5,1),(4,0),(6,0)),
 ((2,1),(1,0),(1,2)),
 ((4,1),(3,0),(3,2)),
 ((6,1),(5,0),(5,2))]

def cover(cells,tiles):
    for p,a,b in tiles:
        signs=set()
        for q in (a,b):
            x,y=q[0]-p[0],q[1]-p[1]
            assert abs(x)==abs(y)==1
            signs.add(x*y)
        assert signs=={1,-1}
        for q in (p,a,b):
            cells.remove(q)
    assert not cells

def patches():
    for h in [2,3]:
        B=set(product(range(1,7),range(h)))
        if h==2:
            cover(B.copy(), [((i,j),(i-1,1-j),(i+1,1-j))
                            for i,j in product([2,5],[0,1])])
        else:
            cover(B.copy(), [((i,1),(i+(-1)**(i+1),0),(i+(-1)**(i+1),2))
                             for i in range(1,7)])
        for a in (0,h-1):
            b=a if h==2 else 2-a
            if h==2:
                tiles=[]
                for start,y in [(0,a),(1,a)]:
                    path=[(start+i,y^(i%2)) for i in range(6)]
                    tiles.extend((path[j],path[j-1],path[j+1]) for j in (1,4))
            else:
                tiles=[tuple((x,2-y if a else y) for x,y in triple)
                       for triple in LIFT]
            cover((B-{(6,b)})|{(0,a)},tiles)

def chains():
    def ok(n,L):
        # On a two-row strip each component is a simple path.
        pos=[-1]+sorted(L)+[n]
        return all((v-u)%3==1 for u,v in zip(pos,pos[1:]))
    for gap in (4,10,2002):
        n=3*gap
        assert n%6==0
        P=range(0,n,gap)
        for mask in product([0,1],repeat=3):
            assert ok(n,[i for i,b in zip(P,mask) if b])==(sum(mask)%3==0)
    for gap in (3,9,2001):
        A=[i*(2*gap+4) for i in range(3)]
        B=[i+gap for i in A]
        assert [i%6 for i in A]==[0,4,2]
        assert [i%6 for i in B]==[3,1,5]
        n=B[-1]+6-B[-1]%6
        for a,b in product([0,1],repeat=2):
            assert ok(n,a*A+b*B)==(not (a and b))
    # A mixed center takes 1 interior site, a normal end supplies 0 or 1.
    for mixed in (False,True):
        for u in ([-1] if mixed else [0,1]):
            for v in [0,1]:
                assert ((-1+u+v)%3==0)==(not mixed and u+v==1)

def replication():
    for r in range(1,22):
        ends=Counter()
        same={i:{i} for i in range(r)}
        for i,c in product(range(r),range(3)):
            ends['b',i,c,c]+=1
            for name,k,color in [('a',i,(c+1)%3),('d',(i+(c==0))%r,(c+2)%3)]:
                ends['b',i,c,color]+=1
                ends[name,k,color]+=1
                if name=='d':
                    same[k].add(i)
                    same[i].add(k)
        assert len(ends)==15*r and set(ends.values())=={1}
        known={0}
        for _ in range(r):
            known.update(set.union(*(same[i] for i in known)))
        assert len(known)==r
    for parity in product(range(2),repeat=2):
        assert len({(x%3,y%3) for x,y in product(range(6),repeat=2)
                    if (x%2,y%2)==parity})==9

def corners():
    # Coordinates in thousandths. The q-steps are *outer* interval bounds.
    # The H and V bands need only be within 4 of the common port locally.
    D = (100000, 100000)
    q = (1414, 1415)
    narrow, wide = (-50, 50), (-4000, 4000)
    def signed(x, sign):
        return x if sign == 1 else (-x[1], -x[0])
    def add(x, y):
        return x[0]+y[0], x[1]+y[1]
    def meets(x, y):
        return max(x[0],y[0]) < min(x[1],y[1])
    def within(x, y):
        return y[0] <= x[0] <= x[1] <= y[1]
    contacts = set()
    for u,v in product(range(-4,5),repeat=2):
        hx = add(narrow,(100000*u,)*2)
        vy = add(narrow,(100000*v,)*2)
        assert (meets(hx,wide) and meets(wide,vy)) == (u==v==0)
        for axis,s,t in product(range(2),(-1,1),(-1,1)):
            dx,dy = (D,q) if not axis else (q,D)
            xx,yy = add(hx,signed(dx,s)),add(wide,signed(dy,t))
            if meets(xx,wide) and meets(yy,vy):
                contacts.add((u,v,axis))
                if axis == 0:   # The V-side point must be inside the port.
                    assert v==0 and within(xx,narrow)
                else:           # The H-side point must be inside the port.
                    assert u==0 and within(add(vy,signed(dy,-t)),narrow)
    assert contacts == {(-1,0,0),(1,0,0),(0,-1,1),(0,1,1)}
    # Pick a rational interval enclosing exactly the requested second row.
    for axis,direction,hand in product(range(2),(-1,1),(-1,1)):
        side = hand*direction
        band = signed((-1000,2400),side)
        assert 2*q[1] < band[1]-band[0] < 3*q[0]
        assert within(narrow,band)
        for i in (-2,-1,1,2):
            row = add(narrow,signed((abs(i)*q[0],abs(i)*q[1]),1 if i>0 else -1))
            if i == side:
                assert within(row,band)
                step = (direction,i) if not axis else (i,direction)
                assert step[0]*step[1] == hand
            else:
                assert not meets(row,band)

if __name__=='__main__':
    if not __debug__: raise SystemExit("Run without -O.")
    patches()
    chains()
    replication()
    corners()
    print('board checks: 6 local covers, two chains, mixed centers, 21 replication sizes, residues and corners')
