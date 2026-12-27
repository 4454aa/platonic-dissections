"""Exact checks for the optional-prototype-region reduction (Python >=3.10).

All gate coordinates are integer pairs a+b*q, q=(sqrt(5)-1)/2.
The background routine is from the adjacent golden/ directory.
"""
from collections import defaultdict
from dataclasses import dataclass
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'golden'))
from check_paths import tiles
from verify import roots, axes, dot, one, p, q, zero, Z, plus, sub

@dataclass(frozen=True)
class Number:
    a: int
    b: int = 0
    def __add__(self,v): return Number(self.a+v.a,self.b+v.b)
    def __neg__(self): return Number(-self.a,-self.b)
    def __sub__(self,v): return self+-v
    def __mul__(self,v): return Number(self.a*v.a+self.b*v.b,
                                       self.a*v.b+self.b*v.a-self.b*v.b)
    def __lt__(self,v):
        d = self-v
        return Z(d.a-d.b,d.b).sign()<0
    def floor(self):
        low,high = self.a-abs(self.b)-1,self.a+abs(self.b)+1
        while high-low>1:
            middle=(low+high)//2
            if self<Number(middle): high=middle
            else: low=middle
        return low

O,U,Q = Number(0),Number(1),Number(0,1)
W = Number(-63,102)
A = W*Q

def check_gate():
    power=U
    for _ in range(9): power=power*Q
    assert W==Number(3)*power
    assert O<A<W and Number(25)*W<U
    assert Number(3)*Q-Number(1)>W and Number(2)-Number(3)*Q>W
    assert Q>W and U-Q>W
    buckets=defaultdict(list)
    lengths=[]
    for side,a,b,lo,hi in [(-1,102,165,O,W-A),(1,165,267,W-A,W)]:
        assert Number(a,-b)==(A if side==-1 else A-W)
        x,y=O,0
        seq=[(x,y)]
        for delta_x,delta_y,n in [(Number(side),0,300),(-Q,1,b),(U,0,a),
                                 (O,1,300-b),(Number(-side),0,300)]:
            assert n>0 and n%3==0
            for _ in range(n):
                x+=delta_x; y+=delta_y
                seq.append((x,y))
        assert (x,y)==(Number(a,-b),300)
        lengths.append(len(seq)-1)
        for x,y in seq:
            # Different integer y levels are disjoint since W<1.
            left,right=x+lo,x+hi
            assert Number(-466)<left<right<Number(466)
            for j in range(left.floor(),right.floor()+1):
                for u,v in buckets[y,j]:
                    assert not max(left,u)<min(right,v)
                buckets[y,j].append((left,right))
    print('gate step counts',lengths,'all open sites disjoint')

def check_axes():
    v0=(one+one,zero,zero)
    v1=(q,one,-p)
    v2=sub(tuple(q*x for x in v1),v0)
    v4=sub(tuple(q*x for x in v0),v1)
    assert {v0,v1,v2,v4}<=roots|axes
    for ico in (False,True):
        def swap(u): return (u[0],u[2],u[1]) if ico else u
        normal=swap((zero,p,one))
        for v in (v0,v1,v2,v4):
            assert dot(swap(v),normal)==zero
        # No two holes in adjacent columns of a single grid coset.
        for j in range(-4,5):
            delta=normal[1]+Z(j)*normal[2]
            assert (Z(100)*delta*delta-normal[2]*normal[2]).sign()>0
        assert (Z(4)*normal[2]-normal[1]).sign()>0
    print('both regular bodies: directions and vertical separation passed')

def check_holes():
    count=0
    for left,right,row in product(range(3),range(3),range(2)):
        cells = [(i,j) for i,x in enumerate((left,right))
                 for j in range(-6+x,9+x) if i!=row or not 0<=j<3]
        assert len(cells)==27 and tiles(cells)
        count+=1
    print('two-row repairs',count)

def check_wires():
    # A center must cover both neighbors. Endpoints cannot be centers.
    for n in (3,6,9,12):
        answers=[]
        for mask in range(1<<(n-1)):
            used=[0]*(n+1)
            for i in range(1,n):
                if (mask>>(i-1))&1:
                    for j in (i-1,i,i+1): used[j]+=1
            if all(t==1 for t in used[1:-1]):
                answers.append((used[0],used[-1]))
        assert sorted(answers)==[(0,1),(1,0)]
    print('short wires: both endpoint states passed')

if __name__=='__main__':
    if not __debug__: raise SystemExit("Run without -O.")
    check_axes()
    check_gate()
    check_holes()
    check_wires()
