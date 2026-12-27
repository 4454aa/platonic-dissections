"""Exact bounded-complexity search for a solid Platonic polyhedron.

Python >= 3.10. Printing SMT-LIB needs no packages. Optional --solve needs
z3-solver. The instance is for *at most* t tetrahedra per copy. A negative
answer is local to that bound. Only the five solids T, C, O, D, I are used.
"""
import argparse
from itertools import combinations, product
from math import comb, prod
from pathlib import Path

from check_flags import Z, U, P, Q, orbit, mul, vecneg

N = orbit((U, U, U))
O = orbit((U, Z, Z))
D = N | orbit((Z, Q, P))
I = orbit((Z, P, U))
T = {v for v in N if prod(x[0] for x in v) == 1}
# Vertices, outer normals, common plane height and six times volume.
SOLIDS = {
    'T': (T, {vecneg(v) for v in T}, U, (16, 0)),
    'C': (N, O, U, (48, 0)),
    'O': (O, N, U, (8, 0)),
    'D': (D, I, mul(P, P), (48, 24)),
    'I': (I, D, mul(P, P), (40, 40)),
}

def convex_bound(solid, k, r=1):
    """A sufficient number of tetrahedra to test for a decomposition
    into <= r convex sets per copy. The converse needs convexity constraints.
    """
    if k < 1 or r < 1:
        raise ValueError("k and r must be positive")
    h = len(SOLIDS[solid][1]) + (k-1)*r*r
    return (4*h-12) * (1 if r == 1 else sum(comb(h,i) for i in range(4)))

def term(op, *args):
    return '(' + op + ' ' + ' '.join(map(str,args)) + ')'

def num(x):
    return str(x) if x >= 0 else term('-',-x)

def times(*args):
    if '0' in args: return '0'
    rest = [x for x in args if x != '1']
    return '1' if not rest else rest[0] if len(rest)==1 else term('*',*rest)

def plus(*args):
    rest = [x for x in args if x != '0']
    return '0' if not rest else rest[0] if len(rest)==1 else term('+',*rest)

def scalar(v):
    a,b = v
    return plus(num(a),times(num(b),'phi'))

def dot(a,b):
    return plus(*(times(x,y) for x,y in zip(a,b,strict=True)))

def cross(b,c):
    return [term('-', times(b[i-2],c[i-1]), times(b[i-1],c[i-2])) for i in range(3)]

class Instance:
    def __init__(self, solid, k, t, proper=False):
        if solid not in SOLIDS or k<1 or t<1:
            raise ValueError("Expected a solid T/C/O/D/I and positive k,t")
        self.solid,self.k,self.t = solid,k,t
        self.lines = [f"; {solid}, k={k}, tetrahedra per copy <= {t}, proper={proper}",
                      "(set-logic QF_NRA)"]
        vertices,normals,height,volume6 = SOLIDS[solid]
        if solid in ('I','D'):
            self.var('phi')
            self.require('=',times('phi','phi'),plus('phi','1'))
            self.require('>', 'phi', '1')
        planes = [tuple(map(scalar,n)) for n in sorted(normals)]
        self.base = [[self.vector(f'x_{j}_{l}') for l in range(4)] for j in range(t)]
        volumes = []
        for j,(a,*others) in enumerate(self.base):
            offsets = [[term('-',x,y) for x,y in zip(p,a)] for p in others]
            a1,b1,c1 = offsets
            prod1 = [self.define(f'area_{j}_{i}',value) for i,value in enumerate(cross(b1,c1))]
            v = self.define(f'v_{j}',dot(a1,prod1))
            volumes.append(v)
            self.require('>',v,'0')
        self.require('=',times(str(k),plus(*volumes)),scalar(volume6))
        self.copies = [self.base]
        self.maps = []
        for i in range(1,k):
            rows = [self.vector(f'a_{i}_{u}') for u in range(3)]
            shift = self.vector(f'b_{i}')
            self.maps.append((rows,shift))
            for u,row in enumerate(rows):
                for w in range(u+1):
                    self.require('=',dot(row,rows[w]),int(u==w))
            if proper:
                for value,ref in zip(cross(rows[0],rows[1]),rows[2]):
                    self.require('=',value,ref)
            def point(j,l,p):
                return [self.define(f'y_{i}_{j}_{l}_{u}',plus(b,dot(a,p)))
                        for u,(a,b) in enumerate(zip(rows,shift))]
            self.copies.append([[point(j,l,p) for l,p in enumerate(b)]
                                for j,b in enumerate(self.base)])
        for copy in self.copies:
            for simplex in copy:
                for p in simplex:
                    for n in planes:
                        self.require('<=',dot(n,p),scalar(height))
        # Every extreme point must literally occur. By relabelling copies,
        # tetrahedra and vertices we may put the first one at base[0][0].
        corners = [p for copy in self.copies for tet in copy for p in tet]
        # Each tetrahedron in a nontrivial tiling has at most three
        # exterior faces. A convex boundary with v vertices needs at
        # least 2v-4 triangles, even without face-to-face compatibility.
        if len(corners) < len(vertices) or (k*t>1 and 3*k*t < 2*len(vertices)-4):
            self.lines.append('(assert false)')
        for j,v in enumerate(sorted(vertices)):
            vec = tuple(map(scalar,v))
            if j == 0:
                for x,y in zip(self.base[0][0],vec):
                    self.require('=',x,y)
            else:
                self.require('or',*(term('and',*(term('=',x,y) for x,y in zip(p,vec)))
                                    for p in corners[1:]))
        # Inside one copy the same separation holds after every isometry.
        for u,v in combinations(range(t),2):
            self.separate(f'int_{u}_{v}',self.base[u],self.base[v])
        for i,j in combinations(range(k),2):
            for u,v in product(range(t),repeat=2):
                self.separate(f'ext_{i}_{j}_{u}_{v}',self.copies[i][u],self.copies[j][v])

    def var(self,name):
        self.lines.append(f'(declare-fun {name} () Real)')
        return name

    def vector(self,name):
        return [self.var(f'{name}_{u}') for u in range(3)]

    def define(self,name,expr):
        # Separate constrained reals keep the expanded polynomial degree <= 2.
        self.var(name)
        self.require('=',name,expr)
        return name

    def require(self,op,*args):
        self.lines.append(term('assert',term(op,*args)))

    def separate(self,name,A,B):
        n = self.vector('n_'+name)
        b = self.var('c_'+name)
        self.require('>',dot(n,n),'0')
        for p in A: self.require('<=',dot(n,p),b)
        for p in B: self.require('>=',dot(n,p),b)

    def smt2(self):
        return '\n'.join([*self.lines,'(check-sat)',''])

    def solve(self,timeout_ms=None):
        import z3
        solver = z3.SolverFor('QF_NRA')
        if timeout_ms is not None: solver.set(timeout=timeout_ms)
        solver.from_string(self.smt2())
        return str(solver.check())

if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('solid',choices=SOLIDS)
    cli.add_argument('k',type=int)
    cli.add_argument('t',type=int)
    cli.add_argument('--proper',action='store_true')
    cli.add_argument('--out',type=Path)
    cli.add_argument('--solve',action='store_true')
    cli.add_argument('--timeout-ms',type=int)
    args=cli.parse_args()
    if args.k < 1 or args.t < 1: cli.error('k and t must be positive')
    ins=Instance(args.solid,args.k,args.t,args.proper)
    if args.out: args.out.write_text(ins.smt2(),encoding='utf-8')
    if args.solve:
        verdict=ins.solve(args.timeout_ms)
        print(f'{verdict}  (only for {args.solid}, k={args.k}, t<={args.t}, proper={args.proper})')
    elif not args.out: print(ins.smt2(),end='')
