"""Exercise the emitted SMT constraints on exact solutions, with no solver needed.
Use --z3 for additional small solver calls, some with fixed coordinates.
"""
from argparse import ArgumentParser
from functools import reduce
from itertools import combinations, product
from math import prod
import re
from bounded import Instance, SOLIDS, convex_bound
from check_flags import Z,U,P,sign,dot,cross,add,neg,mul,sub,vecneg

ORIGIN = (Z,)*3
def det(tet):
    v,w,x = [sub(p,tet[0]) for p in tet[1:]]
    return dot(v,cross(w,x))


def order(tet):
    A,B,C,D = tet
    d = sign(det(tet))
    assert d != 0
    return (A,B,C,D) if d>0 else (A,B,D,C)


def pyramids(name):
    V, normals, h, expected = SOLIDS[name]
    faces = [{v for v in V if dot(v,n)==h} for n in sorted(normals)]
    assert all(sign(add(dot(v,n),neg(h)))<=0 for v in V for n in normals)
    edges = {frozenset((v,w)) for v,w in combinations(V,2)
             if sum(v in F and w in F for F in faces)==2}
    tets = []
    for F in faces:
        start = min(F)
        ring = [start]
        while len(ring)<len(F):
            reach = [v for v in F if v not in ring and frozenset((v,ring[-1])) in edges]
            ring.append(min(reach))
        assert frozenset((ring[0],ring[-1])) in edges
        tets.extend(order((start,ORIGIN,b,c)) for b,c in zip(ring[1:],ring[2:]))
    assert len(tets)==2*len(V)-4
    assert reduce(add,map(det,tets),Z)==expected
    tets.sort()
    assert tets[0][0]==min(V)
    return tets


def separating(A,B):
    # In the cone triangulation and in our two-cut example a plane through
    # the origin and two noncollinear corners always separates the two cells.
    for x,y in combinations(dict.fromkeys(A+B),2):
        n = cross(x,y)
        if n == ORIGIN:
            continue
        for v in (n,vecneg(n)):
            if (all(sign(dot(v,p))<=0 for p in A)
                    and all(sign(dot(v,p))>=0 for p in B)):
                return v
    raise ValueError((A,B))


def parse(expr):
    stack = [[]]
    for a in re.findall(r'\(|\)|[^()\s]+',expr):
        if a=="(":
            stack.append([])
        elif a==")":
            k=stack.pop()
            stack[-1].append(k)
        else:
            stack[-1].append(a)
    assert len(stack)==1 and len(stack[0])==1
    return stack[0][0]


def evaluate(node,vals):
    if isinstance(node,str):
        if node.isdigit():return (int(node),0),0
        if node == "false":return False,0
        return vals[node],1
    op,*children=node
    parts = [evaluate(a,vals) for a in children]
    L = [p[0] for p in parts]
    d = max(p[1] for p in parts)
    if op=="*":return reduce(mul,L),sum(p[1] for p in parts)
    if op=="+":return reduce(add,L),d
    if op=="-":return (neg(L[0]) if len(L)==1 else add(L[0],neg(L[1]))),d
    if op=="=":return L[0]==L[1],d
    if op=="or":return any(L),d
    if op=="and":return all(L),d
    s = sign(add(L[0],neg(L[1])))
    return {"<=":s<=0,">=":s>=0,">":s>0,"<":s<0}[op],d


def validate(ins,tets,maps=()):
    vals={"phi":P} if ins.solid in ("D","I") else {}
    def put(keys,vs):
        vals.update(zip(keys,vs,strict=True))
    for simplex,tet in zip(ins.base,tets,strict=True):
        for point,c in zip(simplex,tet):
            put(point,c)
    copies = [tets]
    for (rows,shift),(A,b) in zip(ins.maps,maps,strict=True):
        put(shift,b)
        for keys,row in zip(rows,A):put(keys,row)
        copies.append([tuple(tuple(add(dot(r,p),s) for r,s in zip(A,b)) for p in t)
                       for t in tets])
    def sep(prefix,A,B):
        n=separating(A,B)
        put([f'n_{prefix}_{i}' for i in range(3)],n)
        vals['c_'+prefix]=Z
    for u,v in combinations(range(ins.t),2):
        sep(f'int_{u}_{v}',tets[u],tets[v])
    for i,j in combinations(range(ins.k),2):
        for u,v in product(range(ins.t),repeat=2):
            sep(f'ext_{i}_{j}_{u}_{v}',copies[i][u],copies[j][v])
    declared=set()
    checked=0
    for line in ins.smt2().splitlines():
        if not line or line.startswith(';'):continue
        node = parse(line)
        if node[0]=='declare-fun':
            assert node[1] not in declared
            declared.add(node[1])
        if node[0]!='assert':continue
        expr=node[1]
        if (isinstance(expr,list) and expr[0]=='=' and isinstance(expr[1],str)
                and expr[1] not in vals):
            assert expr[1].startswith(('area_','v_','y_'))
            vals[expr[1]]=evaluate(expr[2],vals)[0]
        ok,degree=evaluate(expr,vals)
        assert degree<=2 and ok, (line,degree)
        checked+=1
    assert declared==vals.keys()
    return checked


def check(z3=False):
    for key in SOLIDS:
        cells = pyramids(key)
        ins=Instance(key,1,len(cells))
        n=validate(ins,cells)
        print(key, "verified six times volume",SOLIDS[key][3], "cells",len(cells),"assertions",n)
        assert convex_bound(key,1,1)>=len(cells) or key=='T'
    a,b,c,d=sorted(SOLIDS['T'][0])
    cell=order((a,c,d,(neg(U),Z,Z)))
    assert sign(det(cell))>0 and det(cell)==(8,0)
    half_turn=((U,Z,Z),(Z,neg(U),Z),(Z,Z,neg(U)))
    mirror=((U,Z,Z),(Z,Z,U),(Z,U,Z))
    total=0
    for proper,A in ((True,half_turn),(False,mirror)):
        ins=Instance("T",2,1,proper)
        total+=validate(ins,[cell],[(A,ORIGIN)])
        if z3:
            for keys,pt in zip(ins.base[0],cell):
                for name,q in zip(keys,pt):
                    ins.require('=',name,str(q[0]) if q[0]>=0 else "(- 1)")
            for keys,pt in zip(ins.maps[0][0],A):
                for name,q in zip(keys,pt):
                    ins.require('=',name,str(q[0]) if q[0]>=0 else "(- 1)")
            for name in ins.maps[0][1]:ins.require('=',name,'0')
            assert ins.solve(10000)=='sat'
    print("T two copies with one tetrahedron, rotation and mirror, assertions",total)
    if z3:
        for solid,k,t,proper,want in [
            ('T',1,1,False,'sat'), ('T',1,1,True,'sat'),
            ('C',1,1,False,'unsat'), ('C',2,1,False,'unsat'),
            ('O',2,1,False,'unsat'), ('D',3,1,False,'unsat'),
            ('I',2,2,True,'unsat')]:
            result=Instance(solid,k,t,proper).solve(10000)
            assert result==want,(result,want)
        print("Z3: 7 free and 2 coordinate-constrained formulas as expected")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError('Do not use -O')
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('--z3', action='store_true')
    check(cli.parse_args().z3)
