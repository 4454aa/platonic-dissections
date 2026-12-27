"""Regression tests and certificate checks for the exact placement solver."""
from __future__ import annotations
import json
from itertools import product
from math import floor
from pathlib import Path
from random import Random
from exact3 import (IDENT, ZERO, ONE, SOLIDS, decode, dot, vertices, cut, volume6,
                    encode_motion, decode_motion, scalar, solid, sub, add, scale)
from discrete import solve_json, lattice
from certify import check


def test_geometric_kernel():
    rng = Random(20261227)
    phi = scalar(0,1)
    assert phi*phi==phi+1 and phi*(phi-1)==1
    assert 1<phi<2 and -2 < -phi < -1 and floor(2-phi)==0
    assert 1/(phi+1)==2-phi
    for name in SOLIDS:
        body,planes,vol = solid(name)
        assert volume6(body)==vol
        points = vertices(body)
        for n,h in planes:
            assert max(dot(n,v) for v in points)==h
        directions = list(IDENT)+[(1,1,1),(0,1,-1),(1,phi,0)]
        for _ in range(12):
            n=tuple(rng.randint(-3,3) for _ in range(3))
            if n!=ZERO:
                directions.append(n)
        for j,n in enumerate(directions):
            h = 0 if j%2==0 else dot(n,rng.choice(points))
            a,b = cut(body,n,h)
            assert sum(volume6(t) for t in (a,b) if t is not None)==vol
            if a:
                assert all(dot(n,v)<=h for v in vertices(a))
            if b:
                assert all(dot(n,v)>=h for v in vertices(b))
    _,_,q,res = lattice([(3,0,0),(0,2,0),(1,1,0)])
    assert q==6 and len(res)==6
    x=(phi,phi+1,0)
    y=(1,-phi,phi)
    _,_,q,res = lattice([x,y,add(scale(x,scalar("1/3")),scale(y,scalar("2/3")))])
    assert q==3 and len(res)==3


def trial(t,expected,verify=True):
    s = solve_json(t)
    assert s["status"]==expected,(s,expected)
    if verify and expected!="outside":
        check(t,s)
    return s


def test_tables():
    count = 0
    for path in sorted(Path(__file__).with_name("examples").glob("*.json")):
        t=json.loads(path.read_text(encoding="utf-8"))
        expected = "no" if path.name=="cube-two-thirds.json" else "yes"
        result = trial(t,expected)
        print(path.name,expected,result.get("tetrahedra","obstruction"))
        count+=1
    assert count>=7

    def instance(name,table):
        return {"solid":name,"motions":list(map(encode_motion,table))}

    def shifts(name,points):
        return instance(name,[(IDENT,t) for t in points])

    for m in range(1,11):
        # [-1,1] on a lattice of step 2/m consists of m generic points.
        t=shifts("C",[ZERO,(scalar("2/"+str(m)),0,0)])
        trial(t,"yes" if m%2==0 else "no",m<=5)
        count+=1

    phi=scalar(0,1)
    trial(shifts("C",[ZERO,(1,0,0),(phi,0,0)]),"outside")
    trial(shifts("C",[ZERO,(phi-1,0,0)]),"no")
    trial(shifts("C",[ZERO,ZERO]),"no")
    big=((scalar("3/5"),scalar("4/5"),0),(scalar("-4/5"),scalar("3/5"),0),(0,0,1))
    trial(instance("T",[ONE,(big,ZERO)]),"outside")
    for d in [2,3]:
        t=shifts("C",[t+(0,)*(3-d) for t in product((0,1),repeat=d)])
        s=trial(t,"yes")
        assert s["translation_rank"]==d
        trial(shifts("T",[ZERO]+list(IDENT[:d])),"no")
    # Discrete with both nonzero translations and a nontrivial point group.
    swap = (IDENT[1],IDENT[0],IDENT[2])
    t=instance("C",[(A,(x,y,0)) for A in (IDENT,swap) for x,y in product((0,1),repeat=2)])
    s=trial(t,"yes")
    assert s["orientations"]==2 and s["translation_rank"]==2
    bad=instance("O",[ONE,((IDENT[1],IDENT[2],IDENT[0]),ZERO)])
    trial(bad,"no")
    # An intentional duplicate inside a prototype cannot pass the volume check.
    s["prototype"].append(s["prototype"][0])
    try:
        check(t,s)
    except ValueError:
        pass
    else:
        raise AssertionError("Damaged certificate accepted")
    # With a genuine crossing of the walls, each cell still has exact volume.
    t=shifts("C",[ZERO,(1,0,0),(-1,1,0)])
    trial(t,"no")
    count+=11
    print("Discrete placement tests:",count)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    test_geometric_kernel()
    test_tables()
