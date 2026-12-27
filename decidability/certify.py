"""Check a discrete.py answer without its cell decomposition or group data.

A yes certificate works by containment, the separating axis test for pairs
of tetrahedra, and total volume. A no certificate uses a single finite local
obstruction, allowing candidate edges to extend outside the tested orbit list.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
from exact3 import (IDENT, ONE, SOLIDS, apply, compose, cross, decode,
                    decode_motion, det, dot, mv, scale, sub, transpose)


def require(truth,msg):
    if not truth:
        raise ValueError(msg)


def planes_for(solid):
    _,N,h,v = SOLIDS[solid]
    return [(tuple(map(decode,n)),decode(h)) for n in sorted(N)],decode(v)


class Tet:
    def __init__(self,points):
        require(len(points)==4 and all(len(v)==3 for v in points),"Malformed tetrahedron")
        self.points = tuple(points)
        x,y,z,w = self.points
        self.volume = abs(det(sub(y,x),sub(z,x),sub(w,x)))
        require(self.volume>0,"A tetrahedron has zero volume")
        self.box = [(min(col),max(col)) for col in transpose(self.points)]
        self.faces = []
        for i,p in enumerate(self.points):
            a,b,c = (q for j,q in enumerate(self.points) if j!=i)
            n = cross(sub(b,a),sub(c,a))
            if dot(n,sub(p,a))>0:
                n = scale(n,-1)
            self.faces.append((n,dot(n,a)))
        self.edges = [sub(a,b) for a,b in combinations(self.points,2)]


def separated(x,y):
    if any(b<=c or d<=a for (a,b),(c,d) in zip(x.box,y.box,strict=True)):
        return True
    for p,q in [(x,y),(y,x)]:
        if any(all(dot(n,w)>=h for w in q.points) for n,h in p.faces):
            return True
    for u in x.edges:
        for v in y.edges:
            n = cross(u,v)
            if not any(n):
                continue
            a = [dot(n,w) for w in x.points]
            b = [dot(n,w) for w in y.points]
            if max(a)<=min(b) or max(b)<=min(a):
                return True
    return False


def check_yes(table,planes,expected,result):
    items = []
    for raw in result["prototype"]:
        tet = tuple(tuple(map(decode,x)) for x in raw)
        for g in table:
            t = Tet([apply(g,x) for x in tet])
            require(all(dot(n,x)<=h for x in t.points for n,h in planes),"Outside mother")
            items.append(t)
    require(sum(t.volume for t in items)==expected,"Volume mismatch")
    for x,y in combinations(items,2):
        require(separated(x,y),"Two interiors overlap")
    return len(items)


def inverse(f):
    a,b = f
    return transpose(a),scale(mv(transpose(a),b),-1)


def check_no(table,planes,result):
    if len(set(table))<len(table):
        return 0
    x = tuple(map(decode,result["interior_point"]))
    labels = set(map(decode_motion,result["orbit_labels"]))
    require(labels and all(dot(n,apply(h,x))<v for h in labels for n,v in planes),
            "A tested point is not strictly interior")
    # Keep even an ambiguous boundary candidate. This only weakens the obstruction.
    candidates = {compose(inverse(g),h) for h in labels for g in table}
    edges = set()
    for start in candidates:
        orbit = {compose(g,start) for g in table}
        if all(dot(n,apply(h,x))<=v for h in orbit for n,v in planes):
            edges.add(frozenset(labels & orbit))
    stack = [frozenset(labels)]
    seen = set()
    while stack:
        rest = stack.pop()
        if rest in seen:
            continue
        require(rest,"The submitted local obstruction permits a cover")
        seen.add(rest)
        first = next(iter(rest))
        stack.extend(rest-e for e in edges if first in e and e<=rest)
    return len(labels)


def check(instance,result):
    planes,volume = planes_for(instance["solid"])
    table = list(map(decode_motion,instance["motions"]))
    require(table and table[0]==ONE,"Identity must be first")
    if result["status"]=="yes":
        return check_yes(table,planes,volume,result)
    if result["status"]=="no":
        return check_no(table,planes,result)
    raise ValueError("Only yes/no certificates can be verified here")


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("instance",type=Path)
    p.add_argument("certificate",type=Path)
    args = p.parse_args()
    src,res = (json.loads(path.read_text(encoding="utf-8"))
               for path in [args.instance,args.certificate])
    count = check(src,res)
    print("Verified",res["status"],"tetrahedra" if res["status"]=="yes" else "targets",count)
