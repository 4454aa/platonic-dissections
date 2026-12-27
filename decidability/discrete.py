"""Decide a given placement table under the discrete group condition.

Supply JSON with {"solid":"T|C|O|D|I","motions":[...]} and the identity first.
Each motion has 3 rows of 4 entries [a,b,c,shift]. Use integers, rational strings
or [u,v] for u+v*phi. Output with --out includes a prototype or an obstruction.
See discrete.md for the distinction between "no" and "outside".
"""
from __future__ import annotations
import argparse
from itertools import product
import json
from math import floor, lcm
from pathlib import Path
from exact3 import (ONE, IDENT, ZERO, SOLIDS, Golden, add, apply_cell, compose,
                    cross, cut, decode_motion, det, dot, encode, encode_motion,
                    mean, mv, reciprocal, scale, solid, sub, tetrahedra, transpose,
                    vertices, volume6)


class Outside(Exception):
    """The table cannot give a solution satisfying the discrete group condition."""


def linear_group(table, cap):
    lifts = {IDENT:ONE}
    queue = [ONE]
    generators = set()
    for w in queue:
        for g in table:
            u = compose(w,g)
            h,b = u
            if h not in lifts:
                if len(lifts)==cap:
                    raise Outside("More than %d orientations" % cap)
                lifts[h] = u
                queue.append(u)
            v = sub(b,lifts[h][1])
            if v != ZERO:
                generators.add(v)
    return queue,sorted(generators)


def dual_basis(basis):
    if not basis:
        return ()
    if len(basis)==1:
        a, = basis
        return (scale(a,reciprocal(dot(a,a))),)
    abc = tuple(basis) if len(basis)==3 else (*basis,cross(*basis))
    invvol = reciprocal(det(*abc))
    return tuple(scale(cross(abc[i-2],abc[i-1]),invvol) for i in range(len(basis)))


def lattice(generators):
    """Return a real basis and dual, then residues B with L = U(Z^d+B/q)."""
    basis = []
    for v in generators:
        if v==ZERO:
            continue
        if (not basis or (len(basis)==1 and cross(basis[0],v)!=ZERO) or
                (len(basis)==2 and det(*basis,v)!=0)):
            basis.append(v)
    dual = dual_basis(basis)
    coords = [mv(dual,v) for v in generators]
    if any(isinstance(x,Golden) for p in coords for x in p):
        raise Outside("Translation group is not discrete")
    q = lcm(*(x.denominator for p in coords for x in p))
    jumps = {tuple(int(x*q)%q for x in p) for p in coords}
    queue = [(0,)*len(basis)]
    seen = set(queue)
    for z in queue:
        for p in jumps:
            u = tuple(x%q for x in add(p,z))
            if u not in seen:
                queue.append(u)
                seen.add(u)
    return tuple(basis), dual, q, sorted(seen)


def local_words(points, lifts, lat):
    """List a superset of the group words with an open overlap P intersect gP."""
    basis,dual,q,residues = lat
    for f in lifts:
        A,b = f
        limits = []
        for n in dual:
            # Integer coefficient of a translation sending A*x+b to y.
            m = mv(transpose(A),n)
            a1 = [dot(n,v) for v in points]
            a2 = [dot(m,v) for v in points]
            lo = q*(min(a1)-max(a2)-dot(n,b))
            hi = q*(max(a1)-min(a2)-dot(n,b))
            limits.append((floor(lo)+1, -floor(-hi)))
        for r in residues:
            ranges = [range(lo+(r[i]-lo)%q,hi,q) for i,(lo,hi) in enumerate(limits)]
            for z in product(*ranges):
                offset = b
                for x,u in zip(z,basis,strict=True):
                    offset = add(offset,scale(u,x*reciprocal(q)))
                yield A,offset


def preimage(planes,g):
    A,b = g
    BT = transpose(A)
    return [(mv(BT,n),c-dot(n,b)) for n,c in planes]


def first_order(g):
    """Return inequality n.x < c for x < g*x off a finite union of planes."""
    A,b = g
    for row,axis,z in zip(A,IDENT,b,strict=True):
        n = sub(axis,row)
        if n!=ZERO or z:
            return n,z
    raise ValueError("Identity has no strict order inequality")


def segment(cell, tests):
    """Success region and disjoint failures, ignoring lower-dimensional parts."""
    outside = []
    current = cell
    for n,c in tests:
        current,other = cut(current,n,c)
        if current is None:
            return None,[cell]
        if other is not None:
            outside.append(other)
    return current,outside


def active_words(body,planes,words):
    """Discard disjoint images and inequalities redundant throughout the body."""
    data = []
    for g in words:
        if g==ONE:
            continue
        tests = []
        current = body
        for n,c in preimage(planes,g):
            after,other = cut(current,n,c)
            if after is None:
                break
            if other is not None:
                tests.append((n,c))
            current = after
        else:
            data.append((g,tests,first_order(g)))
    # Global symmetries first to reduce the region for later tests.
    return sorted(data,key=lambda d:(len(d[1]),d[0]))


def canonical_cells(body,data):
    """One representative per generic orbit. Use an explicit stack."""
    stack = [(0,body,(ONE,))]
    while stack:
        i,current,labels = stack.pop()
        if i==len(data):
            yield current,labels
            continue
        g,tests,order = data[i]
        inside,outside = segment(current,tests)
        for cell in reversed(outside):
            stack.append((i+1,cell,labels))
        if inside is not None:
            winner,_ = cut(inside,*order)
            if winner is not None:
                stack.append((i+1,winner,labels+(g,)))


def exact_cover(labels,table):
    """Select some starting labels. Each target must occur once. No recursion."""
    if len(labels)%len(table):
        return None
    index = {g:i for i,g in enumerate(labels)}
    incident = [[] for _ in labels]
    for i,h in enumerate(labels):
        placed = [index.get(compose(g,h)) for g in table]
        if None in placed:
            continue
        mask = sum(1<<v for v in placed)
        for v in placed:
            incident[v].append((mask,i))
    stack = [((1<<len(labels))-1,())]
    seen = set()
    while stack:
        rest,chosen = stack.pop()
        if not rest:
            return chosen
        if rest in seen:
            continue
        seen.add(rest)
        active = rest
        best = None
        while active:
            last = active & -active
            candidates = [(m,i) for m,i in incident[last.bit_length()-1] if m&rest==m]
            if best is None or len(candidates)<len(best):
                best = candidates
            if not best:
                break
            active -= last
        for m,i in reversed(best):
            stack.append((rest^m,chosen+(i,)))
    return None


def encode_point(x):
    return list(map(encode,x))


def solve(name,table):
    if not table or table[0]!=ONE:
        raise ValueError("Put the identity first")
    if len(set(table))<len(table):
        return {"status":"no","reason":"Duplicate motions"}
    cap = 120 if name in ("D","I") else 48
    try:
        lifts,generators = linear_group(table,cap)
        lat = lattice(generators)
    except Outside as problem:
        return {"status":"outside","reason":str(problem)}
    body,planes,expected = solid(name)
    words = local_words(vertices(body),lifts,lat)
    data = active_words(body,planes,words)
    info = {"orientations":len(lifts),"translation_rank":len(lat[0]),
            "overlap_words":1+len(data)}
    parts = []
    seen = 0
    cache = {}
    for region,labels in canonical_cells(body,data):
        seen += 1
        if labels not in cache:
            cache[labels] = exact_cover(labels,table)
        chosen = cache[labels]
        if chosen is None:
            return {**info,"status":"no","reason":"No exact cover on an open orbit pattern",
                    "witness_cell":list(map(encode_point,vertices(region))),
                    "interior_point":encode_point(mean(vertices(region))),
                    "orbit_labels":list(map(encode_motion,labels))}
        parts.extend(apply_cell(labels[i],region) for i in chosen)
    if not seen or len(table)*sum(map(volume6,parts))!=expected:
        raise ArithmeticError("Exact volume check failed")
    tets = [[encode_point(x) for x in tet] for p in parts for tet in tetrahedra(p)]
    return {**info,"status":"yes","representative_cells":seen,
            "patterns":len(cache),"convex_parts":len(parts),"tetrahedra":len(tets),
            "prototype":tets}


def solve_json(instance):
    if instance.get("solid") not in SOLIDS:
        raise ValueError("Unknown solid")
    return solve(instance["solid"],[decode_motion(r) for r in instance["motions"]])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("--out",type=Path)
    args = p.parse_args()
    if args.out and args.out.resolve()==args.input.resolve():
        p.error("Choose a different output file")
    with args.input.open(encoding="utf-8") as f:
        instance = json.load(f)
    try:
        result = solve_json(instance)
    except (ValueError,KeyError,ZeroDivisionError,TypeError) as exc:
        p.error(str(exc))
    if args.out:
        args.out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({k:v for k,v in result.items() if not isinstance(v,list)},
                     ensure_ascii=False,indent=2))


if __name__=="__main__":
    main()
