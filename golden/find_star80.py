"""Optional SAT certificate generation. Requires python-sat via pysat.solvers."""
from itertools import combinations
from zlib import compress

from pysat.solvers import Solver
from check_star80 import CERT, cases, check, neighbours


def cover(V,leaves,solver,budget):
    center = {v:i+1 for i,v in enumerate(sorted(V-leaves))}
    n = len(center)
    arcs = {c:{} for c in center}
    predecessors = {c:[] for c in V}
    for c in center:
        for i,v in enumerate(neighbours(c)):
            if v in V:
                n += 1
                arcs[c][i] = n
                predecessors[v].append(n)
    with Solver(name=solver) as sat:
        for c in sorted(V):
            incoming = predecessors[c]+([center[c]] if c in center else [])
            sat.add_clause(incoming)
            for x,y in combinations(incoming,2):
                sat.add_clause([-x,-y])
            if c not in center:
                continue
            u = center[c]
            outgoing = list(arcs[c].values())
            for x in outgoing:
                sat.add_clause([-x,u])
            for A in combinations(outgoing,4):
                sat.add_clause([-x for x in A])
            if len(outgoing) < 3:
                sat.add_clause([-u])
            else:
                for A in combinations(outgoing,len(outgoing)-2):
                    sat.add_clause([-u]+list(A))
        sat.conf_budget(budget)
        result = sat.solve_limited()
        if result is not True:
            return result
        model = set(sat.get_model())
    return bytes(sum(1 << i for i,x in arcs.get(c,{}).items() if x in model)
                 for c in sorted(V))


def main():
    proof = bytearray()
    for i,(key,V,leaf) in enumerate(cases()):
        for solver,budget in [('minisat22',10000),('glucose4',50000),('cadical195',100000)]:
            solution = cover(V,leaf,solver,budget)
            if solution is False:
                raise RuntimeError(f'No solution for {key}')
            if solution:
                break
            print(key,solver,'conflict limit',flush=True)
        if not solution:
            raise RuntimeError(f'Conflict limit for {key}')
        check(V,leaf,solution)
        proof.extend(solution)
        if i%20 == 0:
            print(i,key,flush=True)
    CERT.write_bytes(compress(proof,9))


if __name__ == '__main__':
    main()
