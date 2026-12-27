"""Optional SAT generator for octahedron 9, independently checked by verify9.py."""
import json,itertools,sys
from pysat.solvers import Solver

def rot(x, i):
    return x[i:]+x[:i]

def centers(n, k):
    vals = range(-2*n+2-k, 2*n, 2)
    return [p for p in itertools.product(vals,repeat=3)
            if sum(map(abs,p))<2*n and (k or (sum(p)//2+n)%2)]
def solve(n,k,sgn=(1,-1,1),t=(2,0,0),perm=(0,1,2)):
    C = centers(n,k)
    cols = {p:[] for p in C}
    variables = [None]
    for p,f in itertools.product(C,range(3)):
        newflag=perm.index(f)
        aa=rot(p,f)
        bb=tuple(-z for z in aa)
        cc=rot(tuple(s*(p[j]+2*t[j]) for j,s in zip(perm,sgn)),newflag)
        if cc not in cols or len({aa,bb,cc})<3:continue
        v=len(variables)
        variables.append([*p,f])
        for x in [aa,bb,cc]:cols[x].append(v)
    with Solver(name='cadical195') as sol:
        for mask in cols.values():
            sol.add_clause(mask)
            for a,b in itertools.combinations(mask,2):
                sol.add_clause([-a,-b])
        assert sol.solve()
        return [variables[v] for v in sol.get_model() if v>0]
if __name__=='__main__':
    prefix=sys.argv[1] if len(sys.argv)>1 else 'out9.json'
    L=solve(9,0)+solve(9,1)
    with open(prefix,'w') as stream:json.dump(L,stream,separators=(',',':'))
    print(len(L))
