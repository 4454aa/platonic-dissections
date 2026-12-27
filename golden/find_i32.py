"""Optional SAT regeneration of i32.z. Verification does not require python-sat."""
from itertools import combinations
from pathlib import Path
from zlib import compress
from pysat.solvers import Cadical195
from check_i32 import cases,directions,verify_table


def solve(V):
    opt={v:[] for v in sorted(V)}
    rods=[None]
    for v in opt:
        for d in range(8):
            pts=[v,*directions(v,d)]
            if all(p in V for p in pts):
                for p in pts:
                    opt[p].append(len(rods))
                rods.append((v,d+1))
    with Cadical195() as S:
        for row in opt.values():
            S.add_clause(row)
            for a,b in combinations(row,2):
                S.add_clause([-a,-b])
        assert S.solve()
        solution=dict(rods[i] for i in S.get_model() if i>0)
        return bytes(solution.get(v,0) for v in opt)


if __name__=='__main__':
    data=bytearray()
    for name,V in cases():
        print(name,len(V),flush=True)
        data.extend(solve(V))
    Path(__file__).with_name('i32.z').write_bytes(compress(data,9))
    verify_table()
