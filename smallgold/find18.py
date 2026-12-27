"""Optional reconstruction of D18.json. Requires python-sat with CaDiCaL."""
import check18 as c
from sheets import *
import json

assert F[2][:32] == c.R
assert all(F[j][:32] in c.K for j in K)
labels = cosets(K)


def solve(name, points, sign):
    dirs = (0, 2, 4)
    target = tuple(c.V.index(v if sign==1 else neg(v))
                   for v in (c.U, c.T, c.W))
    if not any(tuple(F[g][j] for j in dirs)==target for g in A):
        dirs = (0, 4, 2)
    g = next(g for g in A if tuple(F[g][j] for j in dirs)==target)
    B = tuple(sorted(points))
    tiles = up(0, K, (31,32), 2, dirs)
    if name.startswith("cap"):
        B = tuple((-i,j-w,w) for i,n in enumerate(c.CAP)
                  for w in range(3) for j in range(n))
    r = shape(B, tiles, budget=1000000)
    assert r, name
    out = []
    for x,f,y,a,z,b in r[1]:
        for v,l in [(diff(y,x),a), (diff(z,x),b)]:
            i = next(i for i,w in enumerate(v) if w)
            s = dirs[i] if v[i]>0 else op[dirs[i]]
            t = next(t for t in A if F[t][s]==0 and labels[t]==f)
            assert labels[m[2][t]] == l
            q = m[t][inv[g]]
            out.append([*x,c.G.index(F[q][:32])])
    out.sort()
    c.cover(name, points, sign, out)
    return out


if __name__ == "__main__":
    c.geometry()
    data = {k:solve(k,p,s) for k,p,s in c.shapes()}
    (c.HERE / "D18.json").write_text(json.dumps(data,separators=(',',':'))+'\n')
