"""Optional reconstruction of I18.json with python-sat and CaDiCaL."""
import check_i18 as c
from sheets import *
import json

assert F[4][:32] == c.R
assert all(F[j][:32] in c.K for j in K)
labels = cosets(K)


def solve(name, points, sign):
    dirs = (7,3,11)
    target = tuple(c.V.index(v if sign==1 else neg(v))
                   for v in (c.U, neg(c.T), neg(c.W)))
    if not any(tuple(F[g][j] for j in dirs)==target for g in A):
        dirs = (7,11,3)
    g = next(g for g in A if tuple(F[g][j] for j in dirs)==target)
    B = tuple(sorted((u,-t,-w) for u,t,w in points))
    tiles = up(0, K, (31,35), 4, dirs)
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
            assert labels[m[4][t]] == l
            q = m[t][inv[g]]
            out.append([x[0],-x[1],-x[2],c.G.index(F[q][:32])])
    out.sort()
    c.cover(name,points,sign,out,(c.U,c.T,c.W),c.H,c.R)
    return out


if __name__=="__main__":
    c.geometry()
    data = {k:solve(k,p,s) for k,p,s in c.shapes()}
    (c.HERE/"I18.json").write_text(json.dumps(data,separators=(',',':'))+'\n')
