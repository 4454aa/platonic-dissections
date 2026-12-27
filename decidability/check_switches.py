"""Check the six finite local exchanges that force the 180 placements.

Coordinates are twice the displacement in the text (d=(2,0,0)).
Formal motions use a linear permutation on the golden roots and pretranslation.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'golden'))
from check_proper import G, U, ix, action, pre
from verify import p, one, zero, neg, plus, Z

def mul(g,h): return tuple(g[x] for x in h)

def closure(gens):
    out = [identity]
    for b in out:
        for a in gens:
            c = mul(b,a)
            if c not in out: out.append(c)
    return set(out)

identity=tuple(range(len(U)))
m=tuple(ix[neg(x)] for x in U)
F=set(G)|{mul(m,g) for g in G}
d=(Z(2),zero,zero)
O=(zero,zero,zero)
rs=[]
for n in [(zero,p,one),(zero,p,-one)]:
    fix=[g for g in G if action(g,n)==n and g!=identity]
    assert len(fix)==4
    rs.append(min(fix))
assert closure(rs)==set(G) and closure(rs+[m])==F
B=[(h,O) for h in G]+[(h,d) for h in F]

def motion(b,c):
    g,x=b; h,y=c
    return (mul(g,h),plus(O if x==O else pre(h,x),y))

def check_exchange(a,b,label):
    first={motion(g,t):i for i,g in enumerate(B) for t in a}
    second={motion(g,t):i for i,g in enumerate(B) for t in b}
    assert len(first)==len(B)*len(a)==len(B)*len(b)==len(second)
    assert set(first)==set(second)
    print(label,'matches',len(first))
    return [(first[x],second[x]) for x in first]

def main():
    if not __debug__: raise SystemExit("Run without -O.")
    assert len(F)==120 and len(B)==180
    edges=[]
    for i,r in enumerate(rs):
        j=pre(r,d)
        assert j!=d and j!=neg(d)
        a=list(product([identity,m],[O,j,neg(j)]))
        b=list(product([r,mul(m,r)],[O,d,neg(d)]))
        edges.extend(check_exchange(a,b,'straight-'+str(i)))
        for w in [r,mul(r,r)]:
            t=mul(m,w)
            j=pre(t,d)
            assert j!=d and j!=neg(d)
            a=list(product([identity,m],[d,plus(d,j)]))
            b=[(identity,O),(t,O),(m,plus(plus(d,d),j)),(w,plus(plus(d,d),j))]
            edges.extend(check_exchange(a,b,'bent-'+str(i)))
    reached={0}
    while True:
        new=reached|{u for a,b in edges if a in reached or b in reached for u in (a,b)}
        if new==reached: break
        reached=new
    assert len(reached)==180
    print('total matches',len(edges),'connected placements',len(reached))

if __name__=='__main__':
    main()
