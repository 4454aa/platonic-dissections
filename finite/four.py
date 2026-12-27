"""Tetrahedron, 5 pieces. Four contacts with a common preimage."""
from field import *
from collections import Counter

B=diag(4)
A=((E,)*4,)+((Z,)*4,)*3
U0=orthant(4)
def noncentral(cone):
    return any(len(set(x))>1 for x in cone[1])
def anchor(P):
    # Canonical representative after applying an ambient rotation in H
    # and taking as prototype the copy covering vertex 0.
    for g in H:
        R=sorted((comp(g,p)for p in P),key=lambda a:a[0])
        h=inv(R[0])
        yield tuple(comp(r,h)for r in R)
def types():
    return sorted({min(anchor(P)) for P in product([I],*[[h for h in H if h[0]==i] for i in (1,2,3)])})
def plans(P):
    for n in (2,1,0):
        for U in combinations(H,n):
            W={comp(p,q) for p in P for q in U}
            if I not in W and len(W)==4*n:
                yield U,tuple(sorted(set(H)-W))
class Test:
    def __init__(self,g,s):
        self.R=bary(g,s)
        self.T=transpose(self.R)
    @lru_cache(None)
    def forward(self,u,Y,k):
        return matadd(times(B,4*k),matmul(self.R,matsub(permute(u,Y),times(A,k))))
    @lru_cache(None)
    def back(self,h,Y,k):
        return matadd(times(A,4*k),matmul(self.T,matsub(permute(h,Y),times(B,k))))
    def valid(self,choices,Y,k=1,init=U0):
        for U,V in choices:
            cone=init
            for h in V:
                if h==I:continue
                cone=cut(cone,self.back(h,Y,k))
                if not noncentral(cone):break
            if not noncentral(cone):continue
            for u in U:
                cone=cut(cone,self.forward(u,Y,k))
                if not noncentral(cone):break
            if noncentral(cone):yield U,V,cone
    def recur(self,choices,Y,k=1,init=U0,depth=1,stats=None):
        for U,V,w in self.valid(choices,Y,k,init):
            if stats is not None:stats[0]+=1
            current=[w]
            if depth:
                for u in U:
                    Ym=self.forward(u,Y,k)
                    current=[c for t in current for c in self.recur(choices,Ym,4*k,t,depth-1)]
                    if not current:break
            yield from current
def run():
    t=Counter()
    # Use all 48 orientations outside H for each P and each sign.
    for P in types():
        choices=list(plans(P))
        count=[0];out=0;final=0
        for g in G:
            if g in H:continue
            for s in (1,-1):
                test=Test(g,s)
                w=list(test.recur(choices,B,stats=count))
                Test.forward.cache_clear()
                Test.back.cache_clear()
                if w:
                    w2=list(test.recur(choices,B,depth=2))
                    final+=len(w2)
                    print('third round',list(map(label,P)),label(g),s,len(w),len(w2),flush=True)
                    out+=1
        print('P',*map(label,P),'plans',len(choices),'noncentral',*count,'second',out,'last',final,flush=True)
        t['first']+=count[0]
        t['second']+=out
        t['final']+=final
    print(t)
    assert t==dict(first=169,second=1,final=0)
if __name__=='__main__':run()
