"""Check all covering tables and connectivity by common integer edges.

No SAT library is used. The 48 simultaneous relabellings and the bands in
README.md turn the successful rows into an edge-connected dissection.
"""
from pathlib import Path
from itertools import combinations
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from verify import verify,read_certificate,require

def incidence(b,L,dim):
    # The vertices of [b,b+1] cut by sum=L are the 0-1 vectors of
    # the prescribed weight, plus b. Two vertices form an edge precisely
    # when their difference is a root.
    vs=[tuple(z+(i in t) for i,z in enumerate(b))
        for t in combinations(range(4),L-sum(b))]
    if dim==0:
        yield from vs
    else:
        for x,y in combinations(sorted(vs),2):
            if sum(abs(a-b)for a,b in zip(x,y))==2:
                yield x,y

def components(B,L,dim):
    parent=list(range(len(B)))
    def find(i):
        while i!=parent[i]:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    first={}
    for i,b in enumerate(B):
        for e in incidence(b,L,dim):
            j=first.setdefault(e,i)
            parent[find(i)]=find(j)
    return len({find(i)for i in range(len(B))})

def check(path):
    kind,k,n,na,vol=verify(path,False)
    _,_,poses,base=read_certificate(path)
    L=n if kind=='T' else 2*n
    B=sorted({b for b,_,_ in base})
    edge=components(B,L,1)
    point=components(B,L,0)
    print(f'{path.stem:4} support={len(B):4}   edge_components={edge}   vertex_components={point}')
    return (path.stem,len(B),edge,point)

if __name__=="__main__":
    results=[check(x)for x in sorted(HERE.glob("*.json"))]
    targets={"T10","T14","T15","T16","T20","T32","T48","T9",
             "O14","O15","O18","O20","O28","O30","O32","O40","O60","O64","O9","O96"}
    edge=[name for name,n,e,v in results if e==1]
    vertex=[name for name,n,e,v in results if v==1]
    require(targets<=set(edge),"a claimed edge connection is missing")
    require(len(results)>=27 and len(vertex)==len(results),"vertex connection is missing")
    print("Edge connected",len(edge),*edge)
    print("Vertex connected",len(vertex),*vertex)
