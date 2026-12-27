from verify import *
from itertools import permutations,combinations,product
from functools import cache
from collections import Counter,defaultdict
from time import perf_counter
from math import factorial
def ordcoord(x):return tuple((a.a,a.b) for a in x)
V=sorted(I,key=ordcoord)+sorted(D,key=ordcoord)+sorted(axes|roots,key=ordcoord)
vi={v:i for i,v in enumerate(V)}
vs=range(len(V))
fops=[lambda x:(-x[0],x[1],x[2]),cyc,reflect]
gens=[tuple(vi[f(v)] for v in V)for f in fops]
def mul(a,b):return tuple(a[j]for j in b)
def closure(gs):
 A=[tuple(vs)]
 dets={A[0]:1}
 for a in A:
  for j,b in enumerate(gs):
   g=mul(a,b)
   if g not in dets:A.append(g);dets[g]=dets[a]*[-1,1,-1][j]
 return sorted(A,key=lambda x:-dets[x]),dets
F,det=closure(gens)
idx={v:i for i,v in enumerate(F)}
G=range(120);A=tuple(range(60))
inv=[idx[tuple(a.index(j)for j in vs)]for a in F]
m=[[idx[mul(a,b)]for b in F]for a in F]
op=[vi[neg(v)]for v in V]
lines=sorted([i for i in range(12)if i<op[i]])
def line(i):return min(i,op[i])
def stab(i,axis=False,gg=A):
 return tuple(a for a in gg if F[a][i]==i or axis and F[a][i]==op[i])
def subgroup(L):
 L=set(L)|{0}
 while 1:
  a={m[g][h]for g in L for h in L}
  if len(a)==len(L):return tuple(sorted(L))
  L=a
@cache
def cosets(L,gg=A):
 v=[min(m[h][g]for h in L)for g in gg]
 return tuple((sorted(set(v)).index(t)) for t in v)
@cache
def subgroups(gg=A):
 L=[(0,)]
 S=set(L)
 for h in L:
  for g in gg:
   if g in h:continue
   w=subgroup(h+(g,))
   if w in S:continue
   L.append(w);S.add(w)
 return L
def direction(u,v):
 return next(i for i,(a,b)in enumerate(zip(u,v))if a!=b)
def move(a,t):
 return tuple(x+y for x,y in zip(a,t))
def negu(a):return tuple(-x for x in a)
def diff(a,b):return move(a,negu(b))
def basis(d=3):return [tuple(int(j==i)for i in range(d))for j in range(d)]
def assemble16(d,H,K,gg=A,X=None):
 a=cosets(H,gg);b=cosets(K,gg)
 c=subgroup(H+K)
 if X is None:X=0
 arcs=defaultdict(set)
 for g in gg:arcs[F[inv[g]][d]].add((a[g],b[m[X][g]]))
 return {s:sorted(v)for s,v in arcs.items()}
def graph_data(d,H,K,dirs=None,X=0,gg=A):
 D=assemble16(d,H,K,gg,X)
 if dirs is None:dirs=lines
 e=basis(len(dirs))
 return [(v, D[z])for a,i in zip(e,dirs) for v,z in [(a,i),(negu(a),op[i])]]
def flow16(C,L,E,a=10,b=5,verbose=False):
 if len(C)*a!=len(L)*b:return False
 ix={x:i for i,x in enumerate(L)}
 N=a*len(C)
 adj=[[]for _ in range(N)]
 for j,x in enumerate(C):
  for v,e in E:
   u=move(x,v)
   if u not in ix:continue
   for h,k in e:adj[j*a+h].append(ix[u]*b+k)
 match=[-1]*N
 seen=[-1]*N
 def aug(j,t):
  if seen[j]==t:return False
  seen[j]=t
  for l in adj[j]:
   if match[l]<0 or aug(match[l],t):
    match[l]=j
    return True
  return False
 n=sum(aug(j,j)for j in range(N))
 if verbose:print(n,'/',N)
 return n==N
if __name__=='__main__':
 print(len(F),Counter(det.values()),Counter(map(len,subgroups())))
 for d in lines:print(d,V[d],op[d])
 for k in (3,4,6,8,10,12):
  print(k,len([h for h in subgroups()if len(h)==k]))
