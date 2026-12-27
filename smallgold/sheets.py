from hg import *
from s18 import *
from pysat.solvers import Solver
sline=next(j for j in K if F[j][0]==op[0])
sides=[j for j in K if j not in (0,sline) and m[j][j]==0]
side=sides[0]
def up(d,H,U,R,dirs):
 labels=cosets(H)
 D={a:i for a,i in zip(dirs,basis(len(dirs)))}
 D.update({op[a]:negu(i) for a,i in D.items()})
 T=set()
 for u in U:
  for a in A:
   v=m[u][a]
   try:
    x,y=D[F[inv[a]][d]],D[F[inv[v]][d]]
   except KeyError:continue
   if labels[a]!=labels[v]:raise ValueError
   e=((x,labels[m[R][a]]),(y,labels[m[R][v]]))
   T.add((labels[a],tuple(sorted(e))))
 return sorted(T)
def shape(B,tiles,parts=5,optional=False,focus=None,budget=10000,extra=None):
 B=tuple(B);index={p:j for j,p in enumerate(B)}
 n=len(B)
 cols=[[[-j] if optional else [] for _ in range(parts)]for j in range(1,n+1)]
 # every site x every sheet is used by a seed or by a terminal
 tbl=[None]*(n+1)
 for j,x in enumerate(B):
  for f,((u,t),(v,l)) in tiles:
   y,z=move(x,u),move(x,v)
   if y not in index or z not in index:continue
   tag=len(tbl);tbl.append((x,f,y,t,z,l))
   cols[j][f].append(tag);cols[index[y]][t].append(tag);cols[index[z]][l].append(tag)
 with Solver(name='cadical195')as s:
  for C in cols:
   for w in C:
    s.add_clause(w)
    for a,b in combinations(w,2):s.add_clause([-a,-b])
  if optional:
   s.add_clause([index[focus or B[0]]+1])
   if extra is not None:extra(s,B)
  s.conf_budget(budget)
  ok=s.solve_limited()
  if not ok:return ok
  M={x for x in s.get_model()if x>0}
  return ([b for j,b in enumerate(B,1)if not optional or j in M],
     [tbl[j]for j in M if j>n])
def frontier(B,dirs): # tiles in collinear residue
 col={b:sum(x*y for x,y in zip(b,dirs))%3 for b in B}
 return Counter(col.values())
def irreducible(s,B):
 # disallow *all* axis-parallel triples
 Q={b:j for j,b in enumerate(B,1)}
 for v in basis(len(B[0])):
  for x in B:
   y=move(x,v);z=move(y,v)
   if z in Q and y in Q:s.add_clause([-Q[x],-Q[y],-Q[z]])
def test():
 pairs=[(sline,u)for u in sides]
 for R in [0,2,4,6,9,29]:
  for U in pairs:
   dirs=[0,1]
   t=up(0,K,U,R,dirs)
   B=tuple(product(range(5),repeat=2))
   r=shape(B,t,optional=True,extra=irreducible)
   print(R,U,len(t),r[0] if r else r)
if __name__=='__main__':
 print(sline,sides)
 test()
