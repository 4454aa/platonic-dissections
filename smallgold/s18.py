from hg import *
d=0
def selectH(n,G=A):return [h for h in subgroups(G)if len(h)==n]
K=selectH(12)[0]
def test2(H,K=K,d=d,gg=A):
 E=graph_data(d,H,K,gg=gg)
 dirs=[v for v,t in E]
 c=tuple([0]*6)
 success=[]
 for v,z in combinations(dirs,2):
  if v==negu(z):continue
  y=move(v,z)
  for t in dirs:
   if t in (v,z):continue
   for u in dirs:
    w=move(y,u)
    if w in(v,z,t):continue
    if flow16([c,y],[v,z,t,w],E,len(gg)//6,len(gg)//12):
     success.append(tuple(dirs.index(i)for i in(v,z,t,u)))
  if v!=dirs[0]:break
 return success
if __name__=='__main__':
 for H in selectH(6):
  Z=test2(H)
  print(len(H),H,'intersection',set(H)&set(K),'hits',len(Z),Z[:5],flush=True)
