// C4, matched tips. See local.md. Low coordinates are scaled by eta.
// One LP variable is redundant so the same integer certificates as hinge/ can be used.
#include "../hinge/linear.hpp"
#include <iomanip>
using Block=vector<A>;
V inv(V a){V p;for(int j:all)p[a[j]]=j;return p;}
A part(A q,int n,int d){for(auto&c:q){assert(c%d==0);c=c/d*n;}return q;}
const A eta=one,v1=var(2),v2=var(3),v3=var(4),b=v1+v3,u=eta-b-v2;
const P woff{u,v1,v2,v3};
struct Ball{int id;P x;int bound=3;Z tol=0;};
using Clause=vector<Block>;
Ball perm(Ball z,V p){z.id=p[z.id];z.x=act(z.x,p);return z;}
Ball rot(Ball z,int k){return perm(z,cyclic(k));}
const Ball W{0,woff},M=rot(W,1),N=rot(W,3),V2=rot(W,2);
#include "stable.hpp"
struct Near:Robust{
  V s,p,t,q;
  P col[4];
  Z radius;
  int budget,depthlimit=200;
  Z opens=0,visits=0,extra=0;
  vector<Clause> c;
  int used[256]{};
  Ball send(Ball z,int i,bool back=false)const{
    if(i==4)return z;
    if(back){
       if(i&1)z=rot(z,3);
       if(i>=2)z=perm(z,t);
       z=perm(z,p);
       z.x=z.x+col[z.id];
       if(i>=2)z=rot(z,1);
    }else{
       if(i>=2)z=rot(z,3);
       z.x=z.x-col[z.id];
       z=perm(z,q);
       if(i>=2)z=perm(z,s);
       if(i&1)z=rot(z,1);
    }
    z.tol+=(z.bound+8)*radius;
    z.bound+=12;
    return z;
  }
  void forms(){
     t=inv(s);q=inv(p);
     P S[4]{};
     for(int k=0;k<3;k++){
        int i=k,j=(i+1)%3;
        A a=32*(var(k+5)-one);
        for(auto [l,h]:{pair<int,int>{i,j},{j,3},{3,i}}){
          S[l][h]=S[l][h]+a;S[h][l]=S[h][l]-a;
        }
     }
     P v=woff-position(0,eta);
     for(int j:all)col[j]=v+S[j]-S[0];
  }
  void pos(Block&d,Ball z){
    for(int i:all)if(i!=z.id)d.push_back(z.x[i]+cn(z.tol));
  }
  void diam(Block&d,Ball z,int k){
    if(z.id!=k)d.push_back(z.x[k]-z.x[z.id]-eta+cn(2*z.tol));
  }
  void inD(Block&d,Ball z){
    pos(d,z);
    int j=z.id;
    d.push_back(z.x[(j+3)%4]+z.x[(j+1)%4]-2*z.x[j]+cn(4*z.tol));
    for(int i:{0,2}){
       Ball a=send(z,i);pos(d,a);diam(d,a,i);
    }
  }
  void put(Block&d){for(auto a:d)add(a);}
  void askD(Ball z){
    Block d;inD(d,z);put(d);
    Clause a(2);
    inD(a[0],rot(z,1));inD(a[1],rot(z,3));
    c.push_back(std::move(a));
  }
  void requirestart(Ball y,bool force=false){
    Clause a(2);
    for(int j:{0,2}){
       diam(a[j/2],y,j);
       if(force&&j!=y.id)a[j/2].push_back(32*y.x[j]-26*eta-13*b);
       inD(a[j/2],send(y,j,true));
    }
    if(!force){Block d;inD(d,y);inD(d,rot(y,1));a.push_back(std::move(d));}
    c.push_back(std::move(a));
  }
  void at(Ball y,int avoid=-1){
    Clause a;
    for(int i=0;i<5;i++)if(i!=avoid){
        Block d;
        inD(d,send(y,i,true));a.push_back(std::move(d));
    }
    c.push_back(std::move(a));
  }
  void init(){
    reset();c.clear();forms();
    fill(used,used+256,0);
    add(eta-2*b);
    add(b-2*u);add(10*u+8*eta);add(10*u+8*eta-18*b);
    add(cn(6*radius)+2*u-b);
    for(int i=1;i<=7;i++){
      add(2*one-var(i));
    }
    add(one-var(1));
    askD(W);askD(M);
    requirestart(W,true);requirestart(V2,true);
    Ball B=send(M,0),C=send(W,2);
    for(auto [x,j]:{pair<Ball,int>{B,0},{C,2}}){
        assert(x.id!=j);
        add(eta-x.x[j]+cn(x.tol));
        requirestart(rot(x,2));
        at(x,j);
    }
    for(int i:{0,2})for(int j:all)if(i!=j){
        A L=j==(i^2)?eta:part(eta,21,32);
        Ball y{i,position(i,eta-L)+position(j,L)};
        askD(send(y,i,true));
    }
    for(int j:all)for(int k:all)if(j!=k)for(int n:{2,3,4,5,6,7,8}){
        A l=part(eta,n,4);at({j,position(j,eta-l)+position(k,l)});
    }
    Clause away;
    for(int j:all)for(int i:all){
        A delta=col[j][i]-part(eta,i?1:-3,4);
        away.push_back({delta-part(eta,3,512)});
        away.push_back({-delta-part(eta,3,512)});
    }
    c.push_back(away);
    assert(c.size()<256);
  }
  #include "local_path.hpp"
  #include "local_tree.hpp"
  bool walk(Basis a,int depth=0){
    ++visits;
    if(--budget<0||depth>depthlimit||n>1700)return miss(a,budget<0?"budget":n>1700?"rows":"depth");
    int idx=-1;double best=1.e-10;
    for(int i=0;i<int(c.size());i++)if(!used[i]){
      double score=1.e7;
      for(const auto& d:c[i]){
        double f=0;
        for(const A&x:d)f=max(f,-value(x,a));
        score=min(score,f);if(score==0)break;
      }
      score/=(i+1==int(c.size())?1:c[i].size());
      if(score>best){best=score;idx=i;}
    }
    int mark=n;
    if(idx>=0){
       used[idx]=1;
       for(auto&d:c[idx]){
           int cur=n;
           put(d);Basis tmp=a;if(possible(tmp,cur)&&walk(tmp,depth+1))return true;
           n=cur;
           if(d.size()==1)add(-d[0]);
       }
       n=mark;
       used[idx]=0;
       return false;
    }
    ++extra;Block cut;
    if(!conflict(a,cut,.022)&&!deep(a,cut)&&!conflict(a,cut,.00001))return miss(a,"open");
    assert(!cut.empty());
    for(auto&x:cut){
       int cur=n;
       add(x);Basis tmp=a;
       if(possible(tmp,cur)&&walk(tmp,depth+1))return true;
       n=cur;add(-x);
    }
    n=mark;
    return false;
  }
  bool miss(Basis a,const char* why){
    if(++opens<200){
      for(int i:p)cout<<i;cout<<" ";
      for(int i:s)cout<<i;
      cout<<" "<<why<<" ";
      for(int i=1;i<=7;i++)cout<<" "<<a.t[0][i];
      cout<<endl;
    }
    return true;
  }
  void run(int M){
    s={2,0,1,3};
    do{
      p=all;
      do{

        init();budget=M;
        Basis x;
        Z old=visits;
        if(possible(x))walk(x);
        cerr<<"p ";for(int i:p)cerr<<i;
        cerr<<" visits "<<visits-old<<"\n";
      }while(next_permutation(p.begin()+1,p.end()));
      cerr<<"s ";for(int i:s)cerr<<i;
      cerr<<" visits "<<visits<<" dual "<<LP::proofs<<" extra "<<extra<<" fix "<<Robust::alter<<" bad "<<Robust::stuck<<" open "<<opens<<endl;
    }while(next_permutation(s.begin()+1,s.end()));
  }
} test;
int main(){
   cout<<setprecision(9);
   test.radius=scale>>17;
   test.run(10000);
   if(test.opens)return 1;
   cerr<<"All 36 local pairs excluded."<<endl;
}
