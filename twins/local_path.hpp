using D4=array<double,4>;
struct Pt{int id;D4 x;double tol;int bound;};
double T,rr;
D4 c0[4];
Pt eval(Ball y,const Basis&a)const{
  Pt q{y.id,{},double(y.tol)/scale,y.bound};for(int i:all)q.x[i]=value(y.x[i],a);return q;
}
static Pt spin(Pt y,V p){
   y.id=p[y.id];D4 u=y.x;for(int j:all)y.x[p[j]]=u[j];return y;
}
Pt tr(Pt z,int i,bool back=false)const{
  if(i==4)return z;
  if(back){
     if(i&1)z=spin(z,cyclic(3));
     if(i>=2)z=spin(z,t);
     z=spin(z,p);
     for(int j:all)z.x[j]+=c0[z.id][j];
     if(i>=2)z=spin(z,cyclic(1));
  }else{
     if(i>=2)z=spin(z,cyclic(3));
     for(int j:all)z.x[j]-=c0[z.id][j];
     z=spin(z,q);
     if(i>=2)z=spin(z,s);
     if(i&1)z=spin(z,cyclic(1));
  }
  z.tol+=(z.bound+8)*rr;z.bound+=12;
  return z;
}
double out(Pt y)const{
    double a=0;
    auto test=[&](Pt y){
        for(int i:all)if(i!=y.id)a=max(a,-y.x[i]-y.tol);
    };
    test(y);
    int i=y.id;
    a=max(a,y.x[i]-.5*(y.x[(i+1)%4]+y.x[(i+3)%4])-2*y.tol);
    if(a>1.e-7)return a;
    for(int j:{0,2}){
       Pt z=tr(y,j);
       test(z);
       if(z.id!=j)a=max(a,(T+z.x[z.id]-z.x[j])/2-z.tol);
    }
    return a;
}
double priority;
struct Step{int op=-1,i=0,j=0,k=0;};
double stop(Pt y,int src,Step&st)const{
    double m=out(y);
    if(m>priority){st.op=0;return m;}
    double r=min(out(spin(y,cyclic(1))),out(spin(y,cyclic(3))));
    if(r>priority){st.op=1;return r;}
    double best=priority;
    for(int i=0;i<5;i++)if(i!=src){
       Pt z=tr(y,i);
       for(int j=0;j<5;j++)if(i!=j){
          Pt u=tr(z,j,true);
          int id=u.id;
          double low=5;
          for(int a:all)if(a!=id)low=min(low,u.x[a]-u.tol);
          if(low<=best)continue;
          for(int k=0;k<5;k++)if(k!=j){
             Pt v=tr(u,k);int a=v.id;
             double gap=1.65*T+v.x[a]-v.tol;
             for(int l:all)if(l!=a)gap=min(gap,v.x[l]-v.tol);
             if(gap<=best)continue;
             for(int l=0;l<5;l++)if(l!=k){
                gap=min(gap,out(tr(v,l,true)));
                if(gap<=best)break;
             }
             if(gap>best){
                best=gap;st={2,i,j,k};
             }
          }
       }
    }
    return best;
}
struct Plan{Ball z;int part=-1;Step step[5];};
bool conflict(const Basis&a,Block&cut,double tol){
   T=value(eta,a);
   rr=double(radius)/scale;
   for(int i:all)for(int j:all)c0[i][j]=value(col[i][j],a);
   priority=max(T*tol,1.e-8);
   Plan chosen;
   auto trythis=[&](Ball b,int first=-1){
      Plan z;z.z=b;z.part=first;
      Pt y=eval(b,a);double g=1.e3;
      int lo=first==-1?0:first,hi=first==-1?4:first;
      for(int i=lo;i<=hi;i++){
         Pt v=tr(y,i,true);
         double h=stop(v,i,z.step[i]);
         if(h<=priority)return;
         g=min(g,h);
      }
      priority=g;chosen=z;
   };
   trythis(W,4);trythis(M,4);
   for(int i:{0,2})for(int j:all)if(i!=j){
       A l=i==(j^2)?eta:part(eta,21,32);
       trythis({i,position(i,eta-l)+position(j,l)},i);
   }
   if(priority<.055*T)for(int i:all)for(int j:all)if(i!=j){
       A l=eta;
       trythis({i,position(j,eta)});
       for(int k:all)if(k!=j&&k!=i){
        for(int n:{1,2,3,4})for(int m:{1,2,3,4}){
            l=part(eta,n,4);A a=part(eta,m,4);
            trythis({i,position(i,eta-l-a)+position(j,l)+position(k,a)});
        }
       }
   }
   if(priority<.04*T)for(int i:all)for(int j=1;j<=5;j++)for(int k=1;k<=5;k++)for(int l=1;l<=5;l++)if(j+k+l<=10){
       P x;
       x[i]=part(eta,4-j-k-l,4);
       x[(i+1)%4]=part(eta,j,4);x[(i+2)%4]=part(eta,k,4);x[(i+3)%4]=part(eta,l,4);
       trythis({i,x});
   }
   if(priority<=max(T*tol,1.e-8))return false;
   auto hit=[&](A x){
       assert(value(x,a)<-1.e-9);
       if(find(cut.begin(),cut.end(),x)==cut.end())cut.push_back(x);
   };
   auto reject=[&](Ball y){
      Block b;inD(b,y);
      auto m=min_element(b.begin(),b.end(),[&](A x,A y){return value(x,a)<value(y,a);});
      hit(*m);
   };
   for(int h=0;h<=4;h++)if(chosen.part==-1||chosen.part==h){
       Ball z=send(chosen.z,h,true);
       auto [op,i,j,k]=chosen.step[h];
       if(op==0){reject(z);continue;}
       if(op==1){reject(rot(z,1));reject(rot(z,3));continue;}
       assert(op==2&&i!=j&&k!=j);
       Ball v=send(send(send(z,i),j,true),k);
       for(int r:all)hit(-v.x[r]+cn(v.tol)-(r==v.id?part(eta,53,32):A{}));
       for(int l=0;l<5;l++)if(l!=k)reject(send(v,l,true));
   }
   return true;
}
