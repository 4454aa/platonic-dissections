struct Branch{
    int rule=-1,i=-1,j=-1,k=-1;
};
struct Rec{
    Branch leaf[2000];
    int n=0,steps=0;
    bool burnt=false;
    bool valid()const{return n<1995&&!burnt;}
    bool push(Branch b){if(n>=1995){burnt=true;return false;}leaf[n++]=b;return true;}
};
bool deny(Pt x,int src,int depth,double eps,Rec&tree){
    if(++tree.steps>200000){tree.burnt=true;return false;}
    if(out(x)>eps)return tree.push({0});
    if(out(spin(x,cyclic(1)))>eps&&out(spin(x,cyclic(3)))>eps)return tree.push({1});
    if(depth<=0||!tree.valid())return false;
    int mark=tree.n;
    for(int i=0;i<5;i++)if(i!=src){
       Pt z=tr(x,i);
       for(int j=0;j<5;j++)if(i!=j){
          Pt u=tr(z,j,true);
          int id=u.id;
          double low=5;
          for(int a:all)if(a!=id)low=min(low,u.x[a]-u.tol);
          if(low<=eps)continue;
          if(out(u)>eps)continue;
          for(int k=0;k<5;k++)if(k!=j){
             Pt v=tr(u,k);int a=v.id;
             double gap=1.65*T+v.x[a]-v.tol;
             for(int l:all)if(l!=a)gap=min(gap,v.x[l]-v.tol);
             if(gap<=eps)continue;
             if(!tree.push({2,i,j,k}))return false;
             bool ok=true;
             for(int l=0;l<5;l++)if(l!=k){
                if(!deny(tr(v,l,true),l,depth-1,eps,tree)){
                   ok=false;break;
                }
             }
             if(ok)return true;
             tree.n=mark;
             if(!tree.valid())return false;
          }
       }
    }
    return false;
}
bool deep(const Basis&a,Block&cut){
   T=value(eta,a);
   rr=double(radius)/scale;
   for(int i:all)for(int j:all)c0[i][j]=value(col[i][j],a);
   Rec proof;
   auto hit=[&](A x){
       assert(value(x,a)<-1.e-10);
       if(find(cut.begin(),cut.end(),x)==cut.end())cut.push_back(x);
   };
   auto reject=[&](Ball y){
      Block b;inD(b,y);
      auto m=min_element(b.begin(),b.end(),[&](const A&x,const A&y){return value(x,a)<value(y,a);});
      hit(*m);
   };
   int reader=0;
   auto verify=[&](auto&&self,Ball z)->void{
       assert(reader<proof.n);
       auto [op,i,j,k]=proof.leaf[reader++];
       if(op==0){reject(z);return;}
       if(op==1){reject(rot(z,1));reject(rot(z,3));return;}
       assert(op==2&&i!=j&&k!=j);
       Ball v=send(send(send(z,i),j,true),k);
       for(int r:all)hit(-v.x[r]+cn(v.tol)-(r==v.id?part(eta,53,32):A{}));
       for(int l=0;l<5;l++)if(l!=k)self(self,send(v,l,true));
   };
   double eps=max(1.e-8,T*.023);
   auto attempt=[&](Ball y,int first,int depth){
      proof.n=proof.steps=0;proof.burnt=false;
      Pt v=eval(y,a);
      for(int j=0;j<5;j++)if(first==-1||first==j){
          auto x=tr(v,j,true);
          if(!deny(x,j,depth,eps,proof))return false;
      }
      reader=0;
      for(int j=0;j<5;j++)if(first==-1||first==j)verify(verify,send(y,j,true));
      assert(reader==proof.n);
      return true;
   };
   for(int depth:{1,2}){
       if(attempt(W,4,depth)||attempt(M,4,depth))return true;
       for(int i:{0,2})for(int j:all)if(i!=j){
           A l=i==(j^2)?eta:part(eta,21,32);
           if(attempt({i,position(i,eta-l)+position(j,l)},i,depth))return true;
       }
       for(int i:all)for(int j:all)if(i!=j)for(int m:{0,1,2}){
           A x=part(eta,8*m+1,32);
           P v{x,x,x,x};v[i]=-3*x;v[j]=x+eta;
           if(attempt({i,v,4},-1,depth))return true;
       }
   }
   return false;
}
