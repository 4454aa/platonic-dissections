struct Cut{
    A acts[200];int used=0;
    void push(A a){assert(used<200);if(find(acts,acts+used,a)==acts+used)acts[used++]=a;}
};
using F4=array<double,4>;
struct Point{
    F4 x;
    unsigned long long path=0;
};
struct Rule{unsigned long long path=0;int k=0;};
struct Issue{
    Rule val[200];int n=0;
    void add(Point y,int k=0){assert(n<200);val[n++]={y.path,k};}
};
long long hist[64]{},hist2[100]{};int cat;
double H[4][4],m0,e0,limit;
F4 W0;
Point tr(Point a,int op) const{
    assert(a.path<(1ULL<<60)&&op>0&&op<16);
    a.path=(a.path<<4)|op;
    auto act=[&](V p){
        F4 z=a.x;for(int i:all)a.x[p[i]]=z[i];
    };
    if(op<4){act(cyclic(op));return a;}
    if(op<8){
        int z=op-4;
        if(z>=2)act(cyclic(3));
        F4 b=a.x;
        for(int i:all){
            double u=i==0?m0:0;
            for(int j:all)u+=H[j][i]*(b[j]-W0[j]);
            a.x[i]=u;
        }
        if(z>=2)act(s);
        if(z&1)act(cyclic(1));
        return a;
    }
    int z=op-8;
    if(z&1)act(cyclic(3));
    if(z>=2)act(t);
    F4 b=a.x;b[0]-=m0;
    for(int i:all){
        double u=W0[i];
        for(int j:all)u+=H[i][j]*b[j];
        a.x[i]=u;
    }
    if(z>=2)act(cyclic(1));
    return a;
}
Ball replay(Ball base,unsigned long long path){
    if(!path)return base;
    int op=path%16;
    Ball b=replay(base,path>>4);
    if(op<4)return rot(b,op);
    assert(op<12);
    return send(b,(op-4)%4,op>=8,true);
}
A denial(Ball base,Rule why){
    auto[p,k]=why;
    auto b=replay(base,p);
    if(k<4)return b.x[k]+b.tol;
    if(k<8){int i=k-4;return 2*one-2*b.x[i]+b.x[(i+3)%4]+b.x[(i+1)%4]+4*b.tol;}
    if(k<24){
       int i=(k-8)/4,j=k%4;assert(i!=j);
       return one-eta+b.x[i]-b.x[j]+2*b.tol;
    }
    if(k<28)return -b.x[k-24]+b.tol;
    if(k<32){
        int i=k-28;
        return -2*one+2*b.x[i]-b.x[(i+3)%4]-b.x[(i+1)%4]+4*b.tol;
    }
    abort();
}
bool blockD(Point a,Issue &u,double &score)const{
    double best=limit;
    Rule r;
    auto test=[&](double g,Point v,int k){
        if(g>best)best=g,r={v.path,k};
    };
    for(int j:all){
        test(-a.x[j],a,j);
        test(a.x[j]-(a.x[(j+1)%4]+a.x[(j+3)%4])/2-1,a,j+4);
    }
    if(best<=limit*3+1.e-6){
       for(int i:{0,2}){
            Point z=tr(a,i+4);
            for(int j:all){
                test(-z.x[j],z,j);
                if(i!=j)test((z.x[j]-z.x[i]+e0-1)*.5,z,8+4*i+j);
            }
       }
    }
    if(best<=limit)return false;
    assert(u.n<200);u.val[u.n++]=r;score=min(score,best);return true;
}
bool startfail(Point y,Issue &u,double &score,bool requirePrimary=false)const{
    if(!requirePrimary){
        if(!blockD(y,u,score)&&!blockD(tr(y,1),u,score))return false;
    }
    return blockD(tr(y,8),u,score)&&blockD(tr(y,10),u,score);
}
bool noD(Point y,Issue& u,double &score)const{
    if(blockD(y,u,score))return true;
    int n0=u.n;
    double b0=score;
    if((blockD(tr(y,1),u,score)||startfail(tr(y,2),u,score))
       &&(blockD(tr(y,3),u,score)||startfail(tr(y,1),u,score)))return true;
    for(int i:{0,2}){
        u.n=n0;score=b0;
        if(startfail(tr(tr(y,i+4),2),u,score))return true;
    }
    u.n=n0;score=b0;
    return false;
}
bool anypart(Point y,Issue&u,double&score,int except=-1)const{
    int n=u.n;double b=score;
    if(except<0){
        auto out=[&](Point x){int k=u.n;double v=score;
            if(startfail(x,u,score))return true;
            u.n=k;score=v;return startfail(tr(x,2),u,score);};
        if(out(y)&&out(tr(y,1)))return true;
        u.n=n;score=b;
    }
    if(except!=4&&!noD(y,u,score))return false;
    for(int j:all)if(j!=except&&!noD(tr(y,8+j),u,score))return false;
    return true;
}
bool local(const Basis &a,Cut&c){
    A tau=side-2*(Wvar[1]+Wvar[3]);
    A gap=Wvar[1]-Wvar[3], x=Wvar[0]-Wvar[2];
    Z u=Z(4096*value(tau,a)),v=Z(4096*value(x,a)),w=Z(4096*value(gap,a));
    assert(abs(u)+abs(v)+abs(w)<32768);
    A e=cn(root(Wide(2)*scale*scale*(u*u+v*v+w*w)))-u*tau-v*x-w*gap;
    if(value(e,a)<-1.e-4){c.push(mul(e,scale/4096)+cn(16));return true;}
    return false;
}
#include "overlap.hpp"
#include "probe.hpp"
bool conflict(const Basis&a,Cut&cut){
    e0=value(eta,a);m0=1+e0;
    for(int i:all){
        W0[i]=a.t[0][i+1];
        for(int j:all){
            H[i][j]=double(R[i][j])/scale;
            for(int k=0;k<3;k++)H[i][j]+=(a.t[0][5+k]-1)*double(G[k][i][j])/scale;
        }
    }
    limit=double(kappa)/scale*.6;
    struct Event{
        double val;Ball base;Issue u;
    };
    Event ev[6];
    for(auto&r:ev)r.val=limit;
    auto suggest=[&](const Ball& y,int kind,int part=0){
        Point v;
        for(int i:all)v.x[i]=value(y.x[i],a);
        Issue z;
        double f=1.e3;
        bool good=false;
        switch(kind){
        case 0:good=noD(v,z,f);break;
        case 1:good=noD(tr(v,8+part),z,f);break;
        case 2:good=noD(tr(v,8),z,f)&&noD(tr(v,10),z,f);break;
        case 3:good=anypart(v,z,f);break;
        case 4:good=anypart(tr(v,part+4),z,f,part);break;
        case 5:good=blockD(tr(v,8+part),z,f);break;
        case 6:good=blockD(v,z,f);break;
        case 7:good=testoverlap(v,z,f,part);break;
        case 8:good=testoverlap(v,z,f);break;
        case 10:good=aim(v,z,part);break;
        case 9:good=testoverlap(v,z,f,0)&&testoverlap(v,z,f,2);break;
        }
        if(!good)return;
        int j=min(z.n-1,5);
        if(f>ev[j].val){
           ev[j].val=f;ev[j].base=y;
           ev[j].u.n=z.n;
           copy(z.val,z.val+z.n,ev[j].u.val);
        }
    };
    bool frame_set=false;
    auto testev=[&](){
        for(auto &item:ev){
            if(!item.u.n)continue;
            if(!frame_set){frame.choose(a,*this);frame_set=true;}
            for(int i=0;i<item.u.n;i++){
                A g=denial(item.base,item.u.val[i]);
                if(value(g,a)>=-5.e-10){cut.used=0;break;}
                cut.push(g);
            }
            item.val=limit;
            item.u.n=0;
            if(cut.used)return true;
        }
        return false;
    };
    suggest(W,6);suggest(M,6);
    for(int i:{0,2})for(int j:all)if(i!=j){
        A l=mul(eta,j==(i^2)?scale:2*scale/3);
        suggest({position(i,side-l)+position(j,l),{}},5,i);
    }
    ++cat;if(testev())return true;
    suggest(V2,2);suggest(W,2);
    suggest(W,0);suggest(M,0);
    suggest(M,4,0);suggest(W,4,2);
    for(int i:{0,2})for(int j:all)if(i!=j){
        A l=mul(eta,j==(i^2)?scale:2*scale/3);
        suggest({position(i,side-l)+position(j,l),{}},1,i);
    }
    ++cat;if(testev())return true;
    for(int j:all){
       A c=mul(side,scale/3);
       P z{c,c,c,c};z[j]=A{};z[(j+1)%4]=side-2*c;
       suggest({z,{}},3);
       z[j]=mul(eta,scale/8);z[(j+1)%4]=z[(j+1)%4]-z[j];
       suggest({z,{}},3);
    }
    ++cat;if(testev())return true;
    for(int j:all)for(int k:all)if(j!=k){
        for(A l:{eta,mul(eta,scale/2),mul(side,scale/4)}){
            suggest({position(j,side-l)+position(k,l),{}},3);
        }
        if(j<k)suggest({position(j,mul(side,scale/2))+position(k,mul(side,scale/2)),{}},3);
    }
    ++cat;if(testev())return true;
    for(int j:all)for(int k:all)if(j!=k){
        for(A l:{mul(eta,3*scale/2),mul(eta,5*scale/4),mul(eta,2*scale)}){
            suggest({position(j,side-l)+position(k,l),{}},3);
        }
    }
    ++cat;if(testev())return true;
    suggest(W,7,4);suggest(M,7,4);
    suggest(W,9);suggest(V2,9);
    for(int i:{0,2})for(int j:all)if(i!=j){
        A l=mul(eta,j==(i^2)?scale:2*scale/3);
        suggest({position(i,side-l)+position(j,l),{}},7,i);
    }
    ++cat;if(testev())return true;
    for(int i:all)for(int j:all)if(i!=j){
        for(int n:{1,3,5,7,8})for(int m:{1,3,5,7,8})if(m!=n && m+2*n<=21){
           A a=mul(eta,n*scale/8),b=mul(eta,m*scale/8);
           P z{a,a,a,a};z[j]=b;z[i]=side-2*a-b;
           suggest({z,{}},3);
        }
    }
    ++cat;if(testev())return true;
    for(int i:all){
        for(int h:{1,2,3,4,5,6}){
            A l=mul(eta,scale*h/32);A g=mul(side-l,scale/3);
            P z{g,g,g,g};z[i]=l;z[(i+1)%4]=side-l-2*g;
            suggest({z,{}},3);
        }
    }
    ++cat;if(testev())return true;
    for(int i:all)for(int j:all)if(i!=j){
       for(int n:{4,5,6,7,8}){
           A l=mul(eta,scale*n/4);
           suggest({position(i,side-l)+position(j,l),{}},8);
       }
    }
    ++cat;if(testev())return true;
    A cen=mul(side,scale/4);
    suggest({P{cen,cen,cen,cen},{}},8);
    for(int i:all)for(int j:all)if(i!=j){
        for(int k:{1,2,3,4}){
            A l=mul(eta,k*scale/4);
            A a=mul(side-l,scale/4);
            P z{a,a,a,a};z[j]=a+l;
            suggest({z,{}},8);
        }
    }
    ++cat;if(testev())return true;
    for(int i:all){
      for(int j:all)if(i!=j)for(int k:all)if(k!=i&&k<j){
        for(int l=1;l<=4;l++)for(int m=1;m<=4;m++){
           A y1=mul(eta,scale*l/4),y2=mul(eta,scale*m/4);
           suggest({position(i,side-y1-y2)+position(j,y1)+position(k,y2),{}},8);
        }
      }
      ++cat;if(testev())return true;
    }
    for(int mode=0;mode<2;++mode){
       for(int i:all){
           for(int n:{1,3,5,7})for(int k:{1,3,5,7})for(int j:{1,3,5,7}){
              if(mode && k!=1 && k!=3)continue;
              P z{};z[i]=side;
              for(int t0=1;t0<=3;t0++){
                 int t=(i+t0)%4;
                 z[t]=mul(eta,(t0==1?k:t0==2?j:n)*scale/8);
                 z[i]=z[i]-z[t];
              }
              suggest({z,{}},mode?8:3);
           }
       }
       ++cat;if(testev())return true;
    }
    limit=max(2.*double(kappa)/scale,.018*e0);
    suggest(W,10,4);suggest(M,10,4);
    ++cat;if(testev())return true;
    for(int i:{0,2})for(int j:all)if(i!=j){
        A l=mul(eta,j==(i^2)?scale:21*scale/32);
        suggest({position(i,side-l)+position(j,l),{}},10,i);
        ++cat;if(testev())return true;
    }
    for(int i:all)for(int j:all)if(i!=j)for(int m:{0,1,2}){
       A x=mul(eta,(8*m+1)*scale/32);
       P z{x,x,x,x};z[i]=one-3*x;z[j]=x+eta;
       suggest({z,{}},10,-1);
       if(testev())return true;
    }
    return false;
}
