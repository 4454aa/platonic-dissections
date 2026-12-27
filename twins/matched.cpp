// Matched tips C4, W -> rW, normalized d=1, m=1+eta
#include "../hinge/rotation.hpp"
#include <iomanip>
using Block=vector<A>;
struct Clause{
    vector<Block> b;bool chosen=false;
};
V inv(V a){V p;for(int j:all)p[a[j]]=j;return p;}
const A side=one+eta;
const P A0=position(0,side);
Ball rot(Ball x,int k){return {act(x.x,cyclic(k)),x.tol};}
Ball perm(Ball x,V q){return {act(x.x,q),x.tol};}
const Ball W{Wvar,{}},M=rot(W,1),N=rot(W,3),V2=rot(W,2);
#include "stable.hpp"
struct Stats{
    int maxdepth=8,maxnodes=80;
    Z boxes=0,leaves=0,open=0,prune=0,cuts=0,base=0,branches=0,visits=0,local=0;
    Z at[32]{};
    void print(int chart){
        cerr<<chart<<" box="<<boxes<<" leaf="<<leaves<<" open="<<open<<" prune="<<prune<<" base="<<base
            <<" cuts="<<cuts<<" local="<<local<<" branches="<<branches<<" fix="<<Robust::alter<<" bad="<<Robust::stuck<<" dual="<<LP::proofs<<endl;
    }
} stats;
constexpr Z ceildiv(Z a,Z b){return (a+b-1)/b;}
struct Tip:Rotation,Robust{
    V s,t;
    int top;
    Clause row[256];
    int nr=0,budget=80,why=0;
    Basis result;
    Clause& clause(){
        assert(nr<256);auto& c=row[nr++];c.b.clear();c.chosen=false;return c;
    }
    void put(const Block& b){for(auto& x:b)add(x);}
    #include "../hinge/tight.hpp"
    // At the ideal vertex W=e0. s0=1-W0+(W1+W3)/2 >=0.
    Ball ideal(const P& x,bool trans)const{
        D c{},u{};
        const A s0=2*one-2*Wvar[0]+Wvar[1]+Wvar[3];
        for(int i:all)c[i]=x[i][0]+x[i][1]+x[i][5]+x[i][6]+x[i][7];
        A err=cn(rounding+up(kappa,norm(c)));
        for(int k=1;k<=7;k++){
            for(int j:all){
                u[j]=2*x[j][k];
                if(k==2||k==4)u[j]+=x[j][1];
            }
            Z d=(up(dr,norm(u))+1)/2;
            if(k==1){
                Z e=(d+1)/2;
                for(int b=0;b<8;b++)err[b]+=mul(e,s0[b]);
            }
            else if(k<=4)err[k]+=d;
            else err[0]+=d;
        }
        P out=centerrot(x,trans);
        for(int i:all)for(int k=0;k<3;k++){
            Wide d=0;
            for(int j:all)d+=Wide(trans?G[k][j][i]:G[k][i][j])*c[j];
            Z v=Z(d/scale);
            out[i][5+k]+=v;out[i][0]-=v;
        }
        return {out,err};
    }
    Ball ideal_h(Ball q,bool rev)const{
        Ball z=ideal(rev?q.x-Wvar:q.x-position(0),rev);
        return {z.x+(rev?position(0):Wvar),z.tol+q.tol};
    }

    Ball f(Ball x,bool rev=false,bool sharp=false)const{
        if(!rev)x.x=x.x-position(0,eta);
        Ball r=sharp?narrow(x,rev):ideal_h(x,rev);
        if(rev)r.x=r.x+position(0,eta);
        return r;
    }
    // Y_i = map(D,i), i=0..3
    Ball send(Ball x,int i,bool rev=false,bool sharp=false)const{
        if(i==4)return x;
        if(rev){
            if(i&1)x=rot(x,3);
            if(i>=2)x=perm(x,t);
            x=f(x,false,sharp);
            if(i>=2)x=rot(x,1);
        }else{
            if(i>=2)x=rot(x,3);
            x=f(x,true,sharp);
            if(i>=2)x=perm(x,s);
            if(i&1)x=rot(x,1);
        }
        return x;
    }
    void pos(Block& b,Ball q){
        for(auto v:q.x)b.push_back(v+q.tol);
    }
    void diam(Block& b,Ball q,int j){
        for(int i:all)if(i!=j)b.push_back(one-eta+q.x[j]-q.x[i]+2*q.tol);
    }
    void inD(Block& b,Ball q){
        pos(b,q);
        for(int i:all){
            b.push_back(2*one+eta-2*q.x[i]+2*q.tol);
            b.push_back(2*one-2*q.x[i]+q.x[(i+1)%4]+q.x[(i+3)%4]+4*q.tol);
        }
        for(int i:{0,2}){
            Ball u=send(q,i);
            pos(b,u);diam(b,u,i);
        }
    }
    void paired(Block& b,Ball q){
        inD(b,q);inD(b,rot(q,1));
    }
    void checkD(Ball q){
        Block b;inD(b,q);put(b);
        Clause& c=clause();
        for(int i:{1,3}){
            Block d;inD(d,rot(q,i));c.b.push_back(d);
        }
    }
    void test(Ball q){
        Clause& c=clause();
        for(int j:{0,2,4}){
            Block b;
            if(j==4)paired(b,rot(q,2));
            else inD(b,send(rot(q,2),j,true));
            c.b.push_back(b);
        }
    }
    V nearP=all;
    bool skip=false;
    Z minrot=0, maxrot=0;
    void proximity(){
       skip=false;minrot=0;maxrot=scale;
       V p=all;
       do{
           Wide u=0;
           for(int a:all)for(int j:all){
              Wide z=R[p[a]][j]-(j==a?scale:0);
              u+=z*z;
           }
           // Frobenius / sqrt(2) if the central matrix has matching sign.
           if(u>=Wide(scale)*scale)continue;
           Z v=root((u+1)/2);nearP=p;
           minrot=max(minrot,max(Z(0),v-32-dr));
           maxrot=min(maxrot,v+32+dr);
           if(maxrot<=scale/(1<<21))skip=true;
       }while(next_permutation(p.begin()+1,p.end()));
    }
    bool start(int pick){
        t=inv(s);reset();precise=true;nr=0;
        low.fill(0);
        top=pick;
        for(int i:{5,6,7})add(2*one-var(i));
        if(maxrot<=scale/8) {
           add(16*eta-cn(max(minrot,scale>>21)));
           A b=Wvar[1]+Wvar[3];
           add(mul(eta,6*maxrot)+cn(10)-2*one-b+2*Wvar[0]);
           add(cn(ceildiv(5*maxrot,2))-2*eta+4*b);
           add(cn(ceildiv(5*maxrot,2))-one+(Wvar[0]-Wvar[2])-(side-2*b-one));
        }
        add(eta);add(cn(ceildiv(3*scale,5))-eta);
        A big=Wvar[top],sm=Wvar[top^2],y=Wvar[1]+Wvar[3];
        add(big-sm);
        add(big-cn(scale*707/1000));
        low[top]=scale*707/1000;
        add(10*(big-sm-one)+25*(side-2*y-one)+3*y);
        add(10*big+8*eta-10*one-18*y);

        add(eta-2*y);
        add(2*sm+3*y-2*eta);
        A tau=side-2*y;
        add(cn(ceildiv(1415*scale,1000))-tau);
        {
            // t=tau-1, z=1-(big-sm). (2-z)z= (2+t)t + (W1-W3)^2.
            Clause &c=clause();
            int prev=0;
            for(int h:{60,180,300,372,415}){
                int maxb=(600-prev)/2;
                Z bound=2000000-(1000+h)*(1000+h)-maxb*maxb;
                int l=bound>0?1001-root(bound):1000;
                Block cut;
                for(A z:{1000*(tau-one)-prev*one,h*one-1000*(tau-one),
                    (2000+h)*(tau-one)+maxb*y-(2000-l)*(one-big+sm)})cut.push_back(mul(z,scale/1024));
                c.b.push_back(cut);
                prev=h;
            }
        }
        // tau²+(big-sm)²+(w1-w3)²=2
        for(int i:{1,3}){
            A gap=Wvar[i]-Wvar[i^2];
            for(int h:{0,1,2,3,4})for(int k:{0,1,2}){
                Z c=root(Wide(2*(64+4*h*h+k*k))*scale*scale);
                add(cn(c)-8*tau-(h*2)*(big-sm)-k*gap);
            }
        }
        Block b;
        pos(b,f(M,true));pos(b,f(N,true));
        for(int j:all){
            Z mx=*max_element(R[j].begin(),R[j].end());
            Z fac=mx-R[j][0]+coarse;
            A m=mul(side,fac)+cn(8);
            b.push_back(14*(Wvar[j]+m)-side);
        }
        put(b);
        Basis a;
        if(!possible(a)){++stats.prune;return false;}
        int mark=n;
        frame.choose(a,*this);
        Ball B=f(M,true,true),C=perm(f(N,true,true),s);
        for(int j:all){add(B.x[j]+B.tol);add(C.x[j]+C.tol);}
        add(eta-B.x[0]+B.tol);add(eta-C.x[2]+C.tol);
        A tb=side-B.x[0]-B.tol,tc=side-C.x[2]-C.tol;
        add(cn(325*scale/100)-tb-tc-mul(eta,188*scale/100));
        add(2*one-tb-tc+mul(tau-one,2415*scale/1000)+cn(8));
        A sum=2*one-tb-tc+mul(tau-one,2415*scale/1000)+B.tol+C.tol+cn(8);
        for(int i:{1,2,3}) {
            // (a+c-1)(?) <= a c provided a,c <=1.
            add(sum+one-B.x[i]-C.x[s[i]]);
        }
        for(int i:{1,2,3}){
            add(2*one-side+B.x[0]-B.x[i]+2*B.tol);
            add(2*one-side+C.x[2]-C.x[i^2]+2*C.tol);
        }
        auto step=[&](Ball x,int i){
            // x in T and at dist=1 from e_i m => 1 <= (v²+max low *v)/2
            Clause& c=clause();
            for(int j:all)if(i!=j){
                // (v+max low)v >= 2 hence v+max low>=4-2v
                A v=side-x.x[i];
                c.b.push_back({3*v+x.x[j]-4*one+4*x.tol});
            }
        };
        step(B,0);step(C,2);
        if(!possible(a,mark)){++stats.base;return false;}
        mark=n;
        frame.choose(a,*this);
        for(int i:{0,2})for(int j:all)if(i!=j){
            A l=mul(eta,j==(i^2)?scale:2*scale/3);
            Ball q{position(i,side-l)+position(j,l),{}};
            checkD(send(q,i,true));
        }
        if(!possible(a,mark)){++stats.base;return false;}
        mark=n;
        for(Ball y0:{V2,W}){
           Clause& c=clause();
           for(int j:{0,2}){
             Block d;diam(d,y0,j);
             d.push_back(32*y0.x[j]-26*eta-13*y);
             inD(d,send(y0,j,true));
             c.b.push_back(d);
           }
        }
        test(B);test(C);
        if(maxrot<=scale/2){
           Clause& c=clause();V q=inv(nearP);
           for(int j:all){
              Ball y=ideal_h({position(q[j]),{}},false);
              for(int i:all){
                  A delta=y.x[i]-mul(eta,scale/4)-(j==i?one:A{});
                  A e=y.tol-mul(eta,scale/1024);
                  c.b.push_back({delta+e});
                  c.b.push_back({-delta+e});
              }
           }
        }
        for(int j:all)for(int k:all)if(j<k){
            Ball y{position(j,mul(side,scale/2))+position(k,mul(side,scale/2)),{}};
            addpoint(y);
        }


        if(!possible(a,mark)){++stats.base;return false;}
        budget=min(stats.maxnodes,dr>scale/10?5:dr>scale/22?15:dr>scale/46?30:dr>scale/85?70:dr>scale/170?150:dr>scale/350?750:stats.maxnodes);
        return walk(a,0);
    }
    void addpoint(Ball y){
        Clause& c=clause();
        for(int i=0;i<5;i++){
           Block b;inD(b,send(y,i,true));c.b.push_back(b);
        }
    }
    bool walk(Basis a,int depth){
        stats.branches++;
        if(--budget<0 || n>1500 || depth>95){why=1;result=a;return true;}
        int choice=-1;double best=1.e-10;
        for(int t=0;t<nr;t++)if(!row[t].chosen){
            const auto&c=row[t].b;
            double score=1.e30;
            for(const Block&b:c){
                double v=0;
                for(const A&x:b)v=max(v,-value(x,a));
                score=min(score,v);
                if(score==0)break;
            }
            score/=c.size();
            if(score>best)best=score,choice=t;
        }
        int mark=n;
        if(choice>=0){
            row[choice].chosen=true;
            for(const auto& b:row[choice].b){
                int cur=n;
                put(b);Basis c=a;
                if(possible(c,cur)&&walk(c,depth+1))return true;
                n=cur;
                if(b.size()==1)add(-b[0]);
            }
            n=mark;
            row[choice].chosen=false;
            return false;
        }
        return extra(a,depth);
    }
    #include "query.hpp"
    bool extra(Basis a,int depth){
        ++stats.visits;
        Cut c;
        cat=0;
        if(local(a,c)||conflict(a,c)){
            hist[cat]++;hist2[min(99,c.used)]++;
            ++stats.cuts;
            int mark=n;
            for(int i=0;i<c.used;i++){
                int cur=n;
                add(c.acts[i]);Basis v=a;
                if(possible(v,cur)&&walk(v,depth+1))return true;
                n=cur;add(-c.acts[i]);
            }
            n=mark;
            return false;
        }
        result=a;why=0;return true;
    }
};
Tip job;
void run(int chart,D q,int depth,int pick){
    stats.boxes++;stats.at[depth]++;
    if(depth>=4){
        job.setup(q,chart,depth);
        job.proximity();
        if(job.skip){++stats.local;stats.leaves++;return;}
        if(!job.start(pick)){stats.leaves++;return;}
    }
    if(depth>=stats.maxdepth){
        if(++stats.open<25000){
            cout<<chart<<" "<<depth;for(Z h:q)cout<<" "<<h;
            cout<<" "<<pick;
            for(int j=1;j<=7;j++)cout<<" "<<job.result.t[0][j];
            cout<<" "<<job.why<<"\n";
        }
        stats.leaves++;return;
    }
    for(int k=0;k<8;k++){
        int h=0;D a{};
        for(int j:all){a[j]=q[j]*2;if(j!=chart%4)a[j]+=((k>>h++)&1)?1:-1;}
        run(chart,a,depth+1,pick);
    }
}
int main(int argc,char**argv){
    // One full quaternion chart and one choice of s. Any open leaf is a failure.
    if(argc!=3)return 2;
    V s={2,0,1,3};int idx=atoi(argv[1]),chart=atoi(argv[2]);
    assert(idx>=0&&idx<6&&chart>=0&&chart<8);
    for(int i=0;i<idx;i++)assert(next_permutation(s.begin()+1,s.end()));
    job.s=s;
    stats.maxdepth=27;stats.maxnodes=3000;
    cout<<setprecision(11);
    D q{};q[chart%4]=1;
    run(chart,q,0,0);
    cerr<<"s="<<idx<<" chart=";
    stats.print(chart);
    assert(7*stats.boxes+1==8*stats.leaves);
    return stats.open!=0;
}
