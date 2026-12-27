// Exhaustive four-cycle test, with exact integer rejection. See global.md.
#include "rotation.hpp"
#include <iomanip>
#include <cstdio>
#include <string>
constexpr int mode=4,maxdepth=22;
struct Stats{
    Z boxes=0,lp=0,open=0,leaves=0,branches=0,cuts=0,visits=0,basic=0;
    Z at[32]{},local=0;
    void print(int chart){
        cerr<<chart<<" boxes="<<boxes<<" LP="<<lp<<" base="<<basic<<" leaves="<<leaves
            <<" open="<<open<<" branches="<<branches<<" cuts="<<cuts
            <<" local="<<local<<" visits="<<visits<<" dual="<<LP::proofs<<" pivots="<<LP::iterations<<endl;
    }
};
Stats stats;
using Block=vector<A>;
struct Clause{
    vector<Block> b;
    bool chosen=false;
    void either(A a,A z){b={{a},{z}};}
};
struct Problem : Rotation,LP{
    V s, sig[4], pull[4];
    static constexpr double pathgap=1.e-7;
    Ball Y[4];
    Clause row[30];
    int nr,init,budget;
    int why;
    Basis result;
    Ball u(Ball y)const{return {orig+act(y.x-orig,s),y.tol};}
    Ball rot(Ball y,int p)const{return {act(y.x,cyclic(p)),y.tol};}
    void positive(Block &b,Ball y){
        for(auto &a:y.x)b.push_back(a+y.tol);
    }
    void cap(Block &b,Ball y){
        A top=one+mul(eta,scale/3)+cn(32)+y.tol;
        for(int j:{1,2,3}){
            b.push_back(top-y.x[j]);
            b.push_back(one+y.x[j^2]-y.x[j]+2*y.tol);
            b.push_back(3*one+eta-3*y.x[j]-y.x[j^2]+4*y.tol);
        }
    }
    void inD(Block &b,Ball y){
        cap(b,y);
        positive(b,h(y,true));
    }
    void inF(Block &b,Ball y){
        b.push_back(y.x[0]-eta+y.tol);
        Ball v=h({y.x-orig,y.tol});
        positive(b,v);cap(b,v);
    }
    void put(const Block&b){for(const A&a:b)add(a);}
    bool local(){
        constexpr Z radius=scale/(1<<16);
        if(dr+4>radius)return false;
        V used{};
        Wide rem=Wide(radius-dr-4)*(radius-dr-4);
        for(int i:all){
            int j=int(max_element(R[i].begin(),R[i].end())-R[i].begin());
            if(used[j]++)return false;
            for(int k:all){
                Z x=R[i][k]-(j==k?scale:0);
                rem-=Wide(x)*x;
            }
        }
        return rem>=0;
    }
    bool start(){
        nr=0;reset();
        if(local()){stats.local++;return false;}
        for(int j:{5,6,7})add(2*one-var(j));
        add(eta);add(cn(scale/2)-eta);
        Block b;
        Y[0]={Wvar,A{}};
        for(int j=1;j<=3;j++)Y[j]=h({position(j),{}});
        positive(b,Y[1]);cap(b,Y[0]);cap(b,Y[1]);
        for(int i:all){
            Z rmax=*max_element(R[i].begin(),R[i].end());
            Clause &width=row[nr++];width.b.clear();
            for(int k:all)if(R[i][k]>=rmax-coarse)
                width.b.push_back({14*(Y[k].x[i]+Y[k].tol)-one-eta});
            A a=eta-Y[0].x[i];
            A z=eta-Y[1].x[i]+Y[1].tol;
            if(R[i][1]-R[i][0]>coarse)add(a);
            else if(R[i][0]-R[i][1]>coarse)add(z);
            else row[nr++].either(a,z);
        }
        for(int j:{1,2,3})positive(b,h({position(0,one-eta)+position(j,eta),{}}));
        put(b);
        Basis a;
        if(!possible(a)){++stats.basic;return false;}
        // Some non-designated apex lies outside the mother tetrahedron.
        Clause &out=row[nr++];out.b.clear();
        for(int i:all)for(int k:{2,3})
            if(R[i][k]<=*min_element(R[i].begin(),R[i].end())+coarse)
               out.b.push_back({-Y[k].x[i]+Y[k].tol});
        if(out.b.empty())return false;
        Clause &cent=row[nr++];
        A rho=one-3*eta;
        Block mid;
        for(int j:all){
            P x={eta,eta,eta,eta};x[j]=x[j]+rho;
            positive(mid,h({x,{}},true));
        }
        cent.b={{rho},mid};
        int first=nr,mark=n;
        for(init=0;init<3;init++){
            nr=first;n=mark;
            if(init){
                Block req;inF(req,Y[init-1]);put(req);
            }
            Basis v=a;
            if(!possible(v,mark))continue;
            for(int i:{1,2,3}){
                Block opts[2][2];
                for(int j:{0,1}){
                    Ball y=rot(j+1==init?u(Y[j]):Y[j],i);
                    inD(opts[j][0],y);
                    y=u(y);
                    inD(opts[j][1],y);inF(opts[j][1],y);
                }
                if(init){
                    for(int k:{0,1})row[nr++].b={opts[k][0],opts[k][1]};
                }else{
                    for(int k:{0,1}){
                        auto& d=opts[k][0];auto& r=opts[1-k][1];
                        d.insert(d.end(),r.begin(),r.end());
                    }
                    row[nr++].b={opts[0][0],opts[1][0]};
                }
            }
            for(int i=0;i<nr;i++)row[i].chosen=false;
            budget=dr<=scale/2048?2000:320;
            if(walk(v,0))return true;
        }
        return false;
    }
    bool walk(Basis a,int depth){
        stats.branches++;
        if(--budget<0 || n>1500 || depth>64){why=1;result=a;return true;}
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
                put(b);Basis c=a;
                if(possible(c,mark)&&walk(c,depth+1))return true;
                n=mark;
            }
            row[choice].chosen=false;
            return false;
        }
        return extra(a,depth);
    }
    #include "tight.hpp"
    #include "path.hpp"
    bool extra(Basis a,int depth){
        if(mode){
            ++stats.visits;
            frame.choose(a,*this);
            Cut c;
            if(try_conflict(a,c,dr>scale/128?min(mode,3):mode)){
                ++stats.cuts;
                int mark=n;
                for(int i=0;i<c.used;i++){
                    add(c.acts[i]);Basis v=a;
                    if(possible(v,mark)&&walk(v,depth+1))return true;
                    n=mark;
                }
                return false;
            }
        }
        result=a;why=0;return true;
    }
};
Problem job;
void report(int chart,int depth,D q){
    cout<<chart<<" "<<depth;for(Z x:q)cout<<" "<<x;
    cout<<" "<<job.init;
    for(int i=1;i<=7;i++)cout<<" "<<job.result.t[0][i];
    cout<<" "<<job.result.t[0][8]<<" "<<job.why<<"\n";
}
void run(int chart,int depth,D q){
    stats.boxes++;
    stats.at[depth]++;
    if(depth>=4){
        job.setup(q,chart,depth);
        if(!job.start()){stats.leaves++;stats.lp++;return;}
    }
    if(depth==maxdepth){
        stats.open++;stats.leaves++;
        report(chart,depth,q);return;
    }
    for(int c=0;c<8;c++){
        D child{};int h=0;
        for(int i:all){
            child[i]=2*q[i];
            if(i!=chart%4)child[i]+=((c>>h++)&1?1:-1);
        }
        run(chart,depth+1,child);
    }
}
int main(){
    cout<<setprecision(11);
    for(int flip:{0,1}){
        stats=Stats{};
        LP::proofs=LP::iterations=0;
        job.s=reversal(flip);
        job.sig[0]=job.pull[0]=job.s;
        for(int j:{1,2,3}){
            job.sig[j]=cyclic(j);
            job.pull[j]=cyclic(4-j);
        }
        cerr<<"flip="<<flip<<" cumulative counts by chart"<<endl;
        for(int j=0;j<8;j++){
            D q{};q[j%4]=1;
            run(j,0,q);
            stats.print(j);
        }
        if(stats.open)return 1;
        assert(stats.lp==stats.leaves && stats.boxes*7+8==stats.leaves*8);
        cerr<<"PASS flip "<<flip<<" depths";
        for(int i=0;i<=maxdepth;i++)cerr<<" "<<stats.at[i];
        cerr<<endl;
    }
}
