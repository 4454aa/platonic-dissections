// One forced edge. The integer checks and open-set paths are shared with hinge.
#include "../hinge/rotation.hpp"
#include "four.hpp"
#include <iomanip>
#include <cstdio>
#include <string>
constexpr int mode=4,maxdepth=26;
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
struct Problem : Rotation,LP,Four{

    Ball Y[4];
    static constexpr double pathgap=1.e-10;
    Clause row[200];
    int nr,budget;
    int why;
    Basis result;
    void positive(Block &b,Ball y){
        for(auto &a:y.x)b.push_back(a+y.tol);
    }
    #include "robust.hpp"
    void cap(Block& b,Ball y){
        for(int j:{0,1,2}){
            b.push_back(3*one+eta-3*y.x[j]+3*y.tol);
            for(int k:{0,1,2})if(j!=k){
                int i=move(k,j)[j];
                b.push_back(2*one-2*y.x[j]+y.x[k]+y.x[i]+4*y.tol);
            }
        }
    }
    void inD(Block &b,Ball y){
        cap(b,y);positive(b,h(y,true));
    }
    void put(const Block&b){for(const A&a:b)add(a);}
    bool local(){
        V invnearest{};
        for(int i:all){
            int j=int(max_element(R[i].begin(),R[i].end())-R[i].begin());
            invnearest[j]=i;
        }
        int a=invnearest[0],b=invnearest[1];
        int d=((a==3||b==3)&&a!=2&&b!=2)?11:19;
        const Z radius=scale/(1<<d);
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
    void test(Ball y){
        Block b;positive(b,y);cap(b,y);put(b);
        for(int i:{0,1,2}){
            Clause& c=row[nr++];c.b.clear();
            for(int k:all)if(k!=i)c.b.push_back({y.x[k]+y.tol-eta});
            Block allin;
            for(int j:{0,1,2})if(j!=i){
                Ball u{act(y.x,move(i,j)),y.tol};
                inD(allin,u);
            }
            c.b.push_back(allin);
        }
    }
    bool start(){
        nr=0;reset();precise=true;
        if(local()){stats.local++;return false;}
        for(int j:{5,6,7})add(2*one-var(j));
        add(eta);add(cn(scale/2)-eta);
        Block b;
        Y[0]={Wvar,A{}};
        for(int j=1;j<=3;j++)Y[j]=h({position(j),{}});
        for(int i:all){
            Z rmax=*max_element(R[i].begin(),R[i].end());
            Z rmin=*min_element(R[i].begin(),R[i].end());
            add(14*(Wvar[i]+cn(rmax-R[i][0]+coarse))-one-eta);
            if(i==3||i==1-target){
                Clause& ex=row[nr++];ex.b.clear();
                for(int k:{2,3})if(R[i][k]<=rmin+coarse){
                    Block t{-Y[k].x[i]+Y[k].tol};
                    for(int u:{0,1})t.push_back(Y[u].x[i]-Y[k].x[i]+Y[k].tol+Y[u].tol);
                    ex.b.push_back(t);
                }
                if(ex.b.empty())return false;
                if(ex.b.size()==1){put(ex.b[0]);nr--;}
            }
            A a=eta-Y[0].x[i];
            A z=eta-Y[1].x[i]+Y[1].tol;
            if(R[i][1]-R[i][0]>coarse)add(a);
            else if(R[i][0]-R[i][1]>coarse)add(z);
            else row[nr++].either(a,z);
        }
        positive(b,Y[1]);cap(b,Y[0]);cap(b,Y[1]);
        Ball x=h({position(2)+position(target,eta),{}},true);
        positive(b,x);
        for(int j:{1,2,3})positive(b,h({position(0,one-eta)+position(j,eta),{}}));
        put(b);
        Basis a;
        if(!possible(a)){++stats.basic;return false;}
        int mark=n;
        Clause &ap=row[nr++];ap.b.clear();
        for(int j:{2,3}){
            Block b;
            for(int i:all)b.push_back(Y[j].x[i]+Y[j].tol+256*eta);
            ap.b.push_back(b);
        }
        for(int j:all){
            Ball u=h({position(j,one+eta),{}},true);
            Block b{4*eta-Y[0].x[j],4*eta-Y[1].x[j]+Y[1].tol};
            for(int i:all)b.push_back(u.x[i]+u.tol+256*eta);
            ap.b.push_back(b);
        }
        add(one-eta-x.x[0]+x.tol);

        Clause &cent=row[nr++];
        A rho=one-3*eta;
        Block mid;
        for(int j:all){
            P x={eta,eta,eta,eta};x[j]=x[j]+rho;
            positive(mid,h({x,{}},true));
        }
        cent.b={{rho},mid};
        for(int i:all){
            Clause &c=row[nr++];c.b.clear();
            for(int j:all)if(i!=j)c.b.push_back({x.x[pull[i][j]]-eta+x.tol});
            Block t;
            Ball y{position(i,eta)+act(x.x,sig[i]),x.tol};
            inD(t,y);c.b.push_back(t);
        }
        for(int j:{0,1})test(Y[j]);
        for(int j:{1,2,3})test(h({position(0,one-eta)+position(j,eta),{}}));
        test(h({position(1,one-eta)+position(0,eta),{}}));
        for(int k:{1,2,3}){
            A step=mul(eta,scale*k/4);
            for(int j:{1,2,3})test(h({position(0,one-step)+position(j,step),{}}));
            test(h({position(1,one-step)+position(0,step),{}}));
        }
        // For layouts 2 and 3, the mother edge 31 is opposite the forced edge 20.
        if(target==0){
            int j=pull[3][1];
            for(int k:{1,2,3,4}){
                A step=mul(eta,scale*k/4);
                test(h({position(1,one-step)+position(j,step),{}}));
            }
        }
        if(!possible(a,mark)){++stats.basic;return false;}
        assert(nr<100);
        for(int i=0;i<nr;i++)row[i].chosen=false;
        budget=dr<=scale/2048?1000:160;
        return walk(a,0);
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
    #include "../hinge/tight.hpp"
    #include "../hinge/path.hpp"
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
    cout<<" "<<job.index;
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
int main(int argc,char**argv){
    assert(argc<=2);
    int start=argc==1?0:stoi(argv[1]);
    assert(start>=0&&start<4);
    int end=argc==1?4:start+1;
    cout<<setprecision(11);
    for(int v=start;v<end;v++){
        stats=Stats{};
        LP::proofs=LP::iterations=0;
        job.load(v);
        cerr<<"layout="<<v<<" cumulative counts by chart"<<endl;
        for(int j=0;j<8;j++){
            D q{};q[j%4]=1;
            run(j,0,q);
            stats.print(j);
        }
        if(stats.open)return 1;
        assert(stats.lp==stats.leaves && stats.boxes*7+8==stats.leaves*8);
        cerr<<"PASS layout "<<v<<" depths";
        for(int i=0;i<=maxdepth;i++)cerr<<" "<<stats.at[i];
        cerr<<endl;
    }
}
