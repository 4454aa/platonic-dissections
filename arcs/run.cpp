#include "bounds.hpp"
using Bits=__uint128_t;
int countbits(Bits t){return __builtin_popcountll(uint64_t(t))+__builtin_popcountll(uint64_t(t>>64));}
int firstbit(Bits t){return uint64_t(t)?__builtin_ctzll(uint64_t(t)):64+__builtin_ctzll(uint64_t(t>>64));}
using Choice=vector<Bundle*>;
struct Orbit{
    int target=0;
    Bits by[24]{};
    int M=0;
    int mask[72]{};
    Bundle opt[72];
    bool cover(Bits allowed,int still)const{
        if(!still)return true;
        int best=100;
        Bits u=0;
        for(int i=still;i;i&=i-1){
            auto m=allowed&by[__builtin_ctz(i)];
            if(!m)return false;
            if(countbits(m)<best)best=countbits(m),u=m;
        }
        for(;u;u&=u-1){
            int w=mask[firstbit(u)];
            Bits v=allowed;
            for(int i=w;i;i&=i-1)v&=~by[__builtin_ctz(i)];
            if(cover(v,still^w))return true;
        }
        return false;
    }
    static bool admits(Database&db,const Bundle&b,const Vec&x){
        for(auto r:b)if(dot(db.value(r),x)<-eps)return false;
        return true;
    }
    Choice extra(Database&db,const Vec&x){
        Bits yes=0;
        for(int i=0;i<M;i++)if(admits(db,opt[i],x))yes|=Bits(1)<<i;
        Choice q;
        if(cover(yes,target))return q;
        for(int j=0;j<M;j++)if(!(yes&(Bits(1)<<j))){
            auto v=yes|(Bits(1)<<j);
            if(cover(v,target))q.push_back(&opt[j]);else yes=v;
        }
        assert(!cover(yes,target));
        if(q.empty())throw logic_error("no combinatorial cover");
        return q;
    }
};
struct Tile{
    int mode,p,q;
    bool unique;
    vector<pair<Row*,array<Poly,3>>> angles;
    Mat R,S,Rt,St;
    Pt A=vertex(0),E3=vertex(3);
    Pt B,C,W,Z;
    Form t0,t3;
    Database db;
    exact::Library library;
    vector<int> L[3];
    Bundle initial;
    deque<Orbit> orbits;
    vector<Choice> clauses;
    Pt g(const Pt&x)const{return E3+R*(x-B);}
    Pt f(const Pt&x)const{return W+S*(x-A);}
    Pt pre(const Pt&x,int c)const{return c==0?x:c==1?B+Rt*(x-E3):A+St*(x-W);}
    void apex(const Pt&X,const Mat&L,int k){
        for(int i=0;i<4;i++){
            array<Poly,3> check{};
            int v=0;
            for(int j=0;j<4;j++)if(j!=k){
                for(int s=0;s<5;s++)check[v][s]=L[i][k][s]-L[i][j][s];
                v++;
            }
            angles.push_back({db.add(X[i],-1),check});
        }
        for(int i=0;i<4;i++){
            initial.push_back(db.add(X[i]));
            initial.push_back(db.add(variable(0)-X[i],-1));
        }
    }
    Tile(int h,int a,int i,int j,const Mat&r,const Mat&s):mode(h),p(i),q(j),R(r),S(s),Rt(trans(r)),St(trans(s)){
        L[0]={0,p};L[1]={0};L[2]={0};L[a==3?0:1].push_back(q);
        B={variable(0)-variable(1)-variable(2)-variable(3),variable(1),variable(2),variable(3)};
        W={variable(0)-variable(4)-variable(5)-variable(6),variable(4),variable(5),variable(6)};
        C=g(A);Z=f(B);
        apex(B,Rt,3);apex(C,R,0);apex(W,S,0);
        for(int i=0;i<4;i++){
            initial.push_back(db.add(Z[i]));initial.push_back(db.add(variable(0)-Z[i],-1));
            array<Poly,3> check{};
            for(int j=0;j<3;j++){
                for(int l=0;l<4;l++)for(int t=0;t<5;t++)for(int k=0;k<5;k++)
                    check[j][t+k]=check[j][t+k]+S[i][l][t]*(Rt[l][3][k]-Rt[l][j][k]);
            }
            angles.push_back({db.add(Z[i],-1),check});
        }
        t0=variable(0)-B[0];t3=variable(0)-C[3];
        initial.push_back(db.add(t0-variable(0,7,12)));
        initial.push_back(db.add(t3-variable(0,7,12)));
    }
    void generate(const Pt&Y,int fixed,int k){
        auto&o=orbits.emplace_back();
        o.target=(1<<24)-1;
        if(fixed>=0)for(int i:L[fixed])o.target^=1<<i;
        for(int c=0;c<3;c++)for(int r=0;r<24;r++){
            int mask=0;
            for(int h:L[c])mask|=1<<mult[h][r];
            if(mask&~o.target)continue;
            for(int i=mask;i;i&=i-1)o.by[__builtin_ctz(i)]|=Bits(1)<<o.M;
            o.mask[o.M]=mask;
            auto &b=o.opt[o.M++];
            Pt y=perm(r,Y),x=pre(y,c),gx=g(x),fx=f(x);
            for(int j=0;j<4;j++){
                if(c!=0)b.push_back(db.add(x[j]));
                if(c!=1)b.push_back(db.add(gx[j]));
                if(c!=2)b.push_back(db.add(fx[j]));
            }
            if(unique&&k<=1&&c==k&&G[r][k?3:0]==(k?3:0))
                for(int i=0;i<4;i++)b.push_back(db.add(y[i]-Y[i]));
            if((k==2||k==3)&&c<=1){
                int i=G[inv[r]][c?3:0];
                b.push_back(db.add(k==2?W[i]-Z[i]:Z[i]-W[i]));
            }
            if(k==4&&c<=1){
                double d2=0;
                for(int j=0;j<4;j++){
                    double z=y[j].value(0,0)-(j==(c?3:0));
                    d2+=z*z/2;
                }
                int lower=int(sqrt(d2)*60);
                int sq=0;
                for(int j=0;j<4;j++){
                    int z=int(y[j].a[0][0].a)-scale*(j==(c?3:0));
                    sq+=z*z;
                }
                while(2*lower*lower>sq)lower--;
                b.push_back(db.add(t0-variable(0,lower,60)));
                b.push_back(db.add(t3-variable(0,lower,60)));
            }
            if(k<=1&&c<=1)b.push_back(db.add(y[c?3:0]-(k?C[3]:B[0])));
            for(int j=0;j<4;j++){
                if(c!=2)b.push_back(db.add(variable(0)-fx[j],-1));
                if(j!=0){
                    auto u=variable(0)-x[0]+x[j];
                    b.push_back(db.add(2*t0-u));b.push_back(db.add(2*t3-u));
                }
                if(j!=3){
                    auto u=variable(0)-gx[3]+gx[j];
                    b.push_back(db.add(2*t0-u));b.push_back(db.add(2*t3-u));
                }
            }
        }
        for(int i=o.target;i;i&=i-1){
            Choice w;
            for(auto z=o.by[__builtin_ctz(i)];z;z&=z-1)w.push_back(&o.opt[firstbit(z)]);
            clauses.push_back(w);
        }
    }
    void prepare(){
        if(!orbits.empty())return;
        generate(B,0,0);generate(C,1,1);generate(W,2,2);generate(Z,2,3);
        for(array<int,4> w:vector<array<int,4>>{{1,1,1,1},{1,1,0,0},{1,1,1,0},{1,2,0,0},{1,1,2,0}}){
            Pt y{};
            int d=accumulate(w.begin(),w.end(),0);
            for(int i=0;i<4;i++)y[i]=variable(0,w[i],d);
            generate(y,-1,4);
        }
    }
    int nodes=0,limit=800;
    int alt=0;
    bool recover(LP&lp,int depth){
        auto &arc=lp.tr.arc;
        double old=db.u;
        if(depth>70||alt>=25||nodes>=limit)throw Incomplete{1};
        alt++;
        for(double f : {.001,.999,.25,.75}){
            double t=arc.point(f);
            if(t==old)continue;
            db.start(t);
            int len=lp.size();
            try{
                Basis F;
                bool v=lp.check(F,1,true)&&search(lp,F,depth+1);
                db.start(old);return v;
            }catch(Incomplete e){
                lp.pop(len);
                if(e.reason!=1){db.start(old);throw;}
            }
        }
        db.start(old);throw Incomplete{1};
    }
    bool search(LP&lp,Basis K,int depth){
        if(++nodes>limit||depth>200)throw Incomplete{3};
        int n=lp.size();
        int select=-1,mi=100,samples=0;
        for(int j=0;j<int(clauses.size());j++){
            auto &cl=clauses[j];
            bool ok=false;
            for(auto b:cl)if(Orbit::admits(db,*b,K.x[0])){ok=true;break;}
            if(ok)continue;
            int cand=0;
            for(auto b:cl){
                Basis F=K;
                lp.push(*b);
                if(lp.check(F,n))cand++;
                lp.pop(n);
                if(cand>=mi)break;
            }
            if(cand<mi)select=j,mi=cand;
            if(mi<=1||++samples>10)break;
        }
        if(select<0){
            for(auto&o:orbits){
                Choice w=o.extra(db,K.x[0]);
                if(w.empty())continue;
                select=int(clauses.size());clauses.push_back(w);break;
            }
            if(select<0)return true;
        }
        Choice options=clauses[select];
        for(auto b:options){
            lp.push(*b);
            Basis F=K;
            bool feasible;
            try{
                feasible=lp.check(F,n,true);
            }catch(Incomplete e){
                if(e.reason!=1)throw;
                int restore=lp.size();
                if(recover(lp,depth))return true;
                lp.pop(restore);
                feasible=false;
            }
            if(feasible&&search(lp,F,depth+1))return true;
            lp.pop(n);
        }
        return false;
    }
#include "volume.inc"
    int solve(Arc a){
        db.start(a.point());nodes=alt=0;counter[8]++;
        try{
            LP lp(db,transform(a),library);
            lp.push(initial);
            for(auto&pr:angles)for(auto&q:pr.second)if(lp.tr.positive(q)){
                lp.rows.push_back(pr.first);break;
            }
            addvolume(lp);
            Basis K;
            if(!lp.check(K,1,true))return 0;
            prepare();
            if(search(lp,K,0))return 4;
            return 0;
        }catch(Incomplete e){return e.reason;}
    }
    int deepest=0,leaves=0;
    int run(Arc x,int hi){
        if(x.empty())return 0;
        deepest=max(deepest,x.depth);
        db.margin=0;
        int f=solve(x);
        if(f&&x.depth>=7){
            for(double k : {.8,5.,26.}){
                db.margin=min(.02,k/x.denom());
                f=solve(x);
                if(!f)break;
            }
        }
        counter[10+f]++;
        if(!f){leaves++;return 0;}
        if(x.depth>=hi){
            cerr<<" miss "<<x.depth<<" "<<x.num<<" type "<<f<<" nodes "<<nodes;
            return f;
        }
        if(int s=run(x.half(0),hi))return s;
        return run(x.half(1),hi);
    }
};
int main(int argc,char**argv){
    init();
    static_assert(sizeof(long)>=8);
    assert(argc==2);
    int job=stoi(argv[1]);assert(0<=job&&job<5);
    const Arc start[]={{1,0},{1,0},{1,0},{2,-1},{3,0}};
    const int sizes[]={790,524,720,4752,4752};
    int mode,a,p,q,M;
    cin>>mode>>a>>p>>q>>n>>M;
    assert(cin&&mode==min(job,3));
    assert(M==(mode==3?120:48)&&n==(mode>=2?3:1));
    assert(a==(mode==1?2:3));
    base={E{4,0},E{},E{8*n,0},E{},E{4*n*n,0}};
    vector<Mat>T(M);
    int keep[120],least[120];
    for(int i=0;i<M;i++){
        cin>>keep[i]>>least[i];
        for(int j=0;j<=4;j++)for(auto&r:T[i])for(auto&x:r)cin>>x[j].a>>x[j].b;
    }
    int N;
    cin>>N;assert(cin&&N==sizes[job]);
    int depth=0,leaves=0;
    set<pair<int,int>> seen;
    for(int k=0;k<N;k++){
        int r,s;
        cin>>r>>s;
        assert(cin&&0<=r&&r<M&&0<=s&&s<M);
        assert(least[r]&&!(keep[r]&&keep[s]));
        assert(seen.emplace(r,s).second);
        Tile model(mode,a,p,q,T[r],T[s]);
        model.unique=!keep[r];
        if(model.run(start[job],20)){
            cerr<<" job "<<job<<" pair "<<r<<" "<<s<<endl;
            return 1;
        }
        leaves+=model.leaves;
        depth=max(depth,model.deepest);
    }
    string tail;
    assert(!(cin>>tail));
    cout<<"arc "<<job<<" pairs "<<N<<" leaves "<<leaves<<" deepest "<<depth
        <<" tests "<<counter[8]<<" rational conflicts "<<counter[0]+counter[3]
        <<" cofactor conflicts "<<counter[2]<<" PASS"<<endl;
}
