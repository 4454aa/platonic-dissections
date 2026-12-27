#include "proof.hpp"
using namespace proof;
using namespace std;
#include <numeric>
using Pt=array<Form,4>;
using Mat=array<array<K,4>,4>;
using Perm=array<int,5>;
using Types=array<int,5>;
int mult[60][60],iv[60];
vector<int> H;
Perm G[60];
Mat M[120];
void init(){
    auto& f=cin;
    for(int g=0;g<60;g++){
        for(auto&t:G[g])f>>t;
        for(int i=0;i<4;i++)for(int j=0;j<4;j++){
            int x,y;f>>x>>y;
            M[g][i][j]=K(x,y);
            M[g+60][i][j]=-M[g][i][j];
        }
        if(G[g][4]==4)H.push_back(g);
    }
    assert(f&&H.size()==12);
    for(int i=0;i<60;i++)for(int j=0;j<60;j++){
        auto v=G[j];for(auto&x:v)x=G[i][x];
        int k=lower_bound(G,G+60,v)-G;assert(k<60&&G[k]==v);
        mult[i][j]=k;if(k==0)iv[i]=j;
    }
}
Pt operator+(Pt a,const Pt&b){for(int i=0;i<4;i++)a[i]=a[i]+b[i];return a;}
Pt operator-(Pt a,const Pt&b){for(int i=0;i<4;i++)a[i]=a[i]-b[i];return a;}
Pt operator*(K c,Pt a){for(auto&x:a)x=c*x;return a;}
Pt operator*(const Mat&m,const Pt&v){
    Pt r{};
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)r[i]=r[i]+m[i][j]*v[j];
    for(auto&v:r)v=v/4;
    return r;
}
Pt perm(int h,const Pt&v){Pt r;for(int i=0;i<4;i++)r[G[h][i]]=v[i];return r;}
Mat trans(const Mat&m){Mat r;for(int i=0;i<4;i++)for(int j=0;j<4;j++)r[i][j]=m[j][i];return r;}
Pt vertex(int i){Pt v{};v[i]=var(0);return v;}
using Bundle=vector<Rule>;
struct Option{
    Bundle rows;
    int c=0,h=0,mask=0;
    void add(Form v){rows.emplace_back(v);}
    bool admits(const Vec&x)const{
        for(auto&r:rows)if(dot(x,r.f)<-eps)return false;
        return true;
    }
};
struct Clause{
    vector<Option> opt;int id=-1;
    bool covered(const Vec&x)const{
        for(auto&v:opt)if(v.admits(x))return true;
        return false;
    }
};
struct Orbit{
    vector<Option> opt;
    uint64_t by[12]{};
    int universe=0;
    bool solve(uint64_t allowed,int still)const{
        if(!still)return true;
        int mi=10;uint64_t opts=0;int left=still;
        while(left){
            int j=__builtin_ctz(left);left&=left-1;
            uint64_t u=by[j]&allowed;
            if(!u)return false;
            int size=__builtin_popcountll(u);
            if(size<mi)mi=size,opts=u;
        }
        while(opts){
            int j=__builtin_ctzll(opts);opts&=opts-1;
            int mask=opt[j].mask;uint64_t r=allowed;
            for(int t=mask;t;t&=t-1)r&=~by[__builtin_ctz(t)];
            if(solve(r,still^mask))return true;
        }
        return false;
    }
    bool refute(const Vec&x,Clause&out)const{
        uint64_t allowed=0;
        for(int i=0;i<int(opt.size());i++)if(opt[i].admits(x))allowed|=1ull<<i;
        if(solve(allowed,universe))return false;
        for(int i=0;i<int(opt.size());i++)if(!(allowed&(1ull<<i))){
            uint64_t v=allowed|(1ull<<i);
            if(!solve(v,universe))allowed=v;
            else out.opt.push_back(opt[i]);
        }
        assert(!solve(allowed,universe));
        return true;
    }
};
int hbit(int h){return 1<<(find(H.begin(),H.end(),h)-H.begin());}
struct TileProblem{
    Types t;
    int a;vector<int> L[3];
    Mat R,S,Rt,St;
    const Pt A=vertex(0),E=vertex(3);
    Pt B,C,W,Z,V;

    vector<Clause> clauses;vector<Orbit> global;
    LP lp;
    long long nodes=0;
    int depth=0;
    Pt f(const Pt&x)const{return W+S*(x-A);}
    Pt g(const Pt&x)const{return E+R*(x-B);}
    Pt pre(const Pt&x,int c)const{
        return c==0?x:c==1?B+Rt*(x-E):A+St*(x-W);
    }
    void apex(const Pt&v){
        for(int i=0;i<4;i++){
            lp.add(v[i]);lp.add(var(0)-v[i],true);
        }
    }
    TileProblem(Types q,int a):t(q),a(a){
        for(int i=0;i<a;i++)L[0].push_back(t[i]);
        L[1].push_back(0); L[2].push_back(0);
        if(a==2)L[1].push_back(mult[t[2]%60][iv[t[3]%60]]);
        R=M[t[3]];S=M[t[4]];Rt=trans(R);St=trans(S);
        V={K(-1)*(var(1)+var(2)+var(3)),var(1),var(2),var(3)};
        B=A+V;C=E-R*V;
        W={var(0)-var(4)-var(5)-var(6),var(4),var(5),var(6)};
        Z=f(B);
        apex(B);apex(C);apex(W);apex(Z);
    }
    void prepare(){
        for(int k=0;k<4;k++){
            auto Y=k==0?B:k==1?C:k==2?W:Z;
            orbit(Y,min(k,2),k);
        }
        vector<array<int,4>> pts={{1,1,0,0},{1,1,1,1},{1,1,1,0}};
        int k=4;
        for(auto x:pts){
            Pt y{};
            for(int i=0;i<4;i++)y[i]=K(x[i])*var(0)/accumulate(x.begin(),x.end(),0);
            orbit(y,-1,k++);
        }
    }
    void orbit(const Pt&Y,int fixed,int k){
        Orbit orbit;
        for(int h:H){
            if(fixed>=0&&find(L[fixed].begin(),L[fixed].end(),h)!=L[fixed].end())continue;
            Clause point;point.id=k;orbit.universe|=hbit(h);
            for(int c=0;c<3;c++)for(int p:L[c]){
                int r=mult[iv[p]][h];
                if(c==fixed){
                    bool no=false;
                    for(int l:L[c])for(int m:L[c])if(mult[l][r]==m)no=true;
                    if(no)continue;
                }
                Option op;op.c=c;op.h=r;
                Pt y=perm(r,Y);Pt x=pre(y,c);Pt gx=g(x);Pt fx=f(x);
                for(int j=0;j<4;j++){
                    if(c!=0)op.add(x[j]);
                    if(c!=1)op.add(gx[j]);
                    if(c!=2)op.add(fx[j]);
                }
                if(!p){
                    for(int l:L[c])op.mask|=hbit(mult[l][r]);
                    for(int i=op.mask;i;i&=i-1)orbit.by[__builtin_ctz(i)]|=1ull<<orbit.opt.size();
                    orbit.opt.push_back(op);
                }
                point.opt.push_back(std::move(op));
            }
            clauses.push_back(std::move(point));
        }
        global.push_back(std::move(orbit));
    }
    Vec witness{};
    bool search(const Basis&K,int d=0){
        depth=max(d,depth);nodes++;
        int row=lp.size();
        int best=100;int k=-1;
        int samples=0;
        for(int j=0;j<int(clauses.size());j++){
            const auto&c=clauses[j];
            if(c.covered(K.x[0]))continue;
            int cand=0;
            for(int i=0;i<int(c.opt.size());i++){
                auto &op=c.opt[i];
                Basis F=K;
                lp.push(op.rows);
                if(lp.check(F,row))cand++;
                lp.pop(row);
                if(k>=0&&cand>=best)break;
            }

            if(k<0||cand<best){k=j;best=cand;}
            if(best<=1||++samples>10)break;
        }
        if(k<0){
            for(auto&o:global){
                Clause extra;
                if(o.refute(K.x[0],extra)){
                    clauses.push_back(std::move(extra));
                    return search(K,d);
                }
            }
            witness=K.x[0];return true;
        }
        // Re-run each alternative of this necessary disjunction.
        // A branch can close only by a checked exact certificate or by
        // the complete exclusion of all alternatives in a child.
        int n=int(clauses[k].opt.size());
        for(int i=0;i<n;i++){
            lp.push(clauses[k].opt[i].rows);
            Basis next=K;
            if(lp.check(next,row,true)&&search(next,d+1))return true;
            lp.pop(row);
        }
        return false;
    }
    bool solve(){
        Basis K;
        if(!lp.check(K,1,true))return false;
        prepare();
        return search(K);
    }
};
int main(){
    init();
    for(int a : {3,2}){
        int done=0,survive=0,maxdepth=0;long long nodes=0,leaves=0;
        // All P and J. Index 3 always represents the placement at e3.
        for(int p:H)if(G[p][0]==1)
        for(int q:H)if(G[q][a==3?0:3]==2)
        for(int r=0;r<120;r++)for(int s=0;s<120;s++){
            if(G[r%60][4]==4&&G[s%60][4]==4)continue;
            Types t={0,p,a==3?q:mult[q][r%60]+60*(r/60),r,s};
            TileProblem m(t,a);
            if(m.solve()){
                cerr<<"not excluded";
                for(auto x:t)cerr<<" "<<x;
                cerr<<endl;
                return 1;
            }
            done++;maxdepth=max(maxdepth,m.depth);nodes+=m.nodes;leaves+=m.lp.count;
            if(m.nodes)survive++;
        }
        assert(done==124416);
        cout<<a<<"+"<<4-a<<" checked "<<done<<" initial feasible "<<survive<<" nodes "<<nodes<<" exact conflicts "<<leaves<<" max depth "<<maxdepth<<" coefficient bound "<<maximum<<endl;
    }
    return 0;
}
