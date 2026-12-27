#include "cert.hpp"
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
    Perm p={0,1,2,3,4};int k=0;
    do{G[k]=p;H.push_back(k++);}while(next_permutation(p.begin(),p.begin()+4));
    assert(k==24);
    for(int i:H)for(int j:H){
        auto v=G[j];for(auto&x:v)x=G[i][x];
        int k=lower_bound(G,G+24,v)-G;assert(k<24&&G[k]==v);
        mult[i][j]=k;if(k==0)iv[i]=j;
    }
}
using Wide=__uint128_t;
int ones(Wide m){
    return __builtin_popcountll(uint64_t(m))+__builtin_popcountll(uint64_t(m>>64));
}
int bottom(Wide m){
    if(uint64_t(m))return __builtin_ctzll(uint64_t(m));
    return 64+__builtin_ctzll(uint64_t(m>>64));
}
Pt operator+(Pt a,const Pt&b){for(int i=0;i<4;i++)a[i]=a[i]+b[i];return a;}
Pt operator-(Pt a,const Pt&b){for(int i=0;i<4;i++)a[i]=a[i]-b[i];return a;}
Pt operator*(K c,Pt a){for(auto&x:a)x=c*x;return a;}
Pt operator*(const Mat&m,const Pt&v){
    Pt r{};
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)r[i]=r[i]+m[i][j]*v[j];
    for(auto&v:r)v=v/den;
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
    Wide by[24]{};
    int universe=0;
    bool solve(Wide allowed,int still)const{
        if(!still)return true;
        int mi=10;Wide opts=0;int left=still;
        while(left){
            int j=__builtin_ctz(left);left&=left-1;
            Wide u=by[j]&allowed;
            if(!u)return false;
            int size=ones(u);
            if(size<mi)mi=size,opts=u;
        }
        while(opts){
            int j=bottom(opts);opts&=opts-1;
            int mask=opt[j].mask;Wide r=allowed;
            for(int t=mask;t;t&=t-1)r&=~by[__builtin_ctz(t)];
            if(solve(r,still^mask))return true;
        }
        return false;
    }
    bool refute(const Vec&x,Clause&out)const{
        Wide allowed=0;
        for(int i=0;i<int(opt.size());i++)if(opt[i].admits(x))allowed|=Wide(1)<<i;
        if(solve(allowed,universe))return false;
        for(int i=0;i<int(opt.size());i++)if(!(allowed&(Wide(1)<<i))){
            Wide v=allowed|(Wide(1)<<i);
            if(!solve(v,universe))allowed=v;
            else out.opt.push_back(opt[i]);
        }
        assert(!solve(allowed,universe));
        return true;
    }
};
int hbit(int h){return 1<<(find(H.begin(),H.end(),h)-H.begin());}
int testAligned;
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
        if(a==2)L[1].push_back(t[2]);
        R=M[t[3]];S=M[t[4]];Rt=trans(R);St=trans(S);
        V={K(-1)*(var(1)+var(2)+var(3)),var(1),var(2),var(3)};
        B=A+V;C=E-R*V;
        W={var(0)-var(4)-var(5)-var(6),var(4),var(5),var(6)};
        Z=f(B);
        apex(B);apex(C);apex(W);apex(Z);
        lp.add(var(0)-K(2)*B[0]);lp.add(var(0)-K(2)*C[3]);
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
                if(k<2&&c<2)op.add(y[c?3:0]-(k?C[3]:B[0]));
                if(!p){
                    for(int l:L[c])op.mask|=hbit(mult[l][r]);
                    for(int i=op.mask;i;i&=i-1)orbit.by[__builtin_ctz(i)]|=Wide(1)<<orbit.opt.size();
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
int main(int argc,char**argv){
    init();
    string name;
    int a,p,q,m,sets=0;
    bool quarter=argc==2&&string(argv[1])=="--quarter";
    assert(argc==1||quarter);
    while(cin>>name>>a>>p>>q>>m>>den){
        assert((m==48||m==120)&&den<=36&&den>0);
        scale=12*den*den*den;
        int wide[120],aligned[120],axis[120];
        for(int i=0;i<m;i++){
            cin>>wide[i]>>aligned[i]>>axis[i];
            for(auto&row:M[i])for(auto&x:row){
                cin>>x.a>>x.b>>x.c>>x.d;
                assert(max({abs(x.a),abs(x.b),abs(x.c),abs(x.d)})<=27);
            }
        }
        assert(cin);
        sets++;
        if(quarter)assert(name==(sets==1?"C4a":"C4b"));
        int done=0,survive=0,maxdepth=0;long long nodes=0,leaves=0;
        for(int r=0;r<m;r++)for(int s=0;s<m;s++){
            if((wide[r]&&wide[s])||(axis[r]&axis[s]))continue;
            Types t={0,p,q,r,s};
            TileProblem model(t,a);
            try{
                if(model.solve())throw runtime_error("not excluded");
            }catch(const exception&e){
                cerr<<name<<" "<<e.what();
                for(auto x:t)cerr<<" "<<x;
                cerr<<" max "<<maximum<<endl;
                return 1;
            }
            done++;maxdepth=max(maxdepth,model.depth);nodes+=model.nodes;leaves+=model.lp.count;
            if(model.nodes)survive++;
        }
        cout<<name<<" checked "<<done<<" initial "<<survive<<" nodes "<<nodes<<" conflicts "<<leaves<<" depth "<<maxdepth<<" bound "<<maximum<<endl;
        maximum=0;
    }
    assert(sets==(quarter?2:18));
}
