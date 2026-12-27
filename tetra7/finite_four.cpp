#define T7D 13
#include "pair_lp.hpp"
#include "four_a4.hpp"
#include <cstdlib>
using Four=First::Four;
using Choice=vector<Rule>;
using Clause=vector<Choice>;
using Point=array<Kvec,4>;
using FormPt=array<Form,4>;
using P4=array<int,4>;
const Kvec one=unit(0);
Point vertex(int i,Kvec c=one){Point x{};x[i]=c;return x;}
Point operator+(Point a,const Point&b){for(int i=0;i<4;i++)a[i]=a[i]+b[i];return a;}
Point operator-(Point a,const Point&b){for(int i=0;i<4;i++)a[i]=a[i]-b[i];return a;}
Group G;


map<First::Quad,First::Options> tab;
vector<vector<Form>> tangent_options;
int option=0;
void firstSetup(Four cfg){
    First::Quad v={cfg.r,cfg.q1,cfg.q2,cfg.q3};
    First::Normal norm(G,v);
    auto&opts=tab[norm.v];
    if(opts.empty())opts=First::Packet(G,norm.v).options();
    tangent_options.clear();
    if(opts.size()==1&&opts[0].empty()){tangent_options.emplace_back();return;}
    int p[5]={0,cfg.r,cfg.q1,cfg.q2,cfg.q3};
    Point A[5];
    for(int i=1;i<5;i++){
        int j=3*i-2;
        A[i]={one-unit(j)-unit(j+1)-unit(j+2),unit(j),unit(j+1),unit(j+2)};
    }
    if(!p[1])A[1]=vertex(3,unit(1))+vertex(0,one-unit(1));
    Form y[4][3]{};
    for(int i=0;i<4;i++){
        int b=norm.pos[0],j=norm.pos[i];
        int rel=G.mm[p[j]][G.iv[p[b]]];
        ensure(norm.v[i]==G.mm[norm.k][G.mm[rel][G.iv[norm.k]]]);
        auto&M=G.M[G.mm[G.iv[norm.v[i]]][norm.k]];
        for(int s=0;s<3;s++)for(int l=0;l<4;l++)for(int k=0;k<3;k++)
            y[i][s]=y[i][s]+(G.vt[l][k]*M[s][k])*A[j][l];
    }
    for(auto&rows:opts){
        auto&list=tangent_options.emplace_back();
        for(auto&r:rows){
            Form row{};
            for(int i=0;i<3;i++)for(int j=0;j<3;j++)
                row=row+r[3*i+j]*(y[1+i][j]-y[0][j]);
            list.push_back(row);
        }
    }
    ensure(tangent_options.size());
}


struct Report{
    long long configurations=0,pairs=0,axial=0,small=0,branches=0,leaves=0,open=0;
    int maxdepth=0;
    void show(ostream&out)const{
        out<<G.n<<" configurations "<<configurations<<" pairs "<<pairs<<" axial "<<axial<<" A4 "<<small<<" branches "<<branches
           <<" leaves "<<leaves<<" depth "<<maxdepth<<" cheap "<<times_.cheap
           <<" minors "<<times_.full<<" unresolved "<<open<<endl;
    }
} report;
int im(int h,int j){return j<3?(j+h)%3:3;}
int times(int i){return i==0?3:1;}
Point act(int h,const Point&A){Point x;for(int j=0;j<4;j++)x[im(h,j)]=A[j];return x;}

using IntVec=array<int,3>;
IntVec cross(IntVec a,IntVec b){
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
int prod(IntVec a,IntVec b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
vector<IntVec> kernel(const vector<IntVec>&rows){
    vector<IntVec>v;
    IntVec z{};
    for(auto a:rows)if(prod(a,a)){
        for(auto b:rows)if(prod(cross(a,b),cross(a,b))){
            auto x=cross(a,b);
            for(auto t:rows)if(prod(t,x))return {};
            v.push_back(x);return v;
        }
        for(int i=0;i<3;i++){z={};z[i]=1;auto x=cross(z,a);if(prod(x,x))v.push_back(x);}
        return v;
    }
    for(int i=0;i<3;i++){z={};z[i]=1;v.push_back(z);}return v;
}
struct Probe{
    int i,side,h;
    P4 dir;  // in source coordinates when i>=0
    P4 y;
    // i>=0 encodes the point h F_i(a) or h F_i(b).
};
struct Tile{
    Four cfg;
    int p[5],q,target[2],single;
    Point A[5];
    FormPt B[5];
    Form con;
    Arc arc;
    ELP lp;
    vector<Probe>probes;
    vector<Clause>tests;
    vector<bool>active;
    int far=0,hard=0,used=0;
    bool extra=false;
    Tile(Four t,Arc a,double rel=.5,double eps=1e-9):cfg(t),p{0,t.r,t.q1,t.q2,t.q3},
        q(G.order),target{0,q},single(1),arc(a),lp(a,rel,eps){
        tests.reserve(180);active.reserve(180);probes.reserve(180);
        con=G.den*one;
        A[0]=vertex(0);
        for(int i=1;i<5;i++){
            int j=3*i-2;
            A[i]={one-unit(j)-unit(j+1)-unit(j+2),unit(j),unit(j+1),unit(j+2)};
        }
        if(!p[1])A[1]=vertex(3,unit(1))+vertex(0,one-unit(1));
        ensure(!G.inside(p[1])||!p[1]);
        lp.nonneg(one-unit(1)-unit(2)-unit(3));
    }
    int rot(int i,int j)const{return G.mm[p[i]][G.iv[p[j]]];}
    void addR(FormPt&out,int g,const Point&x,int m=1){
        for(int s=0;s<4;s++)for(int j=0;j<D;j++)if(!x[s][j].zero()){
            K w=K(m)*x[s][j];
            for(int l=0;l<4;l++)out[l][j]=out[l][j]+G.rot[g][l][s]*w;
        }
    }
    FormPt image(int i,const Point&x,int den=1)const{
        FormPt out;
        for(int j=0;j<4;j++)out[j]=G.den*(K(den)*x[j]);
        (void)i;
        return out;
    }
    bool negative(const Poly&p)const{return lp.bn.negative(p);}
    bool fits(){
        if(G.inside(p[1]))return true;
        Poly alpha=G.rot[p[1]][q][0]+G.den/4;
        int s=arc.sign(alpha,false);
        if(s==1||s==2)return false;
        for(int t=0;t<2;t++){
            auto&R=G.rot[rot(1-t,t)];
            for(int l=0;l<4;l++)if(l!=target[1-t]){
                bool min=true;
                for(int j=0;j<4&&min;j++)if(j!=target[t]){
                    auto z=arc.sign(R[l][j]-R[l][target[t]],false);
                    if(!(z==1||z==2))min=false;
                }
                if(min)return false;
            }
        }
        return true;
    }
    void derivative(){
        if(G.n!=24||cfg.def!=6)return;
        array<int,7>r{};
        Point P[7];
        int n=0;
        for(int i=0;i<5;i++)for(int h=0;h<times(i);h++){
            r[n]=G.mm[G.h[h]][p[i]];P[n]=act(h,A[i]);n++;
        }
        ensure(n==7);
        if(G.subgroup(r)!=12)return;
        for(int g:r)ensure(G.isA4[g]);
        int M[3][3]={},H[3][3]={},R[7][3][3]={};
        for(int i=0;i<3;i++)for(int j=0;j<3;j++){
            for(int t=0;t<7;t++){
                auto z=G.M[r[t]][i][j]/2;ensure(!z.b&&abs(z.a)<=1);
                M[i][j]+=R[t][i][j]=int(z.a);
            }
            for(int t=0;t<G.order;t++){
                auto z=G.M[G.h[t]][i][j]/2;ensure(!z.b&&abs(z.a)<=1);
                H[i][j]+=int(z.a);
            }
        }
        vector<IntVec>l(6),brow(3);
        for(int i=0;i<3;i++)for(int j=0;j<3;j++){
            l[i][j]=M[j][i];l[3+i][j]=H[i][j];
            for(int k=0;k<3;k++)brow[i][j]+=(id[i][k]-R[1][i][k])*M[k][j];
        }
        auto L=kernel(l);if(L.size()!=1)return;
        auto a=L[0];
        Form shift[7][3];
        for(int t=0;t<7;t++)for(int i=0;i<3;i++){
            for(int k=0;k<4;k++)shift[t][i]=shift[t][i]+G.vt[k][i]*P[t][k];
            for(int k=0;k<3;k++)shift[t][i]=shift[t][i]-(G.vt[0][k]*K(R[t][i][k]))*one;
        }
        for(auto b:kernel(brow)){
            Form row{};
            for(int t=0;t<7;t++)for(int i=0;i<3;i++)for(int k=0;k<3;k++)if(i!=k){
                int u=3-i-k;
                for(int j=0;j<3;j++)row=row+K(a[i]*R[t][u][j]*b[j])*shift[t][k];
            }
            lp.put(row);lp.put(K(-1)*row);
        }
    }
    void volumes(int side,const FormPt&Y){
        int i0=target[side],i1=target[1-side];
        auto&R=G.rot[rot(1-side,side)];
        static const array<int,3> arr[]={{1,1,1},{1,2,2},{2,1,2},{2,2,1},
            {2,1,1},{1,2,1},{1,1,2},{3,1,1},{1,3,1},{1,1,3},
            {4,3,3},{3,4,3},{3,3,4},{1,0,0},{0,1,0},{0,0,1},
            {0,1,1},{1,0,1},{1,1,0}};
        I den[5];
        for(int j=0;j<5;j++){den[j]=lp.bn.upper(G.den,j);if(den[j]<=0)return;}
        for(auto v:arr){
            I a=I(600)*600*600*v[0]*v[1]*v[2],b=1;
            for(int j=0;j<4&&b;j++)if(j!=i1){
                Poly r;
                for(int k=0;k<4;k++)if(k!=i0)r=r+(R[j][k]-R[i1][k])*K(v[k-(k>i0)]);
                I m=7200;
                for(int u=0;u<5;u++){
                    I x=-lp.bn.upper(r,u);
                    if(x<=0){m=0;break;}
                    m=min(m,600*x/den[u]);
                }
                b*=m;
            }
            if(!b)continue;
            I k=I(cbrt(pow(sqrt(double(a))+sqrt(double(b)),2)/7)/10);
            ensure(k>=0&&k<2000);
            auto good=[&](I h){
                I w=I(7000)*h*h*h-a-b;
                if(w<=0)return true;
                auto x=Wide<3>(w).square();Wide<6> y(a);y.times(4*b);y.neg();x.add(y);return x.sign()<=0;
            };
            while(!good(k))k--;
            if(!k)continue;
            Form row=K(-k)*con;
            for(int j=0;j<4;j++)if(j!=i0)row=row+K(60*v[j-(j>i0)])*Y[j];
            lp.put(row);
        }
    }

    void centroid(){
        array<int,7> r{};
        Point total{};
        int n=0;
        for(int i=0;i<5;i++)for(int h=0;h<times(i);h++){
            r[n++]=G.mm[G.h[h]][p[i]];
            total=total+act(h,A[i]);
        }
        Mat3 M{},adj{};
        for(int g:r)for(int i=0;i<3;i++)for(int j=0;j<3;j++)M[i][j]=M[i][j]+G.M[g][i][j];
        for(int i=0;i<3;i++)for(int j=0;j<3;j++){
            int a=(i+1)%3,b=(i+2)%3,c=(j+1)%3,d=(j+2)%3;
            adj[j][i]=M[a][c]*M[b][d]-M[a][d]*M[b][c];
        }
        auto prod=mul(M,adj);K det=prod[0][0];
        for(int i=0;i<3;i++)for(int j=0;j<3;j++)
            ensure(prod[i][j]==det*K(i==j));
        W v;v.set(det);int sign=v.sign();
        Form physical[3];
        for(int i=0;i<3;i++)for(int j=0;j<4;j++)physical[i]=physical[i]+G.vt[j][i]*total[j];
        Form center[3];
        for(int i=0;i<3;i++)for(int j=0;j<3;j++)center[i]=center[i]+adj[i][j]*physical[j];
        if(!sign){
            for(auto&a:center){lp.put(a);lp.put(K(-1)*a);}return;
        }
        Form cs[5][4]{};
        auto den=det*K(sign);
        auto dc=den*con;
        for(int i=0;i<5;i++){
            for(int k=0;k<4;k++){
                auto&x=cs[i][k];
                x=den*(G.den*A[i][k]);
                for(int l=0;l<3;l++)for(int j=0;j<3;j++)if(!G.M[p[i]][l][j].zero()){
                    Poly w=G.vt[k][l]*(K(-2*sign)*G.M[p[i]][l][j]);
                    for(int q=0;q<D;q++)x[q]=x[q]+w*center[j][q];
                }
                lp.put(K(42)*x-dc);lp.put(K(11)*dc-K(18)*x);
                for(int j=0;j<k;j++)lp.put(K(7)*(x+cs[i][j])-dc);
            }
        }

        if(extra&&arc.depth>=11){
            const int lo[3][2]={{1,41},{1,20},{3,38}};
            const int hi[3][2]={{14,23},{25,49},{10,23}};
            const int pr[3][2]={{2,13},{7,31},{13,46}};
            auto safe=[&](const Form&row){
                for(auto&x:row)if(x.norm()>=(1<<22))return;
                lp.put(row);
            };
            for(int mask=1;mask<128;mask++){
                int r=0;
                for(int i=0;i<7;i++)r+=((mask>>i)&1);
                if(r>3)continue;
                auto l=lo[r-1],u=hi[r-1],b=pr[r-1];
                Form y[4]{};
                for(int i=0;i<7;i++)if(mask>>i&1){
                    int j=i<3?0:i-2;
                    int s=i<3?3-i:0;
                    for(int k=0;k<4;k++)y[k]=y[k]+cs[j][im(s,k)];
                }
                for(int k=0;k<4;k++){
                    safe(K(l[1])*y[k]-K(l[0]*r)*dc);
                    safe(K(u[0]*r)*dc-K(u[1])*y[k]);
                    for(int j=0;j<k;j++)
                        safe(K(b[1])*(y[j]+y[k])-K(b[0]*r)*dc);
                }
            }
        }

        for(int k=0;k<4;k++){
            auto u=K(-7)*dc;
            for(int i=0;i<5;i++)for(int h=0;h<times(i);h++)u=u+K(4)*cs[i][im(h,k)];
            for(auto&x:u)ensure(x.zero(),"centroid sum");
        }
    }


    void setup(){
        for(int i=0;i<5;i++){
            B[i]=image(i,A[i]);
            addR(B[i],rot(i,1),vertex(q)-A[1]);
            for(int s=0;s<2;s++)if(i!=s){
                auto&R=G.rot[rot(i,s)];
                for(int j=0;j<4;j++){
                    bool strict=false;
                    for(int k=0;k<4&&!strict;k++)if(k!=target[s])strict=negative(R[j][k]-R[j][target[s]]);
                    auto row=s?B[i][j]:G.den*A[i][j];
                    lp.put(row,strict);lp.put(con-row,true);
                }
            }
        }
        for(int t=0;t<2;t++){
            auto y=t?image(1,A[1]):B[0];
            lp.put(K(12)*con-K(25)*y[target[t]]);
            volumes(t,y);
        }
        if(!p[1]){
            for(int i=2;i<5;i++)if(G.inside(p[i]))
                for(int j=0;j<3;j++)lp.put(G.den*A[1][q]-B[i][j],true);
        }
        derivative();centroid();
        if(option>=0)for(auto&f:tangent_options.at(option)){lp.put(f);lp.put(K(-1)*f);}
        lp.begin();
    }

    void make(int stage0){
        if(!p[1]&&stage0==0)probes.push_back({-8,0,0,{-3,1,1,1},{}});
        if(stage0<=1){
            for(int i=single;i<5;i++)for(int s=0;s<2;s++)if(i!=s)
                for(int h=1;h<G.order;h++){
                    if(!stage0){
                        P4 d={1,1,1,1};d[target[s]]=-3;
                        probes.push_back({i,s,h,d,{}});
                    }else for(int j=0;j<4;j++)if(j!=target[s]){
                        P4 d={1,1,1,1};d[target[s]]=-67;d[j]=65;
                        probes.push_back({i,s,h,d,{}});
                    }
                }
        }else{
            P4 w={0,1,2,3};
            do{
                P4 d={1,1,1,1};d[w[0]]=-67;d[w[1]]=65;
                for(P4 r:{P4{1,1,0,0},P4{2,1,0,0},P4{1,1,1,0},P4{1,1,1,1}}){
                    P4 y{};for(int j=0;j<4;j++)y[w[j]]=r[j];
                    probes.push_back({-1,0,0,d,y});
                }
            }while(next_permutation(w.begin(),w.end()));
        }
        tests.resize(probes.size());active.resize(probes.size());
    }
    void candidate(Choice&c,const Probe&probe,int j,int h){
        int i=probe.i,s=probe.side,step=probe.h,den=1;
        bool fixed=i<0;
        if(fixed)den=accumulate(probe.y.begin(),probe.y.end(),0);
        Point base;
        P4 dir;
        if(fixed){
            for(int k=0;k<4;k++)base[k]=K(probe.y[im(h,k)])*one,dir[k]=probe.dir[im(h,k)];
        }else{
            ensure(!h&&j>=single);dir=probe.dir;
            base=act(step,A[i]);
        }
        base=base-Point{K(den)*A[j][0],K(den)*A[j][1],K(den)*A[j][2],K(den)*A[j][3]};
        auto add=[&](const Form&row,bool strict=false){c.emplace_back(row,strict,lp.ref);};
        for(int l=0;l<5;l++){
            if(l==j&&j>=2)continue;
            int x=rot(l,j),g=fixed?x:G.mm[G.mm[x][G.h[step]]][rot(i,s)];
            FormPt z=image(l,A[l],den);
            addR(z,x,base);
            if(!fixed&&s)addR(z,g,vertex(q)-A[1]);
            array<Poly,4> dz;
            for(int k=0;k<4;k++)for(int b=0;b<4;b++)if(dir[b])
                dz[k]=dz[k]+G.rot[g][k][b]*K(dir[b]);
            for(int k=0;k<4;k++){
                if(l!=j){
                    add(z[k],negative(dz[k]));
                    if(l>=2||k!=target[l])add(K(den)*con-z[k],true);
                }
            }
            if(l<2){
                int e=target[l];
                for(int k=0;k<4;k++)if(k!=e){
                    auto x0=K(den)*con+z[e]-z[k];
                    bool strict=negative(dz[e]-dz[k]);
                    add(x0-K(2*den)*B[0][0],strict);
                    add(x0-K(2*den)*(G.den*A[1][q]),strict);
                }
            }
        }
        if(j<2){
            int e=target[j];
            if(fixed){
                int sq=0;
                for(int k=0;k<4;k++){int x=probe.y[im(h,k)]-(k==e?den:0);sq+=x*x;}
                int m=0;while(2*den*den*(m+1)*(m+1)<=3600*sq)m++;
                add(K(60-m)*con-K(60)*B[0][0]);
                add(K(60-m)*con-K(60)*(G.den*A[1][q]));
            }else if(i>=2){
                ensure(e==3);
                auto d=G.den*A[i][e]-B[i][e];add(s?K(-1)*d:d);
            }else{
                ensure(i==1&&j==1&&e==3&&!s);
                if(!G.inside(p[1]))for(int k=0;k<3;k++)
                    add(G.den*(A[1][k]-A[1][(k+1)%3]));
            }
        }
    }
    void build(int k){
        auto&test=tests[k];if(test.size())return;
        auto&probe=probes[k];
        if(probe.i==-8){
            for(int h=1;h<3;h++)for(int j=2;j<5;j++){
                auto&c=test.emplace_back();c.reserve(58);
                candidate(c,{1,0,h,probe.dir,{}},j,0);if(lp.light)for(auto&r:c)lp.relax(r);
            }
            return;
        }
        for(int j=probe.i<0?0:single;j<5;j++)for(int h=0;h<times(j);h++){
            auto&c=test.emplace_back();c.reserve(58);
            candidate(c,probe,j,h);if(lp.light)for(auto&r:c)lp.relax(r);
        }
    }
    bool search(Basis b,int dep){
        if(++used>(arc.depth<7?3:arc.depth<10?10:extra?70:30))return false;
        times_.tries++;
        int n=lp.size(),best=99,t=-1,trials=0;
        for(int i=0;i<int(tests.size());i++)if(!active[i]){
            build(i);
            bool ok=false;
            for(auto&choice:tests[i]){
                ok=true;for(auto&r:choice)if(dot(r.z,b.x[0])<-lp.eps){ok=false;break;}
                if(ok)break;
            }
            if(ok)continue;
            int count=0;
            for(auto&choice:tests[i]){
                Basis v=b;lp.push(choice);
                auto s=lp.decide(v,n,-1);
                lp.pop(n);
                if(s!=LP::closed)count++;
                if(count>=best)break;
            }
            if(count<best)t=i,best=count;
            if(best<=1||++trials>=8)break;
        }
        if(t<0){
            if(far<2&&arc.depth>=7){
                make(++far);return search(b,dep);
            }
            return false;
        }
        active[t]=true;
        int sz=int(tests[t].size());
        for(int i=0;i<sz;i++){
            Basis v=b;lp.push(tests[t][i]);
            auto s=lp.decide(v,n,hard);
            bool result=s==LP::closed||(s==LP::possible&&search(v,dep+1))||(s==LP::unresolved&&extra&&arc.depth>=13&&lp.retry());
            lp.pop(n);
            if(!result){
                bool retry=extra&&arc.depth>=11&&dep<=2&&search(b,dep);
                active[t]=false;return retry;
            }
        }
        active[t]=false;
        return true;
    }
    int solve(int coflim,bool upper=false){
        ensure(coflim>=0);hard=coflim;
        times_.starts++;
        if(!fits()){return 0;}
        setup();if(upper)lp.prepare(G.den);Basis b;auto s=lp.decide(b,1,hard);
        if(s==LP::closed){return 1;}
        if(s==LP::unresolved)return extra&&arc.depth>=12&&lp.retry()?1:6;
        make(0);
        if(search(b,0)){return 2+far;}
        return 7;
    }
};
bool cover(Four cfg,Arc a){
    report.maxdepth=max(report.maxdepth,a.depth);

    int hard=a.depth<6?2:a.depth<9?4:a.depth<11?6:8;

    auto attempt=[&](bool extra,bool upper,double rel,double eps,int limit){
        Tile c(cfg,a,rel,eps);c.extra=extra;
        return c.solve(limit,upper);
    };
    int s=attempt(false,false,.5,1e-9,hard);
    if(s>=6&&a.depth>=4)s=attempt(false,true,.5,1e-9,a.depth<9?0:5);
    if(s>=6&&a.depth>=9&&!tangent_options[option].empty()){
        // The system without the first-order equations is weaker. A
        // contradiction for this relaxed system also certifies the branch.
        int save=option;option=-1;
        s=attempt(false,false,.5,1e-10,8);
        option=save;
    }
    if(s>=6&&a.depth>=10){
        bool endpoint=(a.a==0||a.a==-1);
        int lim=endpoint||a.depth>=12?D:10;
        s=attempt(true,false,.5,1.e-10,lim);
        if(s>=6&&a.depth>=12){
            for(auto [rel,eps]:{pair<double,double>{.2,1e-11},{.75,1e-12},{.5,1e-8},{.5,1e-13}}){
                s=attempt(true,false,rel,eps,D);
                if(s<6)break;
                if(a.depth<13)break;
            }
        }
    }
    if(s<6){report.leaves++;return true;}
    if(a.depth>=16){
        cout<<"unresolved "<<G.n<<" "<<cfg.r<<" "<<cfg.q1<<" "<<cfg.q2<<" "
            <<cfg.q3<<" "<<cfg.def<<" option "<<option<<" interval "<<a.a<<" "<<a.depth<<endl;
        return false;
    }
    return cover(cfg,a.child(0))&&cover(cfg,a.child(1));
}

bool repeatedHalfTurn(Four cfg){
    array<int,4> p={cfg.r,cfg.q1,cfg.q2,cfg.q3};
    sort(p.begin(),p.end());
    if(p[0]!=p[1]||p[2]!=p[3]||p[1]==p[2])return false;
    int r=G.mm[p[0]][G.iv[p[2]]];
    return G.iv[r]==r;
}
bool localAxis(Four cfg){
    for(int p:{cfg.q1,cfg.q2,cfg.q3}){
        int g=G.mm[p][G.iv[cfg.r]];
        if(!G.inside(G.mm[g][G.mm[G.h[1]][G.iv[g]]]))return false;
    }
    return true;
}
bool audit(int n){
    G.init(n,2);
    tab.clear();report={};times_={};
    First::Selection all;all.make(G);
    for(auto cfg:all.v){
        report.configurations++;
        if(repeatedHalfTurn(cfg)){report.pairs++;continue;}
        if(localAxis(cfg)){report.axial++;continue;}
        if(A4::excluded(A4::identify(G,cfg))){report.small++;continue;}
        firstSetup(cfg);
        for(option=0;option<int(tangent_options.size());option++){
            report.branches++;
            if((n==60&&!cover(cfg,{-1,2}))||!cover(cfg,{0,n==24?1:3}))report.open++;
        }
        if(report.configurations%500==0)report.show(cerr);
    }
    report.show(cout);return report.open==0;
}

int main(int argc,char**argv){
    init_lp();A4::verify();ensure(argc==1||argc==2);
    bool ok=true;int count=0;
    for(int n:{24,60}){
        if(argc==2&&n!=atoi(argv[1]))continue;
        count++;if(!audit(n))ok=false;
    }
    ensure(count>0);return ok?0:1;
}
