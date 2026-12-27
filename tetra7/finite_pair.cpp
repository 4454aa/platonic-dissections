#include "pair_lp.hpp"
#include "extra_minor.hpp"
#include <cstdlib>

struct TwoTypes{int r,q1,q2,q3,def;};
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
int im(int h,int j){if(G.order==2)return j^h;return j<3?(j+h)%3:3;}
int times(int i){return !i?G.order:i==1&&G.order==2?2:1;}
Point act(int h,const Point&A){Point x;for(int j=0;j<4;j++)x[im(h,j)]=A[j];return x;}

struct Probe{
    int i,side,h;
    P4 dir;  // in source coordinates when i>=0
    P4 y;
    // i>=0 encodes the point h F_i(a) or h F_i(b).
};
Poly Uden;
void group(int n,int mode){
    G.init(n,mode);ensure(G.order==2);
    Uden=Poly(K(1));Uden.v[2]=K(1);
    if(n==24&&mode==0){
        sqrt2_mode=true;
        auto rescale=[](Poly&v){
            K z=1;for(auto&x:v.v){x=x*z;z=z*K(-1,1);}
        };
        rescale(Uden);rescale(G.den);
        for(auto&r:G.vt)for(auto&v:r)rescale(v);
        for(int i=0;i<G.n;i++)for(auto&r:G.rot[i])for(auto&v:r)rescale(v);
    }
}
Extra::Plane reducePlane(const Extra::Triple&t,const Extra::Plane&a){
    if(a.dim==1)return a;
    int i=t[1],j=t[2];
    K M[3][3];for(int l=0;l<3;l++)for(int s=0;s<3;s++)
        M[l][s]=K(2*(l==s))+G.M[i][l][s]+G.M[j][l][s];
    for(int col=0;col<3;col++){
        K l1=M[2][col],l2=-M[1][col];if(l1.zero()&&l2.zero())continue;
        bool ok=true;
        for(int u=0;u<3;u++)if(!(l1*M[1][u]+l2*M[2][u]).zero())ok=false;
        if(!ok)return a;
        K z[2];
        for(int u=0;u<2;u++)for(int k=0;k<2;k++)for(int s=0;s<3;s++)
            z[u]=z[u]+(l1*G.M[t[k+1]][1][s]+l2*G.M[t[k+1]][2][s])*a.v[u][3*k+s];
        if(z[0].zero()&&z[1].zero())continue;
        Extra::Plane best;
        for(int k=0;k<2;k++)if(!z[k].zero()){
            K r=z[k];r={r.a+(sqrt2_mode?0:r.b),-r.b};
            K d=z[k]*r;ensure(!d.b&&d.a);
            if(d.a<0)d=-d,r=-r;
            Extra::Plane b;b.dim=1;b.den=a.den*d.a;
            I g=b.den;
            for(int i=0;i<6;i++){
                K x=(a.v[1-k][i]*z[k]-a.v[k][i]*z[1-k])*r;
                b.v[0][i]=x;g=gcd(g,gcd(x.a,x.b));
            }
            b.den/=g;for(auto&x:b.v[0])x=x/g;
            if(!best.dim||b.size()<best.size())best=b;
        }
        ensure(best.dim&&best.size()<=16);return best;
    }
    return a;
}

bool cyclic(const Extra::Triple&t){
    return G.mm[t[1]][t[1]]==t[2]&&G.iv[t[1]]==t[2];
}
Extra::Plane reduced(const Extra::Triple&t,const Extra::Plane&a){
    if(!cyclic(t))return reducePlane(t,a);
    ensure(a.dim==2);
    for(int col=0;col<3;col++){
        Extra::Row v;
        for(int j=0;j<2;j++)for(int i=0;i<3;i++)
            v[3*j+i]=G.M[t[j+1]][col][i]-K(2*(i==col));
        for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++){
            auto&r=a.v[0];auto&s=a.v[1];
            K w=v[i]*(r[j]*s[k]-r[k]*s[j])+v[j]*(r[k]*s[i]-r[i]*s[k])+v[k]*(r[i]*s[j]-r[j]*s[i]);
            ensure(w.zero(),"cyclic plane");
        }
    }
    Extra::Plane b;b.dim=1;b.den=8;
    for(int j=0;j<2;j++)for(int i=0;i<3;i++)
        b.v[0][3*j+i]=G.M[t[j+1]][0][i]-K(2*(i==0));
    return b;
}

struct Context{
    int p[5]{},q=2,target[2]={0,2},single=2;
    Point A[3];
    FormPt B[5],imageA[5];
    Form con;
    Poly den0;
    Extra::Normal key;
    Extra::Plane plane;
    int den;
    map<pair<int,int>,FormPt>aCache;
    Context(TwoTypes cfg,int id,const Extra::Data&data):
        key(G,{cfg.q1,cfg.q2,cfg.q3}),plane(reduced(key.t,data.at(key.t).at(id))),den(int(plane.den)){
        int t[3]={cfg.q1,cfg.q2,cfg.q3};
        p[1]=cfg.r;for(int i=0;i<3;i++)p[i+2]=t[key.index[i]];
        for(int i=0;i<3;i++)ensure(G.mm[key.k][G.mm[rot(i+2,2)][G.iv[key.k]]]==key.t[i]);
        den0=G.den*K(den);
        con=den0*one;
        A[0]=vertex(0);
        for(int i=1;i<3;i++){
            int j=3*i-2;
            A[i]={one-unit(j)-unit(j+1)-unit(j+2),unit(j),unit(j+1),unit(j+2)};
        }
        if(G.inside(p[1]))A[1]=vertex(q,unit(1))+vertex(p[1]?1:0,one-unit(1));
        makeOrbit();
        for(int i=0;i<5;i++){
            imageA[i]=centered(0,i);
            for(int j=0;j<4;j++)imageA[i][j]=imageA[i][j]+(den0/4)*one;
            B[i]=imageA[i];
            addR(B[i],rot(i,1),vertex(q)-A[1]);
        }
        for(int j=0;j<4;j++)for(auto&x:B[1][j]-den0*vertex(q)[j])ensure(x.zero());
        for(int i=0;i<5;i++){
            Form a{},b{};
            for(int l=0;l<4;l++){a=a+imageA[i][l];b=b+B[i][l];}
            for(auto&x:a-con)ensure(x.zero());
            for(auto&x:b-con)ensure(x.zero());
            if(i>=2&&orbit.size()){
                auto y=spin(rot(i,2),A[2]);
                for(int l=0;l<4;l++)for(auto&x:y[l]-imageA[i][l])ensure(x.zero(),"orbit centre");
            }
        }
    }
    int rot(int i,int j)const{return G.mm[p[i]][G.iv[p[j]]];}
    void addR(FormPt&out,int g,const Point&x,int m=1)const{
        for(int s=0;s<4;s++)for(int j=0;j<D;j++)if(!x[s][j].zero()){
            K w=K(m*den)*x[s][j];
            for(int l=0;l<4;l++)out[l][j]=out[l][j]+G.rot[g][l][s]*w;
        }
    }
    const FormPt& centered(int g,int j){
        auto&v=aCache;
        auto it=v.find({g,j});if(it!=v.end())return it->second;
        FormPt out{};
        if(j<3)addR(out,g,A[j]);
        else{
            int f=G.mm[g][rot(j,2)];
            addR(out,f,A[2]);
            auto&M=G.M[G.mm[f][G.iv[key.k]]];
            for(int b=0;b<plane.dim;b++)for(int l=0;l<4;l++){
                Poly w;
                for(int i=0;i<3;i++)for(int k=0;k<3;k++)
                    w=w+G.vt[l][i]*(M[i][k]*plane.v[b][3*(j-3)+k]);
                w=w*Uden;
                out[l][0]=out[l][0]-w*K(4);
                out[l][b+7]=out[l][b+7]+w*K(8);
            }
        }
        return v.emplace(make_pair(g,j),std::move(out)).first->second;
    }
    vector<int> orbit;
    void makeOrbit(){
        if(!cyclic(key.t))return;
        bool seen[60]={true};orbit.push_back(0);
        for(unsigned i=0;i<orbit.size();i++)for(int g:{G.h[1],rot(3,2)}){
            int j=G.mm[g][orbit[i]];
            if(!seen[j])orbit.push_back(j),seen[j]=true;
        }
    }
    FormPt spin(int g,const Point&input,int m=1)const{
        // Undo the canonical conjugation. It can reverse the x-axis.
        K sign=G.M[key.k][0][0]/2;
        ensure(sign==K(1)||sign==K(-1));
        FormPt t{};addR(t,g,input);
        for(int i=0;i<4;i++){
            t[i]=t[i]+(den0/4)*(K(m)*one);
            Poly w=Uden*K(2*V[i][0]);
            for(int j=0;j<3;j++)w=w-G.vt[i][j]*G.M[g][j][0];
            t[i]=t[i]+(w*Uden)*((sign*K(den*m))*(K(2)*unit(7)-one));
        }
        return t;
    }

    void addCenter(FormPt&out,int g,int j,int m=1){
        auto&v=centered(g,j);
        for(int k=0;k<4;k++)out[k]=out[k]+K(m)*v[k];
    }
};
struct Tile{
    Context&u;
    const int *p;
    int q=2,target[2]={0,2},single=2;
    const FormPt*B;
    const Point*A;
    const Form&con;
    Arc arc;
    ELP lp;
    vector<Probe>probes;
    vector<Clause>tests;
    vector<bool>active;
    int far=0,hard=0,used=0;
    bool extra=false;
    Tile(Context&c,Arc a,double rel=.5,double eps=1e-9):u(c),p(c.p),B(c.B),A(c.A),con(c.con),arc(a),lp(a,rel,eps){
        probes.reserve(400);tests.reserve(400);active.reserve(400);
    }
    int rot(int i,int j)const{return u.rot(i,j);}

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
    void setup(){

        for(int i=0;i<5;i++){

            for(int s=0;s<2;s++)if(i!=s){
                auto&R=G.rot[rot(i,s)];
                for(int j=0;j<4;j++){
                    bool strict=false;
                    for(int k=0;k<4&&!strict;k++)if(k!=target[s])strict=negative(R[j][k]-R[j][target[s]]);
                    auto row=s?B[i][j]:u.imageA[i][j];
                    lp.put(row,strict);lp.put(con-row,true);
                }
            }
        }
        for(int t=0;t<2;t++){
            auto&y=t?u.imageA[1]:B[0];
            lp.put(K(12)*con-K(25)*y[target[t]]);
            volumes(t,y);
        }
        for(int g:u.orbit){
            if(g==0||g==rot(3,2)||g==rot(4,2))continue;
            for(int s=0;s<2;s++){
                int f=G.mm[g][rot(2,s)];
                auto a=u.spin(g,A[2]);
                if(s)u.addR(a,f,vertex(q)-A[1]);
                for(int i=0;i<4;i++){
                    bool strict=false;
                    for(int j=0;j<4&&!strict;j++)if(j!=target[s])
                        strict=negative(G.rot[f][i][j]-G.rot[f][i][target[s]]);
                    lp.put(a[i],strict);lp.put(con-a[i],true);
                }
            }
        }
        lp.nonneg(one-unit(1)-unit(2)-unit(3));

        for(int i=7;i<D;i++)lp.nonneg(one-unit(i));
        lp.begin();
    }

    void make(int stage0){
        if(!extra&&stage0>0)stage0+=2;
        if(stage0==1||stage0==2){
            if(G.n==24&&G.mode==0&&G.isA4[p[1]]&&G.isA4[p[2]]&&u.orbit.size()==12){
                for(int i=2;i<5;i++)for(int j=i+1;j<5;j++)for(int s=0;s<2;s++)for(int t=0;t<2;t++){
                    int r=G.gs[rot(i,s)][target[s]];
                    if(G.gs[rot(j,t)][target[t]]==r)
                    {
                        if(stage0==1)for(int m:{3,2,4,5,6})probes.push_back({-8,m,r,{},{i,j,s,t}});
                        else for(int z=0;z<8;z++)for(int v:{1,4})probes.push_back({-8,1,r,{1+z,v,0,0},{i,j,s,t}});
                    }
                }
            }
            tests.resize(probes.size());active.resize(probes.size());return;
        }
        if(stage0>=3)stage0-=2;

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

        }
        auto add=[&](const Form&row,bool strict=false){c.emplace_back(row,strict,lp.ref);};
        if(fixed&&j>=2)for(int g:u.orbit){
            if(g==0||g==rot(3,2)||g==rot(4,2))continue;
            auto z=u.spin(g,base,den);
            for(int i=0;i<4;i++){
                Poly w;
                for(int v=0;v<4;v++)w=w+G.rot[g][i][v]*K(dir[v]);
                add(z[i],negative(w));add(K(den)*con-z[i],true);
            }
        }
        for(int l=0;l<5;l++){
            if(l==j&&j>=2)continue;
            int x=rot(l,j),g=fixed?x:G.mm[G.mm[x][G.h[step]]][rot(i,s)];
            FormPt z{};
            for(int a=0;a<4;a++)z[a]=K(den)*u.imageA[l][a];
            u.addCenter(z,x,j,-den);
            if(fixed)u.addR(z,x,base);
            else{
                u.addCenter(z,G.mm[x][G.h[step]],i);
                if(s)u.addR(z,g,vertex(q)-A[1]);
            }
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
                    add(x0-K(2*den)*u.imageA[1][q],strict);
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
                add(K(60-m)*con-K(60)*u.imageA[1][q]);
            }else ensure(false);
        }
    }
    // At most one of the two source points can belong to Q at a generic y.
    void avoid(Clause&test,const Probe&probe){
        int r=probe.h;
        int m=probe.side;
        Point y;
        for(int a=0;a<4;a++)y[a]=a==r?K(m)*one-K(3)*A[1][q]:A[1][q];
        if(probe.dir[0]){
            int z=probe.dir[0]-1,k0=probe.dir[1];
            m=32;
            Kvec sum{};
            for(int l=0;l<4;l++)if(l!=r){
                int b=z&1;z>>=1;
                int j=probe.y[b],s=probe.y[b+2];
                auto&v=s?B[j][l]:u.imageA[j][l];
                for(int k=0;k<D;k++){
                    auto a=v[k].v[0]*K(m);
                    y[l][k]=a/u.den0.v[0].a;
                }
                y[l]=y[l]+K(k0)*A[1][q];
                sum=sum+y[l];
            }
            y[r]=K(m)*one-sum;
        }

        P4 d={1,1,1,1};d[r]=-3;
        for(int u0=0;u0<2;u0++){
            int i=probe.y[u0],s=probe.y[u0+2],f=rot(s,i);
            auto form=[&](int t){
                int v=G.mm[t][f];
                FormPt z{};
                u.addCenter(z,t,s,m);
                u.addCenter(z,v,i,-m);
                u.addR(z,v,y);
                return z;
            };
            auto deriv=[&](int t){
                int v=G.mm[t][f];
                array<Poly,4>w;
                for(int a=0;a<4;a++)for(int l=0;l<4;l++)w[a]=w[a]+G.rot[v][a][l]*K(d[l]);
                return w;
            };
            auto z0=form(0);auto dy=deriv(0);
            for(int a=0;a<4;a++){
                auto&c=test.emplace_back();c.emplace_back(K(-1)*(z0[a]+(u.den0/4)*(K(m)*one)),negative(-dy[a]),lp.ref);
            }
            for(int j=0;j<5;j++)for(int k=0;k<times(j);k++)if(j!=s||k){
                auto&c=test.emplace_back();c.reserve(48);
                auto add=[&](const Form&row,bool strict=false){c.emplace_back(row,strict,lp.ref);};
                for(int l=0;l<5;l++){
                    int x=G.mm[rot(l,j)][G.h[k]];
                    auto z=form(x);auto w=deriv(x);
                    for(int a=0;a<4;a++)z[a]=z[a]+K(m)*u.imageA[l][a];
                    u.addCenter(z,rot(l,j),j,-m);
                    for(int a=0;a<4;a++){
                        add(z[a],negative(w[a]));
                        if(l>=2||a!=target[l])add(K(m)*con-z[a],true);
                    }
                    if(l<2){
                        int a=target[l];
                        for(int b=0;b<4;b++)if(a!=b){
                            bool strict=negative(w[a]-w[b]);
                            add(K(m)*con+z[a]-z[b]-K(2*m)*B[0][0],strict);
                            add(K(m)*con+z[a]-z[b]-K(2*m)*u.imageA[1][q],strict);
                        }
                    }
                }
            }
        }
        if(lp.light)for(auto&c:test)for(auto&r:c)lp.relax(r);
    }

    void build(int k){
        auto&test=tests[k];if(test.size())return;
        auto&probe=probes[k];if(probe.i==-8){avoid(test,probe);return;}
        for(int j=probe.i<0?0:single;j<5;j++)for(int h=0;h<times(j);h++){
            auto&c=test.emplace_back();c.reserve(58);
            candidate(c,probe,j,h);if(lp.light)for(auto&r:c)lp.relax(r);
        }
    }
    bool search(Basis b,int dep){
        if(++used>(arc.depth<7?3:arc.depth<10?10:extra?100:30))return false;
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
            if(far<(extra?4:2)&&arc.depth>=7){
                make(++far);return search(b,dep);
            }
            return false;
        }
        active[t]=true;
        int sz=int(tests[t].size());
        for(int i=0;i<sz;i++){
            Basis v=b;lp.push(tests[t][i]);
            auto s=lp.decide(v,n,hard);
            bool result=s==LP::closed||(s==LP::possible&&search(v,dep+1))||(s==LP::unresolved&&extra&&lp.retry());
            lp.pop(n);
            if(!result){
                // Discard the entire failed probe, then try another one.
                // These alternatives start again from the original rows.
                bool retry=extra&&arc.depth>=13&&dep<=3&&search(b,dep);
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
        setup();if(upper)lp.prepare(u.den0);Basis b;auto s=lp.decide(b,1,hard);
        if(s==LP::closed){return 1;}
        if(s==LP::unresolved){if(extra&&lp.retry()){return 1;}return 6;}
        make(0);
        if(search(b,0)){return 2+min(far,3);}
        return 7;
    }
};
struct Report{
    long long packets=0,types=0,groups=0,tests=0,arcs=0,open=0,maxDepth=0;
    void show(ostream&out)const{
        out<<G.n<<" "<<G.mode<<" packets "<<packets<<" types "<<types
           <<" groups "<<groups<<" tests "<<tests<<" leaves "<<arcs<<" depth "<<maxDepth
           <<" cheap "<<times_.cheap<<" minors "<<times_.full<<" unresolved "<<open<<endl;
    }
} report;

// A successful return requires an exact certificate on this arc or both halves.
bool cover(Context&ctx,const TwoTypes&cfg,int idx,Arc a){
    report.maxDepth=max(report.maxDepth,(long long)a.depth);
    int hard=a.depth<6?2:a.depth<9?4:a.depth<11?6:9;
    auto attempt=[&](bool upper,double rel,double eps,int limit,bool extra){
        Tile c(ctx,a,rel,eps);c.extra=extra;
        return c.solve(limit,upper)<6;
    };
    bool ok=attempt(false,.5,1e-9,hard,false);
    if(!ok&&a.depth>=3)ok=attempt(true,.5,1e-9,a.depth<9?0:5,false);
    if(!ok&&a.depth>=10){
        for(auto [rel,eps]:{pair<double,double>{.5,1e-9},{.2,1e-11},{.7,1e-12},
                          {.12,1e-7},{.9,1e-10},{.5,1e-13},{.05,1e-12}}){
            if(attempt(false,rel,eps,D+1,true)){ok=true;break;}
            if(a.depth==10)break;
        }
    }
    if(ok){report.arcs++;return true;}
    if(a.depth>=16){
        cout<<"unresolved "<<G.n<<" "<<G.mode<<" "<<cfg.r<<" "<<cfg.q1<<" "
            <<cfg.q2<<" "<<cfg.q3<<" "<<cfg.def<<" "<<idx<<" interval "<<a.a<<" "<<a.depth<<endl;
        return false;
    }
    return cover(ctx,cfg,idx,a.child(0))&&cover(ctx,cfg,idx,a.child(1));
}

bool audit(int n,int mode){
    report={};times_={};
    group(n,mode);
    Extra::Data data=Extra::inspect(G);
    for(int i=0;i<n;i++)for(int j=i;j<n;j++)for(int k=j;k<n;k++){
        Extra::Triple v={i,j,k},w=v;
        int def=G.defect(v);if(!def)continue;
        // Simultaneous left multiplication by h leaves the union unchanged.
        for(int&x:w)x=G.mm[G.h[1]][x];
        sort(w.begin(),w.end());if(w<v)continue;
        report.packets++;
        auto key=Extra::Normal(G,v);
        auto&planes=data.at(key.t);
        for(int r=0;r<n;r++){
            int sub=G.subgroup(array<int,5>{G.h[1],r,i,j,k});
            if(sub!=n&&(sub!=12||n!=24))continue;
            if(sub==12)for(int x:{G.h[1],r,i,j,k})ensure(G.isA4[x]);
            report.types++;
            TwoTypes cfg{r,i,j,k,def};
            for(int idx=0;idx<int(planes.size());idx++){
                Context ctx(cfg,idx,data);
                // A union invariant under the entire icosahedral group is too small.
                if(ctx.orbit.size()==60){report.groups++;continue;}
                report.tests++;
                if(!cover(ctx,cfg,idx,{0,int(n!=24||mode!=0)}))report.open++;
                if(report.tests%2000==0)report.show(cerr);
            }
        }
    }
    report.show(cout);return report.open==0;
}

int main(int argc,char**argv){
    init_lp();ensure(argc==1||argc==3);
    int count=0;bool ok=true;
    for(auto [n,mode]:{pair<int,int>{24,0},{24,1},{60,0}}){
        if(argc==3&&(n!=atoi(argv[1])||mode!=atoi(argv[2])))continue;
        count++;
        if(!audit(n,mode))ok=false;
    }
    ensure(count>0);return ok?0:1;
}
