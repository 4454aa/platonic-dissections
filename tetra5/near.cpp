// Quantitative exclusion of a neighborhood of permutations fixing 0.
// The geometric arguments and error bounds are in near.md.
// Every branch is checked by signed integer comparisons.
#define HALF_LIBRARY
#include "half.cpp"
#include <cmath>
#include <cstdlib>
#include <set>
namespace near {
constexpr Z D=3LL<<20;
constexpr X one{D,D,D,D},axis{D,0,0,0};
const array<X,3> base{{{-D,D,0,0},{-D,D/2,D/2,0},{-D,D/3,D/3,D/3}}};
X unit(int j){X x{};x[j]=D;return x;}
S inverse(S h){S s;for(int i:I)s[h[i]]=i;return s;}
Z sq(Z a){return a*a;}
Z n2(X a){assert(lo(a)>=-100*D&&hi(a)<=100*D);return sq(a[0])+sq(a[1])+sq(a[2])+sq(a[3]);}
Z sqrt_ceiling(Z n){
    assert(n>=0);
    // A floating estimate only. The next two assertions certify the bound.
    Z q=Z(std::sqrt(static_cast<double>(n)));
    assert(q>=0&&q<2000000000LL);
    if(q*q<n)++q;
    assert(q*q>=n&&(!q||(q-1)*(q-1)<n));
    return q;
}
Z length(X a){return sqrt_ceiling(n2(a));}
Z dot(X a,X b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3];}
X mulm(const Matrix& m,X x){
    return {dot(m[0],x)/D,dot(m[1],x)/D,dot(m[2],x)/D,dot(m[3],x)/D};
}
X muld(Z a,X x){for(Z& z:x)z=a*z/D;return x;}
Z absmax(X x){return max(hi(x),-lo(x));}
Z ceilpos(Z a,Z b){assert(a>=0&&b>0);return (a+b-1)/b;}
Z upper(Z a,Z b){return ceilpos(a*b,D);}
Matrix transpose(const Matrix& m){Matrix a;for(int i:I)for(int j:I)a[i][j]=m[j][i];return a;}
X col(const Matrix& m,int j){X v;for(int i:I)v[i]=m[i][j];return v;}
// Exact homogeneous barycentric coordinates in the triangle of ordered v.
// before is the equation of the incoming edge.
struct Vertex {
    X u;
    X before;
};
W dot3(X a,X b){return W(a[0])*b[0]+W(a[1])*b[1]+W(a[2])*b[2];}
X cross(X a,X b){
    assert(max(absmax(a),absmax(b))<=100*D);
    X t{a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0],0};
    if(lo(t)<0)t=(-1)*t;
    assert(lo(t)>=0&&hi(t)>0);
    return t;
}
struct Poly{
    vector<Vertex> v;
    Poly(){
        X a{1,0,0,0},b{0,1,0,0},c{0,0,1,0};
        if(kind==7)v={{a,b},{b,c},{c,a}};
        else if(kind==3)v={{a,b},{c,b}};
        else {assert(kind==5);v={{b,a},{c,a}};}
    }
    bool cut(X w){
        if(lo(w)>=0)return true;
        if(max({w[0],w[1],w[2]})<0)return false;
        bool outside=false;
        for(auto& t:v)if(dot3(w,t.u)<0){outside=true;break;}
        if(!outside)return true;
        vector<Vertex> t;
        W prev=dot3(w,v.back().u);
        for(Vertex a:v){
            W cur=dot3(w,a.u);
            if(prev<0&&cur>0)t.push_back({cross(w,a.before),w});
            if(prev>0&&cur<0)t.push_back({cross(w,a.before),a.before});
            if(cur>=0){
                if(prev<0&&cur==0)a.before=w;
                t.push_back(a);
            }
            prev=cur;
        }
        swap(t,v);
        return !v.empty();
    }
    bool proper()const{
        unsigned active=0;
        for(const auto& a:v){if(a.u[0])active|=2;if(a.u[1])active|=4;}
        return (kind&6)==(int(active)&6)&&!v.empty();
    }
    static X center(X u){
        Z s=u[0]+u[1]+u[2];
        Z y=Z((W(u[1])*D/2+W(u[2])*D/3)/s);
        Z z=Z(W(u[2])*D/3/s);
        return {-D,D-y-z,y,z};
    }
};
struct Region{
    X center{},half{};
    S p{};
};
// A point e_k + delta*w/D. Its normalized error in four-space is <= e/D.
struct Point{
    int k;
    X w;
    Z e;
    Point perm(S s)const{return {s[k],per(s,w),e};}
};
// O is the rotation with quaternion (1,delta*u). S0=(O-I)/delta.
// Both center matrices are truncated after multiplication by D.
struct Engine{
    S p,pi;
    Z t,dt,l,h,rad,rs,width,deriv,coef,sigma;
    Matrix O,Ot,S0,St;
    Engine(Region b):p(b.p),pi(inverse(b.p)),t(b.center[0]),dt(b.half[0]),l(t-dt),h(t+dt){
        assert(0<=l&&h<=D/2);
        X v=b.center,r=b.half;v[0]=r[0]=0;
        rad=length(v);rs=length(r);width=rad+rs;
        deriv=2*rs+2*upper(upper(rad,rad),dt);
        coef=2*upper(rad,dt);
        auto [w,x,y,z]=v;
        Z skew[3][3]={{0,-z,y},{z,0,-x},{-y,x,0}};
        int H[4][3]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
        Z n=n2(v);
        W den=2*(W(D)*D*D*D+W(t)*t*n);
        for(int i:I)for(int j:I){
            W a=0;
            for(int k=0;k<3;++k)for(int m=0;m<3;++m){
                W q=W(D)*D*skew[k][m]+W(t)*(v[k+1]*v[m+1]-(k==m?n:0));
                a+=q*H[i][k]*H[j][m];
            }
            S0[i][j]=Z(W(D)*D*a/den);
            O[i][j]=(i==j?D:0)+t*S0[i][j]/D;
        }
        Ot=transpose(O);St=transpose(S0);
        Z a=max({S0[0][1],S0[0][2],S0[0][3]})-S0[0][0]+ceilpos(1225*deriv,1000)+2;
        if(a<0)a=0;
        sigma=755*D/1000;
        if(a<D)sigma=max(sigma,Z(W(D)*D*(D-a)/(D*D-l*a)));
    }
    // Forward and inverse images, including both parameter and rounding errors.
    Point step(X v,Point t,bool back=false,Z be=3)const{
        int k=back?t.k:p[t.k];
        X w=back?t.w-v:per(p,t.w);
        auto& R=back?Ot:O;
        auto& A=back?St:S0;
        X d=unit(k)-axis;
        X y=mulm(R,w)+(col(A,k)-col(A,0));
        Z n=max(length(d+muld(l,w)),length(d+muld(h,w)))+2;
        Z size=length(w);
        Z e=t.e+be+upper(deriv,n)+upper(coef,size)+10+ceilpos(8*size,D);
        if(back)return {pi[k],per(pi,y),e};
        return {k,v+y,e};
    }
};
struct Label{
    Pack P;
    int k;
    unsigned q,d;
};
vector<Label> aims;
// Mixed signatures were excluded in mixed.md. For the other signatures
// every q-label except B itself and every p_i B are mandatory.
void make(int k){
    init_signatures(k);
    aims.clear();
    set<int> present;
    for(auto& a:all){
        bool good=true;
        for(int j=1;j<int(E.size());++j){
            if((a.q&bit(j))&&E[j][0])good=false;
            if((a.d&bit(j))&&!E[j][0])good=false;
        }
        if(!good)continue;
        int i=a.pack;
        Pack P{I,group[6+i/36],group[12+i/6%6],group[18+i%6]};
        bool subgroup=true;
        for(S k:P)for(S l:P){S z=mul(k,l);if(P[z[0]]!=z)subgroup=false;}
        if(subgroup)continue;
        unsigned q=0,d=0;
        for(int j=0;j<6;++j)q|=bit(pos[j]);
        for(S h:P)d|=bit(pos[idx(h)]);
        assert(d==a.d&&(q&~1u)==(a.q&~1u));
        if(!present.insert(i).second)continue;
        aims.push_back({P,i,q&~1u,d&~1u});
    }
}


using Cuts=vector<X>;
constexpr Z mu=Z(989*D/1000),lambda=Z(1969*D/1000);
Z err(const Point& x){
    Z s=x.w[0]+x.w[1]+x.w[2]+x.w[3];
    return (867*x.e+250*abs(s)+999)/1000;
}
Z high(const Engine& g,const Point& x){
    Z w=x.w[x.k]+err(x);
    return D+max(g.h*w,g.l*w)/D+1;
}
Z spine(const Point& x,int j,Z v){
    Z a=755*x.w[j]-1245*x.w[x.k]+1457*x.e;
    return a/1000-lambda-v+1;
}
// Necessary linear inequalities in v for each initial q,d contact.
struct Gates{
    const Engine& g;
    Cuts Q[24],V[24];
    unsigned q=0,d=0;
    Gates(const Engine& g,unsigned needq,unsigned needd):g(g){
        for(int i=1;i<int(E.size());++i){
            if((needq&bit(i))&&make(Q[i],E[i],true))q|=bit(i);
            if((needd&bit(i))&&make(V[i],E[i],false))d|=bit(i);
        }
    }
    bool make(Cuts& s,S h,bool isq){
        X f[7]{};
        for(int i=0;i<3;++i){
            X v=base[i];
            Point x=g.step(v,{h[0],per(h,v),0},!isq,0);
            Z e=err(x);
            for(int j:I)f[j][i]=(j==x.k?high(g,x):x.w[j]+e);
            assert(isq||x.k);
            f[4][i]=-x.w[x.k]+e-mu;
            if(!isq&&x.k){
                f[5][i]=x.w[0]+e-g.sigma;
                f[6][i]=spine(x,0,v[g.p[x.k]]);
            }
        }
        for(auto w:f){
            if(max({w[0],w[1],w[2]})<0)return false;
            if(lo(w)<0)s.push_back(w);
        }
        return true;
    }
    bool apply(const Label& a,Poly& p)const{
        if((a.q&~q)||(a.d&~d))return false;
        for(unsigned u=a.d;u;u&=u-1)for(X w:V[__builtin_ctz(u)])if(!p.cut(w))return false;
        for(unsigned u=a.q;u;u&=u-1)for(X w:Q[__builtin_ctz(u)])if(!p.cut(w))return false;
        return p.proper();
    }
};
long used[6]{};
constexpr int cap=64;
struct Domain{
    const Engine& g;
    const Label& a;
    int n;
    X v[cap];
    Domain(const Engine& g,const Label& a,const Poly& b):g(g),a(a),n(int(b.v.size())){
        assert(n>0&&n<=cap);
        for(int i=0;i<n;++i)v[i]=Poly::center(b.v[i].u);
    }
    bool edge()const{
        Z s=0;
        for(int i=0;i<n;++i)s=max(s,D-v[i][1]+3);
        Z limit=a.P[3]==S{3,1,0,2}?30:120;
        return 1000*s+2450*g.width<=limit*D;
    }
    bool small(Point x,int omit=0)const{
        Z e=err(x);
        for(int j:I)if(j!=x.k&&(!omit||j!=omit)&&x.w[j]+e>=g.sigma)return false;
        return true;
    }
    bool inside(Point x)const{
        Z e=err(x);
        for(int j:I)if(j!=x.k&&x.w[j]<=e)return false;
        return D*D+g.h*(x.w[x.k]-e)>0;
    }
    bool miss(Point x,unsigned& m)const{
        Z e=err(x);
        assert(x.k==0);
        for(int j=1;j<4;++j)if(x.w[j]+e>=0)m&=~(1u<<j);
        return m!=0;
    }
    // A forced overlap on an open set. Four successive images are enough.
    bool force(int j,Z base,Z side)const{
        int k=g.p[j];
        S r=inverse(a.P[j]),s=inverse(a.P[k]);
        X w{-(base+2*side),side,side,side};w[j]=base;
        Point x{0,w,0};
        if(!inside(x)||!small(x,j))return false;
        unsigned mm=14,nn=14,oo=14;
        for(int i=0;i<n;++i){
            X b=v[i];
            if(!miss(g.step(b,x,true),mm))return false;
            if(base>=g.sigma){
                Point u=g.step(b,x.perm(r));
                if(!small(u)||!miss(g.step(b,u.perm(inverse(a.P[u.k])),true),nn))return false;
            }
            Point z=g.step(b,g.step(b,x).perm(s));
            if(!small(z))return false;
            Point t=g.step(b,z.perm(inverse(a.P[z.k])),true);
            if(!inside(t)||!small(t)||!miss(g.step(b,t,true),oo))return false;
        }
        return true;
    }
    bool force()const{
        for(int i=1;i<4;++i)if(force(i,8*D/7,D/21))return true;
        for(int k:{106,123,90,70,50})for(int i=1;i<4;++i)if(force(i,k*D/100,D/40))return true;
        return false;
    }
    bool check(const Point* t,bool isD,bool isQ)const{
        int k=t[0].k;
        if(!k)isQ=false;
        X w=(-100)*one;
        Z m=-100*D,s=m,u=m;
        for(int i=0;i<n;++i){
            const Point& x=t[i];
            Z e=err(x);
            for(int j:I)w[j]=max(w[j],j==k?high(g,x):x.w[j]+e);
            if(isD||isQ)m=max(m,-x.w[k]+e-mu);
            if(isQ){
                s=max(s,x.w[0]+e-g.sigma);
                u=max(u,spine(x,0,v[i][g.p[k]]-3));
            }
        }
        return lo(w)>=0&&(!(isD||isQ)||m>=0)&&(!isQ||min(s,u)>=0);
    }
    // Could a permutation send a low coordinate to position 0 in Q?
    bool unique(const Point* t)const{
        int k=t[0].k;
        X h=(-100)*one,s=h;
        for(int i=0;i<n;++i){
            const Point& x=t[i];
            Z e=err(x);
            for(int j:I)if(j!=k){
                h[j]=max(h[j],x.w[j]+e-g.sigma);
                s[j]=max(s[j],spine(x,j,v[i][3]-3));
            }
        }
        for(int j:I)if(j!=k&&min(h[j],s[j])>=0)return false;
        return true;
    }
    bool member(const Point* t,bool isQ)const{
        if(!check(t,!isQ,isQ))return false;
        Point z[cap];
        for(int i=0;i<n;++i)z[i]=g.step(v[i],t[i],!isQ);
        if(!check(z,isQ,!isQ))return false;
        if(isQ&&z[0].k&&unique(z)){
            S h=inverse(a.P[z[0].k]);
            for(int i=0;i<n;++i)z[i]=g.step(v[i],z[i].perm(h),true);
            if(!check(z,false,true))return false;
        }
        return true;
    }
    bool orbit(const Point* x,bool isQ)const{
        Mask ok=0;
        Point t[cap];
        for(int j=0;j<24;++j){
            S h=group[j];
            for(int i=0;i<n;++i)t[i]=x[i].perm(h);
            if(member(t,true))ok|=bit(j);
            if(member(t,false))ok|=bit(j+24);
        }
        const auto& p=family[a.k];
        for(Mask m:(isQ?p.q:p.d))if(!(m&~ok))return true;
        return false;
    }
    int test(int depth)const{
        // near-edge.md, open-set witness, three families of orbit tests.
        if(edge())return 1;
        if(force())return 2;
        Point t[cap];
        for(unsigned d=a.d;d;d&=d-1){
            S h=E[__builtin_ctz(d)];
            for(int i=0;i<n;++i)t[i]=g.step(v[i],{h[0],per(h,v[i]),3},true);
            if(!orbit(t,true))return 3;
        }
        for(unsigned q=a.q;q;q&=q-1){
            S h=E[__builtin_ctz(q)];
            for(int i=0;i<n;++i)t[i]=g.step(v[i],{h[0],per(h,v[i]),3});
            if(!orbit(t,false))return 4;
        }
        if(depth>=2)for(int j=1;j<=3;++j){
            X w{};w[j]=mu;w[0]=-mu;
            for(int i=0;i<n;++i)t[i]=g.step(v[i],{0,w,0});
            if(!orbit(t,false))return 5;
        }
        return 0;
    }
};


long boxes=0,tested=0,leaves=0,peak=0,inner=0;

struct Branch{int i;Poly b;};
bool split(const Engine& g,const Label& a,const Poly& p,Z width,int depth=0){
    ++tested;inner=max(inner,long(depth));
    Domain t(g,a,p);
    int r=t.test(depth);
    if(r){++used[r];return false;}
    Z goal=width;
    int j=-1;Z m=0;
    for(int i=1;i<4;++i){
        Z l=D,h=0;
        for(int k=0;k<t.n;++k){l=min(l,t.v[k][i]);h=max(h,t.v[k][i]);}
        if(h-l>width){
            width=h-l;j=i;m=(h+l)/2;
        }
    }
    if(j<0||depth>=20)return true;
    X w{};
    for(int i=0;i<3;++i)w[i]=base[i][j]-m;
    for(Z s:{1,-1}){
        Poly z=p;
        if(z.cut(s*w)&&z.proper()&&split(g,a,z,goal,depth+1))return true;
    }
    return false;
}
void cover(Region b,int depth,const vector<Branch>& ids){
    ++boxes;
    peak=max(peak,long(depth));
    Engine g(b);
    if(g.rad-1-g.rs>101*D/1000+1||3*g.sigma*g.l>D*D){++leaves;return;}
    vector<Branch> next;
    if(g.deriv<65*D/100){
        unsigned q=0,d=0;
        for(const auto& y:ids){auto& a=aims[y.i];q|=a.q;d|=a.d;}
        Gates gate(g,q,d);
        for(const auto& y:ids){
            const auto& a=aims[y.i];
            if((a.q&~gate.q)||(a.d&~gate.d))continue;
            Poly p=y.b;
            if(g.deriv<D/4&&!gate.apply(a,p))continue;
            if(g.deriv<55*D/1000&&!split(g,a,p,max<Z>(D/120,2*g.deriv)))continue;
            next.push_back({y.i,std::move(p)});
        }
    }else next=ids;
    if(next.empty()){++leaves;return;}
    X w=b.half;
    w[0]=upper(4*g.width/5+2*D/25,w[0]);
    int k=max_element(w.begin(),w.end())-w.begin();
    assert(b.half[k]>0&&b.half[k]%2==0);
    b.half[k]/=2;b.center[k]-=b.half[k];cover(b,depth+1,next);
    b.center[k]+=2*b.half[k];cover(b,depth+1,next);
}
void run(int m){
    long before=boxes,nodes=tested,past=leaves;
    make(m);
    for(int j=0;j<6;++j){
        S p=group[j];
        vector<Branch> ids;
        for(int i=0;i<int(aims.size());++i){
            auto& y=aims[i];
            // The thin-section obstruction in triple-shift.md.
            if(y.P[2]==S{2,1,3,0}&&y.P[3]==S{3,1,0,2}&&p[1]==1)continue;
            ids.push_back({i,Poly{}});
        }
        Region b{{D/4,0,0,0},{D/4,D/8,D/8,D/8},p};
        cover(b,0,ids);
    }
    assert(2*(leaves-past)==boxes-before+6);
    cout<<"kind="<<m<<" layouts="<<aims.size()<<" boxes="<<boxes-before
        <<" tests="<<tested-nodes<<endl;
}
void execute(){
    initialize();
    for(int m:{7,3,5})run(m);
    assert(2*leaves==boxes+18);
    cout<<"boxes="<<boxes<<" depth="<<peak<<" polygon_depth="<<inner<<'\n';
    cout<<"tests="<<tested<<" leaves="<<leaves<<'\n';
    for(int i=1;i<=5;++i)cout<<used[i]<<(i==5?'\n':' ');
    cout<<"PASS\n";
}
}
int main(){near::execute();}
