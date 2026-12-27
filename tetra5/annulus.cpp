// Exact exclusion of (1-b_0)/5 < ||R-p|| <= .32 for permutations p fixing 0.
// The geometric arguments and error bounds are in annulus.md.
// Every branch is checked by signed integer comparisons.
#define HALF_LIBRARY
#include "half.cpp"
#include "solid.hpp"
#include <cmath>
#include <cstdlib>
namespace ann {
constexpr Z D=3LL<<19;
constexpr X one{D,D,D,D},axis{D,0,0,0};
const array<X,3> base{{{-D,D,0,0},{-D,D/2,D/2,0},{-D,D/3,D/3,D/3}}};
X unit(int j){X x{};x[j]=D;return x;}
S inverse(S h){S s;for(int i:I)s[h[i]]=i;return s;}
Z sq(Z a){return a*a;}
Z n2(X a){assert(lo(a)>=-300*D&&hi(a)<=300*D);return sq(a[0])+sq(a[1])+sq(a[2])+sq(a[3]);}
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
struct Region{
    X center{},half{};
    S p{};
};
// A point e_k + t*w/D. Its normalized error in four-space is <= e/D.
struct Point{
    int k;
    X w;
    Z e;
    Point perm(S s)const{return {s[k],per(s,w),e};}
};
// O is the rotation with quaternion (1,t*u). S0=(O-I)/t.
// Both center matrices are truncated after multiplication by D.
struct Engine{
    S p,pi;
    Z t,dt,l,h,rad,rs,width,deriv,coef;
    Matrix O,Ot,S0,St;
    Engine(Region b):p(b.p),pi(inverse(b.p)),t(b.center[0]),dt(b.half[0]),l(t-dt),h(t+dt){
        assert(0<=l&&h<=D/6);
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
    }
    // Forward and inverse images, including both parameter and rounding errors.
    Point step(X v,Point t,bool back=false,Z be=4)const{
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
Z err(const Point& x){
    Z s=x.w[0]+x.w[1]+x.w[2]+x.w[3];
    return (867*x.e+250*abs(s)+999)/1000;
}
Z high(const Engine& g,const Point& x){
    Z w=x.w[x.k]+err(x);
    return D+max(g.h*w,g.l*w)/D+1;
}

// Variable location simplex, reset at each angular node before using any cuts.
Matrix VB;
Z basisq;
void basis(Z q){
    basisq=6*ceilpos(q,6);
    for(int j=1;j<4;++j)VB[j]=muld(basisq,base[j-1]);
}
constexpr Z ve=4;
using Cuts=vector<X>;
using Solid=solid::Poly;
vector<Label> labels;
void make(int k){
    init_signatures(k);labels.clear();
    for(auto r:all){
        bool valid=true;
        for(int j=1;j<int(E.size());++j)
            if((r.d&bit(j))&&!E[j][0])valid=false;
        if(!valid)continue;
        int i=r.pack;
        Pack P{I,group[6+i/36],group[12+i/6%6],group[18+i%6]};
        bool subgroup=true;
        for(S k:P)for(S l:P){S z=mul(k,l);if(P[z[0]]!=z)subgroup=false;}
        if(i==125){
            assert((P==Pack{I,S{1,2,3,0},S{2,1,0,3},S{3,2,1,0}}));
            for(S h:P)assert(mul(P[3],h)==P[P[3][h[0]]]);
        }
        if(!subgroup)labels.push_back({P,i,r.q,r.d&~1u});
    }
}
X center(const solid::Vertex& a){
    W sum=a[0]+a[1]+a[2]+a[3];assert(sum>0);
    Z z=Z(a[3]*(basisq/3)/sum);
    Z y=Z((a[2]*(basisq/2)+a[3]*(basisq/3))/sum);
    Z x=Z((a[1]*basisq+a[2]*(basisq/2)+a[3]*(basisq/3))/sum);
    return {-x-y-z,x,y,z};
}
Z ubv(X v){return (3*v[1]+7*v[2]+8*v[3])/6;}
// Parameters and support bounds for the current direction box.
struct Turn:Engine{
    Z a,e,loss,qmax,ex,ord;
    bool skip;
    Turn(Region b):Engine(b){
        X r=b.half,x=b.center;
        x[0]=r[0]=0;
        for(int j:I)x[j]=max<Z>(0,abs(x[j])-r[j]);
        Z s=max(D,length(x)-1);
        // r > .32 if 4*l*l*s*s > .1024*(D^4+l*l*s*s).
        skip=W(38976)*l*l*s*s>W(1024)*D*D*D*D;
        x=b.center;x[0]=0;
        for(int j:I)x[j]=abs(x[j])+r[j];
        Z top=length(x);
        qmax=10*top;if(l>0)qmax=min(qmax,up(D*D,2*l));
        a=max({S0[0][1],S0[0][2],S0[0][3]})-S0[0][0]+ceilpos(1225*deriv,1000)+2;
        a=max<Z>(0,min(a,ceilpos(245*top,100)));
        assert(h*a<D*D);
        Z z=upper(h,top);
        Z rmax=min(up(32*D,100),sqrt_ceiling(up(W(4)*D*D*z*z,D*D+z*z)));
        e=ceilpos(1225*rmax,1000);
        loss=2*upper(top,rmax);
        ex=sqrt_ceiling(2*D*D+8*e*e);
        ord=D-2*e;
    }
    Z lower(X v,Z size=0)const{
        return Z(W(D)*D*(-v[0]-size-a)/(D*D-l*a))-1;
    }
    Z cap1(X v,Z size=0)const{return -v[0]-size-loss;}
    Z cap2(X v)const{
        Z u=length(v)+ve,q=-v[0]-ve;
        W f=W(2)*D*D*(q+v[3]-ve)-W(h)*u*u;
        Z d=2*(D*D-h*(v[2]-v[3]-2*ve));
        assert(d>0);
        return max<Z>(0,min(q,Z(f/d)));
    }
    Z spine(Point x,int j,Z q,Z mu,Z low)const{
        Z s=ord*x.w[j]-(D+2*e)*x.w[x.k]+ex*x.e;
        return s/D+1-(q+mu+low-loss);
    }
};
// Necessary affine cuts from the initial contacts at permutations of B.
struct Gates{
    const Turn& g;
    Cuts Q[24],V[24];
    unsigned q=0,d=0;
    Gates(const Turn& g,unsigned uq,unsigned ud):g(g){
        basis(g.qmax);
        for(unsigned u=uq;u;u&=u-1){int i=__builtin_ctz(u);if(make(Q[i],E[i],true))q|=bit(i);}
        for(unsigned u=ud;u;u&=u-1){int i=__builtin_ctz(u);if(make(V[i],E[i],false))d|=bit(i);}
    }
    bool make(Cuts& s,S h,bool isq)const{
        assert(isq||h[0]);
        X f[12]{};
        for(int i:I){
            X b=VB[i];Z q=-b[0];
            Point root{h[0],per(h,b),0};
            Point x=g.step(b,root,!isq,0);
            int k=x.k;
            X a=isq?per(g.p,root.w):root.w-b;
            X d=unit(isq?k:root.k)-axis;
            const auto& r=isq?g.S0:g.St;
            Z n=max(length(d+muld(g.l,a)),length(d+muld(g.h,a)))+2;
            Z e=ceilpos(867*upper(g.deriv,n),1000)+10+ceilpos(8*length(a),D);
            X u{};
            for(int j:I){
                Z slope=ceilpos(abs(dot(r[isq?j:g.p[j]],a)),D);
                u[j]=min(err(x),e+upper(g.dt,slope));
                f[j][i]=k==j?high(g,x):x.w[j]+u[j];
            }
            f[4][i]=-x.w[k]+u[k]-g.cap1(b);
            f[5][i]=-x.w[k]+u[k]-ubv(b);
            Point y=isq?root:x;
            if(y.k){
                f[6][i]=y.w[0]+(isq?0:u[0])-g.lower(b);
                f[7][i]=g.spine(y,0,q,g.cap1(b),b[g.p[y.k]]);
                f[8][i]=g.spine(y,0,q,ubv(b),b[g.p[y.k]]);
            }
            if(isq&&h[0]){
                f[9][i]=2*g.loss-g.ord*(b[2]+b[3])/D-b[g.p[h[0]]];
                f[10][i]=2*b[1]-b[2]-b[3]-g.cap1(b);
                f[11][i]=2*b[1]-b[2]-b[3]-ubv(b);
            }
        }
        for(X w:f){
            if(hi(w)<0)return false;
            if(lo(w)<0)s.push_back(w);
        }
        return true;
    }
    bool apply(const Label& a,Solid& p)const{
        for(unsigned u=a.d;u;u&=u-1)for(X x:V[__builtin_ctz(u)])if(!p.cut(x))return false;
        for(unsigned u=a.q;u;u&=u-1)for(X x:Q[__builtin_ctz(u)])if(!p.cut(x))return false;
        return p.proper();
    }
};

// Extra initial cuts when dQ'=Q' for Q'=gQ.
bool dual_corner(const Turn& g,const Label& a,Solid& h){
    if(a.k!=125)return true;
    auto add=[&](int j,S s){
        X f[9]{};
        for(int i:I){
            X b=VB[i];
            Point x{s[0],per(s,b),0};
            if(j){
                Z r=ubv(b);assert(6*r==3*b[1]+7*b[2]+8*b[3]);
                x.w=X{};x.w[0]=-r;x.w[j]=r;
            }
            Point y=g.step(b,x,false,0);
            Point z=g.step(b,y.perm(a.P[3]),true,0);
            Z e=err(z);int k=z.k;
            for(int r:I)f[r][i]=r==k?high(g,z):z.w[r]+e;
            if(k){
                f[4][i]=-z.w[k]+e-g.cap1(b);
                f[5][i]=-z.w[k]+e-ubv(b);
                f[6][i]=z.w[0]+e-g.lower(b);
                f[7][i]=g.spine(z,0,-b[0],g.cap1(b),b[g.p[k]]);
                f[8][i]=g.spine(z,0,-b[0],ubv(b),b[g.p[k]]);
            }
        }
        for(X w:f)if(!h.cut(w))return false;
        return h.proper();
    };
    for(int j=1;j<4;++j)if(!add(j,I))return false;
    for(unsigned u=a.q;u;u&=u-1)if(!add(0,E[__builtin_ctz(u)]))return false;
    return true;
}
constexpr int cap=128;
long why[8]{};
// An impossible member remains impossible on any subregion at this node.
struct Learn{
    Mask no[51]{};
};
struct Domain{
    Learn& learn;
    const Turn& g;
    const Label& a;
    const Patterns& p;
    int n;
    X v[cap];
    Z m[cap],mu[cap],sigma[cap];
    Domain(const Turn& g,const Label& a,const Solid& h,Learn& x):learn(x),g(g),a(a),p(family[a.k]),n(int(h.v.size())){
        assert(n>0&&n<=cap);
        bool tight=true;
        for(int i=0;i<n;++i){
            v[i]=center(h.v[i].x);
            if(10*g.h*(-v[i][0]+ve)>9*D*D)tight=false;
        }
        for(int i=0;i<n;++i){
            m[i]=g.cap1(v[i],ve);
            mu[i]=tight?g.cap2(v[i]):ubv(v[i])-12;
            sigma[i]=g.lower(v[i],ve);
        }
    }
    // dP=P implies H=g^-1 d g preserves Q. Find an interior point X of
    // the mandatory corner with J(X)=g^-1 p_2 H X also in that corner.
    // The choices may differ at different vertices by convex interpolation.
    Point J(int i,X w)const{
        Point y=g.step(v[i],{0,w,0},false,ve);
        Point u=g.step(v[i],y.perm(a.P[3]),true,ve);
        return g.step(v[i],u.perm(a.P[2]),true,ve);
    }
    bool conflict(int i,S k)const{
        Z cap=m[i];
        if(cap<=0)return false;
        X w{};
        Point z=J(i,w);
        for(int it=0;it<4;++it){
            assert(z.k==0);
            X y{};
            for(int j=1;j<4;++j)y[j]=max<Z>(0,w[j]-z.w[k[j]]);
            Z val=y[1]+y[2]+y[3],gap=cap-val-max<Z>(0,w[0]-z.w[0]);
            if(gap<=0&&it>0)return false;
            Z r=max<Z>(1,gap/4);
            for(int j=1;j<4;++j)y[j]+=r;
            y[0]=-val-3*r;
            w=y;z=J(i,w);
            Z e=err(z);
            if(-w[0]<cap&&-z.w[0]+e<cap&&min({z.w[1],z.w[2],z.w[3]})>e){
                assert(lo(X{1,w[1],w[2],w[3]})>0&&w[0]+w[1]+w[2]+w[3]==0);
                return true;
            }
        }
        return false;
    }
    bool force()const{
        if(a.k!=125||(g.p!=group[1]&&g.p!=group[3]))return false;
        for(S h:a.P)assert(mul(a.P[3],h)==a.P[a.P[3][h[0]]]);
        S k=mul(g.pi,mul(a.P[2],mul(g.pi,mul(a.P[3],g.p))));
        assert(k[0]==0);
        for(int i=0;i<n;++i)if(!conflict(i,k))return false;
        return true;
    }
    bool check(const Point* t,bool isq)const{
        int k=t[0].k;
        X w=-1000*one;
        Z a=-1000*D,b=a,c=a,d=a,f=a;
        for(int i=0;i<n;++i){
            Point x=t[i];Z e=err(x);
            for(int j:I)w[j]=max(w[j],j==k?high(g,x):x.w[j]+e);
            if(!isq||k){
                a=max(a,-x.w[k]+e-m[i]);b=max(b,-x.w[k]+e-mu[i]);
            }
            if(isq&&k){
                c=max(c,x.w[0]+e-sigma[i]);
                d=max(d,g.spine(x,0,-v[i][0]-ve,m[i],v[i][g.p[k]]-ve));
                f=max(f,g.spine(x,0,-v[i][0]-ve,mu[i],v[i][g.p[k]]-ve));
            }
        }
        return lo(w)>=0&&((isq&&!k)||min(a,b)>=0)&&(!(isq&&k)||min({c,d,f})>=0);
    }
    // A marker assigning a low coordinate to role 0 is impossible.
    bool unique(const Point* t)const{
        int k=t[0].k;
        for(int j:I)if(j!=k){
            Z a=-1000*D,b=a,c=a;
            for(int i=0;i<n;++i){
                Point x=t[i];
                a=max(a,x.w[j]+err(x)-sigma[i]);
                b=max(b,g.spine(x,j,-v[i][0]-ve,m[i],v[i][3]-ve));
                c=max(c,g.spine(x,j,-v[i][0]-ve,mu[i],v[i][3]-ve));
            }
            if(min({a,b,c})>=0)return false;
        }
        return true;
    }
    bool member(const Point* t,bool isq,int depth)const{
        if(!check(t,isq))return false;
        Point z[cap];
        for(int i=0;i<n;++i)z[i]=g.step(v[i],t[i],!isq,ve);
        if(!check(z,!isq))return false;
        if(isq&&a.k==125){
            Point u[cap];
            for(int i=0;i<n;++i)u[i]=g.step(v[i],z[i].perm(a.P[3]),true,ve);
            if(!check(u,true))return false;
        }
        if(depth&&!orbit(z,!isq,depth-1))return false;
        if(isq&&z[0].k&&unique(z)){
            S h=inverse(a.P[z[0].k]);
            for(int i=0;i<n;++i)z[i]=g.step(v[i],z[i].perm(h),true,ve);
            if(!check(z,true))return false;
        }
        return true;
    }
    // Optionally ask the image point of each candidate for one more marker.
    bool orbit(const Point* t,bool isq,int depth=0,int row=-1)const{
        Mask init=0,good=0;
        Mask& bad=row<0?init:learn.no[row];
        for(Mask m:(isq?p.q:p.d)){
            if(m&bad)continue;
            for(Mask left=m&~good;left;left&=left-1){
                int k=__builtin_ctzll(left),j=k%24;
                Point y[cap];for(int i=0;i<n;++i)y[i]=t[i].perm(group[j]);
                if(member(y,k<24,j==0&&isq==(k<24)?0:depth))good|=bit(k);
                else{bad|=bit(k);break;}
            }
            if(!(m&bad))return true;
        }
        return false;
    }
    bool quick()const{
        Point t[cap];
        for(unsigned u=a.d;u;u&=u-1){
            S h=E[__builtin_ctz(u)];
            for(int i=0;i<n;++i)t[i]=g.step(v[i],{h[0],per(h,v[i]),ve},true,ve);
            if(!check(t,true))return false;
        }
        for(unsigned u=a.q;u;u&=u-1){
            S h=E[__builtin_ctz(u)];
            for(int i=0;i<n;++i)t[i]=g.step(v[i],{h[0],per(h,v[i]),ve},false,ve);
            if(!check(t,false))return false;
        }
        return true;
    }
    int test(int depth,bool probes=false)const{
        Point t[cap];
        for(unsigned u=a.d;u;u&=u-1){
            S h=E[__builtin_ctz(u)];
            for(int i=0;i<n;++i)t[i]=g.step(v[i],{h[0],per(h,v[i]),ve},true,ve);
            if(!orbit(t,true,depth,__builtin_ctz(u)))return 1;
        }
        if(probes)for(int j=1;j<4;++j){
            for(int i=0;i<n;++i){
                X w{};w[j]=ubv(v[i]);w[0]=-w[j];
                t[i]=g.step(v[i],{0,w,20},false,ve);
            }
            if(!orbit(t,false,depth,47+j))return 3;
        }
        for(unsigned u=a.q;u;u&=u-1){
            S h=E[__builtin_ctz(u)];
            for(int i=0;i<n;++i)t[i]=g.step(v[i],{h[0],per(h,v[i]),ve},false,ve);
            if(!orbit(t,false,depth,24+__builtin_ctz(u)))return 2;
        }
        return 0;
    }
};

// Columns M[j] are (P0+...+P3+p)e_j, d[j]=4M[j]-5*1.
// Eq. (5): z must be in the left kernel of M. The vector w is arbitrary.
struct Mean {
    const Turn& g;
    Matrix M{},d{};
    Solid& h;
    Mean(const Turn& g,const Label& a,Solid& h):g(g),h(h){
        for(int j:I){
            for(S s:a.P)++M[j][s[j]];
            ++M[j][g.p[j]];
            for(int k:I)d[j][k]=4*M[j][k]-5;
        }
    }
    static Z support(X c){
        sort(c.begin(),c.end());
        return (10*c[0]+44*c[1]+77*c[2]+169*c[3])/300+1;
    }
    bool cut(X z,X w){
        X plus=-10000*one,minus=plus;
        for(Z t:{g.l,g.h}){
            X u=D*z+t*w;
            Z e=upper(length(u),ceilpos(1415*g.deriv,1000)+4);
            X p{};
            for(int j:I){
                X a=col(g.S0,g.p[j])-col(g.S0,0);
                p[j]=dot(u,a)/D+dot(w,d[j])*D/4;
            }
            Z hi=support(p)+e+2,lo=support((-1)*p)+e+2;
            for(int j:I){
                Z a=dot(u,VB[j])/D;
                plus[j]=max(plus[j],hi+a);
                minus[j]=max(minus[j],lo-a);
            }
        }
        for(X c:{plus,minus}){
            if(absmax(c)>300*D)for(Z& t:c)t=t/16+1;
            if(!h.cut(c))return false;
        }
        return h.proper();
    }
    bool project(X z){
        for(X m:M)if(dot(z,m))return true;
        for(X m:M)assert(dot(z,m)==0);
        X p{};
        for(int j:I)p[j]=dot(z,col(g.S0,g.p[j])-col(g.S0,0));
        if(!cut(z,{}))return false;
        for(int i:I){
            Z a=0,b=0;
            for(int j:I){a-=4*p[j]*d[j][i];b+=D*d[j][i]*d[j][i];}
            assert(b>0);
            X w{};w[i]=(a+(a<0?-b/2:b/2))/b;
            if(w[i]&&!cut(z,w))return false;
        }
        return true;
    }

    X direction(int j)const{
        X a=M[(j+1)%4]-M[(j+2)%4],b=M[(j+1)%4]-M[(j+3)%4],w{};
        for(int i:I){
            int l=(i+1)%4,k=(i+2)%4,m=(i+3)%4;
            w[i]=(a[l]-a[m])*(b[k]-b[m])-(a[k]-a[m])*(b[l]-b[m]);
            if(i%2)w[i]=-w[i];
        }
        return w;
    }
    bool simple(){
        if(g.l==0)return true;
        for(int j:I){
            X w=direction(j);
            if(w!=X{}&&!cut({},w))return false;
        }
        return true;
    }
    bool judge(){
        if(!simple())return false;
        for(X x:M){
            Z a=x[1]-x[3],b=x[2]-x[3];
            if(a||b)return project({0,b,-a,a-b});
        }
        return project({0,1,-1,0})&&project({0,1,0,-1});
    }
};

long total=0,leaves=0,tested=0,splits=0,peak=0,deep=0,thin_removed=0;
bool split(const Turn& g,const Label& a,const Solid& h,int dp=0,Learn learn={}){
    ++tested;deep=max(deep,long(dp));
    Domain t(g,a,h,learn);
    if(t.force()){++why[7];return false;}
    if(dp==0&&!t.quick()){++why[4];return false;}
    int r=t.test(0,dp>=1);if(r){++why[r];return false;}
    bool deeper=(a.k==125&&g.deriv<8*D/100&&dp%4==0);
    if(deeper){
        int r=t.test(1,false);if(r){++why[4+r];return false;}
    }
    Z width=max(D/200,g.deriv*17/10);
    X w{};int k=-1;
    for(int j:I){
        Z l=1000*D,r=-1000*D;
        for(int i=0;i<t.n;++i){l=min(l,t.v[i][j]);r=max(r,t.v[i][j]);}
        if(r-l>width){width=r-l;k=j;for(int i:I)w[i]=VB[i][j]-(r+l)/2;}
    }
    if(k<0||dp>=31||h.rows.size()>=63){
        if(!deeper&&g.deriv<(a.k==125?8:3)*D/100){
            int r=t.test(1,false);if(r){++why[4+r];return false;}
        }
        return true;
    }
    ++splits;
    for(Z u:{1,-1}){
        Solid p=h;if(p.cut(u*w)&&p.proper()&&split(g,a,p,dp+1,learn))return true;
    }
    return false;
}
struct State{int i;};
void search(Region b,int depth,const vector<State>& ids){
    ++total;
    peak=max(peak,long(depth));
    Turn g(b);if(g.skip){++leaves;return;}
    vector<State> keep;
    if(g.deriv<14*D/10){
        unsigned q=0,d=0;
        for(auto& x:ids){auto& a=labels[x.i];q|=a.q;d|=a.d;}
        Gates gate(g,q,d);
        for(auto& x:ids){
            auto& a=labels[x.i];
            if((a.q&~gate.q)||(a.d&~gate.d))continue;
            Solid h;
            if(g.deriv<8*D/10){
                if(!gate.apply(a,h))continue;
                if(g.deriv<35*D/100&&!Mean(g,a,h).judge())continue;
                if(g.deriv<17*D/100&&!dual_corner(g,a,h))continue;
                if(g.deriv<17*D/100&&!split(g,a,h))continue;
            }
            keep.push_back({x.i});
        }
    }else keep=ids;
    if(keep.empty()){++leaves;return;}
    X w=b.half;w[0]=upper(upper(g.width,g.width)+4*g.width,w[0]);
    int j=int(max_element(w.begin(),w.end())-w.begin());
    assert(b.half[j]>0&&b.half[j]%2==0);
    b.half[j]/=2;b.center[j]-=b.half[j];search(b,depth+1,keep);
    b.center[j]+=2*b.half[j];search(b,depth+1,keep);
}
bool thin(const Label& a,S p){
    for(int j:{1,2})if(p[j]==j){
        S c=I;
        for(int k=1;k<4;++k)if(k!=j){
            if(!c[0])c[0]=k;
            else{c[c[0]]=k;c[k]=0;}
        }
        S d=inverse(c);
        if(a.P[c[0]]==c&&a.P[d[0]]==d&&
           (a.d&bit(pos[idx(c)]))&&(a.d&bit(pos[idx(d)])))return true;
    }
    return false;
}
void run(int i){
    int k=i/6,z=i%3+1;
    Region b{{D/12,0,0,0},{D/12,D,D,D},group[k]};
    b.center[z]=i%6<3?D:-D;b.half[z]=0;
    vector<State> ids;
    for(int j=0;j<int(labels.size());++j){
        if(thin(labels[j],b.p))++thin_removed;
        else ids.push_back({j});
    }
    long n=total,t=tested,f=leaves;
    search(b,0,ids);
    assert(2*(leaves-f)==total-n+1);
    cout<<kind<<" "<<i<<" "<<total-n<<" "<<tested-t<<" "<<peak<<endl;
}
void execute(){
    initialize();
    for(auto& p:family){
        auto order=[](Mask a,Mask b){return __builtin_popcountll(a)<__builtin_popcountll(b);};
        stable_sort(p.q.begin(),p.q.end(),order);
        stable_sort(p.d.begin(),p.d.end(),order);
    }
    for(int k:{7,3,5}){
        make(k);
        for(int i=0;i<36;++i)run(i);
    }
    assert(2*leaves==total+108);
    assert(tested>=splits+why[1]+why[2]+why[3]+why[4]+why[5]+why[6]+why[7]);
    cout<<"boxes="<<total<<" depth="<<peak<<" leaves="<<leaves<<'\n';
    cout<<"tests="<<tested<<" splits="<<splits<<" inside="<<deep<<" thin="<<thin_removed<<'\n';
    for(int i=1;i<=7;++i)cout<<why[i]<<(i==7?'\n':' ');
    cout<<"PASS\n";
}
}
int main(){ann::execute();}
