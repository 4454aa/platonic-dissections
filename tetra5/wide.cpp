// Exact exclusion if all permutations fixing 0 are at operator distance >= .32.
// See wide.md for the geometric reductions and interval estimates.
#define HALF_LIBRARY
#include "half.cpp"
#include <cmath>
#include <cstdlib>
#include "solid.hpp"
namespace wide {
constexpr Z D=scale;
constexpr X one{D,D,D,D},C{D/4,D/4,D/4,D/4};
constexpr Matrix BB{{A,{D/2,D/2,0,0},{D/2,D/4,D/4,0},{D/2,D/6,D/6,D/6}}};
constexpr Z maxerr=4;
using Solid=solid::Poly;
using Cuts=vector<X>;
X unit(int i){X y{};y[i]=D;return y;}
S inverse(S h){S t;for(int i:I)t[h[i]]=i;return t;}
Z dot(X a,X b){Z s=0;for(int i:I)s+=a[i]*b[i];return s;}
Z n2(X a){return dot(a,a);}
Z len(X a){
    Z n=n2(a);assert(n>=0);
    Z q=Z(std::sqrt(static_cast<double>(n)));
    assert(q>=0&&q<2000000000LL);
    if(q*q<n)++q;
    assert(q*q>=n&&(!q||(q-1)*(q-1)<n));
    return q;
}
X center(const solid::Vertex& a){
    W sum=a[0]+a[1]+a[2]+a[3];assert(sum>0);
    Z z=Z(a[3]*(D/6)/sum);
    Z y=Z((a[2]*(D/4)+a[3]*(D/6))/sum);
    Z x=Z((a[1]*(D/2)+a[2]*(D/4)+a[3]*(D/6))/sum);
    return {D-x-y-z,x,y,z};
}
Z dist2(X b,Z e){Z a=len(b-unit(2))+e;return a*a;}
Z upper(X b,Z e){return min(D,max(b[0]+e,up(dist2(b,e),2*(D-b[2]+b[3]-2*e))));}
Z cap2(X b,Z e,Z u){return dist2(b,e)+2*u*(u-D+b[2]-b[3]+2*e);}
struct Label {Pack P;int k;unsigned q,d;};
vector<Label> labels;
void make(int k){
    init_signatures(k);
    labels.clear();
    for(auto& a:all){
        int i=a.pack;
        Pack P{I,group[6+i/36],group[12+i/6%6],group[18+i%6]};
        bool subgroup=true;
        for(S k:P)for(S l:P){S z=mul(k,l);if(P[z[0]]!=z)subgroup=false;}
        if(!subgroup)labels.push_back({P,i,a.q,a.d&~1u});
    }
}
// Quaternion-center motion, angular error, and distance to the omitted patches.
struct Map{
    const Motion g;
    Z eta,alpha;
    Map(Box b):g(b,{},D),eta(g.eta){
        Z a=g.R[0][0]-max({g.R[0][1],g.R[0][2],g.R[0][3]});
        alpha=Z(W(a)*D/g.den)-1-up(1225*eta,1000);
    }
    Ball step(X b,Ball x,bool back,Z e=maxerr)const{
        X v=x.x-(back?b:A);
        Z r=x.e+e+up(eta*len(v),D)+2;
        return {(back?A:b)+g.rotate(v,back),r};
    }
    bool far(Z cutoff)const{
        if(eta>=cutoff)return true;
        for(int i=0;i<6;++i){
            Z a=4*g.den;
            for(int j:I)a-=g.R[group[i][j]][j];
            if(W(a)*D*D<W(g.den)*(cutoff-eta)*(cutoff-eta))return false;
        }
        return true;
    }
};
// Cuts recorded at the four vertices of the initial position domain.
struct Gates{
    const Map& f;
    Cuts Q[24],V[24],base;
    unsigned q=0,d=0;
    bool bad=false;
    bool put(Cuts& s,X w){
        if(hi(w)<0)return false;
        if(lo(w)<0)s.push_back(w);
        return true;
    }
    Gates(const Map& f,unsigned uq,unsigned ud):f(f){
        X w{},mean{};
        for(int i:I){
            X b=BB[i];w[i]=upper(b,0)-504*D/1000;
            W a=0;for(int j:I)a+=W(f.g.R[j][0])*(b[j]-C[j]);
            mean[i]=Z(a/f.g.den)+1+up(W(f.eta)*867*len(b-C),1000*D)-51*D/1000;
        }
        if(!put(base,w)||!put(base,mean)){bad=true;return;}
        for(int j=1;j<4;++j){
            Matrix low{},high{};
            for(int i:I){
                X b=BB[i];Z u=upper(b,0);
                X x{};x[0]=u;x[j]=D-u;
                Ball a=f.step(b,{x,0},false,0);
                Z e=f.g.width(a);
                for(int k:I){low[k][i]=a.x[k]+e;high[k][i]=u-a.x[k]+e;}
            }
            for(int k:I)if(!put(base,low[k])||!put(base,high[k])){bad=true;return;}
        }
        for(unsigned t=uq;t;t&=t-1){
            int i=__builtin_ctz(t);if(make(Q[i],E[i],true))q|=bit(i);
        }
        for(unsigned t=ud;t;t&=t-1){
            int i=__builtin_ctz(t);if(make(V[i],E[i],false))d|=bit(i);
        }
    }
    bool make(Cuts& s,S h,bool isq){
        if(!isq&&f.alpha>0&&!h[0])return false;
        Matrix low{},high{};X extra{};
        for(int i:I){
            X b=BB[i],w=per(h,b);
            Ball x=f.step(b,{w,0},!isq,0);
            Z e=f.g.width(x);
            Z m=upper(b,0);
            for(int j:I){
                low[j][i]=x.x[j]+e;
                high[j][i]=m-x.x[j]+e;
            }
            if(isq&&h[0])extra[i]=2*(b[1]-b[2])+m-D+b[2]-b[3];
            if(!isq&&f.alpha>0)extra[i]=b[0]+f.alpha*(x.x[0]-D+e)/D+1;
        }
        for(int j:I)if(!put(s,low[j])||(isq&&!put(s,high[j])))return false;
        return put(s,extra);
    }
    bool apply(const Label& a,Solid& p)const{
        for(unsigned t=a.d;t;t&=t-1)for(X x:V[__builtin_ctz(t)])if(!p.cut(x))return false;
        for(unsigned t=a.q;t;t&=t-1)for(X x:Q[__builtin_ctz(t)])if(!p.cut(x))return false;
        return p.proper();
    }
};

constexpr int capacity=128;
// Each propagated point is affine in B at fixed orientation.
struct Domain {
    const Map& f;
    const Label& a;
    const Patterns& p;
    int n;
    X b[capacity];
    Z U[capacity],G[capacity];
    Domain(const Map& f,const Label& a,const Solid& h):f(f),a(a),p(family[a.k]),n(int(h.v.size())){
        assert(n>0&&n<=capacity);
        for(int i=0;i<n;++i){
            b[i]=center(h.v[i].x);
            U[i]=upper(b[i],maxerr);
            G[i]=cap2(b[i],maxerr,U[i]);
        }
    }
    // Test the supporting hyperplane inequality for squared distance.
    bool range(const Ball* t,int j)const{
        X c=t[0].x-unit(j);
        Z l=len(c);
        for(int i=0;i<n;++i)
            if(G[i]+n2(c)-2*dot(c,t[i].x-unit(j))+2*l*t[i].e>=0)return true;
        return false;
    }
    bool check(const Ball* t,bool isq)const{
        if(isq&&!range(t,0))return false;
        X low=-50*one,high=low;
        for(int i=0;i<n;++i){
            Z e=f.g.width(t[i]);
            for(int j:I){
                low[j]=max(low[j],t[i].x[j]+e);
                high[j]=max(high[j],U[i]-t[i].x[j]+e);
            }
        }
        if(isq)high[0]=0;
        return lo(low)>=0&&lo(high)>=0;
    }
    bool unique(const Ball* t,int k)const{
        for(int j:I)if(j!=k&&range(t,j))return false;
        return true;
    }
    bool unary(const Ball* t,bool isq)const{
        if(!check(t,isq))return false;
        Ball z[capacity];
        for(int i=0;i<n;++i)z[i]=f.step(b[i],t[i],!isq);
        if(!check(z,!isq))return false;
        if(isq){
            int k=int(max_element(z[0].x.begin(),z[0].x.end())-z[0].x.begin());
            if(k&&unique(z,k)){
                S h=inverse(a.P[k]);
                for(int i=0;i<n;++i)z[i]=f.step(b[i],{per(h,z[i].x),z[i].e},true);
                if(!check(z,true))return false;
            }
        }
        return true;
    }
    bool fixed()const{
        for(const auto& set:fixedpoints){
            Ball t[capacity];Mask ok=0;
            for(auto [y,m,r]:set){
                for(int i=0;i<n;++i)t[i]={y,0};
                if(unary(t,true))ok|=m;
                if(unary(t,false))ok|=m<<24;
            }
            bool yes=false;
            for(Mask w:p.world)if(!(w&~ok)){yes=true;break;}
            if(!yes)return false;
        }
        return true;
    }
    bool orbit(const Ball* t,bool isq)const{
        Mask bad=0,good=0;
        for(Mask w:(isq?p.q:p.d)){
            if(w&bad)continue;
            for(Mask left=w&~good;left;left&=left-1){
                int k=__builtin_ctzll(left),j=k%24;
                Ball y[capacity];
                for(int i=0;i<n;++i)y[i]={per(group[j],t[i].x),t[i].e};
                if(unary(y,k<24))good|=bit(k);
                else{bad|=bit(k);break;}
            }
            if(!(w&bad))return true;
        }
        return false;
    }
    int test()const{
        if(!fixed())return 1;
        for(unsigned u=a.d;u;u&=u-1){
            S h=E[__builtin_ctz(u)];Ball t[capacity];
            for(int i=0;i<n;++i)t[i]=f.step(b[i],{per(h,b[i]),maxerr},true);
            if(!orbit(t,true))return 2;
        }
        for(unsigned u=a.q;u;u&=u-1){
            S h=E[__builtin_ctz(u)];Ball t[capacity];
            for(int i=0;i<n;++i)t[i]=f.step(b[i],{per(h,b[i]),maxerr},false);
            if(!orbit(t,false))return 3;
        }
        return 0;
    }
};
long total=0,leaves=0,tested=0,splits=0,reason[4]{},maxdepth=0,terminals=0;
constexpr Z cutoff=32*D/100;
static_assert(100*cutoff==32*D);
// A return value of true only asks for finer angular subdivision.
bool split(const Map& f,const Label& a,const Solid& h,int dp=0){
    ++tested;
    Domain t(f,a,h);
    int r=t.test();if(r){++reason[r];return false;}
    Z width=max(6*D/1000,8*f.eta/10);
    if(dp>15)return true;
    X w{};int k=-1;
    for(int j:I){
        Z l=D,r=0;
        for(int i=0;i<t.n;++i){l=min(l,t.b[i][j]);r=max(r,t.b[i][j]);}
        if(r-l>width){width=r-l;k=j;for(int i:I)w[i]=BB[i][j]-(r+l)/2;}
    }
    if(k<0)return true;
    ++splits;
    for(int s:{1,-1}){
        Solid p=h;if(p.cut(s*w)&&p.proper()&&split(f,a,p,dp+1))return true;
    }
    return false;
}
void search(Box b,int depth,const vector<int>& ids){
    ++total;
    maxdepth=max(maxdepth,long(depth));
    Map f(b);
    if(!f.far(cutoff)){++leaves;return;}
    vector<int> keep;
    if(100*f.eta<55*D){
        unsigned q=0,dm=0;
        for(int i:ids){auto& a=labels[i];q|=a.q;dm|=a.d;}
        Gates test(f,q,dm);
        if(test.bad){++leaves;return;}
        Solid init;
        for(auto w:test.base)if(!init.cut(w)){++leaves;return;}
        if(!init.proper()){++leaves;return;}
        for(int i:ids){
            auto& a=labels[i];
            if((a.q&~test.q)||(a.d&~test.d))continue;
            if(100*f.eta<15*D){
                Solid h=init;
                if(!test.apply(a,h))continue;
                if(1000*f.eta<85*D){
                    ++terminals;
                    if(!split(f,a,h))continue;
                }
            }
            keep.push_back(i);
        }
    }else keep=ids;
    if(keep.empty()){++leaves;return;}
    int j=int(max_element(b.r.begin(),b.r.end())-b.r.begin());
    assert(b.r[j]>0&&b.r[j]%2==0);b.r[j]/=2;b.q[j]-=b.r[j];
    search(b,depth+1,keep);b.q[j]+=2*b.r[j];search(b,depth+1,keep);
}
void run(int kind){
    long was=total,last=leaves;
    make(kind);
    vector<int> ids;
    for(int i=0;i<int(labels.size());++i)ids.push_back(i);
    for(int sign:{1,-1})for(int j:I){
        Box b{{},{Qn,Qn,Qn,Qn},sign};
        b.q[j]=Qn;b.r[j]=0;
        search(b,0,ids);
        cout<<kind<<" "<<sign<<" "<<j<<" "<<total<<" "<<maxdepth<<endl;
    }
    assert(2*(leaves-last)==total-was+8);
}
void execute(){
    initialize();
    for(int m:{7,3,5})run(m);
    assert(2*leaves==total+24);
    assert(terminals<=tested&&tested>=splits+reason[1]+reason[2]+reason[3]);
    cout<<"boxes="<<total<<" depth="<<maxdepth<<" leaves="<<leaves<<'\n';
    cout<<"tests="<<tested<<" starts="<<terminals<<" splits="<<splits<<'\n';
    cout<<reason[1]<<" "<<reason[2]<<" "<<reason[3]<<'\n';
    cout<<"PASS\n";
}
}
int main(){wide::execute();}
