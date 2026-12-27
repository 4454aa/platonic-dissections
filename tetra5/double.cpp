// Exact interval exclusion on the line joining two opposite-edge midpoints.
// C++17, signed 128-bit integers for intermediate products.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Assertions must be enabled.
#endif
using Z=int64_t;
using W=__int128_t;
using Mask=uint64_t;
using S=array<int,4>;
using Pack=array<S,4>;
using X=array<Z,4>;
using Matrix=array<X,4>;
constexpr S I{0,1,2,3};
constexpr Z scale=600LL<<13,Qn=1LL<<16;
constexpr X A{scale,0,0,0};
constexpr Mask full=(1LL<<24)-1;
vector<S> group;
int edge[24];
X E[6];
Mask bit(int i){return Mask(1)<<i;}
S mul(S s,S t){for(int& j:t)j=s[j];return t;}
int idx(S s){return lower_bound(group.begin(),group.end(),s)-group.begin();}
X per(S s,X x){X y;for(int j:I)y[s[j]]=x[j];return y;}
X operator+(X x,X y){for(int i:I)x[i]+=y[i];return x;}
X operator-(X x,X y){for(int i:I)x[i]-=y[i];return x;}
X operator*(Z k,X x){for(Z& t:x)t*=k;return x;}
Z norm2(X x){Z s=0;for(Z a:x){assert(-100*scale<=a&&a<=100*scale);s+=a*a;}return s;}
Z lo(X y){return *min_element(y.begin(),y.end());}
Z hi(X y){return *max_element(y.begin(),y.end());}
Z up(W n,Z d){assert(n>=0&&d>0);return Z((n+d-1)/d);}
Z root(Z n){
    assert(n>=0);
    if(!n)return 0;
    Z x=Z(1)<<((64-__builtin_clzll(n)+1)/2);
    for(;;){Z y=(x+n/x)/2;if(y>=x)return x+(x*x<n);x=y;}
}
struct Ball{X x;Z e=0;};
struct Box {
    X q,r;
    int parity;
    Z a,dr;
};
struct Motion {
    Matrix R;
    Z den,eta,U;
    Ball B;
    Motion(const Box& b){
        auto [w,x,y,z]=b.q;
        Z n=norm2(b.q);
        den=4*n;
        eta=min(2*scale,root(up(W(4)*scale*scale*norm2(b.r),n)));
        Z a=b.a,beta=scale/2-a;
        B={{a,a,beta,beta},2*b.dr};
        U=scale/4+up(W(2)*(a+b.dr)*(a+b.dr),scale);
        Z m[3][3]={{n-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)},
              {2*(x*y+z*w),n-2*(x*x+z*z),2*(y*z-x*w)},
              {2*(x*z-y*w),2*(y*z+x*w),n-2*(x*x+y*y)}};
        int H[4][3]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
        for(int i:I)for(int j:I){
            Z v=0;
            for(int h=0;h<3;++h)for(int k=0;k<3;++k)v+=H[i][h]*H[j][k]*m[h][k];
            R[i][j]=n+b.parity*v;
        }
    }
    X rotate(X x,bool transpose)const{
        X y;
        for(int i:I){
            W s=0;
            for(int j:I)s+=W(transpose?R[j][i]:R[i][j])*x[j];
            y[i]=Z(s/den);
        }
        return y;
    }
    Ball transform(Ball u,bool back=false)const{
        X v=u.x-(back?B.x:A);
        Z e=u.e+B.e+up(W(eta)*root(norm2(v)),scale)+2;
        return {(back?A:B.x)+rotate(v,back),e};
    }
    bool inside(Ball u)const{return lo(u.x)>=-u.e;}
    bool cut(Ball u)const{return hi(u.x)<=U+u.e;}
    bool cap(Ball u)const{return inside(u)&&cut(u);}
    bool near(Ball u)const{return norm2(u.x-A)<=W(root(2*U*U)+u.e)*(root(2*U*U)+u.e);}
    Ball edgepoint(int i)const{return {B.x+(B.x[0]-B.x[2])*(E[i]-E[0]),B.e};}
    bool quick(int q,int d)const{
        for(int i=1;i<6;++i)if(d&bit(i)){
            X v=rotate(scale*(E[i]-E[0]),true);
            for(int j=1;j<=3;++j)if(v[j]+2*eta+2<0)return false;
        }
        for(int j=1;j<=3;++j){
            X x{};x[0]=U;x[j]=scale-U;
            if(!cap(transform({x})))return false;
        }
        for(int i=0;i<3;++i)if(q&bit(i)){
            Ball u=edgepoint(i);
            if(!near(u)||!cap(transform(u)))return false;
        }
        return true;
    }
};
struct Patterns {
    Mask span[24];
    vector<Mask> world,q,d;
    Patterns(Pack p){
        for(int i=0;i<24;++i){
            span[i]=0;
            for(S a:p)span[i]|=bit(idx(mul(a,group[i])));
        }
        list(0,0,0);
    }
    void list(int start,Mask U,Mask used){
        Mask m=U|((full^used)<<24);
        world.push_back(m);
        if(U&1)q.push_back(m);
        if(!(used&1))d.push_back(m);
        for(int i=start;i<24;++i)if(!(used&span[i]))list(i+1,U|bit(i),used|span[i]);
    }
};
vector<Patterns> family;
struct Collector {
    vector<int>& ids;
    void test(const Motion& g,int qm,int dm){
        auto orbit=[&](Ball x,int type=0){
          Mask allow=0;
          for(int i=0;i<24;++i){
            Ball y{per(group[i],x.x),x.e};
            if(g.near(y)&&g.cap(g.transform(y)))allow|=bit(i);
            if(g.cut(y)&&g.inside(g.transform(y,true)))allow|=bit(i+24);
          }
          int last=0;
          for(int k:ids){
            const auto& p=family[k];
            for(Mask m:(type==1?p.q:type==2?p.d:p.world))if(!(m&~allow)){
                ids[last++]=k;
                break;
            }
          }
          ids.resize(last);
          return last>0;
        };
        for(int i=0;i<3;++i)if(qm&bit(i)){
            if(!orbit(g.transform(g.edgepoint(i)),2))return;
        }
        for(int i=1;i<6;++i)if(dm&bit(i)){
            if(!orbit(g.transform(g.edgepoint(i),true),1))return;
        }
        for(X y:{X{300,300,0,0},X{200,200,200,0},X{150,150,150,150},
                X{396,204,0,0},X{210,210,120,60},X{225,225,75,75}}){
            if(!orbit({(scale/600)*y}))return;
        }
    }
};
map<pair<int,int>,vector<int>> groups;
long boxes=0,term0=0,term1=0,top=0;
void check(Box b,long level,int q,int d,const vector<int>& ids){
    ++boxes;top=max(top,level);
    Motion g(b);
    if(!g.quick(q,d)){++term0;return;}
    vector<int> next;
    if(g.eta*4<scale){
        next=ids; Collector{next}.test(g,q,d);
        if(next.empty()){++term1;return;}
    }else next=ids;
    if(7*b.dr>g.eta){
        assert(b.dr>0&&b.dr%2==0);
        b.dr/=2;b.a-=b.dr;check(b,level+1,q,d,next);
        b.a+=2*b.dr;check(b,level+1,q,d,next);
    }else{
        int j=max_element(b.r.begin(),b.r.end())-b.r.begin();
        assert(b.r[j]>0&&b.r[j]%2==0);
        b.r[j]/=2;b.q[j]-=b.r[j];check(b,level+1,q,d,next);
        b.q[j]+=2*b.r[j];check(b,level+1,q,d,next);
    }
}
int main(){
    S s=I;do{group.push_back(s);}while(next_permutation(s.begin(),s.end()));
    int l=0;
    for(int i:I)for(int j:I)if(i<j){E[l][i]=E[l][j]=1;++l;}
    for(int t=0;t<24;++t)edge[t]=find(E,E+6,per(group[t],E[0]))-E;
    for(S a:group)if(a[0]==1)for(S b:group)if(b[0]==2)for(S c:group)if(c[0]==3){
        int id=family.size();
        family.emplace_back(Pack{I,a,b,c});
        for(Mask m:family.back().d){
            if(m&bit(24+idx(S{1,0,3,2})))continue;
            int q=0,d=0;
            for(int i=0;i<24;++i){
                if(m&bit(i))q|=bit(edge[i]);
                if(m&bit(i+24))d|=bit(edge[i]);
            }
            if((q&~7)||((d&2)&&(d&16))||((d&4)&&(d&8)))continue;
            auto& v=groups[{q,d}];
            if(v.empty()||v.back()!=id)v.push_back(id);
        }
    }
    int count=0;
    for(auto& [key,v]:groups){
        auto [q,d]=key;
        count+=v.size();
        for(int parity:{-1,1})for(int k:I){
            Box b{{},{Qn,Qn,Qn,Qn},parity,9*scale/20,scale/20};
            b.q[k]=Qn;b.r[k]=0;
            check(b,0,q,d,v);
        }
    }
    cout<<"packs="<<family.size()<<" contact-pairs="<<groups.size()<<" systems="<<count<<'\n';
    cout<<"boxes="<<boxes<<" depth="<<top<<" quick="<<term0<<" orbit="<<term1<<'\n';
    assert(family.size()==216&&groups.size()==29&&count==356);
    assert(boxes+8*int(groups.size())==2*(term0+term1));
    cout<<"PASS\n";
}
