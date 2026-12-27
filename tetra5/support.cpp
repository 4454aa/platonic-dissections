// Support bound for an arbitrary regular tetrahedral cone.
// Integer arithmetic only. Quaternion chart q[0]=1 is sufficient by row symmetry.
#include <algorithm>
#include <array>
#include <cassert>
#include <functional>
#include <cstdlib>
#ifdef NDEBUG
#error Assertions must be enabled.
#endif
#include <cstdint>
#include <iostream>
using namespace std;
using Z=int64_t;
using W=__int128_t;
using P=array<int,4>;using Q=array<Z,4>;
constexpr P I{0,1,2,3};
constexpr Z scale=10000,total=20150;
int f[4][3]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
Z form(int i,int j,Q q){
    auto [w,x,y,z]=q;Z n=w*w+x*x+y*y+z*z;
    Z r[3][3]={{n-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)},
        {2*(x*y+z*w),n-2*(x*x+z*z),2*(y*z-x*w)},
        {2*(x*z-y*w),2*(y*z+x*w),n-2*(x*x+y*y)}};
    Z t=0;
    for(int k=0;k<3;++k)for(int l=0;l<3;++l)if(l!=j-1)t+=f[i][k]*r[k][l];
    return t;
}
struct Quadratic {
    Z m[4][4]{};Z tail=0;
    void init(int i,int j){
        for(int k:I){
            Q q{};q[k]=1;
            m[k][k]=form(i,j,q);
        }
        for(int k:I)for(int l=0;l<k;++l){
            Q q{};q[k]=q[l]=1;
            Z v=form(i,j,q)-m[k][k]-m[l][l];assert(v%2==0);
            m[k][l]=m[l][k]=v/2;
        }
        for(int k=1;k<4;++k)for(int l=1;l<4;++l)tail+=abs(m[k][l]);
    }
    pair<Z,Z> range(Q q)const{
        Z v=0,e=tail;
        for(int k:I){
            Z s=0;for(int l:I)s+=m[k][l]*q[l];
            v+=s*q[k];
            if(k)e+=2*abs(s);
        }
        return {v-e,v+e};
    }
};
Quadratic mat[4][4];

bool even(P v){int sign=0;for(int i:I)for(int j=0;j<i;++j)sign^=v[i]<v[j];return !sign;}
Z cap(array<Z,3> x,Z d){
    sort(x.begin(),x.end(),greater<Z>());
    if(x[0]>=d)return scale;
    Z s=x[0];W ss=W(x[0])*x[0];
    int k=1;
    while(k<3&&(k+1)*x[k]>s){s+=x[k];ss+=W(x[k])*x[k];++k;}
    W u=2*(W((k+1)*ss)-W(s)*s)*scale*scale,v=W(k+1)*d*d;
    if(u>=v*scale*scale)return scale;
    Z a=0,b=scale;
    while(b-a>1){
        Z m=(a+b)/2;
        if(W(m)*m*v>=u)b=m;else a=m;
    }
    assert(W(b)*b*v>=u);
    return b;
}
long nodes[24]{},early[24]{},traces[24]{},caps[24]{};
bool solve(Q q,int depth=0){
    ++nodes[depth];
    Z d=q[0]*q[0];for(int k=1;k<=3;++k){Z x=max<Z>(0,abs(q[k])-1);d+=x*x;}d*=2;
    Z a[4][4]{},b[4][4]{};int fix[4]{};
    for(int i:I){
        Z hi=0;
        for(int j=1;j<=3;++j){
            auto [l,u]=mat[i][j].range(q);
            a[i][j]=l;b[i][j]=u;
            hi=max(hi,u);
        }
        if(hi<=0){++early[depth];return true;}
        for(int j=1;j<=3;++j)if(a[i][j]>0){
            bool ok=true;
            for(int k=1;k<=3;++k)if(k!=j&&2*b[i][k]>a[i][j])ok=false;
            if(ok)fix[i]=j;
        }
    }
    for(int i:I){
        P p{-1,-1,-1,-1};p[0]=i;
        bool ok=true;for(int j:I)if(i!=j){if(!fix[j]||p[fix[j]]!=-1){ok=false;break;}p[fix[j]]=j;}
        if(ok&&even(p)){++traces[depth];return true;}
    }
    Z bound=0;
    for(int i:I)bound+=cap({b[i][1],b[i][2],b[i][3]},d);
    if(bound<=total){++caps[depth];return true;}
    if(depth>=14){cerr<<"fail "<<bound;for(auto z:q)cerr<<" "<<z;cerr<<endl;return false;}
    for(int mask=0;mask<8;++mask){
        Q x=q;for(Z& z:x)z*=2;
        for(int k=1;k<=3;++k)x[k]+=mask&(1<<(k-1))?1:-1;
        if(!solve(x,depth+1))return false;
    }
    return true;
}
int main(){
    cout<<"depth boxes nonpositive trace direct"<<endl;
    for(int i:I)for(int j=1;j<=3;++j)mat[i][j].init(i,j);
    bool ok=solve({1,0,0,0});
    for(int k=0;k<24;++k)if(nodes[k])cout<<k<<" "<<nodes[k]<<" "<<early[k]<<" "<<traces[k]<<" "<<caps[k]<<endl;
    cout<<(ok?"PASS":"FAIL")<<endl;
}
