#pragma once
// Integer interval tools for the regular tetrahedron.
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
};
struct Motion {
    Matrix R;
    Z den,eta,U;
    Ball B;
    Motion(const Box& b,Ball base,Z bound):U(bound),B(base){
        auto [w,x,y,z]=b.q;
        Z n=norm2(b.q);
        den=4*n;
        eta=min(2*scale,root(up(W(4)*scale*scale*norm2(b.r),n)));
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
            assert(s>=INT64_MIN&&s<=INT64_MAX);y[i]=Z(s)/den;
        }
        return y;
    }
    Ball transform(Ball u,bool back=false)const{
        X v=u.x-(back?B.x:A);
        Z e=u.e+B.e+up(W(eta)*root(norm2(v)),scale)+2;
        return {(back?A:B.x)+rotate(v,back),e};
    }
    Z width(Ball u)const{
        Z z=u.x[0]+u.x[1]+u.x[2]+u.x[3]-scale;
        return up(867*u.e+250*(z<0?-z:z),1000);
    }
    bool inside(Ball u)const{return lo(u.x)>=-width(u);}
    bool cut(Ball u)const{return hi(u.x)<=U+width(u);}
    bool cap(Ball u)const{return inside(u)&&cut(u);}
    bool near(Ball u)const{Z d=root(2*U*U)+u.e;return norm2(u.x-A)<=W(d)*d;}
    bool corner()const{
        for(int j=1;j<=3;++j){
            X x{};x[0]=U;x[j]=scale-U;
            if(!cap(transform({x})))return false;
        }
        return true;
    }
    Mask allowed(Ball x)const{
        Mask mask=0;
        for(int i=0;i<24;++i){
            Ball y{per(group[i],x.x),x.e};
            if(near(y)&&cap(transform(y)))mask|=bit(i);
            if(cut(y)&&inside(transform(y,true)))mask|=bit(i+24);
        }
        return mask;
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
