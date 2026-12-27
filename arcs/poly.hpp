#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <deque>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Assertions must be enabled
#endif
using namespace std;
using I=int64_t;
using Big=__int128_t;
constexpr int D=7,ND=12;
constexpr I scale=60;
constexpr double eps=1e-9;
constexpr double phi=1.6180339887498948;
struct E{
    I a=0,b=0;
    E operator+(E x)const{return {a+x.a,b+x.b};}
    E operator-(E x)const{return {a-x.a,b-x.b};}
    E operator*(E x)const{return {a*x.a+b*x.b,b*x.a+(a+b)*x.b};}
    E operator*(I x)const{return {a*x,b*x};}
    bool zero()const{return !a&&!b;}
    double value()const{return a+phi*b;}
};
using Poly=array<E,ND+1>;
using Quart=array<E,5>;
using Mat=array<array<Quart,4>,4>;
inline int n;
inline Quart base;
inline Poly multiply(const Poly&p,const Quart&v,int degree){
    assert(degree<=8);
    Poly r{};
    for(int j=0;j<=degree;j++)if(!p[j].zero())
        for(int k=0;k<=4;k++)r[j+k]=r[j+k]+p[j]*v[k];
    return r;
}
inline double eval(const Poly&p,double t,int d=ND){
    double r=0;
    for(int i=d;i>=0;i--)r=r*t+p[i].value();
    return r;
}
struct Form{
    array<Poly,D> a{};
    int pow=0;
    void to(int k){
        assert(k<=3);
        while(pow<k){
            for(auto&x:a)x=multiply(x,base,4*pow);
            pow++;
        }
    }
    double value(int j,double t)const{
        double k=1+n*t*t;
        double d=pow==0?scale:scale*std::pow(4*k*k,pow);
        return eval(a[j],t,4*pow)/d;
    }
};
inline Form operator+(Form a,Form b){
    a.to(b.pow);b.to(a.pow);
    for(int j=0;j<D;j++)for(int i=0;i<=4*a.pow;i++)a.a[j][i]=a.a[j][i]+b.a[j][i];
    return a;
}
inline Form operator-(Form a,Form b){
    a.to(b.pow);b.to(a.pow);
    for(int j=0;j<D;j++)for(int i=0;i<=4*a.pow;i++)a.a[j][i]=a.a[j][i]-b.a[j][i];
    return a;
}
inline Form operator*(I c,Form a){
    for(auto&x:a.a)for(auto&y:x)y=y*c;
    return a;
}
inline Form variable(int j,int numerator=1,int denominator=1){
    assert(scale%denominator==0);
    Form r;r.a[j][0].a=scale/denominator*numerator;return r;
}
using Pt=array<Form,4>;
inline Pt operator+(Pt a,const Pt&b){for(int i=0;i<4;i++)a[i]=a[i]+b[i];return a;}
inline Pt operator-(Pt a,const Pt&b){for(int i=0;i<4;i++)a[i]=a[i]-b[i];return a;}
inline Pt operator*(const Mat&M,const Pt&v){
    int pow=0;for(auto&a:v)pow=max(pow,a.pow);
    Pt r{};
    for(int i=0;i<4;i++)r[i].pow=pow+1;
    for(int j=0;j<4;j++){
        Form w=v[j];w.to(pow);
        for(int k=0;k<D;k++)for(int t=0;t<=4*pow;t++){
            E s=w.a[k][t];if(s.zero())continue;
            for(int i=0;i<4;i++)for(int q=0;q<=4;q++)
                r[i].a[k][t+q]=r[i].a[k][t+q]+s*M[i][j][q];
        }
    }
    return r;
}
inline Mat trans(Mat M){
    for(int i=0;i<4;i++)for(int j=0;j<i;j++)swap(M[i][j],M[j][i]);
    return M;
}
inline Pt vertex(int i){Pt x{};x[i]=variable(0);return x;}
using Perm=array<int,4>;
inline array<Perm,24> G;
inline int mult[24][24],inv[24];
inline void init(){
    Perm p={0,1,2,3};int i=0;
    do{G[i++]=p;}while(next_permutation(p.begin(),p.end()));
    for(int i=0;i<24;i++)for(int j=0;j<24;j++){
        Perm t=G[j];for(auto&x:t)x=G[i][x];
        int g=lower_bound(G.begin(),G.end(),t)-G.begin();
        assert(g<24&&G[g]==t);mult[i][j]=g;
        if(!g)inv[i]=j;
    }
}
inline Pt perm(int h,const Pt&v){Pt r;for(int i=0;i<4;i++)r[G[h][i]]=v[i];return r;}
using Vec=array<double,8>;
inline Vec unit(int i){Vec x{};x[i]=1;return x;}
inline double dot(const Vec&u,const Vec&v){
    double r=0;for(int i=0;i<=D;i++)r+=u[i]*v[i];return r;
}
inline Vec operator-(Vec a,const Vec&b){for(int i=0;i<=D;i++)a[i]-=b[i];return a;}
inline Vec operator*(double t,Vec x){for(auto&z:x)z*=t;return x;}
struct Row{
    Form a;
    int slack=0;
    int stamp=-1;
    Vec y{};
    int id;
    Row(const Form&f,int k,int i):a(f),slack(k),id(i){a.to(3);}
    void set(int it,double u,double den){
        if(stamp==it)return;
        stamp=it;
        for(int j=0;j<D;j++)y[j]=eval(a.a[j],u)/den;
        y[D]=slack;
    }
};
struct Database{
    double margin=0;
    deque<Row> rows;
    int stamp=0;
    double u=0,den=0;
    Form a0=variable(0);
    Database(){
        a0.to(3);
        add(Form{},1);
        for(int i=1;i<7;i++)add(variable(i));
        add(a0,-1);
    }
    Row* add(const Form&a,int k=0){
        return &rows.emplace_back(a,k,int(rows.size()));
    }
    Vec value(Row*r){
        r->set(stamp,u,den);
        Vec x=r->y;
        if(r->id>7)x[0]+=margin;
        return x;
    }
    void start(double t){
        u=t;
        double d=1+n*u*u;
        den=scale*(64.*d*d*d*d*d*d);
        stamp++;
    }
};
using Bundle=vector<Row*>;
