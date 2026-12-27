#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Keep all verification assertions
#endif
using namespace std;
using I=int64_t;
using LL=__int128_t;
using ULL=__uint128_t;
constexpr int D=7;
constexpr double eps=1e-8;
inline I den,scale;
inline int maximum;
inline long long conflicts,small;
template<class J> struct Quad{
    J a,b,c,d;
    Quad(J a=0,J b=0,J c=0,J d=0):a(a),b(b),c(c),d(d){}
    template<class H> Quad(Quad<H> v):a(v.a),b(v.b),c(v.c),d(v.d){}
    bool zero()const{return !a&&!b&&!c&&!d;}
    double approx()const{
        double p=(1+sqrt(5.))*0.5;
        return a+b*p+(c+d*p)*sqrt(2.);
    }
    Quad operator+(Quad r)const{return {a+r.a,b+r.b,c+r.c,d+r.d};}
    Quad operator-(Quad r)const{return {a-r.a,b-r.b,c-r.c,d-r.d};}
    Quad operator-()const{return {-a,-b,-c,-d};}
    Quad operator*(Quad r)const{
        return {a*r.a+b*r.b+2*(c*r.c+d*r.d),
                a*r.b+b*(r.a+r.b)+2*(c*r.d+d*(r.c+r.d)),
                a*r.c+b*r.d+c*r.a+d*r.b,
                a*r.d+b*(r.c+r.d)+c*r.b+d*(r.a+r.b)};
    }
    Quad operator/(I n)const{
        assert(n>0&&a%n==0&&b%n==0&&c%n==0&&d%n==0);
        return {a/n,b/n,c/n,d/n};
    }
    // Certified rational enclosures of phi, sqrt(2), phi*sqrt(2).
    // After division by u, truncation of coefficients contributes <7.
    int sign()const{
        if(zero())return 0;
        LL x=a,y=b,z=c,w=d,u=1;
        auto mag=[](LL v){return v<0?-v:v;};
        LL r=max({mag(x),mag(y),mag(z),mag(w)});
        if(r>(LL(1)<<72))u=(r>>72)+1;
        x/=u;y/=u;z/=u;w/=u;
        LL mid=x*(LL(1)<<50)+y*1821744317201705LL+z*1592262918131443LL+w*2576335520562766LL;
        LL diff=mag(y)+mag(z)+mag(w)+(u==1?0:(LL(7)<<50));
        assert(mag(mid)>diff);
        return mid>0?1:-1;
    }
};
using K=Quad<I>;
using Big=Quad<LL>;
using Form=array<K,8>;
using Vec=array<double,8>;
inline Form var(int j){Form v{};v[j]=K(scale);return v;}
inline Form operator+(Form a,const Form&b){for(int i=0;i<=7;i++)a[i]=a[i]+b[i];return a;}
inline Form operator-(Form a,const Form&b){for(int i=0;i<=7;i++)a[i]=a[i]-b[i];return a;}
inline Form operator*(K r,Form a){for(auto&x:a)x=r*x;return a;}
inline Form operator/(Form a,I d){for(auto&x:a)x=x/d;return a;}
inline Vec unit(int j){Vec v{};v[j]=1;return v;}
inline double dot(const Vec&u,const Vec&v){
    double r=0;for(int i=0;i<=7;i++)r+=u[i]*v[i];return r;
}
inline Vec operator-(Vec a,const Vec&b){for(int i=0;i<=7;i++)a[i]-=b[i];return a;}
inline Vec operator*(double r,Vec a){for(auto&x:a)x*=r;return a;}
struct Rule{
    Form exact;
    Vec f;
    I bound=1;
    explicit Rule(Form a,bool strict=false){
        if(strict)a[7]=a[7]-K(scale);
        I d=0;for(K x:a)d=gcd(d,gcd(gcd(x.a,x.b),gcd(x.c,x.d)));
        if(!d)d=1;
        for(int j=0;j<8;j++){
            K x=a[j]/d;exact[j]=x;
            bound=max({bound,abs(x.a),abs(x.b),abs(x.c),abs(x.d)});
            f[j]=a[j].approx()/scale;
        }
        assert(bound<100000000);
        maximum=max(maximum,int(bound));
    }
};
inline bool contradiction(const array<const Rule*,8>&r,bool positive){
    // In a product of j factors, the component bound gains at most 9^(j-1).
    // Every intermediate minor of these rows has magnitude at most 8! 9^7
    // times the product below, less than 2^126.
    LL e=1;
    for(auto v:r){assert(e<(LL(1)<<88)/v->bound);e*=v->bound;}
    Big minor[256]{};minor[0]=Big(1);
    for(unsigned mask=0;mask<255;mask++){
        Big t=minor[mask];if(t.zero())continue;
        unsigned col=__builtin_popcount(mask)+1;
        if(col==8)continue;
        unsigned u=mask^255u;
        while(u){
            unsigned i=__builtin_ctz(u),bit=1u<<i;u&=u-1;
            K y=r[i]->exact[col];if(y.zero())continue;
            Big v=t*Big(y);
            if(__builtin_parity(mask>>(i+1)))v=-v;
            minor[mask|bit]=minor[mask|bit]+v;
        }
    }
    Big b{};
    int s=minor[127].sign();
    for(int i=0;i<8;i++){
        Big w=minor[255^(1<<i)];if(i%2==0)w=-w;
        if(!s||w.sign()*s<0)return false;
        b=b+w*Big(r[i]->exact[0]);
    }
    int z=b.sign()*s;
    return z<0||(positive&&z==0);
}

struct Basis{
    array<Vec,8> x{};
    array<int,8> tight{};
    Basis(){
        for(int i=0;i<=D;i++)x[i]=unit(i),tight[i]=i;
        x[0][D]=1;x[D][D]=-1;
    }
};
struct LP {
    vector<Rule> rows;
    long long count=0;
    LP(){
        rows.reserve(512);
        rows.emplace_back(var(D)); // The separately imposed strict condition q>0
        for(int i=1;i<D;i++)rows.emplace_back(var(i));
        rows.emplace_back(var(0)-var(D));
    }
    int size()const{return int(rows.size());}
    void add(Form a,bool strict=false){rows.emplace_back(a,strict);}
    void push(const vector<Rule>&a){rows.insert(rows.end(),a.begin(),a.end());}
    void pop(int n){rows.erase(rows.begin()+n,rows.end());}
    bool certify(const Basis&K,int k){
        array<const Rule*,8> r;
        for(int i=1;i<=D;i++)r[i-1]=&rows.at(K.tight[i]);
        r[7]=&rows.at(k);
        if(!contradiction(r,k==0))throw runtime_error("invalid exact certificate");
        count++;
        return false;
    }
    // Dual simplex is used only for discovery. A failed attempt affects
    // the proof only when verify=true, and then certify must succeed.
    bool check(Basis &K,int start=1,bool verify=false){
        bool first=true;
        for(int iter=0;iter<500;iter++){
            if(K.x[0][D]<eps)return verify?certify(K,0):false;
            int k=first?start:1;
            first=false;
            for(;k<size();k++)if(dot(rows[k].f,K.x[0])<-eps)break;
            if(k==size())return true;
            const Vec r=rows[k].f;
            double best=0;int j=0;
            for(int i=1;i<=D;i++){
                double c=dot(K.x[i],r);
                if(c<=eps)continue;
                double v=-K.x[i][D]/c;
                if(!j||v<best-eps||(abs(v-best)<=eps&&K.tight[i]<K.tight[j]))
                    j=i,best=v;
            }
            if(!j)return verify?certify(K,k):false;
            K.tight[j]=k;
            K.x[j]=(1./dot(K.x[j],r))*K.x[j];
            for(int i=0;i<=D;i++)if(i!=j)K.x[i]=K.x[i]-dot(K.x[i],r)*K.x[j];
        }
        throw runtime_error("pivot limit");
    }
};
