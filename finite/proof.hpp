#pragma once
// Exact linear infeasibility certificates in Z[phi]. No external libraries.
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
#error Please compile with assertions enabled
#endif
namespace proof {
using namespace std;
using I = int64_t;
constexpr int D=7, SCALE=48;
constexpr double eps=1e-8;
struct K {
    I a,b;
    K(I a=0,I b=0):a(a),b(b){}
    bool zero()const{return !a&&!b;}
    double approx()const{return a+b*((1+sqrt(5.))*0.5);}
    K operator+(K r)const{return {a+r.a,b+r.b};}
    K operator-(K r)const{return {a-r.a,b-r.b};}
    K operator-()const{return {-a,-b};}
    K operator*(K r)const{return {a*r.a+b*r.b,a*r.b+b*(r.a+r.b)};}
    K operator/(I n)const{assert(n>0&&a%n==0&&b%n==0);return {a/n,b/n};}
    int sign()const{
        __int128 x=2*__int128(a)+b,y=b;
        if(!x&&!y)return 0;
        if(x*y>=0)return x+y>0?1:-1;
        return (x>0?1:-1)*(x*x>5*y*y?1:-1);
    }
};
using Form=array<K,8>;
inline Form var(int j){Form v{};v[j]=SCALE;return v;}
inline Form operator+(Form a,const Form&b){for(int i=0;i<=7;i++)a[i]=a[i]+b[i];return a;}
inline Form operator-(Form a,const Form&b){for(int i=0;i<=7;i++)a[i]=a[i]-b[i];return a;}
inline Form operator*(K r,Form a){for(auto&x:a)x=r*x;return a;}
inline Form operator/(Form a,I d){for(auto&x:a)x=x/d;return a;}
using Vec=array<double,8>;
inline Vec unit(int j){Vec v{};v[j]=1;return v;}
inline double dot(const Vec&u,const Vec&v){
    double r=0;for(int i=0;i<=7;i++)r+=u[i]*v[i];return r;
}
inline Vec operator-(Vec a,const Vec&b){for(int i=0;i<=7;i++)a[i]-=b[i];return a;}
inline Vec operator*(double r,Vec a){for(auto&x:a)x*=r;return a;}
inline int maximum=0;
struct Rule{
    Form exact;
    Vec f;
    explicit Rule(Form a,bool strict=false){
        if(strict)a[7]=a[7]-K(SCALE);
        I d=0;for(K x:a)d=gcd(d,gcd(x.a,x.b));
        if(!d)d=1;
        for(int j=0;j<8;j++){
            exact[j]=a[j]/d;
            I m=max(abs(exact[j].a),abs(exact[j].b));
            assert(m<=20);maximum=max(maximum,int(m));
            f[j]=a[j].approx()/SCALE;
        }
    }
};
// An integer vector of dependence for eight inequalities in seven variables.
// During the exterior product after j columns, entry mask is the minor
// formed by those j rows. All coordinates have absolute value at most
// j! * 3^(j-1) * 20^j for j<=8, strictly below 2^63.
inline bool contradiction(const array<const Form*,8>&r,bool need_strict_slack){
    K minor[256]{};minor[0]=K(1);
    for(unsigned mask=0;mask<255;mask++){
        K t=minor[mask];if(t.zero())continue;
        unsigned col=__builtin_popcount(mask)+1;
        if(col==8)continue;
        unsigned unused=mask^255u;
        while(unused){
            unsigned i=__builtin_ctz(unused),bit=1u<<i;unused&=unused-1;
            K u=(*r[i])[col];if(u.zero())continue;
            K v=t*u;
            if(__builtin_parity(mask>>(i+1)))v=-v;
            minor[mask|bit]=minor[mask|bit]+v;
        }
    }
    K free{};
    for(int i=0;i<8;i++){
        // w[7] is the determinant of the first seven row vectors.
        K w=minor[255^(1<<i)];if(i%2==0)w=-w;
        int s=minor[127].sign();
        if(!s||w.sign()*s<0)return false;
        free=free+w*(*r[i])[0];
    }
    int z=free.sign()*minor[127].sign();
    // All seven basis rows are weak inequalities. The eighth row
    // is strict exactly when it is the condition q>0.
    return z<0||(need_strict_slack&&z==0);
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
        array<const Form*,8> r;
        for(int i=1;i<=D;i++)r[i-1]=&rows.at(K.tight[i]).exact;
        r[7]=&rows.at(k).exact;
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
} // namespace proof
