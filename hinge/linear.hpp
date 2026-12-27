// A checked infeasibility test in seven variables 0 <= x_i <= 2.
// Floating point suggests multipliers. Only integer arithmetic can reject.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error This program requires assertions.
#endif
using namespace std;
using Z=int64_t;
using Wide=__int128_t;
using A=array<Z,8>;
using P=array<A,4>;
using V=array<int,4>;
using Row=array<double,9>;
constexpr Z scale=Z(1)<<42;
constexpr Z maxcomp=65536*scale;
constexpr V all={0,1,2,3};
A cn(Z c){A x{};x[0]=c;return x;}
A var(int j){assert(j>=1 && j<=7);A x{};x[j]=scale;return x;}
const A one=cn(scale);
A operator+(A x,const A&y){for(int j=0;j<8;j++)x[j]+=y[j];return x;}
A operator-(A x,const A&y){for(int j=0;j<8;j++)x[j]-=y[j];return x;}
A operator-(A x){for(Z&z:x)z=-z;return x;}
A operator*(Z n,A x){for(Z&z:x)z*=n;return x;}
P operator+(P x,const P&y){for(int j:all)x[j]=x[j]+y[j];return x;}
P operator-(P x,const P&y){for(int j:all)x[j]=x[j]-y[j];return x;}
P position(int j,A q=one){P x{};x[j]=q;return x;}
P act(P x,V p){P y;for(int j:all)y[p[j]]=x[j];return y;}
V cyclic(int r){V p;for(int k:all)p[k]=(k+r)%4;return p;}
V reversal(int flip){return flip?V{1,0,3,2}:V{1,0,2,3};}

struct Basis{
    Row t[9]{};
    int idx[9]={0,1,2,3,4,5,6,7,8};
    Basis(){
        for(int i=0;i<8;i++)t[i][i]=1;
        t[0][8]=1;t[8][8]=-1;
    }
};
double value(const A& a,const Basis& b){
    double x=0;for(int k=0;k<8;k++)x+=double(a[k])*b.t[0][k];
    return x/scale;
}
struct LP{
    static constexpr int maxrows=2048;
    int n=0;
    A m[maxrows];
    Row r[maxrows];
    static inline Z proofs=0,iterations=0;
    void add(const A& u,bool hard=false){
        assert(n<maxrows);
        m[n]=u;
        for(int k=0;k<8;k++){
           assert(u[k]<=maxcomp&&u[k]>=-maxcomp);
           r[n][k]=double(u[k])/scale;
        }
        r[n][8]=hard?0.:-1.;
        ++n;
    }
    void reset(){
        n=0;
        add(A{},true);
        for(int i=1;i<=7;i++)add(var(i),true);
        add(one);
    }
    bool cert(const Basis&b)const{
        Wide out[8]{};
        double largest=1;
        for(int i=1;i<=8;i++){
            double u=-b.t[i][8];
            if(!isfinite(u))return false;
            largest=max(largest,u);
        }
        for(int i=1;i<=8;i++){
            double u=-b.t[i][8];
            Z weight=Z((max(0.,u)/largest)*(maxcomp/2)+.5);
            assert(weight>=0&&weight<=maxcomp);
            assert(b.idx[i]>=0&&b.idx[i]<n);
            for(int k=0;k<8;k++)out[k]+=Wide(m[b.idx[i]][k])*weight;
        }
        Wide total=out[0];
        for(int k=1;k<=7;k++)total+=2*max(Wide(0),out[k]);
        if(total<0){++proofs;return true;}
        return false;
    }
    static double dot(const Row&u,const Row&v){
        double z=0;for(int i=0;i<9;i++)z+=u[i]*v[i];return z;
    }
    bool pivot(Basis &b,int from,double threshold)const{
        for(int it=0;it<100;it++){
            if(b.t[0][8]<-1e-11&&cert(b))return false;
            int k=it?1:from;
            while(k<n && dot(r[k],b.t[0])>=-1.e-12)k++;
            if(k==n)return true;
            int j=0;
            double best=0,d0=0;
            for(int i=1;i<=8;i++){
                double v=dot(r[k],b.t[i]);
                if(v<=threshold)continue;
                double score=-b.t[i][8]/v;
                if(!j||score<best-1e-13||(abs(score-best)<1e-13&&v>d0))
                    j=i,best=score,d0=v;
            }
            if(!j)return true;
            double d=1./dot(r[k],b.t[j]);
            b.idx[j]=k;
            for(auto&x:b.t[j])x*=d;
            for(int i=0;i<=8;i++)if(i!=j){
                double coeff=dot(r[k],b.t[i]);
                for(int u=0;u<9;u++)b.t[i][u]-=coeff*b.t[j][u];
            }
            ++iterations;
        }
        return true;
    }
    static bool usable(const Basis& b){
        if(!(b.t[0][8]>=-1.e-9))return false;
        for(int j=1;j<=7;j++)if(!(abs(b.t[0][j]-1)<=1.00000001))return false;
        return true;
    }
    bool possible(Basis &b,int from=1)const{
        if(!pivot(b,from,1.e-10))return false;
        if(usable(b))return true;
        b=Basis{};
        if(!pivot(b,1,1.e-8))return false;
        if(usable(b))return true;
        b=Basis{};
        if(!pivot(b,1,1.e-6))return false;
        if(!usable(b))b=Basis{};
        return true;
    }
};
