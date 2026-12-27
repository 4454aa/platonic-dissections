#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using I=int64_t;
inline void ensure(bool x,const char*msg="verification failed"){
    if(!x)throw runtime_error(msg);
}
bool sqrt2_mode=false;
struct K{
    I a,b;
    K(I a=0,I b=0):a(a),b(b){}
    bool zero()const{return !a&&!b;}
    K operator-()const{return {-a,-b};}
    K operator+(K z)const{return {a+z.a,b+z.b};}
    K operator-(K z)const{return {a-z.a,b-z.b};}
    K operator*(K z)const{
        if(sqrt2_mode)return {a*z.a+2*b*z.b,a*z.b+b*z.a};
        return {a*z.a+b*z.b,a*z.b+b*z.a+b*z.b};
    }
    K operator/(I d)const{ensure(d>0&&a%d==0&&b%d==0,"inexact");return {a/d,b/d};}
    bool operator==(K z)const{return a==z.a&&b==z.b;}
    double value()const{return double(a)+double(b)*(sqrt2_mode?sqrt(2.):.5*(1+sqrt(5.)));}
};
constexpr int degree=4;
struct Poly{
    K v[degree+1];
    Poly(K x={}):v{}{v[0]=x;}
    bool zero()const{for(K z:v)if(!z.zero())return false;return true;}
    Poly operator-()const{Poly p;for(int t=0;t<=degree;t++)p.v[t]=-v[t];return p;}
    Poly operator+(const Poly&y)const{Poly p;for(int t=0;t<=degree;t++)p.v[t]=v[t]+y.v[t];return p;}
    Poly operator-(const Poly&y)const{Poly p;for(int t=0;t<=degree;t++)p.v[t]=v[t]-y.v[t];return p;}
    Poly operator*(K a)const{Poly p;for(int t=0;t<=degree;t++)p.v[t]=v[t]*a;return p;}
    Poly operator*(const Poly&y)const{
        Poly p;
        for(int i=0;i<=degree;i++)for(int j=0;j<=degree;j++)if(!v[i].zero()&&!y.v[j].zero()){
            ensure(i+j<=degree,"degree");p.v[i+j]=p.v[i+j]+v[i]*y.v[j];
        }
        return p;
    }
    Poly operator/(I a)const{Poly p;for(int t=0;t<=degree;t++)p.v[t]=v[t]/a;return p;}
    double value(double x)const{double y=0;for(int j=degree;j>=0;j--)y=y*x+v[j].value();return y;}
    I norm()const{I y=0;for(K z:v)y+=abs(z.a)+abs(z.b);return y;}
};
using Perm=array<int,5>;
using Mat3=array<array<K,3>,3>;
using PMat=array<array<Poly,4>,4>;
using SVec=array<int,3>;
constexpr int V[4][3]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
constexpr int id[3][3]={{1,0,0},{0,1,0},{0,0,1}};
constexpr int cap=60;
constexpr int prime=30011;
int invmod[prime];

Perm compose(Perm a,Perm b){for(int&x:b)x=a[x];return b;}
Mat3 mul(const Mat3&a,const Mat3&b,int den=1){
    Mat3 c{};
    for(int i=0;i<3;i++)for(int j=0;j<3;j++){
        for(int k=0;k<3;k++)c[i][j]=c[i][j]+a[i][k]*b[k][j];
        c[i][j]=c[i][j]/den;
    }
    return c;
}
Mat3 transpose(Mat3 a){
    for(int i=0;i<3;i++)for(int j=0;j<i;j++)swap(a[i][j],a[j][i]);return a;
}
struct Group{
    int n,mode,order,h[3],len;
    vector<Perm> gs;
    Mat3 M[cap]; // twice canonical rotation
    int mm[cap][cap],iv[cap],rep[cap],elim[cap],rows;
    PMat rot[cap];
    Poly vt[4][3],den;
    bool isA4[cap];
    int lookup(Perm p)const{
        int i=lower_bound(gs.begin(),gs.end(),p)-gs.begin();
        ensure(i<n&&gs[i]==p,"group member");return i;
    }
    void init(int size,int type){
        n=size;mode=type;order=mode==2?3:2;len=mode==2?3:1;
        sqrt2_mode=mode==1;
        ensure(n==24||n==60);
        ensure(!sqrt2_mode||n==24);
        invmod[1]=1;
        for(int i=2;i<prime;i++){
            invmod[i]=prime-((prime/i)*invmod[prime%i])%prime;
            ensure(i*invmod[i]%prime==1);
        }
        gs.clear();Perm p={0,1,2,3,4};
        do{
            int a=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)a+=p[i]>p[j];
            if(n==24?p[4]!=4:a%2!=0)continue;
            int j=gs.size();gs.push_back(p);
            isA4[j]=p[4]==4&&a%2==0;
            if(n!=24)continue;
            Mat3 b{};
            for(int i=0;i<3;i++)for(int k=0;k<3;k++){
                int sum=0;
                for(int l=0;l<4;l++)sum+=V[p[l]][i]*V[l][k];
                ensure(sum%4==0);b[i][k]=(a%2?-1:1)*sum/2;
            }
            if(mode==1){
                const Mat3 frame={{{0,1,1},{K(0,1),0,0},{0,1,-1}}};
                b=mul(mul(frame,b),transpose(frame),2);
            }
            M[j]=b;
        }while(next_permutation(p.begin(),p.end()));
        ensure(int(gs.size())==n);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int k=lookup(compose(gs[i],gs[j]));mm[i][j]=k;if(!k)iv[i]=j;
        }
        if(n==60){
            int v[3]={lookup({0,2,3,1,4}),lookup({1,0,3,2,4}),lookup({0,4,3,2,1})};
            Mat3 a[3]={{{{0,0,2},{2,0,0},{0,2,0}}},
                       {{{2,0,0},{0,-2,0},{0,0,-2}}},
                       {{{-1,K(0,1),K(1,-1)},{K(0,1),K(-1,1),-1},{K(1,-1),-1,K(0,-1)}}}};
            vector<int>todo={0};bool seen[cap]={true};
            M[0]={};for(int i=0;i<3;i++)M[0][i][i]=2;
            for(unsigned int i=0;i<todo.size();i++)for(int k=0;k<3;k++){
                int x=mm[v[k]][todo[i]];
                if(!seen[x])seen[x]=true,todo.push_back(x),M[x]=mul(a[k],M[todo[i]],2);
            }
            ensure(int(todo.size())==n);
        }
        for(int i=0;i<n;i++){
            ensure(transpose(M[i])==M[iv[i]],"orthogonal");
            auto&x=M[i];
            K det;
            for(int j=0;j<3;j++){
                int a=(j+1)%3,b=(j+2)%3;
                det=det+x[0][j]*(x[1][a]*x[2][b]-x[2][a]*x[1][b]);
            }
            ensure(det==8,"orientation");
            for(int j=0;j<n;j++){
                ensure(mul(M[i],M[j],2)==M[mm[i][j]],"group law");
                if(i!=j)ensure(!(M[i]==M[j]));
            }
        }
        h[0]=0;h[1]=lookup(mode==2?Perm{1,2,0,3,4}:mode==1?Perm{1,0,2,3,4}:Perm{1,0,3,2,4});
        h[2]=mm[h[1]][h[1]];
        rows=0;
        for(int i=0;i<n;i++){
            rep[i]=i;for(int j=1;j<order;j++)rep[i]=min(rep[i],mm[h[j]][i]);
            if(rep[i]!=i)elim[rows++]=i;
        }
        ensure(rows==n-n/order);
        // U is the numerator of the rotation about the chosen axis.
        int u[3]={mode==2?-1:1,mode==2?-1:0,mode==2?1:0};
        int S[3][3]={{0,-u[2],u[1]},{u[2],0,-u[0]},{-u[1],u[0],0}};
        Poly U[3][3];
        for(int i=0;i<3;i++)for(int j=0;j<3;j++){
            auto&x=U[i][j];x.v[0]=id[i][j];x.v[1]=2*S[i][j];x.v[2]=2*u[i]*u[j]-len*id[i][j];
        }
        for(int k=0;k<4;k++)for(int i=0;i<3;i++){
            vt[k][i]=Poly();
            for(int j=0;j<3;j++)vt[k][i]=vt[k][i]+U[j][i]*K(V[k][j]);
        }
        den=Poly();den.v[0]=8;den.v[2]=16*len;den.v[4]=8*len*len;
        // rot[k] acts on differences of barycentric coordinates, scaled by den.
        for(int k=0;k<n;k++)for(int i=0;i<4;i++)for(int j=0;j<4;j++){
            auto&r=rot[k][i][j];r=Poly();
            for(int x=0;x<3;x++)for(int y=0;y<3;y++)r=r+(vt[i][x]*vt[j][y])*M[k][x][y];
            ensure(r.norm()<5000);
        }
        Perm iso=mode==2?Perm{1,2,0,3,4}:Perm{1,0,3,2,4};
        for(int i=0;i<4;i++)for(int j=0;j<4;j++){
            ensure((rot[h[1]][i][j]-den*K(i==iso[j]?3:-1)/4).zero(),"wrong h");
        }
    }
    template<class A>int subgroup(const A&y)const{
        int todo[cap]={},count=1;bool seen[cap]={true};
        for(int i=0;i<count;i++)for(int x:y){int z=mm[x][todo[i]];if(!seen[z])seen[z]=true,todo[count++]=z;}
        return count;
    }
    // Upper bound on the dimension of the left kernel orthogonal to K cosets.
    template<class A>int defect(const A& y)const{
        int a[cap][cap]={};
        for(int i=0;i<rows;i++){
            int g=elim[i];
            for(int p:y)a[i][mm[iv[p]][g]]++,a[i][mm[iv[p]][rep[g]]]--;
            for(int j=0;j<n;j++)if(a[i][j]<0)a[i][j]+=prime;
        }
        int r=0;
        for(int j=0;j<n&&r<rows;j++){
            int i=r;while(i<rows&&!a[i][j])i++;
            if(i==rows)continue;
            swap(a[i],a[r]);
            int z=invmod[a[r][j]];
            for(int k=j;k<n;k++)a[r][k]=z*a[r][k]%prime;
            for(int i=r+1;i<rows;i++)if(a[i][j]){
                int t=prime-a[i][j];
                for(int k=j;k<n;k++)a[i][k]=(a[i][k]+t*a[r][k])%prime;
            }
            r++;
        }
        return rows-r;
    }
    bool inside(int g)const{return g==h[0]||g==h[1]||(order==3&&g==h[2]);}
};
