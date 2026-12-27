#pragma once
#include "arc_sign.hpp"
#ifndef T7D
#define T7D 11
#endif
constexpr int D=T7D;
using Form=array<Poly,D+1>;
using Vec=array<double,D+1>;
using Coeff=array<W,(D+1)*degree+1>;
using Kvec=array<K,D+1>;
struct Record{
    long long certificates=0,fail=0,tries=0,tests=0,nodes=0,arcs=0,leaves=0;
    int depth=0;
    long long dimensions[D+1]={};
} rec;
int bitfirst[1<<(D+1)],bitsize[1<<(D+1)];
void init_lp(){
    init_binom();
    for(int m=1;m<1<<(D+1);m++){
        bitfirst[m]=(m&1)?0:1+bitfirst[m>>1];bitsize[m]=bitsize[m>>1]+(m&1);
    }
}
Form operator+(Form a,const Form&b){for(int i=0;i<=D;i++)a[i]=a[i]+b[i];return a;}
Form operator-(Form a,const Form&b){for(int i=0;i<=D;i++)a[i]=a[i]-b[i];return a;}
Form operator*(K t,Form a){for(auto&x:a)x=x*t;return a;}
Form operator*(const Poly&t,Kvec a){Form r;for(int i=0;i<=D;i++)r[i]=t*a[i];return r;}
Kvec unit(int i){Kvec a{};a[i]=1;return a;}
Kvec operator+(Kvec a,const Kvec&b){for(int i=0;i<=D;i++)a[i]=a[i]+b[i];return a;}
Kvec operator-(Kvec a,const Kvec&b){for(int i=0;i<=D;i++)a[i]=a[i]-b[i];return a;}
Kvec operator*(K t,Kvec a){for(auto&x:a)x=x*t;return a;}
struct Rule{
    Form a;
    Vec z{};
    Rule(Form x,bool strict,double ref):a(x){
        I g=0;
        for(auto&v:a)for(auto y:v.v)g=gcd(g,gcd(y.a,y.b));
        if(g>1)for(auto&v:a)v=v/g;
        if(strict){ensure(a[D].zero());a[D].v[0]=-1;}
        double magnitude=1;
        for(int i=0;i<=D;i++){
            ensure(a[i].norm()<(1<<22),"input coefficient bound");
            z[i]=a[i].value(ref);magnitude=max(magnitude,abs(z[i]));
        }
        for(double&v:z)v/=magnitude;
    }
};
Vec direction(int i){Vec a{};a[i]=1;return a;}
Vec operator-(Vec x,const Vec&y){for(int i=0;i<=D;i++)x[i]-=y[i];return x;}
Vec operator*(double a,Vec x){for(double&v:x)v*=a;return x;}
double dot(const Vec&x,const Vec&y){double z=0;for(int i=0;i<=D;i++)z+=x[i]*y[i];return z;}
struct Basis{
    array<Vec,D+1>x;
    array<int,D+1>tight;
    Basis(){for(int i=0;i<=D;i++)x[i]=direction(i),tight[i]=i;
        x[0][D]=1;x[D][D]=-1;}
};
void accum(Coeff&r,const Coeff&v,int d,const Poly&p,int sign){
    for(int i=0;i<=degree;i++)if(!p.v[i].zero()){
        K z=sign>0?p.v[i]:-p.v[i];
        for(int j=0;j<=d;j++)if(!v[j].zero())r[i+j].product(v[j],z);
    }
}
struct Cofactors{
    static constexpr int capacity=1<<(D+1);
    int valid[capacity]={},serial=0;
    vector<Coeff> values;
    const Rule *r[D+1];
    int cols[D];
    // Determinant of the selected rows and the first |mask| chosen columns.
    const Coeff& minor(int mask){
        if(valid[mask]==serial)return values[mask];
        valid[mask]=serial;
        int k=bitsize[mask];auto&out=values[mask];
        for(int j=0;j<=k*degree;j++)out[j].set(0);
        if(!mask){out[0].set(1);return out;}
        for(int x=mask;x;x&=x-1){
            int i=bitfirst[x];const Poly&p=r[i]->a[cols[k-1]];
            if(!p.zero())accum(out,minor(mask^(1<<i)),(k-1)*degree,p,(bitsize[x]&1)?1:-1);
        }
        return out;
    }
    // The alternating omitted-row minors cancel all chosen variable columns.
    // Remaining coefficients must be nonpositive throughout the full arc.
    bool check(int m,const Arc&arc,bool strict){
        rec.tries++;rec.dimensions[m]++;
        const int all=(1<<(m+1))-1;
        if(values.size()<unsigned(all))values.resize(all);
        if(++serial==numeric_limits<int>::max())fill_n(valid,capacity,0),serial=1;
        const Coeff* v[D+1];
        int s=0;
        for(int i=m;i>=0;i--){
            v[i]=&minor(all^(1<<i));
            int t=arc.sign(v[i]->data(),m*degree,i==m);
            if(t==0)return false;
            if(i==m)s=t;
            if(t!=2&&t!=s*((m-i)%2?-1:1))return false;
        }
        for(int col=0;col<=D;col++){
            if(find(cols,cols+m,col)!=cols+m)continue;
            Coeff w{};
            for(int i=0;i<=m;i++)accum(w,*v[i],m*degree,r[i]->a[col],s*((m-i)%2?-1:1));
            int t=arc.sign(w.data(),(m+1)*degree,col==0&&!strict);
            if(t!=2&&t!=-1)return false;
        }
        return true;
    }
} cof;
struct LP{
    Arc arc;
    double ref,eps;
    vector<Rule> initial;
    vector<const Rule*> rows;
    LP(Arc a,double rel=.5,double eps=1.e-9):arc(a),ref(arc.point(rel)),eps(eps){
        nonneg(unit(D));
        for(int i=1;i<D;i++)nonneg(unit(i));
        nonneg(unit(0)-unit(D));
    }
    void nonneg(const Kvec&x,bool strict=false){put(Poly(K(1))*x,strict);}
    void put(const Form&x,bool strict=false){initial.emplace_back(x,strict,ref);}
    void begin(){rows.clear();for(auto&v:initial)rows.push_back(&v);}
    int size()const{return int(rows.size());}
    void pop(int n){rows.resize(n);}
    void push(const vector<Rule>&v){for(const auto&r:v)rows.push_back(&r);}
    bool certificate(const Basis&B,int k,bool full){
        int m=0;
        for(int j=1;j<=D;j++){
            if(!full&&abs(dot(B.x[j],rows[k]->z))<eps)continue;
            cof.r[m++]=rows.at(B.tight[j]);
        }
        cof.r[m]=rows.at(k);
        if(m==D){for(int i=0;i<D;i++)cof.cols[i]=i+1;}
        else{
            Vec v[D];for(int i=0;i<m;i++)v[i]=cof.r[i]->z;
            int a=0;for(int j=1;j<=D&&a<m;j++){
                int b=a;for(int i=a+1;i<m;i++)if(abs(v[i][j])>abs(v[b][j]))b=i;
                if(abs(v[b][j])<eps)continue;
                swap(v[a],v[b]);
                for(int i=a+1;i<m;i++)v[i]=v[i]-(v[i][j]/v[a][j])*v[a];
                cof.cols[a++]=j;
            }
            if(a<m)return false;
        }
#if T7D == 13
        // Expanding a sparse column first visits fewer minor subproblems.
        int count[D+1]={};
        for(int i=0;i<=m;i++)for(int j=0;j<m;j++)
            count[cof.cols[j]]+=!cof.r[i]->a[cof.cols[j]].zero();
        stable_sort(cof.cols,cof.cols+m,[&](int a,int b){return count[a]>count[b];});
#endif
        return cof.check(m,arc,k==0);
    }
    enum Result{closed,possible,unresolved};
    Result close(const Basis&B,int k,bool check){
        if(!check)return closed;
        if(certificate(B,k,false)||certificate(B,k,true)){
            rec.certificates++;return closed;
        }
        rec.fail++;return unresolved;
    }
    // Floating point guides pivots only. A proof call sets check=true.
    Result solve(Basis&B,int start=1,bool check=false){
        for(int iter=0;iter<500;iter++){
            if(B.x[0][D]<eps)return close(B,0,check);
            int k=iter?1:start;
            while(k<size()&&dot(rows[k]->z,B.x[0])>=-eps)k++;
            if(k==size())return possible;
            double best=0;int b=0;
            for(int j=1;j<=D;j++){
                double c=dot(rows[k]->z,B.x[j]);if(c<=eps)continue;
                double t=-B.x[j][D]/c;
                if(!b||t<best-eps||(abs(t-best)<=eps&&B.tight[j]<B.tight[b]))b=j,best=t;
            }
            if(!b)return close(B,k,check);
            B.tight[b]=k;
            B.x[b]=(1./dot(B.x[b],rows[k]->z))*B.x[b];
            for(int j=0;j<=D;j++)if(j!=b)B.x[j]=B.x[j]-dot(B.x[j],rows[k]->z)*B.x[b];
        }
        return check?unresolved:closed;
    }
};
