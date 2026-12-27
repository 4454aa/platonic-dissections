#pragma once
#include "poly.hpp"
struct Interval{I lo=0,hi=0;};
inline I floor_div(Big x,I d){
    assert(d>0);return I(x/d)-(x%d<0);
}
struct Arc{
    int depth;
    I num;
    I denom()const{return I(1)<<depth;}
    bool below(I x)const{
        Big a=Big(x)+denom();
        return a*a<Big(2)*denom()*denom();
    }
    bool empty()const{return n==1&&!below(num);}
    bool cap()const{return n==1&&!below(num+1);}
    double point(double frac=.5)const{
        return cap()?(1-frac)*(double(num)/denom())+frac*(sqrt(2.)-1):(num+frac)/double(denom());
    }
    Arc half(int j)const{return {depth+1,2*num+j};}
};
constexpr I fixed1=I(1)<<50;
constexpr I floorphi=1821744317201705LL;
struct Transform{
    Arc arc;
    Interval power[ND+1][ND+1],gold[ND+1][ND+1];
    explicit Transform(Arc x):arc(x){
        I d=x.denom();assert(x.depth<=40&&-d<=x.num&&x.num<d);
        // Degree ND Bernstein coefficient j of t^k = mean product of k
        // distinct entries among ND-j copies of l and j copies of r.
        for(int j=0;j<=ND;j++){
            auto p=power[j];
            p[0]={fixed1,fixed1};
            for(int m=1;m<=ND;m++){
                I z=x.num+(m<=j);
                for(int k=m;k>0;k--){
                    Big a=Big(p[k-1].lo)*z*k,b=Big(p[k-1].hi)*z*k;
                    Big l=Big(p[k].lo)*(m-k)*d+min(a,b);
                    Big u=Big(p[k].hi)*(m-k)*d+max(a,b);
                    p[k]={floor_div(l,m*d),-floor_div(-u,m*d)};
                }
            }
            for(int k=0;k<=ND;k++){
                auto y=p[k];
                gold[j][k]={floor_div(Big(y.lo)*(floorphi+(y.lo<0)),fixed1),
                            -floor_div(-Big(y.hi)*(floorphi+(y.hi>0)),fixed1)};
            }
        }
    }
    Big upper(const Poly&p,int j)const{
        Big x=0;
        for(int i=0;i<=ND;i++){
            auto z=p[i];auto a=power[j][i],b=gold[j][i];
            x+=Big(z.a)*(z.a>0?a.hi:a.lo);
            x+=Big(z.b)*(z.b>0?b.hi:b.lo);
        }
        return x;
    }
    bool nonnegative(const Poly&p)const{
        Poly q{};
        for(int k=0;k<=ND;k++)q[k]=p[k]*(-1);
        for(int j=0;j<=ND;j++)if(upper(q,j)>0)return false;
        return true;
    }
    bool positive(const Poly&p)const{
        Poly q{};
        for(int k=0;k<=ND;k++)q[k]=p[k]*(-1);
        for(int j=0;j<=ND;j++)if(upper(q,j)>=0)return false;
        return true;
    }
    bool negative(const Form&v)const{
        for(int j=0;j<=ND;j++){
            Big x=upper(v.a[0],j);
            if(x>=0)return false;
            for(int k:{1,4}){
                Big a=0;
                for(int i=k;i<k+3;i++)a=max(a,upper(v.a[i],j));
                x+=a;
            }
            if(x>=0)return false;
        }
        return true;
    }
};
inline const Transform& transform(Arc a){
    static map<pair<int,I>,Transform> table;
    return table.try_emplace({a.depth,a.num},a).first->second;
}
inline int max_input;
inline long long counter[64]{};
struct Basis{
    array<Vec,8> x{};
    array<int,8> tight{};
    Basis(){
        for(int i=0;i<=D;i++)x[i]=unit(i),tight[i]=i;
        x[0][D]=1;x[D][D]=-1;
    }
};
struct Incomplete{int reason;};
#include "exact.hpp"
struct LP{
    exact::Library& library;
    Database&db;
    Bundle rows;
    const Transform&tr;
    explicit LP(Database&d,const Transform&t,exact::Library&l):library(l),db(d),tr(t){
        for(int i=0;i<=D;i++)rows.push_back(&db.rows[i]);
    }
    int size()const{return int(rows.size());}
    void push(const Bundle&a){rows.insert(rows.end(),a.begin(),a.end());}
    void pop(int n){rows.resize(n);}
    bool negative(const array<Row*,8>&R,const Vec&w)const{
        double m=*max_element(w.begin(),w.end());
        assert(isfinite(m)&&m>0);
        Form v;v.pow=3;
        for(int i=0;i<8;i++){
            const auto &row=R[i]->a;
            I y=llround(max(w[i]/m,0.)*(1U<<24));
            if(!y)continue;
            assert(y>=0&&y<=(1<<24));
            for(int j=0;j<D;j++)for(int k=0;k<=ND;k++){
                auto x=row.a[j][k];
                assert(max(abs(x.a),abs(x.b))<(I(1)<<34));
                v.a[j][k]=v.a[j][k]+x*y;
            }
        }
        return tr.negative(v);
    }
#include "robust.inc"
    bool close(Basis&K,int k,bool verify){
        if(!verify)return false;
        array<Row*,8> R;
        Vec w{};
        for(int j=1;j<=D;j++){
            R[j-1]=rows[K.tight[j]];
            w[j-1]=-dot(K.x[j],db.value(rows[k]));
        }
        R[7]=rows[k];w[7]=1;
        if(negative(R,w)){counter[0]++;return false;}
        if(robust(0)){counter[3]++;return false;}
        counter[1]++;
        if(library.check(R,db.a0.a[0],tr.arc)){counter[2]++;return false;}
        throw Incomplete{1};
    }
    bool check(Basis&K,int start=1,bool verify=false){
        bool first=true;
        for(int iter=0;iter<300;iter++){
            if(K.x[0][D]<eps)return close(K,0,verify);
            int j=first?start:1;
            first=false;
            for(;j<size();j++)if(dot(db.value(rows[j]),K.x[0])<-eps)break;
            if(j==size())return true;
            Vec r=db.value(rows[j]);
            double best=0;int b=0;
            for(int i=1;i<=D;i++){
                double c=dot(K.x[i],r);
                if(c<=eps)continue;
                double v=-K.x[i][D]/c;
                if(!b||v<best-eps||(abs(v-best)<=eps&&K.tight[i]<K.tight[b]))b=i,best=v;
            }
            if(!b)return close(K,j,verify);
            K.tight[b]=j;
            K.x[b]=(1./dot(K.x[b],r))*K.x[b];
            for(int i=0;i<=D;i++)if(i!=b)
                K.x[i]=K.x[i]-dot(K.x[i],r)*K.x[b];
        }
        throw Incomplete{2};
    }
};
