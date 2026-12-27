#pragma once
// Polynomial cofactors using Kronecker substitution.
#include <gmpxx.h>
namespace exact {
constexpr unsigned shift=320;
using Z=mpz_class;
using Pair=array<Z,2>;
const Z B=Z(1)<<shift;
inline Z take(Z&v){
    if(v==0)return 0;
    Z d;
    mpz_fdiv_r_2exp(d.get_mpz_t(),v.get_mpz_t(),shift);
    if(mpz_tstbit(d.get_mpz_t(),shift-1))d-=B;
    v-=d;v>>=shift;
    return d;
}
struct Packed{
    Z a,b;
    void assign(const Poly&p){
        a=0;b=0;
        for(int j=ND;j>=0;j--){
            a<<=shift;b<<=shift;
            a+=static_cast<long>(p[j].a);b+=static_cast<long>(p[j].b);
        }
    }
    bool zero()const{return !a&&!b;}
    void accum(const Packed&x,const Packed&y,bool negate){
        if(y.zero()||x.zero())return;
        auto op=negate?mpz_submul:mpz_addmul;
        if(x.a!=0&&y.a!=0)op(a.get_mpz_t(),x.a.get_mpz_t(),y.a.get_mpz_t());
        if(x.b==0&&y.b==0)return;
        op(a.get_mpz_t(),x.b.get_mpz_t(),y.b.get_mpz_t());
        op(b.get_mpz_t(),x.a.get_mpz_t(),y.b.get_mpz_t());
        op(b.get_mpz_t(),x.b.get_mpz_t(),y.a.get_mpz_t());
        op(b.get_mpz_t(),x.b.get_mpz_t(),y.b.get_mpz_t());
    }
    vector<Pair> decode()const{
        vector<Pair>v;
        Z x=a,y=b;
        while(x!=0||y!=0)v.push_back({take(x),take(y)});
        assert(v.size()<=8*ND+1);
        return v;
    }
};
using PackedRow=array<Packed,8>;
inline PackedRow pack(Row*r,const Poly&slack){
    auto a=r->a.a;
    array<Poly,8>M;
    copy(a.begin(),a.end(),M.begin());
    for(int k=0;k<=ND;k++)M[7][k]=slack[k]*r->slack;
    // Divide out common powers of (1+n*t^2).
    int d=ND;
    while(d>=2){
        auto V=M;
        bool fail=false;
        for(auto&v:V){
            for(int j=2;j<=d;j++)v[j]=v[j]-v[j-2]*n;
            if(!v[d].zero()||!v[d-1].zero()){fail=true;break;}
        }
        if(fail)break;
        M=V;d-=2;
    }
    I g=0;
    for(auto&v:M)for(auto x:v)g=gcd(g,gcd(x.a,x.b));
    if(!g)g=1;
    PackedRow ret;
    for(int j=0;j<=D;j++){
        I mag=0;
        for(auto&x:M[j]){
            x.a/=g;x.b/=g;
            mag+=abs(x.a)+abs(x.b);
        }
        assert(mag<(I(1)<<35));
        ret[j].assign(M[j]);
    }
    return ret;
}
inline int sign(const Pair&p,bool cap){
    if(cap){
        int a=sgn(p[0]),b=sgn(p[1]);
        if(!b)return a;
        if(a*b>=0)return b;
        return p[0]*p[0]>2*p[1]*p[1]?a:b;
    }
    if(!p[1])return sgn(p[0]);
    Z w=(p[0]<<1)+p[1];
    int b=sgn(p[1]),a=sgn(w);
    if(a*b>=0)return b;
    return w*w>5*p[1]*p[1]?a:b;
}
// A sign on the whole closed arc, with the possible exception of t=0.
// Zero constant/leading Bernstein coefficients require a separate test
// when strict positivity at the corresponding endpoint is needed.
inline int orientation(const Packed&p,Arc u,bool strict){
    if(p.zero())return strict?0:2;
    vector<Pair>w=p.decode();
    bool cap=u.cap();
    if(cap)for(auto&z:w)assert(!z[1]);
    auto d=int(w.size())-1;
    Pair v[8*ND+1];
    v[0]=w[d];
    long a=long(u.num),b=a+1;
    for(int k=1;k<=d;k++){
        for(int j=k;j>=0;j--){
            for(int i=0;i<2;i++){
                auto&x=v[j][i];
                x*=a;
                if(j){
                    if(!cap)x+=v[j-1][i]*b;
                    else if(!i)x+=(2*v[j-1][1]-v[j-1][0])*long(u.denom());
                    else x+=(v[j-1][0]-v[j-1][1])*long(u.denom());
                }
            }
        }
        for(int i=0;i<2;i++)if(w[d-k][i]!=0){
            Z coef=w[d-k][i]<<(u.depth*k);
            for(int j=0;j<=k;j++){
                v[j][i]+=coef;
                if(j!=k){
                    coef*=k-j;
                    mpz_divexact_ui(coef.get_mpz_t(),coef.get_mpz_t(),j+1);
                }
            }
        }
    }
    int s=0;
    for(int i=0;i<=d;i++){
        int z=sign(v[i],cap);
        if(z*s<0)return 0;
        if(!z&&strict&&((!i&&a)||(i==d&&b&&!cap)))return 0;
        if(z)s=z;
    }
    assert(s);
    return s;
}
struct Library{
    map<int,PackedRow> data;
    PackedRow&get(Row*r,const Poly&v){
        auto [it,ok]=data.try_emplace(r->id);
        if(ok)it->second=pack(r,v);
        return it->second;
    }
    bool check(const array<Row*,8>&R,const Poly&slack,Arc u){
        array<PackedRow*,8>M;
        for(int i=0;i<8;i++)M[i]=&get(R[i],slack);
        Packed t[256];
        t[0].a=1;
        for(unsigned mask=0;mask<255;mask++){
            if(t[mask].zero())continue;
            int col=__builtin_popcount(mask)+1;
            if(col==8)continue;
            unsigned r=255^mask;
            while(r){
                unsigned i=__builtin_ctz(r);r&=r-1;
                t[mask|(1<<i)].accum(t[mask],(*M[i])[col],__builtin_parity(mask>>(i+1)));
            }
        }
        // Eighth weight must be strictly positive on the tested arc.
        int s=orientation(t[127],u,true);
        if(!s)return false;
        Packed b;
        for(int i=0;i<8;i++){
            auto&w=t[255^(1<<i)];
            if(w.zero())continue;
            int z=i==7?s:orientation(w,u,false);
            if(z!=(i%2?s:-s))return false;
            b.accum(w,(*M[i])[0],i%2==0);
        }
        if(b.zero())return R[7]->slack==1;
        int z=orientation(b,u,R[7]->slack!=1);
        return z==-s;
    }
};
}
