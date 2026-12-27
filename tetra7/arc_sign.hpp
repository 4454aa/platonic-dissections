#pragma once
#include "arc_group.hpp"
// Signed integers in base 2^30. All operations check available space.
template<int L> struct Wide{
    static constexpr int bits=30;
    static constexpr uint32_t mask=(uint32_t(1)<<bits)-1;
    int n=0;
    uint32_t a[L];
    Wide()=default;
    Wide(const Wide&x):n(x.n){for(int i=0;i<abs(n);i++)a[i]=x.a[i];}
    Wide& operator=(const Wide&x){n=x.n;for(int i=0;i<abs(n);i++)a[i]=x.a[i];return *this;}
    Wide(I x){set(x);}
    template<int M> explicit Wide(const Wide<M>&x):n(x.n){
        ensure(abs(n)<=L,"copy overflow");
        for(int i=0;i<abs(n);i++)a[i]=x.a[i];
    }
    void set(I x){
        n=0;
        ensure(x!=numeric_limits<I>::min(),"min");
        I y=abs(x);while(y){ensure(n<L);a[n++]=uint32_t(y)&mask;y>>=bits;}
        if(x<0)n=-n;
    }
    int sign()const{return (n>0)-(n<0);}
    void neg(){n=-n;}
    void trim(int k,int s){while(k&&!a[k-1])k--;n=k*s;}
    void add(const Wide&t){
        if(!t.n)return;
        int u=abs(n),v=abs(t.n),w=max(u,v);
        if(sign()*t.sign()>=0){
            uint32_t c=0;
            for(int i=0;i<w;i++){
                c+=(i<u?a[i]:0)+(i<v?t.a[i]:0);a[i]=c&mask;c>>=bits;
            }
            if(c){ensure(w<L,"add overflow");a[w++]=c;}
            n=w*t.sign();
        }else{
            int cmp=u-v;
            if(!cmp)for(int i=u-1;i>=0;i--)if(a[i]!=t.a[i]){
                cmp=int(a[i])-int(t.a[i]);break;
            }
            if(!cmp){n=0;return;}
            int s=cmp<0?t.sign():sign();
            int c=0;
            for(int i=0;i<w;i++){
                int value=(i<u?int(a[i]):0)-(i<v?int(t.a[i]):0);
                c+=cmp<0?-value:value;
                a[i]=uint32_t(c)&mask;c=c<0?-1:0;
            }
            ensure(c==0);trim(w,s);
        }
    }
    void shift(int b){
        if(!n||!b)return;
        ensure(b>=0);
        int u=abs(n),k=b/bits,l=b%bits,s=sign();
        ensure(u+k<=L,"shift overflow");
        uint32_t c=0;
        for(int i=0;i<u;i++){
            uint64_t v=(uint64_t(a[i])<<l)+c;
            a[i]=uint32_t(v)&mask;c=uint32_t(v>>bits);
        }
        if(c){ensure(u+k<L,"shift overflow");a[u++]=c;}
        if(k){
            for(int i=u;i-->0;)a[i+k]=a[i];
            for(int i=0;i<k;i++)a[i]=0;
        }
        n=s*(u+k);
    }
    void times(I x){
        if(!x||!n){n=0;return;}
        if(x<0){ensure(x!=numeric_limits<I>::min());neg();x=-x;}
        if(x>numeric_limits<uint32_t>::max()){
            Wide y=*this;y.times(x>>bits);y.shift(bits);times(x&mask);add(y);return;
        }
        int u=abs(n);
        uint64_t c=0;
        for(int i=0;i<u;i++){
            c+=uint64_t(a[i])*uint64_t(x);
            a[i]=uint32_t(c)&mask;c>>=bits;
        }
        while(c){ensure(u<L,"scale overflow");a[u++]=uint32_t(c)&mask;c>>=bits;}
        n=sign()*u;
    }
    void plus(const Wide&t,I k){
        if(!t.n||!k)return;
        if(k==1)add(t);
        else {Wide y=t;y.times(k);add(y);}
    }
    Wide<2*L> square()const{
        Wide<2*L> out;
        int u=abs(n);
        for(int i=0;i<2*u;i++)out.a[i]=0;
        for(int i=0;i<u;i++){
            uint64_t c=0;
            for(int j=0;j<u;j++){
                c+=uint64_t(a[i])*a[j]+out.a[i+j];
                out.a[i+j]=uint32_t(c)&mask;c>>=bits;
            }
            out.a[i+u]=uint32_t(c);
        }
        out.trim(2*u,1);return out;
    }
};
template<int L>struct WideK{
    Wide<L>a,b;
    bool zero()const{return !a.n&&!b.n;}
    void set(K z){a.set(z.a);b.set(z.b);}
    void neg(){a.neg();b.neg();}
    void times(I x){a.times(x);b.times(x);}
    void shift(int n){a.shift(n);b.shift(n);}
    void plus(const WideK&v,I k){a.plus(v.a,k);b.plus(v.b,k);}
    void product(const WideK&v,K z){
        if(z.a){a.plus(v.a,z.a);b.plus(v.b,z.a);}
        if(z.b){
            a.plus(v.b,sqrt2_mode?2*z.b:z.b);
            b.plus(v.a,z.b);if(!sqrt2_mode)b.plus(v.b,z.b);
        }
    }
    int sign()const{
        if(!a.n)return b.sign();if(!b.n)return a.sign();
        if(a.sign()==b.sign())return a.sign();
        Wide<L> x=a;
        if(!sqrt2_mode)x.times(2),x.add(b);
        if(x.sign()*b.sign()>=0)return b.sign();
        auto v=x.square();v.plus(b.square(),sqrt2_mode?-2:-5);
        ensure(v.n,"square comparison");
        return v.sign()*x.sign();
    }
};
constexpr int maxdeg=56;
#if defined(T7D) && T7D == 13
using W=WideK<14>;
#else
using W=WideK<12>;
#endif
using B=WideK<70>;
I binom[maxdeg+1][maxdeg+1];
void init_binom(){
    for(int i=0;i<=maxdeg;i++){
        binom[i][0]=1;for(int j=1;j<=i;j++)binom[i][j]=binom[i-1][j-1]+binom[i-1][j];
    }
}
struct Arc{
    int a,depth;
    int den()const{return 1<<depth;}
    double point(double where=.5)const{return (a+where)/den();}
    Arc child(int side)const{ensure(depth<24,"subdivision depth");return {a*2+side,depth+1};}
    // Return a certified sign on the full interval. A zero polynomial
    // returns 2 when strict positivity is not required. The caller must
    // separately rule out parameters 0, -1 and 1 before using this class.
    int sign(const W*p,int d,bool strict)const{
        ensure(d<=maxdeg);
        while(d>=0&&p[d].zero())d--;
        if(d<0)return strict?0:2;
        if(d==0)return p[0].sign();
        B c[maxdeg+1];
        for(int i=0;i<=d;i++){
            for(int j=i;j>=0;j--){
                c[j].times(a);
                if(j)c[j].plus(c[j-1],a+1);
            }
            if(!p[d-i].zero()){
                B z;
                z.a=Wide<70>(p[d-i].a);z.b=Wide<70>(p[d-i].b);
                z.shift(i*depth);
                for(int j=0;j<=i;j++)c[j].plus(z,binom[i][j]);
            }
        }
        int s=0;
        for(int j=0;j<=d;j++){
            int v=c[j].sign();
            if(s*v<0)return 0;
            if(v)s=v;
            else if(strict&&((j==0&&a!=0&&a!=-den())||(j==d&&a+1!=0&&a+1!=den())))return 0;
        }
        ensure(s);return s;
    }
    int sign(const Poly&p,bool strict=true)const{
        if(p.zero())return strict?0:2;
        W w[degree+1];for(int i=0;i<=degree;i++)w[i].set(p.v[i]);
        return sign(w,degree,strict);
    }
};
