// Twisted cube overgroup of a D8 subgroup. No floating arithmetic.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Assertions must be enabled.
#endif
using namespace std;
using Z=int64_t;
struct K {
    Z a=0,b=0; // a + b sqrt(2)
    K()=default;
    K(Z x,Z y=0):a(x),b(y){}
    bool zero()const{return a==0&&b==0;}
    int sign()const{
        if(b==0)return (a>0)-(a<0);
        if(a==0)return (b>0)-(b<0);
        if((a<0)==(b<0))return a>0?1:-1;
        assert(a<1000000000&&a>-1000000000&&b<1000000000&&b>-1000000000);
        return (a*a>2*b*b)==(a>0)?1:-1;
    }
    K operator-()const{return {-a,-b};}
    friend K operator+(K x,K y){return {x.a+y.a,x.b+y.b};}
    friend K operator-(K x,K y){return x+(-y);}
    friend K operator*(K x,K y){return {x.a*y.a+2*x.b*y.b,x.a*y.b+x.b*y.a};}
};
using S=array<int,4>;using Pack=array<S,4>;
using V=array<K,4>;using T=array<V,4>;
constexpr S I{0,1,2,3};
K dot(const V& a,const V& b){
    K r;for(int i:I)r=r+a[i]*b[i];return r;
}
V basis(int i){V v{};v[i]=1;return v;}
K sum(const V& u){K s;for(K a:u)s=s+a;return s;}
V bary(V x){for(int i=2;i>=0;--i)x[i]=x[i]+x[i+1];return x;}
S mul(S x,S y){for(int& a:y)a=x[a];return y;}
S inv(S x){S y;for(int i:I)y[x[i]]=i;return y;}
// Generalized cross product of three homogeneous linear forms.
V cross(const V& a,const V& b,const V& c) {
    V r;
    for(int i:I){
        int j=(i+1)%4,k=(i+2)%4,l=(i+3)%4;
        K x=a[j]*(b[k]*c[l]-b[l]*c[k])+a[k]*(b[l]*c[j]-b[j]*c[l])+a[l]*(b[j]*c[k]-b[k]*c[j]);
        r[i]=i%2?-x:x;
    }
    return r;
}
struct Cone {
    vector<V> rays,planes;
    Cone(){for(int i:I)rays.push_back(basis(i));planes=rays;}
    bool cut(const V& c){
        bool nonnegative=true;for(K j:c)if(j.sign()<0)nonnegative=false;
        if(nonnegative)return true;
        vector<V> keep,pos,neg;
        for(auto& x:rays){
            int s=dot(c,x).sign();
            if(s>=0)keep.push_back(x);
            if(s>0)pos.push_back(x);
            if(s<0)neg.push_back(x);
        }
        if(neg.empty())return true;
        if(keep.empty())return false;
        for(const V& u:pos)for(const V& v:neg){
            // An adjacent pair in a four-dimensional pointed cone has at least
            // two independent tight inequalities in common. Their span gives
            // the intersection ray without accumulating large denominators.
            vector<V> same;
            for(auto& f:planes)if(dot(f,u).zero()&&dot(f,v).zero())same.push_back(f);
            bool found=false;
            for(size_t j=0;j<same.size()&&!found;++j)for(size_t k=0;k<j;++k){
                V w=cross(c,same[j],same[k]);
                if(all_of(w.begin(),w.end(),[](K x){return x.zero();}))continue;
                if(sum(w).sign()<0)for(K& x:w)x=-x;
                for(auto& f:planes)assert(dot(f,w).sign()>=0);
                keep.push_back(w);found=true;break;
            }
        }
        planes.push_back(c);rays.swap(keep);
        return true;
    }
};
// All coordinates in the returned matrix are scaled by eight.
vector<T> rotations(int axis){
    int h[4][3]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
    K u[3][3]={{{0,1},0,0},{0,1,-1},{0,1,1}};
    S z=I;swap(z[1],z[axis]);
    vector<T> out;array<int,3> order{0,1,2};
    do {
        if(order[0]==0)continue;
        for(int mask=0;mask<8;++mask){
            K a[3][3]{};
            for(int i=0;i<3;++i)for(int j=0;j<3;++j)for(int k=0;k<3;++k)
                a[i][j]=a[i][j]+u[i][k]*u[j][order[k]]*((mask>>k&1)?-1:1);
            T r;
            for(int i:I)for(int j:I){
                K x=2;
                for(int k=0;k<3;++k)for(int l=0;l<3;++l)
                    x=x+h[z[i]][k]*a[k][l]*h[z[j]][l];
                r[i][j]=x;
            }
            for(int i:I)for(int j:I)assert((dot(r[i],r[j])-(i==j?64:0)).zero());
            for(int i:I)assert((sum(r[i])-8).zero());
            out.push_back(r);
        }
    }while(next_permutation(order.begin(),order.end()));
    assert(out.size()==32);
    return out;
}
vector<S> G;
using M=uint32_t;
constexpr M full=(M(1)<<24)-1;
M bit(int j){return M(1)<<j;}
struct Orbits {
    M use[24];
    vector<pair<M,M>> records;
    void rec(int k,M u,M occupied){
        records.push_back({u,full^occupied});
        for(int j=k;j<24;++j)if(!(use[j]&(occupied|1)))rec(j+1,u|bit(j),occupied|use[j]);
    }
    Orbits(Pack p){
        for(int i=0;i<24;++i){
            use[i]=0;
            for(S a:p){
                S b=mul(a,G[i]);int j=int(lower_bound(G.begin(),G.end(),b)-G.begin());
                use[i]|=bit(j);
            }
        }
        rec(0,0,0);
    }
};
bool extended=false;
long preliminary=0,pair_count=0,checked=0,empty_count=0,central=0,special=0,uncovered[9]{};
struct Check {
    Pack p;T r;
    T q[24]{},d[24]{}; M oq=0,od=0;
    Check(Pack p,T r):p(p),r(r){
        for(int k=0;k<24;++k)for(int j:I){
            V b=bary(basis(j)),y;
            K s=sum(b);
            for(int i:I)y[G[k][i]]=b[i];
            for(int i:I){
                K a=8*b[i],c=i==0?8*s:K();
                for(int t:I){
                    a=a+r[i][t]*(y[t]-(t==0?s:K()));
                    c=c+r[t][i]*(y[t]-b[t]);
                }
                q[k][i][j]=a;d[k][i][j]=c;
            }
        }
        if(extended)for(int k=0;k<24;++k){
            Cone Q,D;
            if((!G[k][0]||!G[k][1])&&cut(Q,bit(k),q)&&active(Q))oq|=bit(k);
            if(cut(D,bit(k),d)&&active(D))od|=bit(k);
        }
    }
    // In gap coordinates the double-pair line is x[0] = x[2] = 0.
    bool active(const Cone& c)const{
        for(const V& x:c.rays)if(!x[0].zero()||!x[2].zero())return true;
        return false;
    }
    bool cut(Cone& c,M mask,T a[])const{
        while(mask){
            int t=__builtin_ctz(mask);mask&=mask-1;
            for(const V& x:a[t])if(!c.cut(x))return false;
        }
        return true;
    }
    bool missed(const Cone& c,int n,S y)const{
        for(int j=0;j<=4;++j){
            bool fail=false;
            for(int i:I){
                bool bad=true;
                for(auto& x:c.rays){
                    V b=bary(x);K s=sum(b);
                    K a=j==4?(i==0?8*n*s:K()):8*n*b[i];
                    for(int t:I){
                        if(j==4)a=a+r[t][i]*(s*y[t]-n*b[t]);
                        else a=a+r[i][t]*s*(y[p[j][t]]-(t==0?n:0));
                    }
                    if(a.sign()>=0){bad=false;break;}
                }
                if(bad){fail=true;break;}
            }
            if(!fail)return false;
        }
        return true;
    }
    bool run(M u,M v){
        ++checked;
        if(extended&&((u&~oq)||(v&~od))){++preliminary;return true;}
        Cone c;
        if(!cut(c,u,q)||!cut(c,v,d)){++empty_count;return true;}
        if(extended&&!active(c)){++pair_count;return true;}
        // B is also on a vertex-containing piece because the solid angle
        // in T at any non-vertex is larger than the regular tetrahedral angle.
        bool touch=false;
        for(S h:p){
            Cone z=c;auto invh=inv(h);
            int j=int(lower_bound(G.begin(),G.end(),invh)-G.begin());
            if(cut(z,bit(j),q)){touch=true;break;}
        }
        if(!touch){++central;return true;}
        ++special;
        for(int n:{2,5})for(int a=0;a<=n;++a)
        for(int b=0;b<=n-a;++b)for(int u=0;u<=n-a-b;++u)
            if(missed(c,n,{a,b,u,n-a-b-u})){++uncovered[n];return true;}
        cerr<<"remaining rays "<<c.rays.size()<<endl;
        for(auto& x:c.rays){for(auto z:x)cerr<<z.a<<"+"<<z.b<<"r ";cerr<<endl;}
        return false;
    }
};
int main(int argc,char** argv){
    if(argc==2&&string(argv[1])=="--extended")extended=true;
    else if(argc!=1)return 2;
    S x=I;do{G.push_back(x);}while(next_permutation(x.begin(),x.end()));
    int groups=0;
    for(int axis=1;axis<=3;++axis){
        auto R=rotations(axis);vector<S> H;
        for(S a:G)if((a[0]^a[axis])==axis)H.push_back(a);
        assert(H.size()==8);
        const auto& J=extended?G:H;
        for(S a:J)if(a[0]==1)
        for(S b:J)if(b[0]==2)
        for(S c:J)if(c[0]==3){
            Pack p{I,a,b,c};
            ++groups;
            Orbits o(p);
            for(auto& r:R)for(int j=1;j<=3;++j){
                if(!extended&&j!=axis)continue;
                T t=r;for(auto& row:t)swap(row[axis],row[j]);
                Check f(p,t);
                for(auto [u,v]:o.records)if(!f.run(u,v)){cerr<<"FAIL "<<groups<<endl;return 1;}
            }
        }
    }
    cout<<"transversals="<<groups<<" orientations="<<(extended?96:32)<<" systems="<<checked<<endl;
    cout<<"infeasible="<<empty_count<<" no_second_contact="<<central<<" exceptional="<<special<<endl;
    cout<<"missed_denominator_2="<<uncovered[2]<<" denominator_5="<<uncovered[5]<<endl;
    if(extended)cout<<"preliminary="<<preliminary<<" double_pair="<<pair_count<<endl;
    assert(checked==preliminary+empty_count+pair_count+central+special);
    assert(special==uncovered[2]+uncovered[5]);
    cout<<"PASS"<<endl;
}
