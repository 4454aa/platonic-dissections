#pragma once
#include "arc_group.hpp"
#include <fstream>

namespace Extra{
inline int countbits(uint64_t x){int n=0;while(x)x&=x-1,n++;return n;}
using Triple=array<int,3>;
using Wt=array<K,18>;
struct Compare{
    bool operator()(const Wt&v,const Wt&w)const{
        for(int i=0;i<18;i++){
            if(v[i].a!=w[i].a)return v[i].a<w[i].a;
            if(v[i].b!=w[i].b)return v[i].b<w[i].b;
        }
        return false;
    }
};
using Terms=map<Wt,int,Compare>;
struct Matrix{
    struct Col{
        int g;
        int mask;
        Triple v,s;
    };
    vector<Col> cs;
    vector<int>ls;
    Triple t;
    int rep[60]{},sgn[60]{},cnt=0,vars=0;
    int n,mode;
    const Group&G;
    Matrix(const Group&grp,Triple triple):t(triple),n(grp.n),mode(grp.mode),G(grp){
        ensure(t[0]==0&&G.order==2);
        int h=G.h[1];ls={0};
        bool seen[60]={true};
        for(unsigned i=0;i<ls.size();i++)for(int x:{h,t[1],t[2]}){
            int k=G.mm[x][ls[i]];if(!seen[k])seen[k]=true,ls.push_back(k);
        }
        cnt=int(ls.size());
        for(int x:ls)if(G.rep[x]==x){
            int y=G.mm[h][x];
            rep[x]=rep[y]=vars++;sgn[x]=1;sgn[y]=-1;
        }
        for(int g:ls){
            Col c{};c.g=g;
            for(int i=0;i<3;i++){
                int x=G.mm[t[i]][g];
                ensure(!(c.mask>>rep[x]&1));
                c.v[i]=rep[x];c.s[i]=sgn[x];
                c.mask|=1<<c.v[i];
            }
            cs.push_back(c);
        }
    }
    using Bits=uint64_t;
    inline int pop(Bits b){return countbits(b);}
    inline int first(Bits b){ensure(b!=0);int i=0;while(!(b&1))b>>=1,i++;return i;}
    int closure(int active){
        for(;;){
            int save=active;
            for(auto&c:cs)if(pop(c.mask&active)>=2)active|=c.mask;
            if(save==active)return active;
        }
    }
    int found=0,work=0;
    Bits use[30]{};
    int pick[60]{};
    Terms terms;
    void dfs(int rows,Bits w,int sign){
        ensure(++work<=2000000,"expansion bound");
        if(!w){
            found++;
            {
                Wt e{};
                for(int i=0;i<cnt;i++)if(pick[i]>0){
                    int j=G.iv[cs[i].g],b=(pick[i]-1)*9;
                    for(int k=0;k<3;k++)for(int u=0;u<3;u++)e[b+3*k+u]=e[b+3*k+u]+G.M[j][k][u];
                }
                terms[e]+=sign;
            }
            return;
        }
        int a=0,b=10;
        Bits small=0;
        for(int x=rows;x;x&=x-1){
            int i=first(x);Bits y=use[i]&w;
            int k=pop(y);if(!k)return;
            if(k<b)b=k,a=i,small=y;
        }
        if(b>1)for(Bits z=w;z;z&=z-1){
            int j=first(z),u=cs[j].mask&rows;
            if(!u)return;
            if(!(u&(u-1))){a=first(u);small=Bits(1)<<j;break;}
        }
        for(Bits z=small;z;z&=z-1){
            int j=first(z),i=0;
            auto&c=cs[j];
            while(c.v[i]!=a)i++;
            pick[j]=i;
            int parity=pop(rows&((1<<a)-1))+pop(w&((Bits(1)<<j)-1));
            dfs(rows^(1<<a),w^(Bits(1)<<j),sign*c.s[i]*((parity&1)?-1:1));
            pick[j]=-1;
        }
    }
    void expand(int rows,Bits cols){
        ensure(rows>0&&rows<(1<<vars)&&cols>0&&cols<(Bits(1)<<cnt));
        ensure(pop(rows)==pop(cols)&&pop(closure(rows))==vars);
        for(int i=0;i<cnt;i++)if((cols>>i)&1)ensure(!(cs[i].mask&~rows));
        found=work=0;fill_n(use,30,0);fill_n(pick,60,-1);terms.clear();
        for(int i=0;i<cnt;i++)for(int a:cs[i].v)use[a]|=Bits(1)<<i;
        dfs(rows,cols,1);
        int sum=0;
        for(auto it=terms.begin();it!=terms.end();){
            if(!it->second)it=terms.erase(it);
            else{sum+=it->second;++it;}
        }
        ensure(sum==0&&!terms.empty());
    }
};
using Row=array<K,6>;
using Point=array<Row,3>;
struct Space{
    Point t1,t2;
    K w[64];
    int rank=0,piv=0;
    Space(){w[0]=K(1);}
    const Row&row(int j)const{return j<3?t1[j]:t2[j-3];}
    K coeff(int mask,const Row&v)const{
        K x;int s=1;
        for(int j=0;j<6;j++)if(mask>>j&1){
            x=x+K(s)*w[mask^(1<<j)]*v[j];s=-s;
        }
        return x;
    }
    bool zero(const Row&v)const{
        for(int j=0;j<6;j++)if(!(piv>>j&1)&&!coeff(piv|(1<<j),v).zero())return false;
        return true;
    }
    bool sub(const Space&t)const{
        if(rank<t.rank)return false;
        for(int i=0;i<t.rank;i++)if(!zero(t.row(i)))return false;
        return true;
    }
    void add(const Row&v){
        if(zero(v))return;
        ensure(rank<5,"no axial freedom");
        if(rank<3)t1[rank]=v;else t2[rank-3]=v;
        rank++;piv=0;
        for(int mask=0;mask<64;mask++)if(countbits(mask)==rank){
            w[mask]=coeff(mask,v);
            if(!w[mask].zero())piv=mask;
        }
        ensure(piv);
    }
    static Row row(const Wt&v,int i){
        return {v[3*i],v[3*i+1],v[3*i+2],v[9+3*i],v[9+3*i+1],v[9+3*i+2]};
    }
    Wt proj(const Wt&v)const{
        Wt y{};
        for(int i=0;i<3;i++){
            auto x=row(v,i);
            for(int j=0;j<6;j++)if(!(piv>>j&1))
                y[6*i+j]=coeff(piv|(1<<j),x);
        }
        return y;
    }
    void match(const Wt&a,const Wt&b){
        for(int i=0;i<3;i++){
            Row v=row(a,i),u=row(b,i);for(int j=0;j<6;j++)v[j]=v[j]-u[j];
            add(v);
        }
    }
};
struct Incidence{
    vector<Terms>polys;
    vector<Space>out;
    int nodes=0;
    struct Class{
        const Wt*m=nullptr;
        int k=0;
    };
    using Pair=pair<const Wt*,const Wt*>;
    vector<Pair> residual(const Space&sp,const Terms&t)const{
        map<Wt,Class,Compare>z;
        for(auto&[v,i]:t){
            auto&c=z[sp.proj(v)];c.m=&v;c.k+=i;
        }
        vector<const Wt*>p,m;
        int a=0,b=0;
        for(auto&[v,c]:z)if(c.k){
            (c.k>0?p:m).push_back(c.m);if(c.k>0)a+=c.k;else b-=c.k;
        }
        ensure(a==b);
        if(p.size()<m.size())p.swap(m);
        vector<Pair>r;
        if(m.size())for(auto x:m)r.emplace_back(p[0],x);
        return r;
    }
    void insert(vector<Space>&a,const Space&sp){
        for(auto&x:a)if(sp.sub(x))return;
        a.erase(remove_if(a.begin(),a.end(),[&](auto&x){return x.sub(sp);}),a.end());
        a.push_back(sp);
    }
    void solve(const Space&sp){
        nodes++;
        for(auto&x:out)if(sp.sub(x))return;
        if(sp.rank>=5){ensure(sp.rank==5);insert(out,sp);return;}
        for(auto&t:polys){
            auto pairs=residual(sp,t);
            if(!pairs.size())continue;
            vector<Space>next;
            for(auto [a,b]:pairs){
                Space s=sp;s.match(*a,*b);ensure(s.rank>sp.rank);
                insert(next,s);
            }
            sort(next.begin(),next.end(),[](auto&a,auto&b){return (a.rank) < (b.rank);});
            for(auto&s:next)solve(s);
            return;
        }
        insert(out,sp);
    }
};

// One or two coordinate parameters spanning the allowable translations.
struct Plane{
    int dim=0,idx[2]={-1,-1};
    I den=1;
    Row v[2];
    I size()const{
        I m=den;
        for(auto&r:v)for(K x:r)m=max(m,I(abs(x.a)+abs(x.b)));
        return m;
    }
    void check(const Space&s)const{
        ensure(dim==6-s.rank&&dim>=1&&dim<=2&&size()<1000);
        for(int i=0;i<dim;i++){
            for(int j=0;j<dim;j++)ensure(v[i][idx[j]]==K(i==j?den:0));
            for(int l=0;l<s.rank;l++){
                K z;
                for(int j=0;j<6;j++)z=z+v[i][j]*s.row(l)[j];
                ensure(z.zero());
            }
        }
    }
    bool make(const Space&s,int m){
        ensure(s.rank==4||s.rank==5);
        if(countbits(m)!=s.rank||s.w[m].zero())return false;
        for(int i=0;i<6;i++)if(!(m>>i&1)){
            int t=m|(1<<i);Row w{};
            I d=0;
            for(int j=0;j<6;j++)if(t>>j&1){
                K x=s.w[t^(1<<j)];
                w[j]=countbits(t&((1<<j)-1))%2?-x:x;
                d=gcd(d,gcd(x.a,x.b));
            }
            ensure(d>0);
            for(auto&x:w){x=x/d;if(abs(x.a)+abs(x.b)>1000000)return false;}
            K c=w[i];c={c.a+(sqrt2_mode?0:c.b),-c.b};
            d=0;
            for(auto&x:w){x=x*c;d=gcd(d,gcd(x.a,x.b));}
            ensure(d>0&&w[i].b==0&&w[i].a!=0);
            if(w[i].a<0)for(auto&x:w)x=-x;
            for(auto&x:w){x=x/d;if(abs(x.a)+abs(x.b)>1000)return false;}
            I a=w[i].a,l=lcm(a,den);
            for(int j=0;j<dim;j++)for(auto&x:v[j])x=x*K(l/den);
            for(auto&x:w)x=x*K(l/a);
            v[dim]=w;idx[dim++]=i;den=l;
        }
        return size()<1000;
    }
    static Plane best(const Space&s){
        Plane p;
        for(int m=1;m<64;m++){
            Plane q;
            if(q.make(s,m)&&(!p.dim||q.size()<p.size()))p=q;
        }
        p.check(s);return p;
    }
};
struct Normal{
    Triple t={999,999,999},index{};
    int k=-1;
    Normal(const Group&G,Triple p){
        int h=G.h[1];
        for(int x=0;x<G.n;x++)if(G.mm[x][h]==G.mm[h][x])for(int a=0;a<3;a++){
            array<pair<int,int>,3>l;
            for(int i=0;i<3;i++)
                l[i]={G.mm[x][G.mm[G.mm[p[i]][G.iv[p[a]]]][G.iv[x]]],i};
            sort(l.begin(),l.end());
            Triple u={l[0].first,l[1].first,l[2].first};
            if(u<t){t=u;k=x;for(int i=0;i<3;i++)index[i]=l[i].second;}
        }
        ensure(k>=0&&t[0]==0&&t[0]<t[1]&&t[1]<t[2]);
    }
};
using Data=map<Triple,vector<Plane>>;
Data inspect(const Group&G,ostream*log=nullptr){
    ensure(G.order==2);
    set<Triple>seen;
    for(int i=0;i<G.n;i++)for(int j=i;j<G.n;j++)for(int k=j;k<G.n;k++){
        Triple t={i,j,k};
        if(G.defect(t))seen.insert(Normal(G,t).t);
    }
    for(int g=0;g<G.n;g++)for(auto&v:G.M[g])for(auto x:v)ensure(abs(x.a)+abs(x.b)<=2);
    Data data;
    for(auto t:seen){
        Matrix m(G,t);Incidence p;
        ifstream in("extra_minors.txt");ensure(bool(in),"extra_minors.txt");
        int n,type,i,j,r;uint64_t w;
        long long terms=0;
        while(in>>n>>type>>i>>j>>r>>w){
            if(n!=G.n||type!=G.mode||i!=t[1]||j!=t[2])continue;
            m.expand(r,w);
            terms+=m.terms.size();
            p.polys.emplace_back(std::move(m.terms));
        }
        ensure(p.polys.size()>0);
        p.solve(Space());
        ensure(p.out.size()>0);
        I bound=0;int d1=0,d2=0;
        for(auto&x:p.out){
            Plane plane=Plane::best(x);
            bound=max(bound,plane.size());
            if(plane.dim==1)d1++;else d2++;
            data[t].push_back(plane);
        }
        if(log)*log<<G.n<<" "<<G.mode<<" "<<t[1]<<" "<<t[2]<<" order "<<m.cnt
                   <<" minors "<<p.polys.size()<<" terms "<<terms<<" nodes "<<p.nodes
                   <<" lines "<<d1<<" planes "<<d2<<" height "<<bound<<endl;
    }
    return data;
}
} // namespace Extra
