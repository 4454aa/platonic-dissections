// Exact certificate checker for the blow-up at a vertex.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error This proof checker needs assertions.
#endif
using S=array<int,4>; using Pack=array<S,4>;
constexpr S I{0,1,2,3};
vector<S> group,H;
S mul(S a,S b) {for(int& i:b)i=a[i];return b;}
S inv(S a) {S b;for(int i:I)b[a[i]]=i;return b;}
int id(S a) {return int(lower_bound(group.begin(),group.end(),a)-group.begin());}
using M=uint64_t;
M bit(int k){return M(1)<<k;}
constexpr M full=(M(1)<<24)-1;
int pop(M m){return __builtin_popcountll(m);}
template<class F>void bits(M m,F f){for(;m;m&=m-1)f(__builtin_ctzll(m));}
int count_nonzero(M m){return pop(m&14);}
struct Patterns {
    Pack P;
    M span[24];
    vector<M> q,d;
    void go(int k,M U,M used){
        M record=(U|((full^used)<<24));
        if(U&1)q.push_back(record);
        if(!(used&1))d.push_back(record);
        for(int j=k;j<24;++j)if(!(used&span[j]))go(j+1,U|bit(j),used|span[j]);
    }
    Patterns(Pack P):P(P){
        for(int k=0;k<24;++k){span[k]=0;for(S h:P)span[k]|=bit(id(mul(h,group[k])));}
        go(0,0,0);
    }
};
// Coordinates of rays and of homogeneous linear forms.
using Z=int64_t;using L=array<Z,6>;
L basis(int k){L v{};v[k]=1;return v;}
L operator+(L x,L y){for(int i=0;i<6;++i)x[i]+=y[i];return x;}
L operator-(L x){for(Z& a:x)a=-a;return x;}
L operator-(L x,L y){return x+(-y);}
L operator*(Z k,L x){for(Z& a:x)a*=k;return x;}
Z dot(L x,L y){Z a=0;for(int i=0;i<6;++i)a+=x[i]*y[i];return a;}
L unit(L a){Z d=0;for(Z x:a)d=gcd(d,x);if(d)for(Z& x:a)x/=d;return a;}
const L sumv={1,1,1,0,0,0};
using V=array<L,4>;
struct Y {int h;V v;};
Y perm(S p,Y y){V w;for(int i:I)w[p[i]]=y.v[i];return {p[y.h],w};}
struct Map {
    S p;array<V,4> offset;
    V b={-sumv,basis(0),basis(1),basis(2)};
    Map(S p):p(p){
        L a=basis(3),d=basis(4),f=basis(5),z{};
        array<V,4> w={V{z,a,d,-a-d},V{-a,z,f,a-f},V{-d,-f,z,d+f},V{a+d,-a+f,-d-f,z}};
        for(int k:I)for(int j:I)offset[k][p[j]]=b[p[j]]+w[j][k]-w[j][0];
    }
    Y g(Y x)const{
        Y y=perm(p,x);
        for(int j:I)y.v[j]=y.v[j]+offset[x.h][j];
        return y;
    }
    Y gi(Y y)const{
        int k=inv(p)[y.h];
        for(int j:I)y.v[j]=y.v[j]-offset[k][j];
        return perm(inv(p),y);
    }
};
// A pointed polyhedral cone is given by its generators and supporting inequalities.
// When an edge crosses the new cut, retain its intersection with the cut.
struct Cone {
    vector<L> r,f;
    bool live()const{for(L x:r)if(dot(x,sumv)>0)return true;return false;}
    bool adjacent(int i,int j)const{
        vector<L> common;
        for(L c:f)if(!dot(c,r[i])&&!dot(c,r[j]))common.push_back(c);
        for(int k=0;k<int(r.size());++k)if(k!=i&&k!=j){
            bool on=true;
            for(L c:common)if(dot(c,r[k])){on=false;break;}
            if(on)return false;
        }
        return true;
    }
    Cone cut(L c)const{
        vector<int> pos,neg;Cone q;
        for(int i=0;i<int(r.size());++i){
            Z s=dot(c,r[i]);
            if(s>=0)q.r.push_back(r[i]);
            if(s>0)pos.push_back(i);
            if(s<0)neg.push_back(i);
        }
        if(neg.empty())return *this;
        q.f=f;q.f.push_back(c);
        for(int i:pos)for(int j:neg)if(adjacent(i,j)){
            L u=unit(dot(c,r[i])*r[j]-dot(c,r[j])*r[i]);
            for(Z a:u)assert(abs(a)<10000000);
            q.r.push_back(u);
        }
        return q;
    }
    static Cone orthant(int mask){
        Cone c;for(int k=0;k<6;++k)c.r.push_back(k>=3&&(mask&bit(k-3))?-basis(k):basis(k));
        c.f=c.r;return c;
    }
};
// Every atom is a disjunction of non-strict linear inequalities.
using Atom=vector<L>; using List=vector<Atom>;
void inside(List& a,Y y){for(int j:I)if(j!=y.h)a.push_back({y.v[j]});}
struct Orbit{
    const vector<M>* use;
    array<List,48> items;
};
struct Movements{
    const Patterns& p;Map m;int least;bool translation=false;
    void qtest(List& a,Y x)const{
        Y y=m.g(x);inside(a,y);
        a.push_back({-sumv-y.v[y.h]});
        Atom v;
        for(int j:I)if(j!=y.h)v.push_back(translation ? y.v[j]-sumv : y.v[j]-y.v[y.h]-2*sumv-m.b[least]);
        Y z=m.gi(perm(inv(p.P[y.h]),y));
        assert(z.h==0);
        for(int j=1;j<4;++j){v.push_back(z.v[j]);a.push_back(v);v.pop_back();}
    }
    void dtest(List& a,Y y)const{
        inside(a,m.gi(y));
        a.push_back({-sumv-y.v[y.h]});
    }
    Orbit orbit(Y x)const{
        Orbit o;o.use=&p.q;
        for(int i=0;i<24;++i){
            Y z=perm(group[i],x);
            qtest(o.items[i],z);dtest(o.items[24+i],z);
        }
        return o;
    }
};
// A symbolic point has one seed variable per low coordinate, plus a linear form.
struct Point{Y y;S label;};
struct Tree {
    const Movements& t;
    array<set<L>,4> lower;
    vector<set<pair<int,L>>> upper;
    vector<List> leaves;
    Point move(int j,Point x,bool forward)const{
        S h=j==4?t.m.p:t.p.P[j],u=forward?h:inv(h);
        S label;for(int k:I)label[u[k]]=x.label[k];
        Y y=j==4?(forward?t.m.g(x.y):t.m.gi(x.y)):perm(u,x.y);
        return {y,label};
    }
    void good(Point x){for(int j:I)if(j!=x.y.h)lower[x.label[j]].insert(x.y.v[j]);}
    void bad(Point x){
        set<pair<int,L>> u;
        for(Point a:{x,move(4,x,true)})
            for(int j:I)if(j!=a.y.h)u.emplace(a.label[j],a.y.v[j]);
        upper.push_back(u);
    }
    void read_node(istream& in,Point y,int skip,bool positive,int depth){
        int n;in>>n;assert(in&&depth<500);
        if(!depth)assert(n==2||n==5);
        else assert(n==(positive?4:1));
        if(!depth||positive)good(y);
        M used=skip<0?0:bit(skip);
        for(int i=0;i<n;++i){
            int j,k;in>>j>>k;assert(in&&j>=0&&j<=4&&!(used&bit(j)));used|=bit(j);
            Point x=move(j,y,false);
            bool want=n<=2;
            if(k==-1){assert(!want);bad(x);}
            else{assert(k>=0&&k<=4);read_node(in,move(k,x,true),k,want,depth+1);}
        }
    }
    Tree(const Movements& t,istream& in):t(t){
        int h;in>>h;assert(in&&h>=0&&h<4);
        read_node(in,{{h,{}},I},-1,false,0);
        for(auto& u:upper){
            List a;
            for(auto [k,c]:u){
                Atom v;for(L b:lower[k])v.push_back(b-c);assert(!v.empty());
                a.push_back(v);
            }
            leaves.push_back(a);
        }
    }
    // A tree contradicts a tiling if every leaf has a way to miss its source.
    bool conflict(L x,Atom& cond)const{
        Atom b;
        for(auto& u:leaves){
            bool ok=false;
            for(auto& a:u){
                bool yes=true;
                for(L c:a)if(dot(c,x)<=0){yes=false;break;}
                if(yes){for(L c:a)b.push_back(-c);ok=true;break;}
            }
            if(!ok)return false;
        }
        cond=std::move(b);
        return true;
    }
};
// For a specified rational ray, combine equations for unit cubes of the four cones.
struct Proofs {
    const Movements& t;
    vector<Tree> trees;
    set<L> excluded;
    Proofs(const Movements& t):t(t){}
    void read_lp(istream& in){
        L v;for(Z& x:v){in>>x;assert(in&&abs(x)<10000);}
        assert(dot(v,sumv)>0);
        int n;in>>n;assert(in&&0<=n&&n<100);
        map<S,Z> left;Z rhs=0;
        auto add=[&](S x,Z w){
            int h=int(find(x.begin(),x.end(),-1)-x.begin());assert(h<4);
            for(int i:I)if(i!=h&&x[i]+dot(v,t.m.offset[h][t.m.p[i]])<0)return;
            left[x]+=w;
        };
        for(int s=0;s<=n;++s)for(int a=0;a<=s;++a)for(int b=0;b<=s-a;++b)for(int h:I){
            Z w;in>>w;assert(in&&abs(w)<100000000);
            if(!w)continue;
            S y{a,b,s-a-b,-1};
            for(int k=3;k>h;--k)swap(y[k],y[k-1]);
            rhs+=w;
            for(S p:t.p.P){
                S x;for(int i:I)x[i]=y[p[i]];add(x,w);
            }
            int k=inv(t.m.p)[h];bool ok=true;S x;
            for(int i:I){
                x[i]=i==k?-1:int(y[t.m.p[i]]-dot(v,t.m.offset[k][t.m.p[i]]));
                if(i!=k&&x[i]<0)ok=false;
            }
            if(ok)add(x,w);
        }
        assert(rhs<0);
        for(auto [x,y]:left)assert(y>=0);
        excluded.insert(unit(v));
    }
    void read(istream& in){
        int n;in>>n;assert(in&&n>=1&&n<=100);
        for(int j=0;j<n;++j){
            char c;in>>c;assert(in);
            if(c=='T')trees.emplace_back(t,in);
            else{assert(c=='L');read_lp(in);}
        }
    }
};
long jobs=0,nodes=0,dead=0,vols=0,proptrees=0;
int depthmax=0;
struct Problem {
    const Proofs& e;
    List root;
    vector<Orbit> orbits;
    Problem(const Proofs& e):e(e){}
    // If an atom fails at x, any feasible point must lie in at least one
    // of its nonnegative halfspaces. Ignore cuts missing all generators.
    bool failure(const List& a,L x,const Cone& c,Atom& b)const{
        bool bad=false;int best=100000000;
        for(auto& row:a){
            bool ok=false;
            for(L d:row)if(dot(d,x)>=0){ok=true;break;}
            if(ok)continue;
            bad=true;int score=0;Atom v;
            for(L d:row){
                int r=0;
                for(L u:c.r){
                    Z k=dot(d,u);r+=k>0?10:k==0?1:0;
                }
                if(r){v.push_back(unit(d));score+=r;}
            }
            if(score<best){best=score;b=v;}
            if(!score)break;
        }
        return bad;
    }
    bool conflict(const Orbit& o,L x,const Cone& c,Atom& b)const{
        array<Atom,48> miss;M excluded=0;
        for(int j=0;j<48;++j)if(failure(o.items[j],x,c,miss[j]))excluded|=bit(j);
        set<L> a;
        for(M m:*o.use){
            M k=m&excluded;
            if(!k)return false;
            int j=__builtin_ctzll(k);
            bits(k,[&](int i){if(miss[i].size()<miss[j].size())j=i;});
            for(L d:miss[j])a.insert(d);
        }
        b=Atom(a.begin(),a.end());return true;
    }
    bool solve(Cone c,int depth=0)const{
        if(!c.live())return true;
        ++nodes;depthmax=max(depthmax,depth);
        assert(c.r.size()<10000&&depth<3000);
        L x{};for(L u:c.r)x=x+u;
        if(e.excluded.count(unit(x))){
            int j=0;
            while(j<int(c.r.size())&&unit(x)==unit(c.r[j]))++j;
            if(j==int(c.r.size())){++vols;return true;}
            do{x=x+c.r[j];}while(e.excluded.count(unit(x)));
        }
        Atom a;
        bool bad=failure(root,x,c,a);
        if(!bad)for(auto& o:orbits)if(conflict(o,x,c,a)){bad=true;break;}
        if(!bad)for(auto& t:e.trees)if(t.conflict(x,a)){bad=true;++proptrees;break;}
        if(!bad){
            cerr<<"unresolved at";
            for(Z z:unit(x))cerr<<' '<<z;
            cerr<<" rays="<<c.r.size()<<" depth="<<depth<<endl;return false;
        }
        if(a.empty()){++dead;return true;}
        for(L& d:a)d=unit(d);
        sort(a.begin(),a.end());a.erase(unique(a.begin(),a.end()),a.end());
        for(L d:a){
            assert(dot(d,x)<0);for(Z z:d)assert(abs(z)<1000);
            Cone q=c.cut(d);
            if(!solve(q,depth+1))return false;
            if(a.size()>1)c=c.cut(-d);
        }
        return true;
    }
    bool run(){
        ++jobs;
        for(int mask=0;mask<8;++mask){
            Cone c=Cone::orthant(mask);
            for(auto& row:root)if(row.size()==1)c=c.cut(row.front());
            if(!solve(c))return false;
        }
        return true;
    }
};
struct Mixed {
    int j;M q,d;
    bool operator<(const Mixed& b)const{return array<M,3>{M(j),q,d}<array<M,3>{M(b.j),b.q,b.d};}
};
int totalroots=0,nmixed=0,special=0;
set<Mixed> mixed(Patterns& p){
    set<Mixed> variants;
    for(M m:p.d){
        ++totalroots;
        M u=m&full,v=m>>24,roles=0,a=0,b=0;
        bits(u,[&](int i){roles|=bit(inv(group[i])[0]);a|=bit(group[i][0]);});
        bits(v,[&](int i){b|=bit(group[i][0]);});
        if(!(roles&14)){
            for(S h:p.P)assert(v&bit(id(h)));
        }else if(count_nonzero(roles)==1){
            int j=__builtin_ctzll(roles&14);M q=0,d=0;
            auto index=[&](int i){return bit(4*group[i][0]+group[i][j]);};
            bits(u,[&](int i){q|=index(i);});bits(v,[&](int i){d|=index(i);});
            bool move=(d&15)!=bit(j);
            if(count_nonzero(a)<2&&count_nonzero(b)<2){
                assert(move&&count_nonzero(b)==1);++special;
            }
            if(!move)variants.insert({j,q,d});
        }
    }
    nmixed+=int(variants.size());
    return variants;
}
bool all(Patterns& p,S h,const set<Mixed>& cases,istream& in){
    Movements f{p,Map(h),1};
    Proofs e(f);
    e.read(in);
    for(int k=1;k<4;++k){
        f.least=k;Problem high(e);
        for(int j=1;j<4;++j)if(j!=k)high.root.push_back({f.m.b[j]-f.m.b[k]});
        for(int i=1;i<4;++i){
            Y z=perm(p.P[i],{0,f.m.b});
            Y x=f.m.gi(z);
            inside(high.root,x);
            f.qtest(high.root,x);
            high.orbits.push_back(f.orbit(x));
        }
        if(!high.run()){cerr<<"high "<<k<<endl;return false;}
    }
    for(auto [j,q,d]:cases){
        f.least=j==1?2:1;
        Problem low(e);
        for(int i=1;i<4;++i)if(i!=j)low.root.push_back({-f.m.b[i]});
        auto y=[](int t){Y x{t/4,{}};x.v[t/4]=-sumv;x.v[t%4]=sumv;return x;};
        bits(q,[&](int t){f.qtest(low.root,y(t));});
        bits(d,[&](int t){f.dtest(low.root,y(t));});
        if(!low.run()){cerr<<"mixed "<<j<<' '<<q<<' '<<d<<endl;return false;}
    }
    return true;
}
bool subgroup(const Pack& p){for(S a:p)for(S b:p)if(p[mul(a,b)[0]]!=mul(a,b))return false;return true;}
bool canonical(const Pack& p){
    for(S h:H){
        Pack w;for(S t:p){S u=mul(h,mul(t,inv(h)));w[u[0]]=u;}
        if(w<p)return false;
    }
    return true;
}
#ifndef CORNER_LIBRARY
int main(int argc,char**argv){
    ifstream in(argc>1?argv[1]:"corner.dat");assert(in);
    S x=I;
    do{group.push_back(x);if(!x[0])H.push_back(x);}while(next_permutation(x.begin(),x.end()));
    int k=-1,total=0;long tests=0;
    for(S a:group)if(a[0]==1)
    for(S b:group)if(b[0]==2)
    for(S c:group)if(c[0]==3){
        ++total;Pack w{I,a,b,c};
        if(!canonical(w))continue;
        ++k;if(subgroup(w))continue;
        Patterns p(w);auto cases=mixed(p);
        for(int j=0;j<6;++j){
            int m,l;in>>m>>l;assert(in&&m==k&&l==j);
            ++tests;
            if(!all(p,H[j],cases,in)){cerr<<"FAIL "<<k<<' '<<j<<endl;return 1;}
        }
    }
    cout<<"placements="<<total<<" normalized="<<k+1<<" orientation_cases="<<tests<<endl;
    cout<<"roots="<<totalroots<<" exceptional="<<special<<" mixed="<<nmixed<<endl;
    cout<<"systems="<<jobs<<" nodes="<<nodes<<" max_depth="<<depthmax<<endl;
    cout<<"propagation_conflicts="<<proptrees<<" volume_conflicts="<<vols<<endl;
    cout<<"PASS"<<endl;
}
#endif
