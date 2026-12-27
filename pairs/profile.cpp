// Integer fan test for the aligned 2+2 gap.  Run via profile_check.py.
// Four homogeneous variables are (m,a,b,c), with m>0.  Dividing by m
// gives 1 and the first three coordinates of the limiting translation.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Assertions must be enabled for this checker
#endif
using namespace std;
using Form = array<int,4>;
using Map = array<int,4>;
using Pack = array<Map,5>;
using Wide = __int128;
using Mask = uint64_t;
using Int = long long;
using Ray = array<Int,4>;
constexpr Form indices{0,1,2,3};
constexpr Form unit{1,0,0,0}, a{0,1,0,0}, b{0,0,1,0}, c{0,0,0,1}, zero{};

Form operator+(Form x,Form y) { for(int i:indices)x[i]+=y[i];return x; }
Form operator-(Form x,Form y) { for(int i:indices)x[i]-=y[i];return x; }
Form operator-(Form x) { return zero-x; }
Form operator*(int m,Form x) { for(int& v:x)v*=m;return x; }
Int dot(Form x, const Ray& y) {
    Int t=0;
    for(int i:indices) {
        assert(-1000<=x[i] && x[i]<=1000);
        t+=Int(x[i])*y[i];
    }
    return t;
}
Wide gcd_wide(Wide a0,Wide b0) {
    if(a0<0)a0=-a0;
    if(b0<0)b0=-b0;
    while(b0) { Wide t=a0%b0;a0=b0;b0=t; }
    return a0;
}
Ray cross_ray(const Ray& x,Int s,const Ray& y,Int t) {
    assert(s>0 && t<0);
    array<Wide,4> z{};
    Wide d=0;
    for(int i:indices) {
        z[i]=Wide(s)*y[i]-Wide(t)*x[i];
        d=gcd_wide(d,z[i]);
    }
    assert(d);
    Ray r;
    for(int i:indices) {
        Wide w=z[i]/d;
        assert(w>=-100000000000LL && w<=100000000000LL);
        r[i]=Int(w);
    }
    return r;
}

// Each nonempty cone is a pointed cone minus the origin and a list of
// forbidden proper faces.  Keep its extreme rays and defining inequalities.
struct Cone {
    struct Wall { Form f;bool strict; };
    vector<Wall> walls;
    vector<Ray> rays;
    vector<Mask> forbidden;
    bool prepare() {
        if(rays.empty())return false;
        assert(rays.size()<=64);
        Mask full=rays.size()==64 ? ~Mask(0) : (Mask(1)<<rays.size())-1;
        forbidden.clear();
        vector<Wall> active;
        vector<Mask> faces;
        for(Wall w:walls) {
            Mask z=0;
            for(size_t j=0;j<rays.size();j++) {
                Int s=dot(w.f,rays[j]);
                assert(s>=0);
                if(!s)z|=Mask(1)<<j;
            }
            if(!z)continue;
            if(z==full) {
                if(w.strict)return false;
                continue;
            }
            if(w.strict)forbidden.push_back(z);
            auto it=find(faces.begin(),faces.end(),z);
            if(it!=faces.end()) {
                if(w.strict)active[it-faces.begin()].strict=true;
            } else {
                faces.push_back(z);
                active.push_back(w);
            }
        }
        walls.swap(active);
        return true;
    }
    // Flags 1, 2 and 4 refer to positive, negative and zero, respectively.
    int signs(Form f) const {
        int ans=0;
        Mask z=0;
        for(size_t j=0;j<rays.size();j++) {
            Int t=dot(f,rays[j]);
            if(t>0)ans|=1;
            else if(t<0)ans|=2;
            else z|=Mask(1)<<j;
            if(ans==3)return 7;
        }
        if(z) {
            for(Mask w:forbidden)if((w&z)==z)return ans;
            ans|=4;
        }
        return ans;
    }
    Ray interior() const {
        Ray x{};
        for(const Ray& y:rays)for(int i:indices)x[i]+=y[i];
        return x;
    }
    template<class F> void split(Form f,F visit) const {
        Cone pos,neg,eq;
        pos.walls=neg.walls=eq.walls=walls;
        pos.walls.push_back({f,true});
        neg.walls.push_back({-f,true});
        const size_t n=rays.size();
        array<Int,64> s{};
        array<Mask,64> inc{};
        bool ps=false,ns=false;
        for(size_t i=0;i<n;i++) {
            s[i]=dot(f,rays[i]);
            if(s[i]>=0)pos.rays.push_back(rays[i]);
            if(s[i]<=0)neg.rays.push_back(rays[i]);
            if(!s[i])eq.rays.push_back(rays[i]);
            ps|=s[i]>0;
            ns|=s[i]<0;
        }
        if(ps && ns) {
            assert(walls.size()<=64);
            for(size_t i=0;i<n;i++)for(size_t j=0;j<walls.size();j++)
                if(!dot(walls[j].f,rays[i]))inc[i]|=Mask(1)<<j;
            for(size_t i=0;i<n;i++)if(s[i]>0)
            for(size_t j=0;j<n;j++)if(s[j]<0) {
                // A pair spans an edge of a section iff no third ray
                // lies on all its common supporting walls.
                Mask both=inc[i]&inc[j];
                bool edge=true;
                for(size_t k=0;k<n;k++)
                    if(k!=i && k!=j && (inc[k]&both)==both)edge=false;
                if(edge) {
                    Ray r=cross_ray(rays[i],s[i],rays[j],s[j]);
                    pos.rays.push_back(r);
                    neg.rays.push_back(r);
                    eq.rays.push_back(r);
                }
            }
        }
        if(ps && pos.prepare())visit(pos);
        if(ns && neg.prepare())visit(neg);
        if(eq.prepare())visit(eq);
    }
};
Cone initial(int sign,int mask) {
    Cone t;
    t.rays={{2,-1,1,0},{2,1,-1,0},{2,1,1,0},{0,0,0,sign}};
    t.walls={{unit,true},{unit-2*a,false},{unit-2*b,false},
             {a+b,false},{sign*c,sign<0}};
    for(int j=0;j<2;++j)if(mask&(1<<j)) {
        Form f=unit-2*(j?b:a);
        auto& r=t.rays;
        r.erase(remove_if(r.begin(),r.end(),
                   [&](Ray x){return dot(f,x)!=0;}),r.end());
    }
    assert(t.prepare());
    return t;
}

using Poly = map<Form,Wide>;
using Shifts = array<array<Form,4>,5>;
int parity(Map v) {
    int s=1;
    for(int i:indices)for(int j:indices)if(i<j && v[i]>v[j])s=-s;
    return s;
}
struct Model {
    Shifts t{};
    array<Poly,5> expr;
    explicit Model(const Pack& p) {
        t[2]=t[3]={-unit,unit,zero,zero};
        t[4]={a-unit,b,c,unit-a-b-c};
        Map g=indices;
        do {
            // Column 4 is a sentinel for the unmodified determinant.
            for(int j=0;j<=4;j++) {
                Poly v{{zero,parity(g)}};
                for(int i:indices)if(g[i]!=j) {
                    Poly tmp;
                    for(int k=0;k<5;k++)if(p[k][i]==g[i])
                        for(auto [x,y]:v)tmp[x+t[k][g[i]]]+=y;
                    v.swap(tmp);
                }
                for(auto [x,y]:v)expr[j][x]+=y;
            }
        } while(next_permutation(g.begin(),g.end()));
        for(Poly& v:expr)for(auto i=v.begin();i!=v.end();) {
            if(!i->second)i=v.erase(i);
            else ++i;
        }
    }
};
struct Term { Form p{};Wide v=0; };
Wide magnitude(Wide w) { return w<0?-w:w; }
// Evaluate leading terms exactly. A thrown form requests subdivision.
struct Solver {
    const Model &model;
    const Cone &cone;
    const Ray sample;
    bool nonnegative(Form f) const {
        int z=cone.signs(f);
        if(z==2)return false;
        if(z&2)throw f;
        return true;
    }
    bool vanishes(Form f) const {
        int z=cone.signs(f);
        if(z==4)return true;
        if(z&4)throw f;
        return false;
    }
    // sign=-1 for direct division and sign=+1 for reversed division.
    Term lead(Poly& p,int sign) const {
        while(!p.empty()) {
            Int best=numeric_limits<Int>::min();
            Form top{};
            for(auto [x,y]:p) {
                assert(y);
                Int z=sign*dot(x,sample);
                if(z>best) { best=z;top=x; }
            }
            Wide n=p.at(top);
            vector<Form> same;
            Form cut{};
            Int next=numeric_limits<Int>::min();
            for(auto [x,y]:p)if(x!=top) {
                Form f=sign*(top-x);
                int z=cone.signs(f);
                if(z==4) { same.push_back(x);n+=y;continue; }
                if(z==1)continue;
                assert(z==5 || z==7);
                Int value=sign*dot(x,sample);
                if(value>next) { next=value;cut=f; }
            }
            if(next!=numeric_limits<Int>::min())throw cut;
            for(Form x:same)p.erase(x);
            if(n) { p[top]=n;return {top,n}; }
            p.erase(top);
        }
        return {};
    }
    struct State {
        Poly p;
        Wide scale=1,sum=0;
        Term next;
    };
    // Return 0 for contradiction, 1 for a singular system and 2 otherwise.
    int test() const {
        array<State,8> states;
        array<Poly,2> denom;
        array<Term,2> d;
        for(int u:{1,0}) {
            int s=u?1:-1;
            denom[u]=model.expr[4];
            d[u]=lead(denom[u],s);
            if(!d[u].v) {
                for(int j:indices) {
                    Poly p=model.expr[j];
                    if(lead(p,s).v)return 0;
                }
                return 1;
            }
            for(int j:indices) {
                State& q=states[4*u+j];
                q.p=model.expr[j];
                Term n=q.next=lead(q.p,s);
                if(!n.v) {
                    if(j<2)return 0;
                    continue;
                }
                Form e=s*(d[u].p-n.p);
                if(u) {
                    if(j<2) {
                        if(n.v!=d[u].v || !vanishes(e-(j?unit:zero)))return 0;
                    } else {
                        if(!nonnegative(e-unit))return 0;
                        if(!nonnegative(2*(e-model.t[4][j])-unit))return 0;
                    }
                } else {
                    for(int k:{0,2,4})if(!nonnegative(e+model.t[k][j]))return 0;
                }
            }
        }
        constexpr int steps=7;
        for(int l=0;l<steps;l++)for(int u:{0,1})for(int j:indices) {
            State& q=states[4*u+j];
            Term n=q.next;
            if(!n.v)continue;
            Term f=d[u];
            Wide m=magnitude(f.v),h=f.v>0?1:-1;
            q.sum=m*q.sum+h*n.v;
            q.scale*=m;
            if(q.sum<0 || q.sum>q.scale)return 0;
            if(u && j<2 && q.sum!=q.scale &&
               !nonnegative(2*(f.p-n.p-(j?unit:zero))-unit))return 0;
            if(l+1==steps)continue;
            if(m!=1)for(auto& e:q.p)e.second*=m;
            Form offset=n.p-f.p;
            for(auto [x,y]:denom[u]) {
                Form t=x+offset;
                if((q.p[t]-=h*n.v*y)==0)q.p.erase(t);
            }
            q.next=lead(q.p,u?1:-1);
        }
        return 2;
    }
};
struct Check {
    int id,nodes=0;
    Model model;
    void visit(const Cone& t,int depth=0) {
        assert(depth<250);
        ++nodes;
        try {
            Solver s{model,t,t.interior()};
            int k=s.test();
            if(k==0)return;
            cout<<(k==1?"singular ":"unresolved ")<<id;
            for(auto x:t.rays)cout<<" "<<x[0]<<","<<x[1]<<","<<x[2]<<","<<x[3];
            cout<<"\n";
        } catch(Form f) {
            t.split(f,[&](const Cone& r) { visit(r,depth+1); });
        }
    }
};
int main() {
    int id,mask;
    while(cin>>id>>mask) {
        Pack p{};
        assert(mask>=0 && mask<4);
        for(int k=0;k<5;++k) {
            string s;
            cin>>s;
            assert(s.size()==4);
            for(int j:indices)p[k][j]=s[j]-'0';
            Map r=p[k];
            sort(r.begin(),r.end());
            assert(r==indices);
            if(k<4)assert(p[k][k]==k/2);
        }
        Check e{id,0,Model(p)};
        for(int sign:{1,-1})e.visit(initial(sign,mask));
        cout<<"done "<<id<<" "<<e.nodes<<"\n";
    }
    assert(cin.eof());
}
