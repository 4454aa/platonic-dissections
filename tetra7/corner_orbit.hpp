#pragma once
// Shared verifier for the one-corner-source case and related orbit tests.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace std;
using Int = int64_t;
#ifndef T7_SQRT2
constexpr bool root2=false;
#else
constexpr bool root2=true;
#endif
#ifdef T7_TWO
constexpr int D = 13, DEN = 60, SCALE = 16, NORM = 160;
#else
constexpr int D = 10, DEN = 2520, SCALE = root2?4:2;
constexpr int NORM = root2?16:11;
#endif
constexpr double eps = 1e-8;
using Perm = array<int,5>;
using Types = array<int,7>;
using Anchors = array<int,4>;

void require(bool flag, const char *message) {
    if (!flag) throw runtime_error(message);
}

// Basis 1,w, with w=phi or sqrt(2). The entries are small enough
// for int64_t. The magnitude bounds are checked where constraints are built.
struct K {
    Int a,b;
    K(Int a=0,Int b=0):a(a),b(b){}
    bool operator==(K t) const { return a==t.a && b==t.b; }
    bool zero() const { return !a && !b; }
    K operator+(K t) const { return {a+t.a,b+t.b}; }
    K operator-(K t) const { return {a-t.a,b-t.b}; }
    K operator-() const { return {-a,-b}; }
    K operator*(K t) const {
        if (root2) return {a*t.a+2*b*t.b,a*t.b+b*t.a};
        return {a*t.a+b*t.b,a*t.b+b*(t.a+t.b)};
    }
    K operator/(Int n) const {
        require(n>0 && a%n==0 && b%n==0,"inexact division");
        return {a/n,b/n};
    }
    K conjugate() const { return {root2?a:a+b,-b}; }
    double value() const { return a+b*(root2?sqrt(2.):(sqrt(5.)+1)*.5); }
    int sign() const {
        // 2(a+b phi)=x+y sqrt(5). Compare a positive rational with
        // sqrt(5)=[2;4,4,...] or sqrt(2)=[1;2,2,...] by Euclidean division.
        Int x=root2?a:2*a+b, y=b;
        if (!x) return (y>0)-(y<0);
        if (!y || (x>0)==(y>0)) return x>0?1:-1;
        int s=x>0?1:-1;
        x=abs(x); y=abs(y);
        for (int q=root2?1:2;;q=root2?2:4) {
            if (x/y!=q) return x/y>q?s:-s;
            Int z=x%y;
            if (!z) return -s;
            x=y; y=z; s=-s;
        }
    }
};
using Mat = array<array<K,4>,4>;
Perm G[60];
Mat M[60]; // four times the action on the subspace sum(x)=0
vector<int> H;
int mult[60][60],invp[60],hi[60];

using Form = array<K,D+1>; // SCALE*variable coefficients, SCALE*DEN*constant
using Pt = array<Form,4>;
using Vec = array<double,D+1>;

Form var(int i) { Form v{}; v[i]=i?SCALE:SCALE*DEN; return v; }
Form operator+(Form a,const Form&b) { for (int i=0;i<=D;i++) a[i]=a[i]+b[i]; return a; }
Form operator-(Form a,const Form&b) { for (int i=0;i<=D;i++) a[i]=a[i]-b[i]; return a; }
Form operator*(K z,Form a) { for (K& x:a) x=z*x; return a; }
Form operator/(Form a,Int m) { for (K& x:a) x=x/m; return a; }
Pt vertex(int i) { Pt v{}; v[i]=var(0); return v; }
Pt operator+(Pt a,const Pt&b) { for (int i=0;i<4;i++) a[i]=a[i]+b[i]; return a; }
Pt operator-(Pt a,const Pt&b) { for (int i=0;i<4;i++) a[i]=a[i]-b[i]; return a; }
Pt operator*(const Mat&m,const Pt&v) {
    Pt r{};
    for (int i=0;i<4;i++) {
        for (int j=0;j<4;j++) r[i]=r[i]+m[i][j]*v[j];
        r[i]=r[i]/4;
    }
    return r;
}
Pt perm(int h,const Pt&v) {
    Pt r{};
    for (int i=0;i<4;i++) r[G[h][i]]=v[i];
    return r;
}
Vec unit(int i) { Vec x{}; x[i]=1; return x; }
Vec operator-(Vec x,const Vec&y) { for (int i=0;i<=D;i++) x[i]-=y[i]; return x; }
Vec operator*(double a,Vec x) { for (double& u:x) u*=a; return x; }
double dot(const Vec&x,const Vec&y) {
    double v=0;
    for (int i=0;i<=D;i++) v+=x[i]*y[i];
    return v;
}

struct Rule {
    Form f;
    Vec z{};
    explicit Rule(const Form&v):f(v) {
        constexpr int bound=(D==13?4:2)*SCALE*DEN;
        require(abs(v[0].a)<=bound && abs(v[0].b)<=bound,"constant bound");
        K q;
        z[0]=v[0].value()/(SCALE*DEN);
        for (int i=1;i<=D;i++) {
            require(abs(v[i].a)<=NORM+1 && abs(v[i].b)<=NORM+1,"entry bound");
            q=q+v[i]*v[i];
            z[i]=v[i].value()/SCALE;
        }
#ifdef T7_TWO
        Int factor=0;
        for (K x:f) factor=gcd(factor,gcd(x.a,x.b));
        if (factor>1) for (K& x:f) x=x/factor;
#endif
        require((K(NORM*NORM)-q).sign()>=0 && (K(NORM*NORM)-q.conjugate()).sign()>=0,"row norm bound");
    }
};

struct Basis {
    array<Vec,D+1> x;
    array<int,D+1> tight;
    Basis() {
        for (int i=0;i<=D;i++) x[i]=unit(i), tight[i]=i;
        x[0][D]=1; x[D][D]=-1;
    }
};


int first_bit[1<<(D+1)], bitcount[1<<(D+1)];
void init_masks() {
    for (int m=1;m<(1<<(D+1));m++) {
        first_bit[m]=(m&1)?0:1+first_bit[m>>1];
        bitcount[m]=1+bitcount[m&(m-1)];
    }
}

long long leaves=0, fallback=0, nodes=0;

struct LP {
    vector<Rule> initial;
    vector<const Rule*> rows;

    LP() {
        initial.emplace_back(var(D)); // strict slack q > 0
        for (int i=1;i<D;i++) initial.emplace_back(var(i));
        initial.emplace_back(var(0)-var(D));
    }
    void prepare() {
        rows.clear();
        for (const Rule& r:initial) rows.push_back(&r);
    }
    int size() const { return int(rows.size()); }
    void pop(int n) { rows.resize(n); }

    bool certificate(const Basis& B,int k,bool full) const {
        // Look for a nonnegative linear dependence of the variable parts.
        // Approximate zero weights are skipped for speed only. If necessary
        // we try again with all ten basis rows.
        const Rule *r[D+1];
        int m=0;
        for (int i=1;i<=D;i++) {
            if (!full && abs(dot(B.x[i],rows[k]->z))<eps) continue;
            r[m++]=rows.at(B.tight[i]);
        }
        r[m]=rows[k];
        int cols[D]{};
        if (m==D) {
            for (int i=0;i<D;i++) cols[i]=i+1;
        } else {
            // Find a possible nonsingular subset of m variable columns.
            Vec g[D];
            for (int i=0;i<m;i++) g[i]=r[i]->z;
            int n=0;
            for (int j=1;j<=D && n<m;j++) {
                int p=n;
                while (p<m && abs(g[p][j])<eps) p++;
                if (p==m) continue;
                swap(g[p],g[n]);
                for (int i=n+1;i<m;i++) g[i]=g[i]-(g[i][j]/g[n][j])*g[n];
                cols[n++]=j;
            }
            if (n!=m) return false;
        }
        // Minor of the rows in mask and the first |mask| chosen columns.
        // All minors of order l have both conjugates bounded by NORM^l.
        const int all=(1<<(m+1))-1;
        static K minor[1<<(D+1)];
        minor[0]=1;
        for (int mask=1;mask<all;mask++) {
            int n=bitcount[mask], col=cols[n-1];
            K acc;
            for (int left=mask;left;left&=left-1) {
                int i=first_bit[left];
                K v=r[i]->f[col];
                if (!v.zero()) {
                    K term=v*minor[mask^(1<<i)];
                    acc=(bitcount[left]&1)?acc+term:acc-term;
                }
            }
#ifdef T7_TWO
            constexpr Int limit=1000000000000LL;
            require(abs(acc.a)<=limit && abs(acc.b)<=limit,"minor bound");
#endif
            minor[mask]=acc;
        }
        int s=minor[(1<<m)-1].sign();
        if (!s) return false;
        Form total{};
        for (int i=0;i<=m;i++) {
            K w=minor[all^(1<<i)];
            if ((i+m)%2) w=-w;
            if (w.sign()*s<0) return false;
            total=total+w*r[i]->f;
        }
        for (int j=1;j<=D;j++) if (!total[j].zero()) return false;
        int c=total[0].sign()*s;
        return c<0 || (k==0 && c==0);
    }

    bool close(const Basis&B,int k,bool verify) const {
        if (!verify) return false;
        if (!certificate(B,k,false)) {
            fallback++;
            require(certificate(B,k,true),"invalid exact certificate");
        }
        leaves++;
        return false;
    }

    bool check(Basis& B,int start=1,bool verify=false) const {
        // Dual simplex guides the search. In proof mode, the only route
        // to false is an exact verification of the proposed contradiction.
        for (int iter=0;iter<500;iter++) {
            if (B.x[0][D]<eps) return close(B,0,verify);
            int k=iter?1:start;
            for (;k<size();k++) if (dot(rows[k]->z,B.x[0]) < -eps) break;
            if (k==size()) return true;
            const Vec& r=rows[k]->z;
            double best=0;
            int j=0;
            for (int i=1;i<=D;i++) {
                double c=dot(B.x[i],r);
                if (c<=eps) continue;
                double v=-B.x[i][D]/c;
                if (!j || v<best-eps || (abs(v-best)<=eps && B.tight[i]<B.tight[j]))
                    j=i,best=v;
            }
            if (!j) return close(B,k,verify);
            B.tight[j]=k;
            B.x[j]=(1./dot(B.x[j],r))*B.x[j];
            for (int i=0;i<=D;i++) if (i!=j) B.x[i]=B.x[i]-dot(B.x[i],r)*B.x[j];
        }
        if (verify) throw runtime_error("pivot limit");
        return false;
    }
};

struct Option {
    vector<Rule> rows;
    int mask=0, c=0;
    bool admits(const Vec& x) const {
        for (const Rule& r:rows) if (dot(r.z,x)<-eps) return false;
        return true;
    }
};
using Clause = vector<int>;
using Bits = uint64_t;

#ifndef T7_TWO
struct Orbit {
    vector<int> ids;
    int universe=0;
    struct Pack { Bits use; int rest; };
    vector<Pack> packs;
    void init(const vector<Option>& options) {
        vector<int> anchors;
        for (int i=0;i<int(ids.size());i++) if (!options[ids[i]].c) anchors.push_back(i);
        require(anchors.size()<=12 && ids.size()<=48,"orbit bounds");
        for (int mask=0;mask<(1<<anchors.size());mask++) {
            int used=0;
            Bits use=0;
            for (int i=0;i<int(anchors.size());i++) if (mask&(1<<i)) {
                int k=anchors[i], v=options[ids[k]].mask;
                if (used&v) { used=-1; break; }
                used|=v; use|=Bits(1)<<k;
            }
            if (used>=0) packs.push_back({use,universe^used});
        }
    }
    bool solve(Bits allowed,const vector<Option>& options) const {
        int extra=0;
        for (int i=0;i<int(ids.size());i++) if (allowed&(Bits(1)<<i)) {
            const Option& o=options[ids[i]];
            if (o.c) extra|=o.mask;
        }
        for (const Pack& p:packs)
            if (!(p.use&~allowed) && !(p.rest&~extra)) return true;
        return false;
    }
    bool refute(const Vec& x,const vector<Option>& options,Clause& out) const {
        Bits allowed=0;
        for (int i=0;i<int(ids.size());i++)
            if (options[ids[i]].admits(x)) allowed|=Bits(1)<<i;
        if (solve(allowed,options)) return false;
        for (int i=0;i<int(ids.size());i++) if (!(allowed&(Bits(1)<<i))) {
            Bits enlarged=allowed|(Bits(1)<<i);
            if (solve(enlarged,options)) out.push_back(ids[i]);
            else allowed=enlarged;
        }
        require(!solve(allowed,options),"not an exclusion");
        return true;
    }
};


struct Problem {
    Types p;
    Mat R[4], Rt[4];
    Pt B[4], A=vertex(0);
    vector<Option> options;
    vector<Clause> clauses;
    vector<Orbit> global;
    LP lp;

    Pt post(const Pt&x,int c) const { return c? B[c]+R[c]*(x-A):x; }
    Pt pre(const Pt&y,int c) const { return c? A+Rt[c]*(y-B[c]):y; }

    explicit Problem(Types t):p(t) {
        for (int c=1;c<=3;c++) {
            int g=p[c+3], u=3*c-2;
            R[c]=M[g]; Rt[c]=M[invp[g]];
            B[c]={var(0)-var(u)-var(u+1)-var(u+2),var(u),var(u+1),var(u+2)};
            for (int i=0;i<4;i++) {
                bool strict=false;
                for (int k=1;k<4;k++) if ((R[c][i][k]-R[c][i][0]).sign()<0) strict=true;
                lp.initial.emplace_back(strict?B[c][i]-var(D):B[c][i]);
                lp.initial.emplace_back(var(0)-B[c][i]-var(D));
            }
        }
        lp.prepare();
    }

    // For nearby general points y=Y+t*dr+o(t), check all twelve target
    // labels h*y simultaneously. If fixed, the identity label is already
    // covered by one of the three extra placements.
    void orbit(const Pt& Y,bool fixed,const Pt& dr) {
        Orbit o;
        o.universe=fixed?4094:4095;
        for (int c=0;c<=3;c++) for (int h:H) {
            Option op;
            op.c=c;
            if (c) op.mask=1<<hi[h];
            else for (int k=0;k<4;k++) op.mask|=1<<hi[mult[p[k]][h]];
            if (op.mask&~o.universe) continue;
            op.rows.reserve(15);
            const Pt x=pre(perm(h,Y),c);
            Pt xd=perm(h,dr);
            if (c) xd=Rt[c]*xd;
            for (int j=0;j<=3;j++) if (j!=c) {
                const Pt w=post(x,j), dw=j?R[j]*xd:xd;
                int single=-1;
                for (int i=0;i<4;i++) {
                    bool strict=dw[i][0].sign()<0;
                    op.rows.emplace_back(strict?w[i]-var(D):w[i]);
                    if (strict) single=single==-1?i:4;
                }
                if (single>=0 && single<4 && (j || single))
                    op.rows.emplace_back(var(0)-w[single]-var(D));
            }
            o.ids.push_back(int(options.size()));
            options.push_back(std::move(op));
        }
        o.init(options);
        for (int i=0;i<12;i++) if (o.universe&(1<<i)) {
            Clause z;
            for (int id:o.ids) if (options[id].mask&(1<<i)) z.push_back(id);
            clauses.push_back(std::move(z));
        }
        global.push_back(std::move(o));
    }

    Pt direction(int i=0) const {
        Pt v{};
        v[0]=K(-10007)*var(0);
        v[1+i]=K(9999)*var(0);
        v[1+(i+1)%3]=K(7)*var(0);
        v[1+(i+2)%3]=var(0);
        return v;
    }

    void sample(array<int,4> u) {
        int n=accumulate(u.begin(),u.end(),0);
        require(n>=2 && n<=10 && u[0]>0,"sample");
        Pt y{};
        for (int i=0;i<4;i++) y[i]=K(u[i])*var(0)/n;
        orbit(y,false,direction());
    }

    void prepare() {
        sample({1,1,0,0});
        sample({2,1,0,0});
        sample({1,1,1,0});
        sample({1,1,1,1});
        for (int i=0;i<3;i++) for (int c=1;c<=3;c++) orbit(B[c],true,R[c]*direction(i));
    }

    void expand() {
        for (int n=3;n<=10;n++) for (int a=1;a<n;a++)
        for (int b=0;b<=n-a;b++) for (int c=0;c<=n-a-b;c++) {
            int d=n-a-b-c;
            if (gcd(gcd(a,b),gcd(c,d))>1) continue;
            array<int,4> x={a,b,c,d};
            bool keep=true;
            for (int h:H) {
                array<int,4> z;
                for (int i=0;i<4;i++) z[i]=x[G[h][i]];
                if (z>x) keep=false;
            }
            if (keep) sample(x);
        }
    }

    void push(int id) {
        for (const Rule& r:options[id].rows) lp.rows.push_back(&r);
    }

    bool search(const Basis& B) {
        nodes++;
        int row=lp.size(),best=100,k=-1,samples=0;
        for (int i=0;i<int(clauses.size());i++) {
            bool ok=false;
            for (int id:clauses[i]) if (options[id].admits(B.x[0])) { ok=true; break; }
            if (ok) continue;
            int cand=0;
            for (int id:clauses[i]) {
                Basis F=B;
                push(id);
                if (lp.check(F,row)) cand++;
                lp.pop(row);
                if (k>=0 && cand>=best) break;
            }
            if (k<0 || cand<best) k=i,best=cand;
            if (best<=1 || ++samples>=7) break;
        }
        if (k<0) {
            for (const Orbit& o:global) {
                Clause c;
                if (o.refute(B.x[0],options,c)) {
                    clauses.push_back(std::move(c));
                    return search(B);
                }
            }
            return true;
        }
        // Only the choice of k used floating-point feasibility guesses.
        // Every member of this necessary disjunction now has to be handled.
        int size=int(clauses[k].size());
        for (int i=0;i<size;i++) {
            push(clauses[k][i]);
            Basis F=B;
            bool ok=lp.check(F,row,true) && search(F);
            lp.pop(row);
            if (ok) return true;
        }
        return false;
    }

    bool solve(bool& more) {
        Basis B;
        if (!lp.check(B,1,true)) return false;
        prepare();
        if (!search(B)) return false;
        more=true;
        expand();
        return search(B);
    }
};


#endif
