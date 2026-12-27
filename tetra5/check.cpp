// C++17. Exhaustive checker for the conditional no-go theorem in README.md.
// Variables use the convention (P_j x)_i = x[p_j(i)].  No SAT package needed.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using namespace std;
using Vec = array<int, 4>;
using Maps = array<int, 5>;
vector<Vec> perm;

vector<Vec> orbit(Vec a) {
    vector<Vec> result;
    sort(a.begin(), a.end());
    do { result.push_back(a); } while (next_permutation(a.begin(),a.end()));
    return result;
}

// A nonzero specialization of the determinant modulo a prime suffices.
constexpr int prime = 30011;
int power(int a, int n) {
    int y = 1;
    for (; n; n /= 2, a = a*a % prime)
        if (n & 1) y = y*a % prime;
    return y;
}
int inv[prime];
struct Test {
    vector<Vec> d;
    int n, col[24][24], weight[2][24][5];
    Test(Vec labels, Vec shift): d(orbit(labels)), n(int(d.size())) {
        for (int r=0; r<n; ++r) {
            for (int k=0; k<24; ++k) {
                Vec f{};
                for (int i=0; i<4; ++i) f[perm[k][i]] = d[r][i];
                col[r][k] = int(find(d.begin(),d.end(),f)-d.begin());
                assert(col[r][k] < n);
            }
            int total = accumulate(shift.begin(),shift.end(),0);
            for (int k=0; k<2; ++k) {
                int t = k ? 13 : 7;
                for (int j=0;j<4;++j)
                    weight[k][r][j] = power(t, total*d[r][j]);
                weight[k][r][4] = power(t, inner_product(d[r].begin(),d[r].end(),shift.begin(),0));
            }
        }
    }
    bool nonsingular(const Maps& p, int k) const {
        int a[24][24] = {};
        for (int r=0; r<n; ++r) for (int j=0; j<5; ++j) {
            int& x = a[r][col[r][p[j]]];
            x = (x+weight[k][r][j]) % prime;
        }
        for (int j=0;j<n;++j) {
            int h=j;
            while (h<n && !a[h][j]) ++h;
            if (h==n) return false;
            if (h!=j) swap(a[h],a[j]);
            for (int i=j+1;i<n;++i) if (a[i][j]) {
                int z = a[i][j]*inv[a[j][j]] % prime;
                for (int l=j+1;l<n;++l)
                    a[i][l] = (a[i][l] + (prime-z)*a[j][l]) % prime;
            }
        }
        return true;
    }
    bool passes(const Maps& p) const {
        return !nonsingular(p,0) && !nonsingular(p,1);
    }
};
const Vec D4{0,0,0,1}, D6{0,0,1,1}, D12{0,0,1,11}, D24{0,1,11,37};

bool radial_ok(const Maps& p) {
    Vec labels{};
    for (int i=0;i<4;++i) labels[i]=perm[p[i]][i];
    for (int i:{0,1}) for (int j:{2,3})
        if (labels[i]==labels[j] && find(labels.begin(),labels.end(),i)!=labels.end()) return false;
    return true;
}

vector<Maps> filter(const vector<Maps>& input, Vec d, Vec v) {
    Test test(d,v);
    vector<Maps> output;
    for (const Maps& m:input) if (test.passes(m)) output.push_back(m);
    return output;
}

// Each clause is a sum of Boolean variables equal to 1. Repetitions
// are allowed: if an inverse point is repeated it cannot be selected.
using Clause = vector<int>;
struct ExactOne {
    vector<Clause> clauses;
    vector<vector<int>> incident;
    vector<int> status, trail;
    void add(const Clause& c) {
        for (int x:c) {
            if (x >= int(incident.size())) incident.resize(x+1);
            incident[x].push_back(int(clauses.size()));
        }
        clauses.push_back(c);
    }
    bool put(int x, int value) {
        if (status[x]>=0) return status[x]==value;
        status[x]=value; trail.push_back(x); return true;
    }
    bool force(int i) {
        int yes=0, unset=0, last=-1;
        for (int x:clauses[i]) {
            if (status[x]==1) ++yes;
            if (status[x]<0) { ++unset; last=x; }
        }
        if (yes>1 || yes+unset<1) return false;
        if (yes==1) {
            for (int x:clauses[i]) if (status[x]<0 && !put(x,0)) return false;
        } else if (unset==1) return put(last,1);
        return true;
    }
    bool propagate(size_t from) {
        for (size_t t=from;t<trail.size();++t)
            for (int i:incident[trail[t]]) if (!force(i)) return false;
        return true;
    }
    void undo(size_t mark) {
        while (trail.size()>mark) { status[trail.back()]=-1; trail.pop_back(); }
    }
    bool search(size_t from) {
        if (!propagate(from)) return false;
        // Failed literal probing. Never discard a branch without a conflict.
        // Among unresolved variables prefer the one propagating the most
        // assignments (product of the two branch sizes).
        int x=-1;
        size_t score=0;
        for (int y=0; y<int(status.size()); ++y) {
            if (status[y]>=0 || incident[y].empty()) continue;
            size_t mark=trail.size(), value_score=1;
            for (int v:{1,0}) {
                bool ok=put(y,v) && propagate(mark);
                value_score *= trail.size()-mark;
                undo(mark);
                if (!ok) {
                    if (!put(y,1-v) || !propagate(mark)) return false;
                    value_score=0;
                    break;
                }
            }
            if (value_score>score) { score=value_score; x=y; }
        }
        if (x>=0 && status[x]>=0) {
            x=-1; // subsequent probes may already have assigned the best variable
            for (int y=0; y<int(status.size()); ++y)
                if (status[y]<0 && !incident[y].empty()) { x=y; break; }
        }
        if (x<0) {
            for (const Clause& c:clauses) {
                int sum=0;
                for (int y:c) { assert(status[y]>=0); sum+=status[y]; }
                if (sum!=1) return false;
            }
            return true;
        }
        size_t mark=trail.size();
        for (int value:{1,0}) {
            if (put(x,value) && search(mark)) return true;
            undo(mark);
        }
        return false;
    }
    bool solve() {
        status.assign(incident.size(),-1);
        for (int i=0;i<int(clauses.size());++i) if (!force(i)) return false;
        return search(0);
    }
};

vector<Vec> simplex(int n) {
    vector<Vec> result;
    for (int a=0;a<=n;++a)
    for (int b=0;b<=n-a;++b)
    for (int c=0;c<=n-a-b;++c) result.push_back(Vec{a,b,c,n-a-b-c});
    return result;
}
struct Board {
    int n, radius;
    // Template for each output composition y, each anchor j and permutation.
    // The input integer composition has degree n-1.  Its fractional labels
    // can independently take all 24 values, permuted by the same p_j.
    vector<array<array<int,24>,5>> cells;
    int flags[24][24];
    Board(int n, int radius):n(n),radius(radius) {
        auto src=simplex(n-1), dst=simplex(n);
        for (const Vec& y:dst) {
            if (n-*max_element(y.begin(),y.end())>radius) continue;
            cells.emplace_back();
            for (int j=0;j<5;++j) for (int k=0;k<24;++k) {
                int a=j%4;
                int& id=cells.back()[j][k]; id=-1;
                if (y[a]==0) continue;
                Vec x{};
                for (int i=0;i<4;++i) x[perm[k][i]]=y[i]-(i==a);
                id=int(lower_bound(src.begin(),src.end(),x)-src.begin());
                assert(id<int(src.size()) && src[id]==x);
            }
        }
        for (int f=0;f<24;++f) for (int k=0;k<24;++k) {
            Vec g{};
            for (int i=0;i<4;++i) g[perm[k][i]]=perm[f][i];
            flags[f][k]=int(find(perm.begin(),perm.end(),g)-perm.begin());
            assert(flags[f][k]<24);
        }
    }
    bool possible(const Maps& p) const {
        ExactOne s;
        for (const auto& cell:cells) for (int f=0;f<24;++f) {
            Clause c;
            for (int j=0;j<5;++j) {
                int a=cell[j][p[j]];
                if (a>=0) c.push_back(24*a+flags[f][p[j]]);
            }
            s.add(c);
        }
        return s.solve();
    }
};
vector<Maps> survive(const vector<Maps>& v, int n, int radius) {
    Board b(n,radius);
    vector<Maps> out;
    for (const Maps& p:v) if (b.possible(p)) out.push_back(p);
    cout<<"  n="<<n<<" radius="<<radius<<" : "<<v.size()<<" -> "<<out.size()<<endl;
    return out;
}

int main() {
    // All modular products fit in signed 32-bit integers.
    for (int i=1;i<prime;++i) {
        inv[i]=power(i,prime-2);
        if (i*inv[i]%prime!=1) return 2;
    }
    perm=orbit(Vec{0,1,2,3});
    vector<Maps> all;
    for (int a=0;a<24;++a) for (int b=0;b<24;++b)
    for (int c=0;c<24;++c) for (int d=0;d<24;++d)
        all.push_back(Maps{a,b,c,d,0});
    cout<<"ordered tuples: "<<all.size()<<endl;
    for (Vec v:{Vec{1,1,1,0},Vec{2,1,1,0}}) {
        auto out=filter(all,D4,v);
        cout<<"support 3, representative "<<v[0]<<"11: "<<out.size()<<endl;
        if (!out.empty()) return 3;
    }
    vector<Maps> edge;
    for (const Maps& p:all) if (radial_ok(p)) edge.push_back(p);
    cout<<"support 2, after radial: "<<edge.size()<<endl;
    edge=filter(edge,D4,Vec{1,1,0,0});
    cout<<"  after 4: "<<edge.size()<<endl;
    int cases=0; size_t n6=0,n12=0,n24=0;
    for (int a=1;a<=24;++a) for (int b=1;b<=a;++b) if (gcd(a,b)==1) {
        ++cases;
        Vec v{a,b,0,0};
        auto r=filter(edge,D6,v); n6+=r.size();
        r=filter(r,D12,v); n12+=r.size();
        r=filter(r,D24,v); n24+=r.size();
        if (!r.empty()) return 4;
    }
    cout<<"  ratios="<<cases<<" total survivors 6/12/24: "<<n6<<"/"<<n12<<"/"<<n24<<endl;
    vector<Maps> corner;
    for (const Maps& p:all) if (p[0]!=0) corner.push_back(p);
    Vec v{1,0,0,0};
    cout<<"support 1, distinct: "<<corner.size()<<endl;
    for (Vec d:{D4,D6,D12,D24}) {
        corner=filter(corner,d,v);
        cout<<"  after "<<orbit(d).size()<<": "<<corner.size()<<endl;
    }
    auto common=survive(corner,4,1);
    if (!survive(common,4,4).empty()) return 5;
    auto mid=survive(common,9,4);
    if (!survive(mid,9,9).empty()) return 6;
    auto large=survive(common,14,4);
    if (!survive(large,14,5).empty()) return 7;
    cout<<"PASS"<<endl;
}
