// Finite verification for the two restricted impossibility results in anchors.md.
// Compile with c++ -std=c++17 -O3 connected/anchor_obstruction.cpp -o /tmp/check-anchors
// Run with argument 10, 14, or no argument to check both. No external data or libraries.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace std;
using Four = array<int, 4>;
using Mask = uint64_t;
vector<Four> group;
int product[24][24], inverse[24];

void require(bool good, const char* msg) {
    if (!good) throw runtime_error(msg);
}

int parity(Four p) {
    int z = 0;
    for (int i=0; i<4; ++i)
        for (int j=0; j<i; ++j) z += p[j] > p[i];
    return z % 2;
}

// List A4 first, then the odd permutations. The identity has number zero.
void prepare() {
    for (int s : {0,1}) {
        Four p = {0,1,2,3};
        do {
            if (parity(p) == s) group.push_back(p);
        } while (next_permutation(p.begin(), p.end()));
    }
    for (int g=0; g<24; ++g) for (int h=0; h<24; ++h) {
        Four v;
        for (int j=0; j<4; ++j) v[j] = group[g][group[h][j]];
        int k = int(find(group.begin(), group.end(), v) - group.begin());
        require(k < 24, "group product");
        product[g][h] = k;
        if (k == 0) inverse[g] = h;
    }
}

// Bit number 12*i+g means the motion x -> g(x) + e_i. Every permutation
// g in a motion is even. Read each of the set bits once, in increasing order.
int first(Mask m) { return __builtin_ctzll(m); }
Mask bit(int i) { return Mask(1) << i; }

struct Matrix4 {
    int m[4][4]{};
    Matrix4 operator+(const Matrix4& b) const {
        Matrix4 a;
        for (int i=0; i<4; ++i) for (int j=0; j<4; ++j)
            a.m[i][j] = m[i][j] + b.m[i][j];
        return a;
    }
    int minor(int i, int j, int a, int b) const {
        return m[i][a]*m[j][b] - m[i][b]*m[j][a];
    }
    bool singular() const {
        return minor(0,1,0,1)*minor(2,3,2,3) - minor(0,1,0,2)*minor(2,3,1,3)
             + minor(0,1,0,3)*minor(2,3,1,2) + minor(0,1,1,2)*minor(2,3,0,3)
             - minor(0,1,1,3)*minor(2,3,0,2) + minor(0,1,2,3)*minor(2,3,0,1) == 0;
    }
};

struct Bundle {
    Mask mask = 0;
    Matrix4 sum;
    // Restriction of sum to the hyperplane with coordinate sum zero
    // in the basis e_0-e_3, e_1-e_3, e_2-e_3.
    array<int,9> small{};
    void add(int i, int g) {
        mask |= bit(12*i + g);
        for (int j=0; j<4; ++j) ++sum.m[group[g][j]][j];
        for (int a=0; a<3; ++a) for (int b=0; b<3; ++b)
            small[3*a+b] += int(a == group[g][b]) - int(a == group[g][3]);
    }
    Bundle operator+(const Bundle& b) const {
        Bundle a;
        a.mask = mask | b.mask;
        a.sum = sum + b.sum;
        for (int j=0; j<9; ++j) a.small[j] = small[j]+b.small[j];
        return a;
    }
    bool singular_sum(const Bundle& y) const {
        array<int,9> t;
        for (int j=0; j<9; ++j) t[j] = small[j] + y.small[j];
        auto [a,b,c,d,e,f,g,h,i] = t;
        return a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g) == 0;
    }
};

vector<Bundle> bundles[4][13];

void prepare_bundles() {
    for (int i=0; i<4; ++i) {
        for (int m=1; m<4096; ++m) {
            // The first bin contains the identity.
            if (i == 0 && !(m & 1)) continue;
            Bundle a;
            for (int g=0; g<12; ++g) if (m & (1<<g)) a.add(i,g);
            bundles[i][__builtin_popcount(m)].push_back(a);
        }
    }
}

// At depth zero there are exactly twelve target ranks. Enumerate all ways
// to cover them disjointly from the twelve possible source ranks.
bool corner(const int w[12], int used=0) {
    if (used == 4095) return true;
    int x = 1 << first(4095 ^ used);
    for (int q=0; q<12; ++q)
        if ((w[q]&x) && !(w[q]&used) && corner(w, used|w[q])) return true;
    return false;
}

// Additional 4 by 4 tests with one variable equal to 2,3,4,5.
bool necessary(Mask m, Matrix4 z) {
    int w[12]{};
    Matrix4 extra;
    for (; m; m &= m-1) {
        int b=first(m), i=b/12, g=b%12, j=group[inverse[g]][i];
        ++extra.m[i][j];
        for (int q=0; q<12; ++q)
            if (group[q][0] == j) w[q] |= 1 << product[g][q];
    }
    for (int t=2; t<=5; ++t) {
        z = z + extra;
        if (!z.singular()) return false;
    }
    return corner(w);
}

// Discard a prefix only if a relabelling preserving its set of bins and
// all bin sizes makes that prefix strictly smaller in lexicographic order.
bool canonical(Mask m, const Four& d, int prefix) {
    for (int h=0; h<24; ++h) {
        bool allowed = true;
        for (int i=0; i<4; ++i) {
            int j=group[h][i];
            if (d[i]!=d[j] || (i<prefix)!=(j<prefix)) allowed=false;
        }
        if (!allowed) continue;
        int i = group[inverse[h]][0];
        Mask left = (m >> (12*i)) & 4095;
        for (; left; left &= left-1) {
            int r = inverse[product[h][first(left)]];
            if (h==0 && r==0) continue;
            Mask alt = 0;
            for (Mask a=m; a; a &= a-1) {
                int b = first(a);
                int p = product[h][product[b%12][r]];
                alt |= bit(12*group[h][b/12] + p);
            }
            Mask diff = alt ^ m;
            if (diff && (alt & bit(first(diff)))) return false;
        }
    }
    return true;
}

struct Enumeration {
    uint64_t total=0, det=0, corner_pass=0;
    vector<Mask> survivors;
    void test(const Bundle& a, const Bundle& b, const Four& d) {
        ++total;
        if (!a.singular_sum(b)) return;
        ++det;
        Mask m = a.mask|b.mask;
        if (!necessary(m, a.sum+b.sum)) return;
        ++corner_pass;
        if (!canonical(m,d,4)) return;
        survivors.push_back(m);
    }
    void enumerate(int k) {
        for (int i=1; 4*i<=k; ++i) for (int j=i; i+3*j<=k; ++j)
        for (int l=j; i+j+2*l<=k; ++l) {
            Four d={i,j,l,k-i-j-l};
            for (const auto& a:bundles[0][d[0]]) {
                if (!canonical(a.mask,d,1)) continue;
                for (const auto& b:bundles[1][d[1]]) {
                    Bundle ab = a+b;
                    if (!canonical(ab.mask,d,2)) continue;
                    for (const auto& c:bundles[2][d[2]]) {
                        Bundle abc = ab+c;
                        for (const auto& t:bundles[3][d[3]]) test(abc,t,d);
                    }
                }
            }
        }
        cout<<"k="<<k<<": tested "<<total<<", singular "<<det
            <<", corner "<<corner_pass<<", canonical "<<survivors.size()<<endl;
    }
};

// Exact cover. Every equation asks for exactly one of its variables to be true.
// Return -1 if a node budget is exhausted. Such tables must survive this test.
struct ExactCover {
    vector<vector<int>> rows, incidence;
    vector<int> value, trail;
    int budget;
    ExactCover(int columns, int equations, int limit)
        : rows(equations), incidence(columns), value(columns,-1), budget(limit) {}
    void add(int row, int x) {
        rows[row].push_back(x);
        incidence[x].push_back(row);
    }
    void assign(int x, int v) {
        require(value[x]==-1, "value assigned twice");
        value[x]=v;
        trail.push_back(x);
    }
    bool inspect(int i) {
        int ones=0, free=0, last=-1;
        for (int x:rows[i]) {
            if (value[x]==1) ++ones;
            if (value[x]==-1) { ++free; last=x; }
        }
        if (ones>1 || ones+free==0) return false;
        if (ones==1) {
            for (int x:rows[i]) if (value[x]==-1) assign(x,0);
        } else if (free==1) assign(last,1);
        return true;
    }
    bool propagate(size_t pos) {
        for (; pos<trail.size(); ++pos)
            for (int r:incidence[trail[pos]]) if (!inspect(r)) return false;
        return true;
    }
    int branch() {
        if (budget==0) return -1;
        --budget;
        int best=-1, count=100;
        for (int r=0; r<int(rows.size()); ++r) {
            int free=0;
            for (int x:rows[r]) if (value[x]==-1) ++free;
            if (free && free<count) {
                count=free;
                best=r;
                if (count==2) break;
            }
        }
        if (best==-1) return 1;
        size_t mark=trail.size();
        for (int x:rows[best]) if (value[x]==-1) {
            assign(x,1);
            if (propagate(mark)) {
                int answer=branch();
                if (answer) return answer;
            }
            while (trail.size()>mark) {
                value[trail.back()]=-1;
                trail.pop_back();
            }
        }
        return 0;
    }
    int solve() {
        for (int i=0; i<int(rows.size()); ++i) if (!inspect(i)) return 0;
        if (!propagate(0)) return 0;
        return branch();
    }
};

struct Patch {
    int sources=0;
    vector<Four> lower;
    Patch(int n, int depth) {
        map<Four,int> idx;
        for (int a=0; a<=depth; ++a) for (int b=0; b<=a; ++b)
        for (int c=0; c<=a-b; ++c) {
            Four x={n-a,b,c,a-b-c}, nbr;
            for (int i=0; i<4; ++i) {
                nbr[i]=-1;
                if (x[i]==0) continue;
                --x[i];
                auto res=idx.emplace(x,sources);
                if (res.second) ++sources;
                nbr[i]=res.first->second;
                ++x[i];
            }
            lower.push_back(nbr);
        }
    }
    int solve(Mask m, int limit) const {
        ExactCover solver(12*sources,12*int(lower.size()),limit);
        int row=0;
        for (const Four& nbr:lower) for (int p=0; p<12; ++p,++row) {
            for (Mask a=m; a; a &= a-1) {
                int b=first(a), i=b/12, g=b%12;
                int source=nbr[group[inverse[p]][i]];
                if (source>=0) solver.add(row,12*source+product[inverse[g]][p]);
            }
        }
        return solver.solve();
    }
};

void test_patch(vector<Mask>& tables, int n, int depth, int budget) {
    require(depth<=n, "bad depth");
    Patch board(n,depth);
    vector<Mask> kept;
    int unknown=0;
    for (Mask m:tables) {
        int answer=board.solve(m,budget);
        if (answer) kept.push_back(m);
        if (answer<0) ++unknown;
    }
    tables.swap(kept);
    cout<<"  n="<<n<<" depth="<<depth<<" kept="<<tables.size()
        <<" (including "<<unknown<<" unknown)"<<endl;
}

void verify(int k) {
    Enumeration search;
    search.enumerate(k);
    auto tables=search.survivors;
    if (k==10) {
        auto short_tables=tables;
        for (int r=1; r<=4; ++r) test_patch(short_tables,4,r,2000);
        test_patch(short_tables,3,3,10000);
        require(short_tables.empty(), "unresolved small table");
        // Patches of depth 8 coincide for all n >= 9.
        for (int r=1; r<=8; ++r) test_patch(tables,9,r,25000);
    } else {
        // Patches of depth 5 coincide for all n >= 6.
        for (int r=1; r<=5; ++r) test_patch(tables,6,r,500);
    }
    require(tables.empty(), "unresolved large table");
    cout<<"PASS k="<<k<<endl;
}
} // namespace

int main(int argc, char** argv) {
    prepare();
    prepare_bundles();
    if (argc==1) {
        verify(10);
        verify(14);
    } else {
        int k = stoi(argv[1]);
        require(k==10 || k==14, "expected 10 or 14");
        verify(k);
    }
}
