// Finite part of the classification in anchors.md. Standard C++17.
// p[i] is the destination of coordinate i. The 24 permutations are in lexicographic order.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>
using namespace std;
using V = array<int,4>;
using Seven = array<int,7>;
using Family = pair<Seven,Seven>;
vector<V> perm;
int mul[24][24], inverse_id[24];

void prepare() {
    V v = {0,1,2,3};
    do { perm.push_back(v); } while (next_permutation(v.begin(), v.end()));
    for (int i=0; i<24; ++i) for (int j=0; j<24; ++j) {
        for (int k=0; k<4; ++k) v[k] = perm[i][perm[j][k]];
        mul[i][j] = int(find(perm.begin(),perm.end(),v)-perm.begin());
        if (mul[i][j]==0) inverse_id[i]=j;
    }
}

// All entries lie in [0,35]. Even 24*35^4 fits in a signed 32-bit integer.
int det(int a[4][4]) {
    int result=0;
    // Laplace expansion in the first two rows.
    for (int i=0; i<4; ++i) for (int j=i+1; j<4; ++j) {
        int k=0, l=3;
        while (k==i || k==j) ++k;
        while (l==i || l==j) --l;
        int d=(a[0][i]*a[1][j]-a[0][j]*a[1][i])*(a[2][k]*a[3][l]-a[2][l]*a[3][k]);
        result += ((i+j)%2 ? d : -d);
    }
    return result;
}
bool singular(const Seven& p, const Seven& a) {
    int b[4][4]={};
    for (int t=0; t<7; ++t) for (int h=0; h<4; ++h) ++b[perm[p[t]][h]][h];
    for (int x=1; x<=5; ++x) {
        if (det(b)) return false;
        if (x<5) for (int t=0; t<7; ++t) ++b[a[t]][perm[inverse_id[p[t]]][a[t]]];
    }
    return true;
}

// Renumber the target coordinates, then use the unique map at vertex 0
// to renumber the source coordinates. Within equal anchors sort the motions.
bool canonical(const Seven& p, const Seven& a) {
    for (int h=1; h<24; ++h) {
        Seven dest{}, q{};
        for (int j=0; j<7; ++j) dest[j]=perm[h][a[j]];
        Seven ad=dest;
        sort(ad.begin(),ad.end());
        if (ad!=a) continue;
        int j0=int(find(dest.begin(),dest.end(),0)-dest.begin());
        int u=inverse_id[mul[h][p[j0]]];
        int start=0;
        for (int i=0; i<4; ++i) {
            int stop=start;
            for (int j=0; j<7; ++j) if (dest[j]==i) q[stop++]=mul[h][mul[p[j]][u]];
            sort(q.begin()+start,q.begin()+stop);
            start=stop;
        }
        if (q<p) return false;
    }
    return true;
}

size_t count_all=0, count_det=0;
vector<Family> pool;
void enumerate(Seven& p, const Seven& a, int i) {
    if (i==7) {
        ++count_all;
        if (!singular(p,a)) return;
        ++count_det;
        if (canonical(p,a)) pool.emplace_back(p,a);
        return;
    }
    int start=(a[i]==a[i-1] ? p[i-1]+1 : 0);
    for (int j=start; j<24; ++j) {
        p[i]=j;
        enumerate(p,a,i+1);
    }
}

// Every constraint says that exactly one of the given variables must be 1.
// A return value of false proves impossibility. A true value says only that
// the tests did not find a contradiction.
struct System {
    vector<vector<int>> clauses, incident;
    vector<int> trail;
    vector<int> value;
    explicit System(int n): incident(n), value(n,-1) {}
    void add(const vector<int>& c) {
        for (int x:c) incident[x].push_back(int(clauses.size()));
        clauses.push_back(c);
    }
    void fix(int x, int b) {
        if (value[x]!=-1) throw logic_error("not free");
        value[x]=b;
        trail.push_back(x);
    }
    bool check(int i) {
        int ones=0, free=0, last=-1;
        for (int x:clauses[i]) {
            if (value[x]==1) ++ones;
            if (value[x]==-1) { ++free; last=x; }
        }
        if (ones>1 || ones+free==0) return false;
        if (ones==1) {
            for (int x:clauses[i]) if (value[x]==-1) fix(x,0);
        } else if (free==1) fix(last,1);
        return true;
    }
    bool propagate(size_t start) {
        for (size_t j=start; j<trail.size(); ++j)
            for (int i:incident[trail[j]]) if (!check(i)) return false;
        return true;
    }
    bool passes(bool probe) {
        for (int i=0; i<int(clauses.size()); ++i) if (!check(i)) return false;
        if (!propagate(0)) return false;
        if (!probe) return true;
        for (int x=0; x<int(value.size()); ++x) if (value[x]==-1) {
            for (int b:{0,1}) {
                size_t start=trail.size();
                fix(x,b);
                bool ok=propagate(start);
                while (trail.size()>start) {
                    value[trail.back()]=-1;
                    trail.pop_back();
                }
                if (!ok) {
                    fix(x,1-b);
                    if (!propagate(start)) return false;
                    break;
                }
            }
        }
        return true;
    }
};

// Consider only target integer parts x with x_0 >= n-radius. For each x,
// lower[x][i] is the index of the source x-e_i (or -1 if x_i=0).
struct Corner {
    vector<V> lower;
    int num_sources;
    Corner(int n, int radius) {
        map<V,int> index;
        for (int r=0; r<=radius; ++r) for (int b=0; b<=r; ++b)
            for (int c=0; c<=r-b; ++c) {
                V x={n-r,b,c,r-b-c}, row{};
                for (int i=0; i<4; ++i) {
                    row[i]=-1;
                    if (x[i]) {
                        --x[i];
                        row[i]=index.emplace(x,int(index.size())).first->second;
                        ++x[i];
                    }
                }
                lower.push_back(row);
            }
        num_sources=int(index.size());
    }
    bool accept(const Seven& p, const Seven& a, bool probe) const {
        System system(24*num_sources);
        vector<int> c;
        for (const V& row:lower) for (int g=0; g<24; ++g) {
            c.clear();
            for (int j=0; j<7; ++j) {
                int i=perm[inverse_id[g]][a[j]];
                if (row[i]>=0) c.push_back(24*row[i]+mul[inverse_id[p[j]]][g]);
            }
            system.add(c);
        }
        return system.passes(probe);
    }
};

void test(int n, int r, bool probe, size_t expected) {
    Corner corner(n,r);
    vector<Family> out;
    for (const auto& f:pool) if (corner.accept(f.first,f.second,probe)) out.push_back(f);
    cout<<"n="<<n<<" R="<<r<<" probe="<<probe<<"   "<<pool.size()<<" -> "<<out.size()<<'\n';
    pool.swap(out);
    if (pool.size()!=expected) throw logic_error("unexpected count");
}

int main() {
    prepare();
    Seven p{};
    for (Seven a: vector<Seven>{{0,1,2,3,3,3,3},{0,1,2,2,3,3,3},{0,1,1,2,2,3,3}})
        enumerate(p,a,1);
    cout<<"total="<<count_all<<" singular="<<count_det<<" canonical="<<pool.size()<<'\n';
    if (count_all!=40552128 || count_det!=461898 || pool.size()!=111493)
        throw logic_error("enumeration");
    test(6,1,false,2171);
    test(6,2,false,232);
    test(6,2,true,109);
    test(6,3,true,6);
    auto saved=pool;
    cout<<"m=7\n";
    test(4,4,true,4);
    test(5,5,true,0);
    pool=saved;
    cout<<"m>=14\n";
    test(13,7,true,4);
    test(13,9,true,2);
    for (const auto& [q,a]:pool) {
        for (int j=0; j<7; ++j) {
            cout<<" "<<a[j]<<".";
            for (int z:perm[q[j]]) cout<<z;
        }
        cout<<'\n';
    }
    cout<<"PASS\n";
}
