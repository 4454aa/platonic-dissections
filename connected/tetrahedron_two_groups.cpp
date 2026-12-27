// Finite checks in tetrahedron-two-groups.md. Compile with GCC or Clang, C++17.
// No external libraries, files, solver, or floating point operations.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace std;
using V = array<int,4>;
using Table = vector<int>;
using Tables = vector<Table>;

void require(bool ok, const char* message) {
    if (!ok) throw runtime_error(message);
}

// Even permutations on the four coordinates. p[i] is the destination of i.
vector<V> perm;
int product[12][12];
void prepare() {
    V p={0,1,2,3};
    do {
        int s=1;
        for (int i=0; i<4; ++i) for (int j=0; j<i; ++j)
            if (p[j]>p[i]) s=-s;
        if(s==1)perm.push_back(p);
    } while (next_permutation(p.begin(),p.end()));
    for (int g=0; g<12; ++g) for (int h=0; h<12; ++h) {
        for (int j=0; j<4; ++j) p[j]=perm[g][perm[h][j]];
        int id=int(find(perm.begin(),perm.end(),p)-perm.begin());
        require(id<12, "missing product");
        product[g][h]=id;
    }
}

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

// Parameters (a,b) represented by (a*d,b*d,d) with integer entries.
// A cell is the relative interior of a triangle, segment, or point.
// A position is an affine function, stored by its last three coordinates (the first entry is unused)
// at each vertex, scaled by that vertex's denominator.
using Parameter = array<int,3>;
using Region = vector<Parameter>;
using Position = array<int,12>;

Position step(Position x,const Position& v,int s) {
    for (int i=0;i<12;++i) x[i]+=s*v[i];
    return x;
}

struct Patch {
    Region region;
    int count, cap;
    Position shift[12]{};
    vector<array<int,3>> edges;
    vector<Position> points;
    map<Position,int> index;
    bool known(const Position& x) const {
        for (int r=0; r<count; ++r) {
            int sum=0;
            for (int j=1;j<4;++j) {
                if (x[4*r+j]<0) return false;
                sum+=x[4*r+j];
            }
            if (sum>cap*region[r][2]) return false;
        }
        return true;
    }
    bool possible(const Position& x,int q) const {
        // Test the three lateral coordinates of q*x - e_0. The first
        // coordinate in the unpermuted frame is left unconstrained.
        for (int i=1;i<4;++i) {
            bool pos=false,neg=false;
            for (int r=0;r<count;++r) {
                int y=x[4*r+i]-(perm[q][i]==0 ? region[r][2] : 0);
                if (y>0) pos=true;
                if (y<0) neg=true;
            }
            if (neg && !pos) return false;
        }
        return true;
    }
    void put(const Position& x) {
        if (known(x) && index.emplace(x,int(points.size())).second) points.push_back(x);
    }
    Patch(const Region& c,int depth,int max_sum)
        : region(c),count(int(c.size())),cap(max_sum) {
        for (int q=0;q<12;++q) for (int r=0;r<count;++r) {
            auto [a,b,d]=region[r];
            V v={-d,a,b,d-a-b};
            for (int i=1;i<4;++i) shift[q][4*r+i]=v[perm[q][i]];
        }
        put(Position{});
        if (cap>1) {
            for (int i=1;i<=3;++i) for (int a=1;a<=3;++a) for (int b=0;b<a;++b) {
                Position p{};
                for (int r=0;r<count;++r) {
                    auto [u,v,z]=region[r];
                    V y={0,u,v,z-u-v};
                    p[4*r+i]=y[a]-y[b];
                }
                put(p);
            }
        }
        int first=0;
        for (int i=0;i<depth;++i) {
            int last=int(points.size());
            for (int j=first;j<last;++j) for (const auto& d:shift)
                for (int s:{-1,1}) put(step(points[j],d,s));
            first=last;
        }
        for (int i=0;i<int(points.size());++i) for (int q=0;q<12;++q) {
            const Position& p=points[i];
            if (possible(p,q)) {
                auto y=step(p,shift[q],1);
                edges.push_back({i,index.count(y)?index.at(y):-1,q});
            }
            auto y=step(p,shift[q],-1);
            if (possible(y,q) && !index.count(y)) edges.push_back({-1,i,q});
        }
    }

    // Special point B, integer grid, actual board parameter n and depth.
    Patch(int n,int depth) : count(0),cap(0) {
        vector<V> xs;
        map<V,int> ids;
        for (int i=0;i<=depth;++i) for (int j=0;j<=i;++j)
        for (int t=0;t<=i-j;++t) {
            V y={n-i,j,t,i-j-t};
            ids[y]=int(xs.size());
            xs.push_back(y);
        }
        points.resize(xs.size());
        V v={-2,0,1,1};
        for (int ix=0;ix<int(xs.size());++ix) for (int q=0;q<12;++q) {
            V x=xs[ix], y=x, z=x;
            for (int i=0;i<4;++i) {
                y[i]+=v[perm[q][i]];
                z[i]-=v[perm[q][i]];
            }
            if (*min_element(y.begin(),y.end())>=0)
                edges.push_back({ix,ids.count(y)?ids.at(y):-1,q});
            if (*min_element(z.begin(),z.end())>=0 && !ids.count(z))
                edges.push_back({-1,ix,q});
        }
    }

    int solve(const Table& table,int h) const {
        ExactCover solver(int(edges.size()),12*int(points.size()),5000);
        for (int i=0;i<int(edges.size());++i) {
            auto [a,b,q]=edges[i];
            if (a>=0) for (int j=0;j<h;++j) solver.add(12*a+product[table[j]][q],i);
            if (b>=0) for (int j=h;j<int(table.size());++j)
                solver.add(12*b+product[table[j]][q],i);
        }
        return solver.solve();
    }
    void filter(Tables& pool,int h) const {
        Tables kept;
        for (const auto& t:pool) if (solve(t,h)!=0) kept.push_back(t);
        pool.swap(kept);
        cout<<" "<<pool.size()<<"["<<points.size()<<"]";
    }
};

Tables enumerate(int h,int k) {
    Tables result;
    for (int i=0;i<4096;++i) {
        if (__builtin_popcount(i)!=h || !(i&1)) continue;
        Table first;
        int slots=0;
        for (int j=0;j<12;++j) if ((i>>j)&1) {
            first.push_back(j);
            slots|=1<<perm[j][0];
        }
        if (slots!=15) continue;
        for (int m=0;m<4096;++m) {
            if (__builtin_popcount(m)!=k-h) continue;
            Table t=first;
            for (int j=0;j<12;++j) if ((m>>j)&1) t.push_back(j);
            result.push_back(t);
        }
    }
    return result;
}

void verify(int k,int h) {
    const Tables tables=enumerate(h,k);
    cout<<"k="<<k<<" h="<<h<<" tables="<<tables.size()<<endl;
    const Parameter A={0,0,1},B={0,1,2},C={1,1,3};
    const vector<pair<string,Region>> cases={
        {"ABC",{A,B,C}},{"AB",{A,B}},{"AC",{A,C}},{"BC",{B,C}},{"B",{B}},{"C",{C}}};
    for (const auto& [tag,r]:cases) {
        if (k==10 && tag=="B") {
            for (int n:{4,9}) {
                auto pool=tables;
                cout<<"  B n="<<n<<" kept";
                for (int depth=3;depth<=min(n,7) && !pool.empty();++depth)
                    Patch(n,depth).filter(pool,h);
                cout<<endl;
                require(pool.empty(),"unresolved integer case");
            }
            continue;
        }
        auto pool=tables;
        cout<<"  "<<tag<<" kept";
        for (int depth=1;depth<=2 && !pool.empty();++depth)
            Patch(r,depth,tag=="AB"?1:2).filter(pool,h);
        cout<<endl;
        if (h==12 && (tag=="B" || tag=="BC")) {
            require(pool.size()==12,"unexpected number of exceptions");
            for (const auto& t:pool) {
                int p=t[12], q=t[13], inv=0;
                while (product[p][inv]!=0) ++inv;
                int rel=product[inv][q];
                require(product[rel][rel]==0 && perm[rel][0]>=2,
                        "unexpected relative motion");
            }
        } else require(pool.empty(),"unresolved real parameter");
    }
}
} // namespace

int main() {
    prepare();
    verify(10,4);
    verify(14,4);
    verify(14,12);
    cout<<"PASS restricted T10 and T14 tests."<<endl;
}
