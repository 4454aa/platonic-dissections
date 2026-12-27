// Finite checks in O7-obstruction.md. Compile with GCC or Clang, C++17.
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
using Table = array<int,7>;
using Tables = vector<Table>;

void require(bool ok, const char* message) {
    if (!ok) throw runtime_error(message);
}

// A permutation p stands for the linear map x -> sign(p) * p(x),
// using coordinates centred at the centre of the octahedron.
vector<V> perm;
int sign_of[24], product[24][24];
void prepare() {
    V p={0,1,2,3};
    do {
        int s=1;
        for (int i=0; i<4; ++i) for (int j=0; j<i; ++j)
            if (p[j]>p[i]) s=-s;
        sign_of[perm.size()]=s;
        perm.push_back(p);
    } while (next_permutation(p.begin(),p.end()));
    for (int g=0; g<24; ++g) for (int h=0; h<24; ++h) {
        for (int j=0; j<4; ++j) p[j]=perm[g][perm[h][j]];
        int id=int(find(perm.begin(),perm.end(),p)-perm.begin());
        require(id<24, "missing product");
        product[g][h]=id;
    }
}

int determinant(const array<V,4>& z) {
    int val=0;
    for (int g=0; g<24; ++g) {
        int t=sign_of[g];
        for (int j=0; j<4; ++j) t*=z[perm[g][j]][j];
        val+=t;
    }
    return val;
}

bool singular(const Table& table) {
    // The sum on eight signed directions at frequency zero splits
    // over the symmetric and antisymmetric subspaces.
    array<V,4> even{}, odd{};
    for (int g:table) for (int j=0; j<4; ++j) {
        ++even[perm[g][j]][j];
        odd[perm[g][j]][j]+=sign_of[g];
    }
    return determinant(even)==0 || determinant(odd)==0;
}

// Corner test. The two lists contain all q whose tangent displacement
// (+ for the first group, - for the second) is nonnegative.
using Bits = unsigned;
constexpr Bits full=(1u<<24)-1;
bool cover(const Bits* masks,int count,Bits used=0) {
    if (used==full) return true;
    Bits first=(full^used)&(0u-(full^used));
    for (int i=0;i<count;++i)
        if ((first&masks[i]) && !(used&masks[i]) && cover(masks,count,used|masks[i]))
            return true;
    return false;
}

struct CandidateTables {
    int h;
    vector<int> outward, inward;
    Table table{};
    Tables kept;
    int tested=0, corner_count=0;
    bool corner() const {
        Bits masks[48]{}, combined=0;
        int count=0;
        for (int type=0; type<2; ++type) {
            for (int q:type ? inward : outward) {
                for (int j=type?h:0; j<(type?7:h); ++j)
                    masks[count]|=1u<<product[table[j]][q];
                combined|=masks[count++];
            }
        }
        return combined==full && cover(masks,count);
    }
    void generate(int pos) {
        if (pos==7) {
            ++tested;
            if (corner()) {
                ++corner_count;
                if (singular(table)) kept.push_back(table);
            }
            return;
        }
        // Each group is sorted independently. The first element is
        // normalized to the identity by applying an inverse on the left.
        int lo=pos==h ? 0 : table[pos-1]+1;
        int hi=24-(pos<h ? h : 7)+pos;
        for (int g=lo;g<=hi;++g) {
            table[pos]=g;
            generate(pos+1);
        }
    }
    CandidateTables(int first_size,bool special) : h(first_size) {
        // A or the remaining parameter triangle. In the latter case a>0
        // and the two positive coordinates must both be on the right side.
        V v=special ? V{0,1,0,-1} : V{1,1,-1,-1};
        for (int q=0; q<24; ++q) {
            bool plus=true, minus=true;
            for (int i=0; i<4; ++i) {
                int u=(i<2?1:-1)*sign_of[q]*v[perm[q][i]];
                if (u<0) plus=false;
                if (u>0) minus=false;
            }
            if (plus) outward.push_back(q);
            if (minus) inward.push_back(q);
        }
        generate(1);
        cout<<(special?"A":"other")<<" h="<<h<<" enumerated="<<tested
            <<" corner="<<corner_count<<" singular="<<kept.size()<<endl;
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

// Parameters (a,c) represented by (a*d,c*d,d) with integer entries.
// A cell is the relative interior of a triangle, segment, or point.
// A position is an affine function, stored by its four tangent coordinates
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
    Position shift[24]{};
    vector<Position> positions;
    map<Position,int> index;
    vector<array<int,3>> edges;
    bool known(const Position& x) const {
        for (int r=0; r<int(region.size()); ++r) for (int i=0; i<4; ++i)
            if (x[4*r+i]<0 || x[4*r+i]>region[r][2]) return false;
        return true;
    }
    bool possible(const Position& x) const {
        // Exclude a point only if a coordinate is nonpositive at every
        // vertex and strictly negative at one. Then it is strictly negative
        // throughout the relative interior.
        for (int i=0; i<4; ++i) {
            bool negative=false, positive=false;
            for (int r=0; r<int(region.size()); ++r) {
                if (x[4*r+i]<0) negative=true;
                if (x[4*r+i]>0) positive=true;
            }
            if (negative && !positive) return false;
        }
        return true;
    }
    void insert(const Position& x) {
        if (index.emplace(x,int(positions.size())).second) positions.push_back(x);
    }
    Patch(const Region& r,int depth,bool extra,bool grid) : region(r) {
        for (int q=0;q<24;++q) for (int j=0;j<int(region.size());++j) {
            auto [a,c,d]=region[j];
            V v={a,d-a,-c,c-d};
            for (int i=0;i<4;++i)
                shift[q][4*j+i]=(i<2?1:-1)*sign_of[q]*v[perm[q][i]];
        }
        if (grid) {
            // For A and C, the size in these scaled coordinates is at least 7.
            for (int d=0;d<=depth;++d) for (int a=0;a<=d;++a)
            for (int b=0;b<=d;++b) insert(Position{a,d-a,b,d-b});
        } else {
            insert(Position{});
            if (extra) {
                for (int i=0;i<2;++i) for (int k=2;k<4;++k) for (int col:{0,2}) {
                    Position x{};
                    for (int j=0;j<int(region.size());++j)
                        x[4*j+i]=x[4*j+k]=region[j][col];
                    insert(x);
                }
            }
            int start=0;
            for (int layer=0;layer<depth;++layer) {
                int end=int(positions.size());
                for (int t=start;t<end;++t) for (const auto& v:shift)
                for (int s:{1,-1}) {
                    Position x=step(positions[t],v,s);
                    if (known(x)) insert(x);
                }
                start=end;
            }
        }
        for (int t=0; t<int(positions.size()); ++t) for (int q=0; q<24; ++q) {
            Position x=step(positions[t],shift[q],1);
            if (possible(x)) edges.push_back({t,index.count(x)?index.at(x):-1,q});
            x=step(positions[t],shift[q],-1);
            if (possible(x) && !index.count(x)) edges.push_back({-1,t,q});
        }
    }
    int solve(const Table& table,int h) const {
        ExactCover solver(int(edges.size()),24*int(positions.size()),5000);
        for (int id=0; id<int(edges.size()); ++id) {
            auto [i,j,q]=edges[id];
            if (i>=0) for (int k=0;k<h;++k) solver.add(24*i+product[table[k]][q],id);
            if (j>=0) for (int k=h;k<7;++k) solver.add(24*j+product[table[k]][q],id);
        }
        return solver.solve();
    }
};

void check(const CandidateTables& source,const string& tag,const Region& region) {
    if (source.kept.empty()) return;
    Tables pool=source.kept;
    bool grid=tag=="A" || tag=="C";
    cout<<"  "<<tag<<" kept";
    for (int layer=1; layer<=3 && !pool.empty(); ++layer) {
        bool extra=tag=="AC" && layer==3;
        Patch patch(region,extra?2:layer,extra,grid);
        Tables next;
        for (const auto& table:pool) {
            int answer=patch.solve(table,source.h);
            if (answer) next.push_back(table); // a timeout never rejects a table
        }
        pool.swap(next);
        cout<<" "<<pool.size()<<"["<<patch.positions.size()<<"]";
    }
    cout<<endl;
    require(pool.empty(),"unresolved action table");
}
} // namespace

int main() {
    prepare();
    Parameter A={0,0,1}, B={1,0,2}, C={1,1,2};
    for (int h=1;h<=3;++h) {
        CandidateTables other(h,false);
        check(other,"ABC",{A,B,C});
        check(other,"AB",{A,B});
        check(other,"BC",{B,C});
        check(other,"AC",{A,C});
        check(other,"B",{B});
        check(other,"C",{C});
        CandidateTables special(h,true);
        check(special,"A",{A});
    }
    cout<<"PASS all two-group proper octahedral 7-tables excluded."<<endl;
}
