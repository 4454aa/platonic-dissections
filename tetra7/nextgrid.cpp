// Exclude all nonvertex, nonmidpoint motions on the denominator-21 grid.
// Standard C++17. See nextgrid.md.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;

namespace {
using Four=array<int,4>;
using Seven=array<int,7>;
constexpr int n=18;
constexpr int T=1330; // binomial(21,3)
constexpr int U=816;  // binomial(18,3), the largest source layer used here
using State=array<signed char,U>;
using Forward=array<int,U>;
using Backward=array<int,T>;
vector<Four> group,targets;
int first[128];

void require(bool ok) {
    if (!ok) throw logic_error("verification failed");
}
vector<Four> cells(int size) {
    vector<Four> v;
    for (int i=0;i<=size;++i) for (int j=0;j<=size-i;++j) for (int k=0;k<=size-i-j;++k)
        v.push_back({i,j,k,size-i-j-k});
    return v;
}
int id(const vector<Four>& a,const Four& x) {
    auto it=lower_bound(a.begin(),a.end(),x);
    require(it!=a.end() && *it==x);
    return int(it-a.begin());
}

// Final label test: each line contains exactly one true variable.
struct BooleanSystem {
    vector<vector<int>> clauses,incident;
    vector<int> value,trail;
    void add(vector<int> c) {
        for (int i:c) incident[i].push_back(int(clauses.size()));
        clauses.push_back(c);
    }
    void fix(int v,int a) {
        require(value[v]<0);
        value[v]=a;
        trail.push_back(v);
    }
    bool test(const vector<int>& row) {
        int ones=0,open=0,last=-1;
        for (int v:row) {
            if (value[v]==1) ++ones;
            if (value[v]<0) {++open;last=v;}
        }
        if (ones>1 || ones+open==0) return false;
        if (ones) {
            for (int v:row) if (value[v]<0) fix(v,0);
        } else if (open==1) fix(last,1);
        return true;
    }
    bool propagate(size_t mark) {
        for (size_t i=mark;i<trail.size();++i)
            for (int j:incident[trail[i]]) if (!test(clauses[j])) return false;
        return true;
    }
    bool passes() {
        value.assign(incident.size(),-1);
        for (const auto& c:clauses) if (!test(c)) return false;
        if (!propagate(0)) return false;
        for (int v=0;v<int(value.size());++v) if (value[v]<0) {
            size_t mark=trail.size();
            for (int b:{0,1}) {
                fix(v,b);
                bool ok=propagate(mark);
                while (trail.size()>mark) {value[trail.back()]=-1;trail.pop_back();}
                if (!ok) {
                    fix(v,1-b);
                    if (!propagate(mark)) return false;
                    break;
                }
            }
        }
        return true;
    }
};

struct Enumeration {
    int d,source_size;
    vector<Four> shifts;
    vector<array<int,24>> renamed;
    vector<array<Forward,24>> out;
    vector<array<Backward,24>> in;
    Seven loc{},order{},perm{};
    array<int,T> supporters{};
    array<const Forward*,7> send{};
    array<const Backward*,7> receive{};
    set<Seven> seen;
    int coverable=0,aggregate=0,passed=0;

    explicit Enumeration(int d): d(d),shifts(cells(d)),renamed(shifts.size()),
            out(shifts.size()),in(shifts.size()) {
        auto source=cells(n-d);
        source_size=int(source.size());
        require(source_size<=U);
        for (int s=0;s<int(shifts.size());++s) for (int g=0;g<24;++g) {
            Four w{};
            for (int i=0;i<4;++i) w[group[g][i]]=shifts[s][i];
            renamed[s][g]=id(shifts,w);
            in[s][g].fill(-1);
            for (int y=0;y<source_size;++y) {
                w=shifts[s];
                for (int i=0;i<4;++i) w[group[g][i]]+=source[y][i];
                int t=id(targets,w);
                out[s][g][y]=t;
                in[s][g][t]=y;
            }
        }
        for (int i=0;i<4;++i) {
            Four w{};
            w[i]=d;
            loc[i]=id(shifts,w);
        }
    }

    bool labels() const {
        // Keep the integer part x in the order of its fractional labels.
        // For every target g(x+f), compute its inverse under each placement.
        BooleanSystem sys;
        map<Four,int> index;
        for (int a=0;a<=12;++a) for (int b=0;b<=a;++b) for (int c=0;c<=a-b;++c) {
            Four x={n-a,b,c,a-b-c};
            for (Four g:group) {
                vector<int> clause;
                for (int j=0;j<7;++j) {
                    Four y{},p{};
                    for (int i=0;i<4;++i) {
                        y[i]=x[i]-shifts[loc[j]][g[i]];
                        const Four& q=group[perm[j]];
                        p[i]=int(find(q.begin(),q.end(),g[i])-q.begin());
                    }
                    if (*min_element(y.begin(),y.end())<0) continue;
                    int r=index.emplace(y,int(index.size())).first->second;
                    clause.push_back(24*r+id(group,p));
                }
                sys.incident.resize(24*index.size());
                sys.add(clause);
            }
        }
        return sys.passes();
    }

    // Aggregate fractions. State 1 denotes a proven one, -1 a proven zero,
    // 0 means unresolved. A target may still have unassigned supporters.
    struct Propagator {
        const Enumeration& e;
        State values;
        int mask,depth;
        int trail[U],size=0;

        Propagator(const Enumeration& e,const State& parent,int m,int depth)
            :e(e),values(parent),mask(m),depth(depth) {}
        void fix(int y,int v) {
            require(values[y]==0 && size<U);
            values[y]=static_cast<signed char>(v);
            trail[size++]=y;
        }
        bool check(int t) {
            int known=e.supporters[t]&mask;
            int ones=0,open=0,last=-1;
            for (int bits=known;bits;bits&=bits-1) {
                int y=(*e.receive[first[bits]])[t];
                if (values[y]==1) ++ones;
                if (!values[y]) {++open;last=y;}
            }
            if (ones>=2) return false;
            if (ones && open) {
                for (int bits=known;bits;bits&=bits-1) {
                    int y=(*e.receive[first[bits]])[t];
                    if (!values[y]) fix(y,-1);
                }
            } else if (!ones && known==e.supporters[t]) {
                if (!open) return false;
                if (open==1) fix(last,1);
            }
            return true;
        }
        bool run(int inserted) {
            // Inspect every equation changed by the newest permutation,
            // then all equations affected by any forced values.
            for (int y=0;y<e.source_size;++y)
                if (!check((*e.send[inserted])[y])) return false;
            for (int k=0;k<size;++k) for (int j=0;j<=depth;++j)
                if (!check((*e.send[e.order[j]])[trail[k]])) return false;
            int low=0,high=0;
            for (int y=0;y<e.source_size;++y) {
                low+=values[y]==1;
                high+=values[y]!=-1;
            }
            return low<=T/7 && T/7<=high;
        }
    };

    void choose(int depth,int assigned,const State& state) {
        if (depth==7) {
            ++aggregate;
            if (labels()) ++passed;
            return;
        }
        int j=order[depth];
        // Cache target sites already occupied, for a quick collision test.
        int on[U],num=0;
        bool occupied[T]={};
        for (int y=0;y<source_size;++y) if (state[y]==1) {
            on[num++]=y;
            for (int k=0;k<depth;++k) occupied[(*send[order[k]])[y]]=true;
        }
        int start=0;
        for (int a=0;a<depth;++a) {
            int k=order[a];
            if (loc[k]==loc[j]) start=max(start,perm[k]+1);
        }
        for (int g=start;g<(depth ? 24:1);++g) {
            perm[j]=g;
            send[j]=&out[loc[j]][g];
            receive[j]=&in[loc[j]][g];
            bool conflict=false;
            for (int a=0;a<num;++a) if (occupied[(*send[j])[on[a]]]) {conflict=true;break;}
            if (conflict) continue;
            int mask=assigned|(1<<j);
            Propagator p(*this,state,mask,depth);
            if (p.run(j)) choose(depth+1,mask,p.values);
        }
    }

    void check_shifts() {
        // Skip pure anchors, which have a separate classification.
        bool pure=true;
        for (int j=4;j<7;++j) if (*max_element(shifts[loc[j]].begin(),shifts[loc[j]].end())<d)
            pure=false;
        if (pure) return;
        Seven best=loc;
        for (int g=0;g<24;++g) {
            Seven v=loc;
            for (int& s:v) s=renamed[s][g];
            sort(v.begin(),v.end());
            best=min(best,v);
        }
        if (!seen.insert(best).second) return;
        Seven unique{};
        for (int t=0;t<T;++t) {
            int mask=0;
            for (int j=0;j<7;++j) if (in[loc[j]][0][t]>=0) mask|=1<<j;
            if (!mask) return;
            supporters[t]=mask;
            if ((mask&(mask-1))==0) ++unique[first[mask]];
        }
        ++coverable;
        iota(order.begin(),order.end(),0);
        sort(order.begin(),order.end(),[&](int i,int j) {
            return unique[i]!=unique[j] ? unique[i]>unique[j] : i<j;
        });
        choose(0,0,State{});
    }
    void extras(int i,int start) {
        if (i==7) {check_shifts();return;}
        for (int s=start;s<int(shifts.size());++s) {
            loc[i]=s;
            extras(i+1,s);
        }
    }
    void verify() {
        extras(4,0);
        cout<<"d="<<d<<" shifts="<<seen.size()<<" coverable="<<coverable
            <<" aggregate="<<aggregate<<" labelled="<<passed<<endl;
        require(!passed);
    }
};
}
int main() {
    Four p={0,1,2,3};
    do {group.push_back(p);} while (next_permutation(p.begin(),p.end()));
    targets=cells(n);
    require(int(targets.size())==T);
    for (int i=1;i<128;++i) while (!(i&(1<<first[i]))) ++first[i];
    for (int d=3;d<=9;++d) Enumeration(d).verify();
    cout<<"PASS"<<endl;
}
