// Standard C++17 verification for midpoints.md. Coordinates are numbered 0,1,2,3.
// Motion 24*s+p applies permutation p and then adds vector shift[s].
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
using namespace std;

namespace {
using Four = array<int,4>;
using Seven = array<int,7>;
vector<Four> group,shift;
int product[24][24], inverse_id[24];

void require(bool v) {
    if (!v) throw logic_error("unexpected result");
}
void prepare() {
    Four x={0,1,2,3};
    do {group.push_back(x);} while (next_permutation(x.begin(),x.end()));
    for (int i=0;i<24;++i) for (int j=0;j<24;++j) {
        for (int h=0;h<4;++h) x[h]=group[i][group[j][h]];
        int t=int(find(group.begin(),group.end(),x)-group.begin());
        require(t<24);
        product[i][j]=t;
        if (!t) inverse_id[i]=j;
    }
    for (int i=0;i<4;++i) {
        Four a{};
        a[i]=2;
        shift.push_back(a);
    }
    for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) {
        Four a{};
        a[i]=a[j]=1;
        shift.push_back(a);
    }
}

// Three rows obtained by subtracting the last row of M(z) from the others.
struct Differences {
    int a[3][4]{};
    Differences operator+(const Differences& b) const {
        Differences r;
        for (int i=0;i<3;++i) for (int j=0;j<4;++j) r.a[i][j]=a[i][j]+b.a[i][j];
        return r;
    }
    int minor(int i,int j,int k) const {
        return a[0][i]*(a[1][j]*a[2][k]-a[2][j]*a[1][k])
              -a[0][j]*(a[1][i]*a[2][k]-a[2][i]*a[1][k])
              +a[0][k]*(a[1][i]*a[2][j]-a[2][i]*a[1][j]);
    }
    bool deficient() const {
        return !minor(0,1,2) && !minor(0,1,3) && !minor(0,2,3) && !minor(1,2,3);
    }
};
Differences D[3][240];
void precompute() {
    for (int z=0;z<=2;++z) for (int m=0;m<240;++m) {
        const int powers[3]={1,z,z*z};
        for (int h=0;h<4;++h) {
            int i=group[m%24][h];
            int value=powers[shift[m/24][i]];
            for (int j=0;j<3;++j) D[z][m].a[j][h]=(i==j ? value:0)-(i==3 ? value:0);
        }
    }
}

// The first a positions are vertices. Renumber the target and renormalize
// the unique permutation at vertex zero. Keep the least tuple of vertices.
bool canonical(const Seven& w,int a) {
    for (int p=1;p<24;++p) {
        int u=0;
        Seven b{};
        for (int i=0;i<a;++i) {
            int t=group[p][w[i]/24];
            int q=product[p][w[i]%24];
            b[i]=24*t+q;
            if (!t) u=inverse_id[q];
        }
        for (int i=0;i<a;++i) b[i]=24*(b[i]/24)+product[b[i]%24][u];
        sort(b.begin(),b.begin()+a);
        bool same=true;
        for (int i=0;i<a;++i) if (b[i]/24!=w[i]/24) same=false;
        if (same && lexicographical_compare(b.begin(),b.begin()+a,w.begin(),w.begin()+a)) return false;
    }
    return true;
}

// If a vertex is covered by one position, the prototype contains a whole
// relative neighbourhood at its preimage. Two such neighbourhoods cannot overlap.
bool forced_corners(const Seven& w,int a) {
    int source[7],seen[4]={};
    bool full[4]={};
    for (int i=0;i<a;++i) {
        int t=w[i]/24;
        source[i]=group[inverse_id[w[i]%24]][t];
        if ((i==0 || w[i-1]/24!=t) && (i==a-1 || w[i+1]/24!=t)) full[source[i]]=true;
    }
    for (int i=0;i<a;++i) if (full[source[i]] && ++seen[w[i]/24]>1) return false;
    return true;
}

struct Line {
    int size=0;
    int terms[7]{};
    void append(int v) {
        require(size<7);
        terms[size++]=v;
    }
};

// Constraints are sums of Boolean variables equal to one.
// The only negative result is a proof of contradiction.
struct System {
    vector<Line> clauses,incident;
    vector<int> state,trail;
    void init(int rows,int variables) {
        clauses.resize(rows);
        incident.resize(variables);
        state.resize(variables);
    }
    void clear() {
        for (Line& row:clauses) row.size=0;
        for (Line& row:incident) row.size=0;
        fill(state.begin(),state.end(),-1);
        trail.clear();
    }
    void add(int i,int j) {
        clauses[i].append(j);
        incident[j].append(i);
    }
    void set_value(int x,int b) {
        require(state[x]==-1);
        state[x]=b;
        trail.push_back(x);
    }
    void restore(size_t mark) {
        while (trail.size()>mark) {
            state[trail.back()]=-1;
            trail.pop_back();
        }
    }
    bool check(const Line& c) {
        int ones=0,unknown=0,last=-1;
        for (int i=0;i<c.size;++i) {
            int x=c.terms[i];
            if (state[x]==1) ++ones;
            if (state[x]==-1) {++unknown;last=x;}
        }
        if (ones>1 || ones+unknown==0) return false;
        if (ones) {
            for (int i=0;i<c.size;++i) if (state[c.terms[i]]==-1) set_value(c.terms[i],0);
        } else if (unknown==1) set_value(last,1);
        return true;
    }
    bool propagate(size_t mark) {
        for (size_t i=mark;i<trail.size();++i) {
            const Line& a=incident[trail[i]];
            for (int j=0;j<a.size;++j) if (!check(clauses[a.terms[j]])) return false;
        }
        return true;
    }
    bool probe(int depth) {
        size_t best=0;
        int chosen=-1;
        for (int x=0;x<int(state.size());++x) if (state[x]==-1 && incident[x].size) {
            size_t mark=trail.size(),score=1;
            for (int b:{0,1}) {
                set_value(x,b);
                bool ok=propagate(mark);
                score*=trail.size()-mark;
                restore(mark);
                if (!ok) {
                    set_value(x,1-b);
                    if (!propagate(mark)) return false;
                    score=0;
                    break;
                }
            }
            if (score>best) {chosen=x;best=score;}
        }
        if (!depth) return true;
        if (chosen<0 || state[chosen]!=-1) {
            chosen=-1;
            for (int x=0;x<int(state.size());++x) if (state[x]==-1 && incident[x].size) {
                chosen=x;
                break;
            }
        }
        if (chosen<0) return true;
        size_t mark=trail.size();
        for (int b:{1,0}) {
            set_value(chosen,b);
            if (propagate(mark) && probe(depth-1)) return true;
            restore(mark);
        }
        return false;
    }
    bool possible(int depth) {
        for (const Line& c:clauses) if (!check(c)) return false;
        return propagate(0) && (depth<0 || probe(depth));
    }
};

// For each integer part x and label g precompute the variable associated
// with a placement. The index is -1 when its inverse image leaves the source.
struct Board {
    vector<array<int,240>> rows;
    System sys;
    Board(int n,int radius) {
        map<Four,int> index;
        for (int r=0;r<=radius;++r) for (int b=0;b<=r;++b) for (int c=0;c<=r-b;++c) {
            Four x={n-r,b,c,r-b-c};
            for (int g=0;g<24;++g) {
                rows.emplace_back();
                for (int s=0;s<10;++s) {
                    Four y{};
                    for (int i=0;i<4;++i) y[i]=x[i]-shift[s][group[g][i]];
                    int k=-1;
                    if (*min_element(y.begin(),y.end())>=0)
                        k=index.emplace(y,int(index.size())).first->second;
                    for (int p=0;p<24;++p)
                        rows.back()[24*s+p]=k<0 ? -1:24*k+product[inverse_id[p]][g];
                }
            }
        }
        sys.init(int(rows.size()),24*int(index.size()));
    }
    bool accept(const Seven& w,int depth) {
        sys.clear();
        for (int i=0;i<int(rows.size());++i) for (int m:w) {
            int x=rows[i][m];
            if (x>=0) sys.add(i,x);
        }
        return sys.possible(depth);
    }
};

array<long long,5> counts{};
vector<Seven> candidates;
void extras(Seven& w,int i,int first,Differences d0,Differences d1,Differences d2) {
    if (i==6) {
        counts[1]+=240-first;
        for (int m=first;m<240;++m) {
            if ((d1+D[1][m]).minor(0,1,2)) continue;
            ++counts[2];
            if (!(d0+D[0][m]).deficient()) continue;
            ++counts[3];
            if (!(d2+D[2][m]).deficient()) continue;
            ++counts[4];
            w[6]=m;
            candidates.push_back(w);
        }
        return;
    }
    for (int m=first;m<240;++m) {
        w[i]=m;
        extras(w,i+1,m+1,d0+D[0][m],d1+D[1][m],d2+D[2][m]);
    }
}
void vertex(Seven& w,const Seven& a,int i,int k) {
    if (i<k) {
        int first=(a[i]==a[i-1] ? w[i-1]+1:24*a[i]);
        for (int m=first;m<24*(a[i]+1);++m) {
            w[i]=m;
            vertex(w,a,i+1,k);
        }
        return;
    }
    if (!forced_corners(w,k) || !canonical(w,k)) return;
    ++counts[0];
    Differences d[3];
    for (int j=0;j<k;++j) for (int z=0;z<=2;++z) d[z]=d[z]+D[z][w[j]];
    extras(w,k,96,d[0],d[1],d[2]);
}
void test(int n,int radius,int depth) {
    Board b(n,radius);
    vector<Seven> out;
    for (const Seven& w:candidates) if (b.accept(w,depth)) out.push_back(w);
    cout<<"n="<<n<<" R="<<radius<<" depth="<<depth<<"   "<<candidates.size()<<" -> "<<out.size()<<endl;
    candidates.swap(out);
}
}

int main() {
    prepare();
    precompute();
    for (Four c:vector<Four>{{1,1,1,1},{1,1,1,2},{1,1,1,3},{1,1,2,2}}) {
        counts.fill(0);
        Seven w{},a{};
        int k=0;
        for (int i=0;i<4;++i) for (int j=0;j<c[i];++j) a[k++]=i;
        vertex(w,a,1,k);
        for (auto v:counts) cout<<v<<" ";
        cout<<endl;
    }
    test(6,1,-1);
    test(6,2,-1);
    test(6,3,-1);
    auto first=candidates;
    cout<<"N=7"<<endl;
    test(4,4,0);
    test(5,5,0);
    test(6,6,0);
    require(candidates.empty());
    candidates=first;
    cout<<"N>=14"<<endl;
    test(13,5,0);
    test(13,8,0);
    test(13,10,0);
    auto large=candidates;
    cout<<"N=14"<<endl;
    test(13,13,0);
    test(12,12,0);
    test(11,11,0);
    require(candidates.empty());
    candidates=large;
    cout<<"N>=21"<<endl;
    test(20,7,10);
    test(20,17,10);
    require(candidates.empty());
    cout<<"PASS"<<endl;
}
