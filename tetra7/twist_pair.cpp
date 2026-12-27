// Two distinct corner preimages in the 45-degree octahedral orientation.
// Each failed branch has an exact linear infeasibility certificate.
#define T7_SQRT2
#define T7_TWO
#include "twist_group.hpp"

int im[LAST][LAST], aligned[4], coset_id[LAST];
Anchors P;

Mat compose(const Mat& a,const Mat& b) {
    Mat c{};
    for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
        for (int k=0;k<4;k++) c[i][j]=c[i][j]+a[i][k]*b[k][j];
        c[i][j]=c[i][j]/4;
    }
    return c;
}

void group_checks() {
    for (int g=FIRST;g<LAST;g++) for (int h=FIRST;h<LAST;h++) {
        int k=int(find(M+FIRST,M+LAST,compose(M[g],M[h]))-M);
        require(k<LAST,"group closure");
        im[g][h]=k;
    }
    for (int i=0;i<4;i++) {
        require(G[P[i]][0]==i,"anchor order");
        Mat h{};
        for (int j=0;j<4;j++) for (int k=0;k<4;k++) h[j][k]=4*(G[P[i]][k]==j)-1;
        aligned[i]=int(find(M+FIRST,M+LAST,h)-M);
        require(aligned[i]<LAST,"aligned group");
    }
    fill_n(coset_id,LAST,-1);
    int n=0;
    for (int g=FIRST;g<LAST;g++) if (coset_id[g]<0) {
        for (int h:aligned) coset_id[im[h][g]]=n;
        n++;
    }
    require(n==6,"six orientation classes");
    // No external orientation carries one face normal to another up to sign.
    // The orbit of the direction (-5,3,1,1) meets the open cone at 0 once.
    const int z[4]={-5,3,1,1};
    int count=0;
    for (int g=FIRST;g<LAST;g++) {
        bool inside=true;
        for (int i=0;i<4;i++) {
            K d;
            for (int j=0;j<4;j++) {
                if (external[g]) require(M[g][i][j].b || abs(M[g][i][j].a)!=3,"face normal");
                d=d+M[g][i][j]*K(z[j]);
            }
            if (i) {
                require(d.sign()!=0,"direction boundary");
                if (d.sign()<0) inside=false;
            }
        }
        count+=inside;
    }
    require(count==1,"exclusive apex");
    // The 16 external rotations form a single V4 double coset.
    K u(0,1),v(0,2);
    Mat A={{{-v,0,u,u},{0,v,-u,-u},{u,-u,-2,2},{u,-u,2,-2}}};
    int q=int(find(M+FIRST,M+LAST,A)-M);
    require(q<LAST,"double coset representative");
    set<int> orbit;
    for (int g:aligned) for (int h:aligned) {
        int k=im[g][im[q][h]];
        require(external[k],"external product");
        orbit.insert(k);
    }
    require(orbit.size()==16,"all external directions");
}

constexpr int prime=30011;
int inverse[prime];
void inverses() {
    inverse[1]=1;
    for (int i=2;i<prime;i++) {
        inverse[i]=prime-((prime/i)*inverse[prime%i])%prime;
        require(i*inverse[i]%prime==1,"modulus");
    }
}

bool singular(int mask,int r,int x,int y,int z) {
    // M_0 with all six indicator columns appended.
    int u[24][30]{};
    for (int h=FIRST;h<LAST;h++) {
        for (int i=0;i<4;i++) {
            int f=mask&(1<<i)?im[aligned[i]][r]:aligned[i];
            u[im[f][h]-FIRST][h-FIRST]++;
        }
        for (int f:{x,y,z}) u[im[f][h]-FIRST][h-FIRST]++;
        u[h-FIRST][24+coset_id[h]]=1;
    }
    int t=0;
    for (int i=0;i<30 && t<24;i++) {
        int p=t;
        while (p<24 && !u[p][i]) p++;
        if (p==24) continue;
        if (p!=t) for (int j=i;j<30;j++) swap(u[p][j],u[t][j]);
        int a=inverse[u[t][i]];
        for (int j=i;j<30;j++) u[t][j]=u[t][j]*a%prime;
        for (int k=t+1;k<24;k++) if (u[k][i]) {
            a=prime-u[k][i];
            for (int j=i;j<30;j++) u[k][j]=(u[k][j]+u[t][j]*a)%prime;
        }
        t++;
    }
    return t<24;
}

struct Orbit {
    vector<int> ids;
    int universe=0;
    Bits singles=0, by[12]{};

    // Any uncovered label with no single-label option must be supplied
    // by a larger option. Branch on all such options for one label.
    bool solve(Bits allowed,const vector<Option>& options,int rest) const {
        int best=100;
        Bits choices=0;
        for (int i=0;i<12;i++) if (rest&(1<<i)) {
            Bits u=by[i]&allowed;
            if (!u) return false;
            if (u&singles) continue;
            int n=0;
            for (Bits b=u;b;b&=b-1) n++;
            if (n<best) choices=u,best=n;
        }
        if (!choices) return true;
        for (int i=0;i<int(ids.size());i++) if (choices&(Bits(1)<<i)) {
            Bits reduced=allowed;
            int m=options[ids[i]].mask;
            for (int j=0;j<12;j++) if (m&(1<<j)) reduced&=~by[j];
            if (solve(reduced,options,rest^m)) return true;
        }
        return false;
    }
    bool refute(const Vec&x,const vector<Option>& options,Clause& out) const {
        Bits allowed=0;
        for (int i=0;i<int(ids.size());i++)
            if (options[ids[i]].admits(x)) allowed|=Bits(1)<<i;
        if (solve(allowed,options,universe)) return false;
        for (int i=0;i<int(ids.size());i++) if (!(allowed&(Bits(1)<<i))) {
            Bits v=allowed|(Bits(1)<<i);
            if (solve(v,options,universe)) out.push_back(ids[i]);
            else allowed=v;
        }
        require(!solve(allowed,options,universe),"not an exclusion");
        return true;
    }
};

struct Pair {
    Mat R[5], Rt[5];
    Pt B[5], source, A=vertex(0);
    vector<int> parts[5];
    vector<Option> options;
    vector<Clause> clauses;
    vector<Orbit> global;
    LP lp;

    Pt post(const Pt&x,int c) const { return c?B[c]+R[c]*(x-A):x; }
    Pt pre(const Pt&y,int c) const { return c?A+Rt[c]*(y-B[c]):y; }

    void apex(const Pt& y,const Mat&r) {
        for (int i=0;i<4;i++) {
            bool strict=false;
            for (int k=1;k<4;k++) if ((r[i][k]-r[i][0]).sign()<0) strict=true;
            lp.initial.emplace_back(strict?y[i]-var(D):y[i]);
            lp.initial.emplace_back(var(0)-y[i]-var(D));
        }
    }

    Pair(int mask,int r,int x,int y,int z) {
        const int g[5]={0,r,x,y,z};
        for (int i=0;i<4;i++) parts[(mask>>i)&1].push_back(P[i]);
        for (int j=1;j<=4;j++) {
            R[j]=M[g[j]];
            Rt[j]=M[invp[g[j]]];
            int k=3*j-2;
            B[j]={var(0)-var(k)-var(k+1)-var(k+2),var(k),var(k+1),var(k+2)};
            if (j==1) {
                source=B[1]; // b
                B[1]=A+R[1]*(A-source); // f(a)
                apex(source,Rt[1]);
                apex(B[1],R[1]);
                lp.initial.emplace_back(var(0)/2-source[0]-var(D));
                lp.initial.emplace_back(var(0)/2-B[1][0]-var(D));
            } else {
                parts[j].push_back(0);
                apex(B[j],R[j]);
                apex(post(source,j),compose(R[j],Rt[1]));
            }
        }
        lp.prepare();
    }

    void orbit(const Pt&Y,int fixed,const Pt&dr) {
        Orbit o;
        o.universe=4095;
        if (fixed>=0) for (int f:parts[fixed]) o.universe&=~(1<<hi[f]);
        for (int c=0;c<=4;c++) for (int h:H) {
            Option op;
            op.c=c;
            for (int f:parts[c]) op.mask|=1<<hi[mult[f][h]];
            if (op.mask&~o.universe) continue;
            op.rows.reserve(32);
            const Pt x=pre(perm(h,Y),c);
            Pt xd=perm(h,dr);
            if (c) xd=Rt[c]*xd;
            for (int j=0;j<=4;j++) if (j!=c) {
                const Pt w=post(x,j), dw=j?R[j]*xd:xd;
                int single=-1;
                for (int i=0;i<4;i++) {
                    bool strict=dw[i][0].sign()<0;
                    op.rows.emplace_back(strict?w[i]-var(D):w[i]);
                    if (strict) single=single==-1?i:4;
                }
                if (single>=0 && single<4 && (j>=2 || single))
                    op.rows.emplace_back(var(0)-w[single]-var(D));
                if (j<=1) for (int i=1;i<4;i++) {
                    Form v=var(0)-w[i];
                    if (dw[i][0].sign()>0) v=v-var(D);
                    op.rows.emplace_back(v-source[0]);
                    op.rows.emplace_back(v-B[1][0]);
                }
            }
            int k=int(o.ids.size());
            require(k<60,"orbit bound");
            for (int i=0;i<12;i++) if (op.mask&(1<<i)) o.by[i]|=Bits(1)<<k;
            if ((op.mask&(op.mask-1))==0) o.singles|=Bits(1)<<k;
            o.ids.push_back(int(options.size()));
            options.push_back(std::move(op));
        }
        for (int i=0;i<12;i++) if (o.universe&(1<<i)) {
            Clause c;
            for (int id:o.ids) if (options[id].mask&(1<<i)) c.push_back(id);
            clauses.push_back(std::move(c));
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
    void sample(array<int,4> v) {
        Pt y{};
        int n=accumulate(v.begin(),v.end(),0);
        for (int i=0;i<4;i++) y[i]=K(v[i])*var(0)/n;
        orbit(y,-1,direction());
    }
    void prepare() {
        sample({1,1,0,0});
        sample({2,1,0,0});
        sample({1,1,1,0});
        sample({1,1,1,1});
        for (int i=0;i<3;i++) for (int j=0;j<=4;j++) {
            Pt v=direction(i);
            if (j) orbit(B[j],j,R[j]*v);
            if (j!=1) orbit(post(source,j),j,j?R[j]*(Rt[1]*v):Rt[1]*v);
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
};

int main() {
    P=initialize();
    init_masks();
    group_checks();
    inverses();
    int total=0,passed=0,queried=0;
    for (int mask:{2,4,8,6,10,12}) {
        for (int r=FIRST;r<LAST;r++) if ((M[r][0][0]+K(1)).sign()<=0)
        for (int i=FIRST;i<LAST;i++)
        for (int j=i;j<LAST;j++)
        for (int k=j;k<LAST;k++) {
            if (!external[r] && !external[i] && !external[j] && !external[k]) continue;
            total++;
            if (!singular(mask,r,i,j,k)) continue;
            passed++;
            Pair t(mask,r,i,j,k);
            Basis B;
            if (!t.lp.check(B,1,true)) continue;
            queried++;
            t.prepare();
            if (t.search(B)) {
                cerr<<"unresolved "<<mask<<" "<<r<<" "<<i<<" "<<j<<" "<<k<<endl;
                return 1;
            }
        }
        cout<<"mask "<<mask<<" cumulative "<<total<<" rank filter "<<passed
            <<" queried "<<queried<<" nodes "<<nodes<<" exact conflicts "<<leaves<<endl;
    }
    require(total==168720,"case count");
    cout<<"full-basis retries "<<fallback<<endl;
    cout<<"PASS"<<endl;
}
