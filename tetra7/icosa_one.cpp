// Four corners with one preimage, all rotations in G = A5 containing A4.
// C++17, no dependencies. Floating point proposes branches and bases.
// Every closed leaf is verified by exact integer arithmetic in Z[phi].
#include "corner_orbit.hpp"

Mat compose(const Mat&a,const Mat&b) {
    Mat c{};
    for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
        for (int k=0;k<4;k++) c[i][j]=c[i][j]+a[i][k]*b[k][j];
        c[i][j]=c[i][j]/4;
    }
    return c;
}

void init() {
    Perm p={0,1,2,3,4};
    int size=0;
    do {
        int inv=0;
        for (int i=0;i<5;i++) for (int j=i+1;j<5;j++) inv+=p[i]>p[j];
        if (inv%2) continue;
        if (p[4]==4) hi[size]=int(H.size()), H.push_back(size);
        G[size++]=p;
    } while (next_permutation(p.begin(),p.end()));
    require(size==60 && H.size()==12,"group order");
    for (int i=0;i<60;i++) for (int j=0;j<60;j++) {
        Perm u=G[j];
        for (int& x:u) x=G[i][x];
        int k=int(find(G,G+60,u)-G);
        require(k<60,"closure");
        mult[i][j]=k;
        if (!k) invp[i]=j;
    }
    bool seen[60]{};
    for (int h:H) {
        seen[h]=true;
        for (int i=0;i<4;i++) for (int j=0;j<4;j++)
            M[h][i][j]=K(4*(G[h][j]==i)-1);
    }
    int r=int(find(G,G+60,Perm{1,0,2,4,3})-G);
    K rho(-1,2);
    Mat R={{{-rho,-1,rho,1},{-1,rho,-rho,1},{rho,-rho,-1,1},{1,1,1,-3}}};
    require(r<60,"external generator");
    for (int a:H) for (int b:H) {
        int g=mult[a][mult[r][b]];
        Mat U=compose(compose(M[a],R),M[b]);
        require(!seen[g] || M[g]==U,"group labelling");
        seen[g]=true; M[g]=U;
    }
    for (int g=0;g<60;g++) {
        require(seen[g],"missing rotation");
        for (int h=0;h<60;h++) require(M[mult[g][h]]==compose(M[g],M[h]),"product");
        for (int i=0;i<4;i++) for (int j=0;j<4;j++)
            require(M[g][i][j]==M[invp[g]][j][i],"orthogonality");
    }
}

set<Anchors> anchors() {
    set<Anchors> out;
    for (int a:H) if (G[a][0]==1)
    for (int b:H) if (G[b][0]==2)
    for (int c:H) if (G[c][0]==3) {
        Anchors P={0,a,b,c},best=P;
        for (int h:H) {
            int j=0;
            for (int p:P) if (G[mult[h][p]][0]==0) j=invp[mult[h][p]];
            Anchors T;
            for (int i=0;i<4;i++) T[i]=mult[mult[h][P[i]]][j];
            sort(T.begin(),T.end());
            best=min(best,T);
        }
        out.insert(best);
    }
    require(out.size()==5,"anchor classes");
    return out;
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
template<int N,int M_>
int rank_mod(int (&u)[N][M_]) {
    int r=0;
    for (int i=0;i<M_ && r<N;i++) {
        int p=r;
        while (p<N && !u[p][i]) p++;
        if (p==N) continue;
        if (p!=r) for (int j=i;j<M_;j++) swap(u[p][j],u[r][j]);
        int z=inverse[u[r][i]];
        for (int j=i;j<M_;j++) u[r][j]=u[r][j]*z%prime;
        for (int k=r+1;k<N;k++) if (u[k][i]) {
            z=prime-u[k][i];
            for (int j=i;j<M_;j++) u[k][j]=(u[k][j]+u[r][j]*z)%prime;
        }
        r++;
    }
    return r;
}
bool singular(const Types& P) {
    int U[60][60]{};
    for (int h=0;h<60;h++) for (int p:P) U[mult[p][h]][h]++;
    return rank_mod(U)<60;
}
bool compatible(const Types& P) {
    int U[5][5]{}, W[5][6]{};
    for (int h=0;h<5;h++) for (int p:P) {
        U[G[p][h]][h]++;
        W[G[p][h]][h]++;
    }
    W[4][5]=1;
    return rank_mod(U)==rank_mod(W);
}

int main() {
    init();
    init_masks();
    inverses();
    int all=0;
    for (const Anchors& P:anchors()) {
        int count=0,sing=0,tested=0,extra=0;
        for (int i=0;i<60;i++) for (int j=i;j<60;j++) for (int k=j;k<60;k++) {
            if (G[i][4]==4 && G[j][4]==4 && G[k][4]==4) continue;
            Types p={P[0],P[1],P[2],P[3],i,j,k};
            count++;
            if (!singular(p)) continue;
            sing++;
            if (!compatible(p)) continue;
            tested++;
            bool more=false;
            Problem z(p);
            if (z.solve(more)) {
                cerr<<"unresolved";
                for (int q:p) cerr<<' '<<q;
                cerr<<endl;
                return 1;
            }
            if (more) extra++;
        }
        all+=count;
        for (int p:P) { for (int d:G[p]) cout<<d; cout<<' '; }
        cout<<" total "<<count<<" singular "<<sing<<" tested "<<tested
            <<" expanded "<<extra<<endl;
    }
    require(all==187280,"case count");
    cout<<"nodes "<<nodes<<" exact conflicts "<<leaves<<" full-basis retries "<<fallback<<endl;
    cout<<"PASS"<<endl;
}
