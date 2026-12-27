// One common source for four corners with the rotated octahedral group.
// The basis 1,sqrt(2) is selected for the shared exact verifier.
#define T7_SQRT2
#include "corner_orbit.hpp"

constexpr int FIRST=12, LAST=36;
bool external[LAST]{};

Anchors initialize() {
    // Labels 0,...,11 denote all tetrahedral rotations for the test orbits.
    Perm p={0,1,2,3,4};
    Anchors P{};
    int i=0,j=0;
    do {
        int inv=0, fixed=0;
        for (int a=0;a<4;a++) {
            fixed+=p[a]==a;
            for (int b=a+1;b<4;b++) inv+=p[a]>p[b];
        }
        if (inv%2) continue;
        G[i]=p; H.push_back(i); hi[i]=i;
        if (!fixed || fixed==4) P[j++]=i;
        i++;
    } while (next_permutation(p.begin(),p.begin()+4));
    require(i==12 && j==4 && P[0]==0,"anchor rotations");
    for (int g:H) for (int h:H) {
        auto q=G[h];
        for (int& t:q) t=G[g][t];
        int k=int(find(G,G+12,q)-G);
        require(k<12,"products");
        mult[g][h]=k;
    }
    // For U a 45 degree rotation around x, the rows below are 2 v_i^t U.
    const K r(0,2);
    K W[4][3]={{2,r,0},{2,-r,0},{-2,0,-r},{-2,0,r}};
    array<int,3> a={0,1,2};
    int count=0;
    do {
        int s=1;
        for (int l=0;l<3;l++) for (int z=l+1;z<3;z++) if (a[l]>a[z]) s=-s;
        for (int b:{-1,1}) for (int c:{-1,1}) {
            int signs[3]={b,c,s*b*c};
            for (int l=0;l<4;l++) for (int z=0;z<4;z++) {
                K t;
                for (int k=0;k<3;k++) t=t+W[l][k]*K(signs[k])*W[z][a[k]];
                M[i][l][z]=t/4;
                if (M[i][l][z].b) external[i]=true;
            }
            count+=external[i];
            i++;
        }
    } while (next_permutation(a.begin(),a.end()));
    require(i==LAST && count==16,"rotated group");
    for (int g=FIRST;g<LAST;g++) {
        Mat tr{};
        for (int l=0;l<4;l++) for (int z=0;z<4;z++) tr[l][z]=M[g][z][l];
        int k=int(find(M+FIRST,M+LAST,tr)-M);
        require(k<LAST,"inverse");
        invp[g]=k;
        if (!external[g]) {
            int sg=M[g][0][0].a;
            sg=(sg==3 || sg==-1)?1:-1;
            bool seen[4]{};
            for (int l=0;l<4;l++) {
                int found=-1;
                for (int z=0;z<4;z++) {
                    if (M[g][l][z].a==3*sg) {
                        require(found<0 && !seen[z],"distinct permuted coordinate");
                        seen[z]=true; found=z;
                    } else require(M[g][l][z].a==-sg,"signed coordinate");
                }
                require(found>=0,"missing coordinate");
            }
        }
    }
    return P;
}

int main() {
    init_masks();
    Anchors P=initialize();
    int total=0,more=0;
    for (int i=FIRST;i<LAST;i++)
    for (int j=i;j<LAST;j++)
    for (int k=j;k<LAST;k++) {
        if (!external[i] && !external[j] && !external[k]) continue;
        Types p={P[0],P[1],P[2],P[3],i,j,k};
        total++;
        Problem t(p);
        bool extended=false;
        if (t.solve(extended)) {
            cerr<<"unresolved "<<i<<" "<<j<<" "<<k<<endl;
            return 1;
        }
        if (extended) more++;
    }
    require(total==2480,"case count");
    cout<<"tested "<<total<<" expanded "<<more<<" nodes "<<nodes
        <<" exact conflicts "<<leaves<<" full-basis retries "<<fallback<<endl;
    cout<<"PASS"<<endl;
}
