// C++17. Orbit checks in shared.md. Here p(i) is the OUTPUT position
// of input coordinate i. This convention is local to this file.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using V=array<int,4>;
using P=array<int,3>;
using Mask=uint32_t;
constexpr int sizeS=24;
constexpr Mask full=(Mask(1)<<sizeS)-1;
constexpr V id{0,1,2,3},swap12{0,2,1,3};
vector<V> G;
int m[sizeS][sizeS],s;
int indexof(V x) {
    auto it=find(G.begin(),G.end(),x);
    assert(it!=G.end());return int(it-G.begin());
}
int indexof(int x) {
    V p{}; for(int i=3;i>=0;--i) { p[i]=x%10; x/=10; }
    return indexof(p);
}
int target(int h,int i) {return G[h][i];}
V applyper(int h,V b) {
    V z{};for(int i:id) z[G[h][i]]=b[i];
    return z;
}
void show(int i) { for(int a:G[i]) cout<<a; }
Mask bit(int i) { return Mask(1)<<i; }
Mask left(int h,Mask A) {
    Mask out=0;
    for(int i=0;i<sizeS;++i) if(A&bit(i)) out|=bit(m[h][i]);
    return out;
}
void showmask(Mask A) {
    for(int i=0;i<sizeS;++i) if(A&bit(i)) {show(i);cout<<' ';}
}
int count(Mask A,int i) {
    int n=0;
    for(int j=0;j<sizeS;++j) if((A&bit(j)) && target(j,0)==i) ++n;
    return n;
}
struct Row {
    Mask A,D;
    int n,r;
};
struct Solver {
    P p;
    Mask image[sizeS]{};
    vector<Row> rows;
    Solver(P q):p(q) {
        for(int i=0;i<sizeS;++i)
            for(int g:p) image[i]|=bit(m[g][i]);
        rec(0,0,0);
    }
    void rec(int k,Mask A,Mask covered) {
        Mask D=full^covered;
        if(left(s,D)==D)
            rows.push_back({A,D,count(A,0),count(D,3)});
        for(int j=k;j<sizeS;++j) if(!(covered&image[j]))
            rec(j+1,A|bit(j),covered|image[j]);
    }
    int mirror() const {
        for(int h=1;h<sizeS;++h) if(G[h][0]==0 && m[h][h]==0) {
            bool ok=true;
            for(auto z:rows) if(left(h,z.A)!=z.A) {ok=false;break;}
            if(ok) return h;
        }
        return -1;
    }
};
bool axial(Row z) {
    if(!(z.A&1) || z.r>0) return false;
    int num=0;
    for(int k:id) num+=count(z.A,k)>0;
    return num<=2;
}
void showrow(Row z) {
    cout<<"n="<<z.n<<" r="<<z.r<<" A ";showmask(z.A);
    cout<<"| D ";showmask(z.D);cout<<endl;
}
int main(){
    V h=id;
    do { G.push_back(h); } while(next_permutation(h.begin(),h.end()));
    for(int i=0;i<sizeS;++i) for(int j=0;j<sizeS;++j){
        V q{};for(int k:id) q[k]=G[i][G[j][k]];
        m[i][j]=indexof(q);
    }
    s=indexof(swap12);
    int cases=0,exceptions=0;
    bool pass=true;
    const P last={0,indexof(1203),indexof(2310)};
    const P axial_special={0,indexof(1023),indexof(2130)};
    Mask axial_a=0;
    for(int i:{123,231,312,3012,3120,3201}) axial_a|=bit(indexof(i));
    for(int g=0;g<sizeS;++g) if(G[g][0]==1)
    for(int k=0;k<sizeS;++k) if(G[k][0]==2 && g<=m[s][m[k][s]]) {
        P p{0,g,k};
        Solver a(p);
        cout<<cases++<<" ";show(g);cout<<" ";show(k);
        cout<<" rows="<<a.rows.size()<<" ";
        int mirror=a.mirror();
        if(mirror>=0){cout<<"mirror ";show(mirror);cout<<endl;continue;}
        if(m[g][g]==k && m[g][k]==0){cout<<"C3"<<endl;continue;}
        int n_axial=0,single=0;
        bool matched=true,ratio=true;
        for(auto z:a.rows) {
            if(axial(z)){
                ++n_axial;
                if(p!=axial_special || z.A!=axial_a) pass=false;
            }
            if(z.r>4) continue;
            if((z.A&1) && z.n==1) {
                ++single;
                if(z.r==0) matched=false;
            }
            if(z.r>2*z.n) ratio=false;
        }
        cout<<"axial="<<n_axial<<" single="<<single<<" ";
        if(single==0) cout<<"no-single";
        else if(matched && ratio) cout<<"ratio";
        else if(p==last){cout<<"last";++exceptions;}
        else {cout<<"unknown";pass=false;}
        cout<<endl;
    }
    if(cases!=21 || exceptions!=1) pass=false;
    Solver a(last);
    cout<<"Last case, 1 <= n <= 2, id in A, r <= 4"<<endl;
    for(auto z:a.rows) if((z.A&1) && z.n<=2 && z.r<=4) showrow(z);
    cout<<"Last case, n = 0, 3102 in D, r <= 4"<<endl;
    for(auto z:a.rows) if(z.n==0 && (z.D&bit(indexof(3102))) && z.r<=4) showrow(z);
    cout<<"Last case, b = (0,1,1,0) up to adding and scaling"<<endl;
    V b{0,1,1,0},c{1,1,0,0};
    int filtered=0;
    for(auto z:a.rows) {
        bool ok=true;
        for(int i=0;i<sizeS;++i) {
            V x=applyper(i,b);
            if((z.A&bit(i)) && x[0]==0 && x!=b) ok=false;
            if((z.D&bit(i)) && x[3]==0 && x!=c && x!=applyper(s,c)) ok=false;
        }
        if(!ok) continue;
        ++filtered;
        if(z.r>2*z.n) pass=false;
    }
    cout<<"filtered="<<filtered<<" all r <= 2n"<<endl;
    cout<<(pass?"PASS":"FAIL")<<endl;
    return pass?0:1;
}
