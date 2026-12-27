// Orbit lemma for four copies sending one and the same corner to the vertices.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using V=array<int,4>;
using Mask=uint32_t;
vector<V> G;
int m[24][24];
constexpr V id{0,1,2,3};
constexpr Mask full=(Mask(1)<<24)-1;
Mask image[24];
Mask bit(int i) { return Mask(1)<<i; }
int number=0, cases=0;
bool check_mask(Mask D) {
    // Full S_4-orbit labelled by the identity position in D.
    Mask seen=1, old=0;
    while(old!=seen) {
        old=seen;
        for(int i=0;i<24;++i) if(D&bit(i))
            for(int j:id) if(seen&bit(j)) seen|=bit(G[i][j]);
    }
    return seen==15;
}
bool rec(int k,Mask used) {
    ++number;
    if(!check_mask(full^used)) return false;
    for(int i=k;i<24;++i)
        if(!(image[i]&(used|1)) && !rec(i+1,used|image[i])) return false;
    return true;
}
int main() {
    V x=id;
    do { G.push_back(x); } while(next_permutation(x.begin(),x.end()));
    for(int i=0;i<24;++i) for(int j=0;j<24;++j) {
        for(int k:id) x[k]=G[i][G[j][k]];
        m[i][j]=int(find(G.begin(),G.end(),x)-G.begin());
        assert(m[i][j]<24);
    }
    for(int i=0;i<24;++i) if(G[i][0]==1)
    for(int j=0;j<24;++j) if(G[j][0]==2)
    for(int k=0;k<24;++k) if(G[k][0]==3) {
        ++cases;
        for(int t=0;t<24;++t)
            image[t]=bit(t)|bit(m[i][t])|bit(m[j][t])|bit(m[k][t]);
        if(!rec(0,0)) {cout<<"FAIL"<<endl;return 1;}
    }
    cout<<"transversals="<<cases<<" patterns="<<number<<endl;
    cout<<"PASS"<<endl;
}
