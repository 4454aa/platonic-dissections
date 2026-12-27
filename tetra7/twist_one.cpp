// One common source for four corners with the rotated octahedral group.
// The basis 1,sqrt(2) is selected for the shared exact verifier.
#define T7_SQRT2
#include "twist_group.hpp"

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
