// In a mixed signature near a permutation, either D includes the
// almost-axial contact (01) or (01)(23), or another obstruction holds.
#define HALF_LIBRARY
#include "half.cpp"
int main(){
    initialize();
    for(int k:{3,7}){
        init_signatures(k);
        int mixed=0,filtered=0,contact=0,allroles=0,twoaxes=0;
        for(auto a:all){
            unsigned q=0,d=0;
            bool ok=true,pair=false;
            for(int i=0;i<int(E.size());++i){
                S h=E[i];
                if(a.q&bit(i))q|=bit(h[0]);
                if(!i||!(a.d&bit(i)))continue;
                if(!h[0]||(h[0]!=1&&h[1]!=1))ok=false;
                if(h[0]==1&&!h[1])pair=true;
                d|=bit(h[0]);
            }
            if(!(q&14))continue;
            ++mixed;
            if(!ok)continue;
            ++filtered;
            if(pair){++contact;continue;}
            if((q&14)==14){++allroles;continue;}
            assert(k==3&&(d&12)==12);++twoaxes;
        }
        cout<<"kind="<<k<<" mixed="<<mixed<<" filtered="<<filtered
            <<" pair="<<contact<<" all_roles="<<allroles<<" two_axes="<<twoaxes<<'\n';
    }
    cout<<"PASS\n";
}
