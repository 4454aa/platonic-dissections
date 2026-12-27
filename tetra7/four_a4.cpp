
#include "four_a4.hpp"

int main(){
    A4::verify(&cout);
    Group g;
    for(int n:{24,60}){
        g.init(n,2);First::Selection all;all.make(g);
        int cnt[6]={};
        for(auto cfg:all.v)cnt[A4::identify(g,cfg)]++;
        cout<<n<<" configurations "<<all.v.size()<<" outside "<<cnt[0]<<" classes";
        for(int i=1;i<=5;i++)cout<<" "<<cnt[i];
        cout<<endl;
    }
}
