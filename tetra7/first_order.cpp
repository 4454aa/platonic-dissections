
#include "first_order.hpp"

int main(){
    Group G;
    for(int n:{24,60}){
        G.init(n,2);First::Selection ts;ts.make(G);
        map<First::Quad,int>classes;
        for(auto x:ts.v)classes[First::Normal(G,{x.r,x.q1,x.q2,x.q3}).v]++;
        int restricted=0,branches=0,largest=0;
        I top=0;
        for(auto&[t,c]:classes){
            First::Packet m(G,t);
            auto op=m.options();int r=9;
            cout<<n<<" "<<t[1]<<" "<<t[2]<<" "<<t[3]<<" count "<<c
                <<" group "<<m.n<<" defect "<<m.d<<" codim";
            ensure(!op.empty());
            for(auto&v:op){
                cout<<" "<<v.size();r=min(r,int(v.size()));top=max(top,First::height(v));
            }
            cout<<"\n";
            if(r)restricted+=c;
            branches+=int(op.size())*c;
            largest=max(largest,int(op.size()));
        }
        cout<<n<<" triples "<<ts.triples<<" singular "<<ts.singular
            <<" configurations "<<ts.v.size()<<" classes "<<classes.size()
            <<" restricted "<<restricted<<" branches "<<branches<<" max "<<largest
            <<" height "<<top<<endl;
    }
}
