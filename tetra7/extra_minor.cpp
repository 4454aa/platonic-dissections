#include "extra_minor.hpp"
Group G;
int main(){
    for(auto a:{pair<int,int>{24,0},{24,1},{60,0}}){
        G.init(a.first,a.second);
        Extra::inspect(G,&cout);
    }
}
