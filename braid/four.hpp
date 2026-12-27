V inv(V x){V y;for(int i:all)y[x[i]]=i;return y;}
V comp(V x,V y){for(auto& v:y)v=x[v];return y;}
struct Four{
    int index,target;
    V pull[4],sig[4];
    void load(int v){
        index=v;
        pull[0]=all;pull[1]={3,0,2,1};
        pull[2]=v>=2?V{3,2,0,1}:V{2,3,0,1};
        pull[3]=(v%2)?V{0,3,2,1}:V{0,2,3,1};
        for(int j:all)sig[j]=inv(pull[j]);
        target=sig[2][3];assert(target==(v<2?1:0));
    }
    V primary(int i)const{return sig[i];}
    V move(int i,int j)const{return comp(sig[j],pull[i]);}
};
