// One forced pair. See near.md for the two radii and the special cases.
#include "../hinge/linear.hpp"
#include "four.hpp"

using Block=vector<A>;
using Clause=vector<Block>;
struct Check : LP, Four {
    V p;
    P col[4];
    A unit;
    vector<Clause> clauses;
    vector<int> required;
    int flip,init;
    Z radius,err;
    Z calls=0,records=0;
    A soft(A x)const{return x+cn(err);}
    void forms(){
        unit={};
        for(int i:all){
            unit=unit+var(i+1)-one;
            for(int j:all)col[j][i]=var(i+1)-one;
        }
        for(int t=0;t<3;t++)for(int j=0;j<3;j++){
            int a=(j+t)%4,b=(t+(j+1)%3)%4;
            A x=var(t+5)-one;
            col[b][a]=col[b][a]+x;
            col[a][b]=col[a][b]-x;
        }
    }
    Block inD(int a,P z)const{
        Block b;
        for(int j:all)if(j!=a){
            b.push_back(soft(z[j]));
            b.push_back(soft(z[j]-col[a][j]));
        }
        if(a!=3)b.push_back(soft(unit-3*z[a]));
        return b;
    }
    void testpoint(int i,P z){
        include(inD(i,z));
        if(i==3)return;
        Clause options;
        for(int j:all)if(j!=i)options.push_back({soft(z[j]-unit)});
        Block both;
        for(int j:{0,1,2})if(j!=i){
            Block b=inD(j,act(z,move(i,j)));
            both.insert(both.end(),b.begin(),b.end());
        }
        options.push_back(both);clauses.push_back(options);
    }
    void include(const Block&r){for(A a:r)add(a);}
    void disjunction(const Block &options,bool relax=true){
        Clause c;
        for(A x:options)c.push_back({relax?soft(x):x});
        clauses.push_back(std::move(c));
    }
    void base(){
        reset();clauses.clear();
        add(unit);add(one-unit);
        Block options{unit-one};
        for(int i=1;i<8;i++){
            add(2*one-var(i));
            options.push_back(var(i)-2*one);
            options.push_back(-var(i));
        }
        disjunction(options,false);
        for(int i:{0,1}){
            int j=p[i];
            add(soft(3*unit+col[j][j]));
            testpoint(j,col[j]);
            for(int u:all)if(i!=u && (i==0||u==0))
                testpoint(j,col[j]+position(p[u],unit)-position(j,unit));
        }
        Block out;
        for(int a:{2,3})for(int i:all)if(p[a]!=i)out.push_back(-col[p[a]][i]);
        disjunction(out);
        for(int j:{3,1-target}){
            Clause opt;
            for(int k:{p[2],p[3]})if(k!=j){
                Block b;
                for(int a:{p[0],p[1]})if(a!=j)b.push_back(soft(col[a][j]-col[k][j]));
                opt.push_back(b);
            }
            clauses.push_back(opt);
        }
        include(inD(2,position(target,unit)));
        if(p[0]==2||p[1]==2){
            int m=p[0]==2?0:1;
            for(int l:all)if(sig[l][m]==l){
                P x=act(position(target,unit)-col[2],inv(p));
                P y=act(x,sig[l])+position(l,unit);
                Clause a; for(int i:all)if(i!=m)a.push_back({soft(x[i]-unit)});
                a.push_back(inD(l,y));clauses.push_back(a);
            }
        }
        int idx=(p[0]<2 && p[1]<2)?2:(p[0]>=2 && p[1]>=2)?target:-1;
        if(idx>=0){
            Block apart;
            for(int i:all)for(int j:all){
                A d=256*(col[j][i]-(i==idx?unit:A{}));
                apart.push_back(d-unit);apart.push_back(-d-unit);
            }
            disjunction(apart,false);
        }
    }

    vector<pair<int,A>> dims(int tip)const{
        vector<pair<int,A>> ret;
        for(int i:all)if(primary(i)[tip]==i)
            for(int k:all)if(k!=tip)
                ret.emplace_back(k,col[i][primary(i)[k]]);
        return ret;
    }
    void mandatory(){
        for(int l:{0,1}){
            int j=p[l];
            for(int m:{0,1})for(int i:all)if(primary(i)[m]==j)
                for(auto [k,u]:dims(l))for(auto [r,v]:dims(m)){
                    Block opts{-u,-v,-unit-col[j][j]};
                    for(int z:all)if(z!=j){
                        A y=col[j][z]-(z==i?unit:A{});
                        opts.push_back(-unit-y);
                        opts.push_back(y-unit);
                        if(z==p[k])opts.push_back(-u-y);
                        if(z==primary(i)[r])opts.push_back(y-v);
                    }
                    disjunction(opts);
                }
        }
    }
    // Choose a violated clause heuristically. Keep every alternative.
    #include "npath.hpp"
    int cuts=0;
    bool walk(Basis a,int depth=0){
        calls++;
        int choice=-1;double best=1.e-11;
        for(int t=0;t<int(clauses.size());t++)if(!required[t]){
            const Clause&c=clauses[t];
            double bad=1.e30;
            for(const Block&b:c){
                double v=0;
                for(const A&x:b)v=max(v,-value(x,a));
                bad=min(bad,v);
                if(bad==0)break;
            }
            bad/=c.size();
            if(bad>best)best=bad,choice=t;
        }
        if(choice<0){
            Cut t;
            if(depth<80&&cuts<2000&&try_conflict(a,t,4)){
               cuts++;
               int mark=n;
               for(int i=0;i<t.used;i++){
                    add(t.acts[i]);Basis b=a;
                    if(possible(b,mark)&&!walk(b,depth+1))return false;
                    n=mark;
               }
               return true;
            }
            cerr<<"cuts="<<cuts<<" ";
            cerr<<"Unresolved "<<flip<<" ";
            for(int x:p)cerr<<x;
            cerr<<" initial "<<init<<" scale "<<value(unit,a);
            for(int j=1;j<8;j++)cerr<<" "<<a.t[0][j]-1;
            cerr<<endl;return false;
        }
        int start=n;
        required[choice]=1;
        for(const auto&rows:clauses[choice]){
            include(rows);Basis b=a;
            if(possible(b,start)&&!walk(b,depth+1))return false;
            n=start;
        }
        required[choice]=0;
        return true;
    }
    bool solve(){
        records++;
        required.assign(clauses.size(),0);
        Basis b;return !possible(b)||walk(b);
    }
    bool verify(){
        forms();
        bool ok=true;
        for(flip=0;flip<4;flip++){
            load(flip);p=all;
            do{
                bool wide=(p[0]==3||p[1]==3)&&p[0]!=2&&p[1]!=2;
                radius=scale>>(wide?11:19);
                err=64*radius;
                for(init=wide?0:1;init<2;init++){
                    cuts=0;
                    base();
                    if(!init)add(cn(3*err)-unit);
                    else {
                        add(unit-cn(wide?3*err:scale/2048));
                        mandatory();
                    }
                    if(!solve())ok=false;
                }
            }while(next_permutation(p.begin(),p.end()));
        }
        if(!ok)return false;
        return true;
    }
};
Check test;
int main(){
    if(!test.verify())return 1;
    assert(test.records==128);
    cout<<"PASS blocks "<<test.records<<" nodes "<<test.calls
        <<" dual "<<test.proofs<<" pivots "<<test.iterations<<endl;
}
