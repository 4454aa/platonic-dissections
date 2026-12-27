// Local case for a four-cycle, with rotations close to a coordinate permutation.
// See local.md. No calls to an external solver.
#include "linear.hpp"

constexpr Z err=scale/1024;
using Block=vector<A>;
using Clause=vector<Block>;
struct Point{ int j; P u; };
constexpr int twice[4][4]={{1,2,1,0},{0,1,2,1},{1,0,1,2},{0,-1,-2,-1}};
struct Check : LP {
    V p,s;
    P col[4];
    A unit;
    vector<Clause> clauses;
    vector<int> required;
    int flip,init;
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
    Point sigma(Point x)const{
        P o=position(0,unit);
        return {s[x.j],o+act(x.u-o,s)};
    }
    Block inD(Point x)const{
        Block rows;
        for(int k:all)if(k!=x.j){
            rows.push_back(soft(x.u[k]));
            rows.push_back(soft(x.u[k]-col[x.j][k]));
        }
        if(x.j)rows.push_back(soft(unit-3*x.u[x.j]));
        return rows;
    }
    void inF(Block &rows,Point x)const{
        P q=x.u-position(0,unit);
        for(int k:all)if(k!=x.j)rows.push_back(soft(q[k]));
        int z=p[x.j]; P d=col[z]+act(q,p);
        for(int k:all)if(k!=z)rows.push_back(soft(d[k]));
        if(z)rows.push_back(soft(unit-3*d[z]));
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
        for(int a:{0,1}){
            int j=p[a],k=p[1-a];
            include(inD({j,col[j]}));
            add(soft(unit-col[k][j]));
        }
        for(int a:{2,3})
            disjunction({unit-col[p[0]][p[a]],unit-col[p[1]][p[a]]});
        Block out;
        for(int a:{2,3})for(int i:all)if(p[a]!=i)out.push_back(-col[p[a]][i]);
        disjunction(out);
        for(int a:{0,1}){
            int j=p[a]; Point x{j,col[j]};
            if(init==a+1){
                Block rows;inF(rows,x);include(rows);
                x=sigma(x);
            }
            for(int i=1;i<4;i++){
                V r=cyclic(i);
                Point t{r[x.j],act(x.u,r)},z=sigma(t);
                Block switched=inD(z);
                inF(switched,z);
                clauses.push_back({inD(t),switched});
            }
        }
        if(!init)for(int i=1;i<4;i++){
            Clause c;
            for(int a:{0,1}){
                V r=cyclic(i);
                Point t=sigma({r[p[a]],act(col[p[a]],r)});
                Block rows=inD(t);inF(rows,t);
                c.push_back(rows);
            }
            clauses.push_back(std::move(c));
        }
    }
    V primary(int j)const{return j?cyclic(j):s;}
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
    void apart(){
        if(!flip||!((p[0]==0 && p[1]==3)||(p[1]==0 && p[0]==3)))return;
        Block opts;
        for(int i:all)for(int j:all){
            A d=56*col[j][i]-(28*twice[i][j])*unit;
            opts.push_back(d-unit);opts.push_back(-d-unit);
        }
        disjunction(opts,false);
    }
    // Choose a violated clause heuristically. Keep every alternative.
    bool walk(Basis a){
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
            if(possible(b,start)&&!walk(b))return false;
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
        for(flip=0;flip<2;flip++){
            s=reversal(flip);
            p=all;
            do{
                for(init=0;init<=2;init++){
                    base();
                    add(cn(3*err)-unit);
                    if(!solve())return false;
                    base();
                    add(unit-cn(3*err));
                    mandatory();
                    apart();
                    if(!solve())return false;
                }
            }while(next_permutation(p.begin(),p.end()));
        }
        return true;
    }
};
Check test;
int main(){
    if(!test.verify())return 1;
    assert(test.records==288);
    cout<<"PASS blocks "<<test.records<<" nodes "<<test.calls
        <<" dual "<<test.proofs<<" pivots "<<test.iterations<<endl;
}
