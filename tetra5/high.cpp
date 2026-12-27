// Two largest coordinates equal. The case of two coincident pairs is
// settled in double.cpp. The angular tests below assume b_2 > b_3.
#include "tetra_interval.hpp"
struct Signature {int pack;unsigned q,d;};
vector<Signature> all;
vector<S> E;
int pos[24];
unsigned conflict[12]{};
struct Poly {X v,w;};
using P3=array<Z,3>;using P5=array<Z,5>;
P3 dot(Poly a,Poly b){
    P3 c{};
    for(int i:I){
        c[0]+=a.v[i]*b.v[i];
        c[1]+=a.v[i]*b.w[i]+a.w[i]*b.v[i];
        c[2]+=a.w[i]*b.w[i];
    }
    return c;
}
template<size_t N>bool negative(array<Z,N> x){
    return *max_element(x.begin(),x.end())<=0&&*min_element(x.begin(),x.end())<0;
}
bool incompatible(Poly a,Poly b){
    auto x=dot(a,a),y=dot(b,b),z=dot(a,b);
    P5 p{};
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)p[i+j]+=4*z[i]*z[j]-x[i]*y[j];
    return negative(z)||negative(p);
}
void init(){
    S s=I;
    do{group.push_back(s);if(s[0]<s[1])E.push_back(s);}while(next_permutation(s.begin(),s.end()));
    for(int i=0;i<24;++i){
        S h=group[i];if(h[0]>h[1])swap(h[0],h[1]);
        pos[i]=find(E.begin(),E.end(),h)-E.begin();
    }
    X V{1,1,0,0},W1{2,2,0,-3};
    Poly direction[12];
    for(int i=0;i<12;++i){
        direction[i]={per(E[i],V)-V,per(E[i],W1)-W1};
        for(int j=1;j<i;++j)if(incompatible(direction[i],direction[j])){
            conflict[i]|=bit(j);conflict[j]|=bit(i);
        }
    }
    for(S a:group)if(a[0]==1)
    for(S b:group)if(b[0]==2)
    for(S c:group)if(c[0]==3){
        int k=family.size();family.emplace_back(Pack{I,a,b,c});
        map<pair<unsigned,unsigned>,bool> seen;
        for(auto m:family.back().d){
            unsigned q=0,d=0;
            for(int i=0;i<24;++i){
                if(m&bit(i))q|=bit(pos[i]);
                if(m&bit(i+24))d|=bit(pos[i]);
            }
            if(q&~63u)continue;
            bool good=true;
            for(unsigned v=d;v;v&=v-1)if(conflict[__builtin_ctz(v)]&d)good=false;
            if(good)seen[{q,d}]=true;
        }
        for(auto [t,used]:seen)all.push_back({k,t.first,t.second});
    }
    assert(family.size()==216&&all.size()==276);
}
long boxes=0,peak=0,counts[5]{};
struct Domain {
    Box rot;
    Z a,ar,s,sr;
    Ball base()const{
        Z t=scale/2-a;
        return {{a,a,t+s,t-s},root(4*ar*ar+2*sr*sr)};
    }
    Z bound()const{return up(3*(a+ar),2);}
};
struct Test {
    Motion g;
    Ball b[12];
    Test(const Domain& x):g(x.rot,x.base(),x.bound()){}
    void keep(vector<int>& ids,Ball x,int type,int j=-1)const{
        Mask mask=g.allowed(x);
        int last=0;
        for(int k:ids){
            const auto& t=all[k];
            if(j>=0&&!(bit(j)&(type==1?t.d:t.q))){ids[last++]=k;continue;}
            auto& f=family[t.pack];
            for(Mask m:(type==1?f.q:type==2?f.d:f.world))if(!(m&~mask)){ids[last++]=k;break;}
        }
        ids.resize(last);
    }
    int prune(vector<int>& ids){
        if(!g.corner())return 1;
        unsigned q=0,d=1;
        for(int i=0;i<12;++i){
            b[i]={per(E[i],g.B.x),g.B.e};
            if(i<6&&g.near(b[i])&&g.cap(g.transform(b[i])))q|=bit(i);
            if(i==1){
                X z=g.rotate(X{0,0,-scale,scale},true);
                if(min({z[1],z[2],z[3]})+up(1225*g.eta,1000)+2>=0)d|=bit(i);
            }else if(i>1&&g.inside(g.transform(b[i],true)))d|=bit(i);
        }
        int last=0;unsigned uq=0,ud=0;
        for(int k:ids){
            const auto& t=all[k];
            if((t.q&~q)||(t.d&~d))continue;
            ids[last++]=k;uq|=t.q;ud|=t.d;
        }
        ids.resize(last);
        if(ids.empty())return 2;
        if(25*g.eta>7*scale)return -1;
        for(X y:{X{300,300,0,0},X{200,200,200,0},X{150,150,150,150},
                X{396,204,0,0},X{210,210,120,60},X{225,225,75,75}}){
            keep(ids,{(scale/600)*y},0);if(ids.empty())return 3;
        }
        for(unsigned v=uq;v;v&=v-1){
            int i=__builtin_ctz(v);
            keep(ids,g.transform(b[i]),2,i);if(ids.empty())return 4;
        }
        for(unsigned v=ud&~1u;v;v&=v-1){
            int i=__builtin_ctz(v);
            keep(ids,g.transform(b[i],true),1,i);if(ids.empty())return 4;
        }
        return -1;
    }
};
void check(Domain x, long depth, vector<int> ids){
    ++boxes;peak=max(peak,depth);
    if(x.s-x.sr>scale/2-x.a+x.ar){++counts[0];return;}
    Test t(x);
    int outcome=t.prune(ids);
    if(outcome>=0){++counts[outcome];return;}
    int j=max_element(x.rot.r.begin(),x.rot.r.end())-x.rot.r.begin();
    Z *mid=&x.rot.q[j],*rad=&x.rot.r[j];
    if(3*max(4*x.ar,3*x.sr)>2*t.g.eta){
        if(4*x.ar>=3*x.sr){mid=&x.a;rad=&x.ar;}
        else {mid=&x.s;rad=&x.sr;}
    }
    assert(*rad>0&&*rad%2==0);
    *rad/=2;*mid-=*rad;check(x,depth+1,ids);
    *mid+=2* *rad;check(x,depth+1,ids);
}
int main(){
    init();
    vector<int> ids;
    for(int i=0;i<int(all.size());++i)ids.push_back(i);
    for(int parity:{1,-1})for(int j:I){
        Z w=3*scale/50;
        Domain x{{{},{Qn,Qn,Qn,Qn},parity},scale/2-w,w,w,w};
        x.rot.q[j]=Qn;x.rot.r[j]=0;
        check(x,0,ids);
    }
    long total=0;
    cout<<"packs="<<family.size()<<" contacts="<<all.size()<<" boxes="<<boxes<<" depth="<<peak<<'\n';
    for(long n:counts){cout<<n<<' ';total+=n;}
    cout<<'\n';
    assert(2*total==boxes+8);
    cout<<"PASS\n";
}
