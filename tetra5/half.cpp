// Exact exclusion of b_0 <= 1/2 once the largest coordinate is unique.
// Bit i of 'kind' indicates the strict gap b_i > b_{i+1}.
#include "tetra_interval.hpp"
#include <string>
bool edge_case=false;
struct Signature {int pack;unsigned q,d;};
vector<Signature> all;
vector<S> E;
int pos[24],nv,kind;
unsigned conflict[24]{};
using Triple=array<X,3>;
constexpr int index3[3]{1,5,25};
template<size_t N>bool negative(array<Z,N> x){
    return *max_element(x.begin(),x.end())<=0&&*min_element(x.begin(),x.end())<0;
}
bool incompatible(Triple a,Triple b){
    array<Z,53> d{},n1{},n2{};
    for(int i=0;i<3;++i)for(int j=0;j<3;++j){
        int k=index3[i]+index3[j];
        for(int r:I){
            d[k]+=a[i][r]*b[j][r];
            n1[k]+=a[i][r]*a[j][r];
            n2[k]+=b[i][r]*b[j][r];
        }
    }
    array<Z,105> p{};
    for(int i=0;i<=50;++i)for(int j=0;j<=50;++j)p[i+j]+=4*d[i]*d[j]-n1[i]*n2[j];
    return negative(d)||negative(p);
}
void init_signatures(int t){
    kind=t;nv=edge_case?2:t==7?4:3;
    E.clear();all.clear();fill(begin(conflict),end(conflict),0);
    X key{};
    for(int i=0;i<3;++i)if(bit(i)&kind)for(int j=0;j<=i;++j)++key[j];
    vector<X> values;
    for(int i=0;i<24;++i){
        X v=per(group[i],key);
        pos[i]=find(values.begin(),values.end(),v)-values.begin();
        if(pos[i]==int(values.size())){values.push_back(v);E.push_back(group[i]);}
    }
    Triple v[24]{};
    for(int i=0;i<int(E.size());++i){
        for(int j=0;j<3;++j)if(bit(j)&kind){
            X z{};for(int r=0;r<=j;++r)z[r]=1;
            v[i][j]=per(E[i],z)-z;
        }
        for(int j=1;j<i;++j)if(incompatible(v[i],v[j])){
            conflict[i]|=bit(j);conflict[j]|=bit(i);
        }
    }
    for(int k=0;k<int(family.size());++k){
        map<pair<unsigned,unsigned>,bool> seen;
        for(auto m:family[k].d){
            unsigned q=0,d=0;
            bool good=true;
            for(int i=0;i<24;++i){
                if(m&bit(i)){
                    if(group[i][0]&&(group[i][1]||kind==5)){good=false;break;}
                    q|=bit(pos[i]);
                }
                if(m&bit(i+24))d|=bit(pos[i]);
            }
            if(!good)continue;
            // Edge contacts on face x_3=0 only, after possibly exchanging 2 and 3.
            if(edge_case&&(d&(bit(2)|bit(3)|bit(5)|bit(9)|bit(10))))continue;
            for(unsigned y=d;y;y&=y-1)if(conflict[__builtin_ctz(y)]&d)good=false;
            if(good)seen[{q,d}]=true;
        }
        for(auto [v,used]:seen)all.push_back({k,v.first,v.second});
    }
    assert(all.size()==(edge_case?131u:kind==7?493u:kind==3?488u:112u));
}
struct Probe {X y; Mask m;Z r;};
vector<vector<Probe>> fixedpoints;
void initialize(){
    S s=I;do{group.push_back(s);}while(next_permutation(s.begin(),s.end()));
    for(S a:group)if(a[0]==1)for(S b:group)if(b[0]==2)for(S c:group)if(c[0]==3)
        family.emplace_back(Pack{I,a,b,c});
    for(X y:{X{300,300,0,0},X{200,200,200,0},X{150,150,150,150},
          X{396,204,0,0},X{210,210,120,60},X{225,225,75,75}}){
        map<X,Mask> seen;
        for(int i=0;i<24;++i)seen[per(group[i],(scale/600)*y)]|=bit(i);
        fixedpoints.emplace_back();
        for(auto [x,m]:seen)fixedpoints.back().push_back({x,m,root(norm2(x-A))});
    }
}
struct Cell {
    Matrix V;
    X U{};
    Ball b{};
    int i=0,j=0;
    Z diam=0;
    Z bound=0;
    bool init(){
        diam=-1;bound=0;
        X c{};
        for(int k=0;k<nv;++k){
            X x=V[k];c=c+x;
            U[k]=up(norm2(x-X{0,0,scale,0}),2*(scale-x[2]+x[3]));
            bound=max(bound,U[k]);
            for(int l=0;l<k;++l)if(norm2(x-V[l])>diam){diam=norm2(x-V[l]);i=k;j=l;}
        }
        if(1000*bound<577*scale)return false;
        for(Z& x:c)x/=nv;
        Z r=0;
        for(int k=0;k<nv;++k)r=max(r,norm2(V[k]-c));
        b={c,root(r)};
        return true;
    }
    void split(int k){
        X z=V[i]+V[j];
        for(Z& x:z){assert(x%2==0);x/=2;}
        V[k]=z;
    }
};
struct Test{
    const Cell& c;
    Motion g;
    Ball b[24];
    Test(const Cell& c,const Box& r):c(c),g(r,c.b,c.bound){}
    Z err(Z len)const{return up(867*g.eta*len,1000*scale)+1;}
    bool fixed(vector<int>& ids)const{
        X bmax{},cmax{},dmax=-3*X{scale,scale,scale,scale};
        for(int j=0;j<nv;++j){
            X v=c.V[j],d=A-g.rotate(v,true);
            for(int i:I){
                bmax[i]=max(bmax[i],v[i]);
                cmax[i]=max(cmax[i],c.U[j]-v[i]);
                dmax[i]=max(dmax[i],d[i]);
            }
        }
        for(const auto& set:fixedpoints){
            Mask ok=0;
            for(auto [y,m,r]:set){
                if(norm2(y-A)<=2*g.U*g.U){
                    X v=g.rotate(y-A,false);
                    if(min(lo(bmax+v),lo(cmax-v))+err(r)>=0)ok|=m;
                }
                if(hi(y)<=g.U){
                    X v=g.rotate(y,true);
                    Z e=err(root(norm2(y-g.B.x))+g.B.e)+1;
                    if(lo(dmax+v)+e>=0)ok|=m<<24;
                }
            }
            int last=0;
            for(int k:ids){
                for(Mask m:family[all[k].pack].world)if(!(m&~ok)){ids[last++]=k;break;}
            }
            ids.resize(last);if(ids.empty())return false;
        }
        return true;
    }
    void keep(vector<int>& ids,Ball x,int type,int j)const{
        Mask mask=g.allowed(x);
        int last=0;
        for(int k:ids){
            auto& a=all[k];
            if(!(bit(j)&(type==1?a.d:a.q))){ids[last++]=k;continue;}
            const auto& p=family[a.pack];
            for(Mask w:(type==1?p.q:p.d))if(!(w&~mask)){ids[last++]=k;break;}
        }
        ids.resize(last);
    }
    bool qtest(S h)const{
        X l=-3*X{scale,scale,scale,scale},u=l;
        for(int j=0;j<nv;++j){
            X v=c.V[j],w=per(h,v)-A;
            X z=v+g.rotate(w,false);
            Z r=err(root(norm2(w)));
            for(int k:I){l[k]=max(l[k],z[k]+r);u[k]=max(u[k],c.U[j]-z[k]+r);}
        }
        return min(lo(l),lo(u))>=0;
    }
    bool dtest(S h)const{
        X m=-3*X{scale,scale,scale,scale};
        for(int j=0;j<nv;++j){
            X v=c.V[j],a=per(h,v)-v;
            if(!norm2(a))continue;
            X y=g.rotate(a,true);Z e=err(root(norm2(a)));
            for(int i=1;i<=3;++i)m[i]=max(m[i],y[i]+e);
        }
        return min({m[1],m[2],m[3]})>=0;
    }
    int prune(vector<int>& ids){
        if(!g.corner())return 1;
        if(edge_case){
            // All three rays of the full corner at B lie in the tangent wedge.
            for(int i=2;i<=3;++i)for(int j=1;j<=3;++j)
                if(W(1000)*scale*(g.R[i][j]-g.R[i][0])+W(1225)*g.eta*g.den<0)return 1;
        }
        if(100*g.eta>45*scale)return -1;
        unsigned q=0,d=1,needq=0,needd=0;
        for(int k:ids){needq|=all[k].q;needd|=all[k].d;}
        for(unsigned v=needq|needd;v;v&=v-1){
            int i=__builtin_ctz(v);S h=E[i];b[i]={per(h,g.B.x),g.B.e};
            if((needq&bit(i))&&g.near(b[i])&&g.cap(g.transform(b[i]))&&qtest(h))q|=bit(i);
            if(i&&(needd&bit(i))&&g.inside(g.transform(b[i],true))&&dtest(h))d|=bit(i);
        }
        int last=0;unsigned uq=0,ud=0;
        for(int k:ids){
            auto& a=all[k];
            if((a.q&~q)||(a.d&~d))continue;
            ids[last++]=k;uq|=a.q;ud|=a.d;
        }
        ids.resize(last);
        if(ids.empty())return 2;
        if(100*g.eta>27*scale)return -1;
        if(!fixed(ids))return 3;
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
long boxes=0,peak=0,counts[5]{};
void check(Cell c,Box b,long depth,vector<int> ids){
    ++boxes;peak=max(peak,depth);
    if(!c.init()){++counts[0];return;}
    Test t(c,b);
    int r=t.prune(ids);
    if(r>=0){++counts[r];return;}
    if(4*c.diam>t.g.eta*t.g.eta){
        Cell w=c;w.split(c.i);c.split(c.j);
        check(w,b,depth+1,ids);check(c,b,depth+1,ids);
    }else{
        int k=max_element(b.r.begin(),b.r.end())-b.r.begin();
        assert(b.r[k]>0&&b.r[k]%2==0);
        b.r[k]/=2;b.q[k]-=b.r[k];check(c,b,depth+1,ids);
        b.q[k]+=2*b.r[k];check(c,b,depth+1,ids);
    }
}
#ifndef HALF_LIBRARY
int main(int argc,char**argv){
    if(argc==2&&string(argv[1])=="--edge")edge_case=true;
    else if(argc!=1)return 2;
    initialize();
    X e=(scale/2)*X{1,1,0,0},f=(scale/3)*X{1,1,1,0},m=(scale/4)*X{2,1,1,0},
        a=(scale/6)*X{3,1,1,1},o=(scale/4)*X{1,1,1,1};
    for(int t:{7,3,5}){
        if(edge_case&&t!=3)continue;
        init_signatures(t);
        vector<Matrix> cells;
        if(t==7)cells={Matrix{o,e,m,f},Matrix{o,e,m,a}};
        if(t==3)cells={Matrix{o,e,a,X{}}};
        if(t==5)cells={Matrix{o,f,m,X{}},Matrix{o,m,a,X{}}};
        if(edge_case)cells={Matrix{e,(scale/10)*X{9,1,0,0},X{},X{}}};
        vector<int> ids;
        for(int i=0;i<int(all.size());++i)ids.push_back(i);
        for(int parity:{1,-1})for(int j:I){
            Box b{{},{Qn,Qn,Qn,Qn},parity};
            b.q[j]=Qn;b.r[j]=0;
            for(auto v:cells){
                check(Cell{v},b,0,ids);
                cout<<kind<<" "<<parity<<" "<<j<<" "<<boxes<<" "<<peak<<endl;
            }
        }
    }
    long total=0;
    cout<<"boxes="<<boxes<<" depth="<<peak<<'\n';
    for(long n:counts){cout<<n<<' ';total+=n;}
    cout<<'\n';
    assert(2*total==boxes+(edge_case?8:40));
    cout<<"PASS\n";
}
#endif
