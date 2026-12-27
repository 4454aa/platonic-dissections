// Candidate rejection by a second point with only one possible covering tile.
struct Cut {
    array<A,40> acts;
    int used=0;
    void push(A a){
        if(find(acts.begin(),acts.begin()+used,a)==acts.begin()+used){
            assert(used<int(acts.size()));
            acts[used++]=a;
        }
    }
};
struct Ball{ P x;int tip;int bound=4;Z tol=0;};
Ball send(Ball q,int i,bool inverse=false){
    assert(i>=0&&i<=4);
    if(i==4){
        q.tol+=(q.bound+(inverse?11:5))*radius;
        if(inverse){
            q.x=act(q.x-col[q.tip],inv(p));q.tip=inv(p)[q.tip];
        }else{
            q.tip=p[q.tip];q.x=act(q.x,p)+col[q.tip];
        }
        q.bound+=6;return q;
    }
    if(inverse){
        q.x=act(q.x-position(i,unit),pull[i]);q.tip=pull[i][q.tip];
    }else{
        q.x=act(q.x,sig[i])+position(i,unit);q.tip=sig[i][q.tip];
    }
    q.bound++;return q;
}
struct Witness{
    int i=-1,j=-1,k=-1;
    int why=-1;
    int rule[5]{};
};
struct Sample{
    int tip=0;
    V low{};
    int den=4;
    int apex=-1;
    int axis=-1;
    int choices(int* opt)const{
        if(apex>=0){opt[0]=-1;return 1;}
        int n=0;
        for(int j:all)if(j==tip||low[j]>=den)opt[n++]=j;
        opt[n++]=4;
        return n;
    }
    Ball point(A unit)const{
        if(axis>=0){assert(apex==0&&axis>=1&&axis<=3);return {position(axis,unit)-position(0,unit),0};}
        if(apex>=0){assert(apex<=1);return {P{},apex};}
        assert((den==2||den==4||den==8)&&tip>=0&&tip<4);
        int sum=0;
        for(int j:all)if(j!=tip){assert(low[j]>=0);sum+=low[j];}
        assert(sum<=3*den);
        P z{};
        for(int i:all)if(i!=tip)for(int k=0;k<8;k++){
            assert(unit[k]%den==0);
            z[i][k]=unit[k]/den*low[i];
        }
        z[tip]=unit;
        for(int i:all)if(i!=tip)z[tip]=z[tip]-z[i];
        return {z,tip};
    }
};
struct Trail{
    Sample s;
    Witness w[5];
};
void deny(const Ball& q,int rule,Cut& c){
    assert(rule>=0&&rule<8);
    Ball t=rule<4?q:send(q,4);
    assert(t.tip!=rule%4);
    c.push(t.x[rule%4]+cn(t.tol));
}
Cut clause(const Trail&t){
    Cut c;
    Ball y=t.s.point(unit);
    int opt[5];int len=t.s.choices(opt);
    for(int part=0;part<len;part++){
        const Witness &w=t.w[part];
        Ball x=opt[part]<0?y:send(y,opt[part],true);
        if(w.why>=0){deny(x,w.why,c);continue;}
        assert(w.i!=w.j && w.k!=w.j);
        Ball p=send(x,w.i),q=send(p,w.j,true);
        Ball m=send(q,w.k);
        for(int j:all)c.push(-m.x[j]+cn(m.tol)-(j==m.tip?2*unit:A{}));
        for(int j=0;j<5;j++)if(j!=w.k){
            Ball z=send(m,j,true);
            deny(z,w.rule[j],c);
        }
    }
    return c;
}
// Everything below suggests samples and paths only.
using D4=array<double,4>;
struct P4{D4 x;int tip;double rad=0;int bound=4;};
double alpha;
D4 vv[4];
void at_point(const Basis& a){
    alpha=value(unit,a);
    for(int j:all)for(int i:all)vv[j][i]=value(col[j][i],a);
}
P4 map_pt(P4 u,int i,bool inverse,bool external=false){
    V f=i==4?p:sig[i];
    V s=inverse?inv(f):f;
    int j=inverse?u.tip:f[u.tip];
    D4 t{};
    for(int k:all)t[k]=i==4?vv[j][k]:alpha*(k==i);
    if(inverse)for(int k:all)u.x[k]-=t[k];
    D4 x=u.x;
    for(int k:all)u.x[s[k]]=x[k];
    if(!inverse)for(int k:all)u.x[k]+=t[k];
    u.tip=s[u.tip];
    if(i==4)u.rad+=double(radius)/scale*(u.bound+(inverse?11:5));
    u.bound+=i==4?6:1;
    return u;
}
double outside(P4 q,int &why,bool inD=false){
    double z=-1.e5;
    for(int k:all)if(q.tip!=k){
        double t=-q.x[k]-q.rad;
        if(t>z)z=t,why=k;
    }
    if(z>0||inD)return z;
    P4 y=map_pt(q,4,false);
    for(int k:all)if(k!=y.tip){
        double t=-y.x[k]-y.rad;
        if(t>z)z=t,why=4+k;
    }
    return z;
}
bool forced(const P4& x,int j,int k,double& gap,Witness& best){
    P4 z=map_pt(x,k,false,true);
    double m=1.e5;for(int a:all)m=min(m,z.x[a]+(a==z.tip?2*alpha:0)-z.rad);
    if(m<=gap)return false;
    int a[5]{};
    for(int h=0;h<5;h++)if(h!=k){
        m=min(m,outside(map_pt(z,h,true),a[h],h==4));
        if(m<=gap)return false;
    }
    gap=m;best.k=k;best.j=j;best.why=-1;
    for(int h=0;h<5;h++)best.rule[h]=a[h];
    return true;
}
double no_choice(P4 x,Witness& best,double floor,int source,int budget){
    int why=-1;
    double h=outside(x,why,source==4);
    if(h>floor){best.why=why;return h;}
    double z=floor;
    for(int i=0;i<5;i++){
        if(i==source)continue;
        P4 y=map_pt(x,i,false);
        for(int j=0;j<5;j++)if(i!=j){
            if(budget==1&&i!=4&&j!=4)continue;
            P4 t=map_pt(y,j,true,true);
            int skip=0;for(int a:all)if(a!=t.tip&&t.x[a]<t.rad+z)skip=1;if(skip)continue;
            for(int k=0;k<5;k++)if(k!=j){
                if(budget==1&&k==4)continue;
                if(forced(t,j,k,z,best))best.i=i;
            }
        }
    }
    return z;
}
bool witness(const Sample&s,Trail&ans,double&gap,int budget){
    Ball r=s.point(unit);
    P4 y{};y.tip=r.tip;
    for(int i:all)y.x[i]=double(r.x[i][1])/scale*alpha;
    Trail t;t.s=s;
    double g=1.e5;
    int opt[5];int len=s.choices(opt);
    for(int k=0;k<len;k++){
        int j=opt[k];
        P4 x=j<0?y:map_pt(y,j,true);
        double h=no_choice(x,t.w[k],gap,j,budget);
        if(h<=gap)return false;
        g=min(g,h);
    }
    ans=t;gap=g;return true;
}
bool try_conflict(const Basis&a,Cut& c,int budget){
    at_point(a);
    Trail best;double gap=1.e-7;
    for(int tip:{0,1}){Sample s{};s.apex=tip;witness(s,best,gap,budget);}
    for(int i:{1,2,3}){Sample s{};s.apex=0;s.axis=i;witness(s,best,gap,budget);}
    for(int j:all)for(int u:{1,3,5,7,9})for(int v:{1,3,5,7,9})for(int w:{1,3,5,7,9})
        if(u+v+w<=11){
             Sample s{};s.tip=j;
             for(int l=0;l<3;l++)s.low[(j+l+1)%4]=l==0?u:l==1?v:w;
             witness(s,best,gap,budget);
        }
    if(gap<=1.e-7)return false;
    c=clause(best);
    assert(c.used>0);
    for(int k=0;k<c.used;k++)if(value(c.acts[k],a)>=-1.e-8)return false;
    return true;
}
