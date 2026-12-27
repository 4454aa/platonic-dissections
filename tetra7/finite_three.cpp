#include "arc_lp.hpp"
using Types=array<int,8>;
using Choice=vector<Rule>;
using Clause=vector<Choice>;
using Point=array<Kvec,4>;
const Kvec one=unit(0),d=unit(1),s=one-d;
Point vertex(int i,Kvec v=one){Point p{};p[i]=v;return p;}
Point operator+(Point a,const Point&b){for(int i=0;i<4;i++)a[i]=a[i]+b[i];return a;}
Point operator-(Point a,const Point&b){for(int i=0;i<4;i++)a[i]=a[i]-b[i];return a;}
Group G;
constexpr int countlimit=20;
struct Case{
    Types p;
    int u,sub,def;
    array<pair<int,int>,3>gap;
    int gaps=0;
    bool valid(int x,int y,int z,int last){
        u=last;p={G.h[1],0,0,G.h[last],x,y,z,0};
        sub=G.subgroup(p);
        if(sub!=G.n&&(sub!=12||G.n!=24))return false;
        if(sub==12)for(int q:p)ensure(G.isA4[q]);
        def=G.defect(array<int,7>{p[0],p[1],p[2],p[3],p[4],p[5],p[6]});
        if(!def)return false;
        gaps=0;
        if(G.order==2){
            gap[gaps++]={0,2};gap[gaps++]={0,3};
        }else{
            gap[gaps++]={0,1};gap[gaps++]={0,2};
            if(u==0)gap[gaps++]={0,3};
            if(u==2)gap[gaps++]={2,3};
        }
        return true;
    }
    void show(ostream&o)const{
        o<<G.n<<" "<<G.mode<<" "<<u<<" "<<p[4]<<" "<<p[5]<<" "<<p[6]<<" def "<<def;
    }
};
using IntVec=array<int,3>;
IntVec cross(IntVec a,IntVec b){
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
int prod(IntVec a,IntVec b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
vector<IntVec> kernel(const vector<IntVec>&rows){
    vector<IntVec>v;
    IntVec z{};
    for(auto a:rows)if(prod(a,a)){
        for(auto b:rows)if(prod(cross(a,b),cross(a,b))){
            auto x=cross(a,b);
            for(auto t:rows)if(prod(t,x))return {};
            v.push_back(x);return v;
        }
        for(int i=0;i<3;i++){z={};z[i]=1;auto x=cross(z,a);if(prod(x,x))v.push_back(x);}
        return v;
    }
    for(int i=0;i<3;i++){z={};z[i]=1;v.push_back(z);}return v;
}
struct Trial{
    Case cfg;
    LP lp;Arc arc;
    Types p;
    Point A[8];
    vector<Clause> tests;
    vector<int> usable[3];
    Trial(Case c,Arc a,double ref=.5,double eps=1.e-9):cfg(c),lp(a,ref,eps),arc(a),p(c.p){
        lp.nonneg(d,true);
        lp.nonneg(one-K(4)*d);
        for(int j=0;j<4;j++){
            int k=(j==0?1:(j==3?cfg.u:0));
            int index=G.order==2?1-k:(1+k)%3;
            A[j]=vertex(j,d)+vertex(index,s);
        }
        for(int j=4;j<7;j++){
            int t=2+3*(j-4);
            A[j]={one-unit(t)-unit(t+1)-unit(t+2),unit(t),unit(t+1),unit(t+2)};
        }
        A[7]=vertex(1,s);
        for(int i=4;i<7;i++)if(G.inside(p[i])){
            int j=p[i]==0?0:p[i]==G.h[1]?1:2;
            int t=G.order==2?1-j:(1+j)%3;
            for(int k=0;k<4;k++)lp.nonneg(d-A[i][k]+(t==k?s:Kvec{}),true);
        }
    }
    // Coordinate k of F_j F_i^{-1}(y), with F_7 equal to identity.
    Form coordinate(int i,int j,int k,const Point&y)const{
        const PMat&R=G.rot[G.mm[p[j]][G.iv[p[i]]]];
        Form v=G.den*A[j][k];
        for(int t=0;t<4;t++)v=v+R[k][t]*(y[t]-A[i][t]);
        return v;
    }
    // First-order condition for the actual tetrahedral subgroup.
    void derivative(){
        if(cfg.sub!=12||cfg.def!=6)return;
        // Canonical matrices are integral signed permutations for this subgroup.
        int M[3][3]={},H[3][3]={},R[7][3][3]={};
        for(int i=0;i<3;i++)for(int j=0;j<3;j++){
            for(int t=0;t<7;t++){
                auto z=G.M[p[t]][i][j]/2;ensure(!z.b&&abs(z.a)<=1);
                M[i][j]+=R[t][i][j]=int(z.a);
            }
            for(int t=0;t<G.order;t++){
                auto z=G.M[G.h[t]][i][j]/2;ensure(!z.b&&abs(z.a)<=1);
                H[i][j]+=int(z.a);
            }
        }
        vector<IntVec>l(6),r(3);
        for(int i=0;i<3;i++)for(int j=0;j<3;j++){
            l[i][j]=M[j][i];l[3+i][j]=H[i][j];
            for(int k=0;k<3;k++)r[i][j]+=(id[i][k]-R[0][i][k])*M[k][j];
        }
        auto L=kernel(l);if(L.size()!=1)return;
        auto a=L[0];
        Form shift[7][3];
        for(int t=0;t<7;t++)for(int i=0;i<3;i++){
            for(int k=0;k<4;k++)shift[t][i]=shift[t][i]+G.vt[k][i]*A[t][k];
            for(int k=0;k<3;k++)shift[t][i]=shift[t][i]-(G.vt[1][k]*K(R[t][i][k]))*s;
        }
        for(auto b:kernel(r)){
            Form row{};
            for(int t=0;t<7;t++)for(int i=0;i<3;i++)for(int k=0;k<3;k++)if(i!=k){
                int u=3-i-k;
                for(int j=0;j<3;j++)row=row+K(a[i]*R[t][u][j]*b[j])*shift[t][k];
            }
            lp.put(row);lp.put(K(-1)*row);
        }
    }
    void cones(){
        for(int j=4;j<7;j++)for(int k=1;k<4;k++)for(int i=0;i<4;i++){
            bool strict=false;
            for(int l=0;l<4&&!strict;l++)if(l!=k){
                const auto&R=G.rot[p[j]][i];
                if(arc.sign(R[k]-R[l])==1)strict=true;
            }
            auto x=coordinate(7,j,i,vertex(k,s));
            lp.put(x,strict);lp.put(G.den*one-x,true);
        }
    }
    // Necessary for positive face area or positive contact along a bounding edge.
    bool face(int j,int i)const{
        if(G.inside(p[j]))return true;
        const auto&row=G.rot[p[j]][i];
        for(int k=1;k<4;k++){
            int s=arc.sign(row[0]-row[k],false);
            if(s==1||s==2)return false;
        }
        return true;
    }
    bool masks(){
        int faces=0;
        for(int j=4;j<7;j++)if(!G.inside(p[j]))for(int i=0;i<4;i++)if(face(j,i))faces|=1<<i;
        if(G.order==2?(!(faces&3)||!(faces&12)):!(faces&8))return false;
        for(int k=0;k<cfg.gaps;k++){
            auto [a,b]=cfg.gap[k];
            for(int j=4;j<7;j++){
                bool ok=true;
                for(int i=0;i<4;i++)if(i!=a&&i!=b&&!face(j,i))ok=false;
                if(ok)usable[k].push_back(j);
            }
            if(usable[k].empty())return false;
        }
        return true;
    }
    Choice option(int i,const Point&y,const array<int,4>&dir){
        Choice ch;ch.reserve(18);
        for(int j=4;j<=7;j++)if(j!=i)for(int k=0;k<4;k++){
            Form z=coordinate(i,j,k,y);
            const auto&R=G.rot[G.mm[p[j]][G.iv[p[i]]]][k];
            Poly der;
            for(int l=0;l<4;l++)der=der+R[l]*K(dir[l]);
            ch.emplace_back(z,arc.sign(der)==-1,lp.ref);
            if(j<7)ch.emplace_back(G.den*one-z,true,lp.ref);
            else if(!k)ch.emplace_back(G.den*s-z,true,lp.ref);
        }
        return ch;
    }
    // A spare placement may cover at most one of the forced edge gaps.
    bool search(Basis B,int step,unsigned covered=0){
        if(step==cfg.gaps)return false;
        rec.nodes++;
        int k=step;
        int n=lp.size();
        int count=int(tests[k].size());
        for(int i=0;i<count;i++){
            int add=1<<usable[k][i];
            if(covered&add)continue;
            auto&opt=tests[k][i];
            lp.push(opt);Basis b=B;
            auto status=lp.solve(b,n,true);
            bool ok=status==LP::closed||(status==LP::possible&&search(b,step+1,covered|add));
            lp.pop(n);
            if(!ok)return false;
        }
        return true;
    }
    bool run(){
        if(!masks())return true;
        cones();derivative();
        lp.begin();Basis B;
        auto status=lp.solve(B,1,true);
        if(status!=LP::possible)return status==LP::closed;
        tests.reserve(3);
        for(int k=0;k<cfg.gaps;k++){
            auto [a,b]=cfg.gap[k];
            Point y=vertex(a,s)+vertex(b,d);
            array<int,4>dir{};dir[a]=-1;dir[b]=1;
            Clause c;
            for(int j:usable[k])c.push_back(option(j,y,dir));
            tests.push_back(std::move(c));
        }
        rec.tests++;
        return search(B,0);
    }
};
bool cover(const Case&c,Arc arc){
    rec.arcs++;
    rec.depth=max(rec.depth,arc.depth);
    if(Trial(c,arc).run()||
      (arc.depth>=5&&Trial(c,arc,.1875,1.e-10).run())||
      (arc.depth>=8&&Trial(c,arc,.8125,1.e-11).run())){
        rec.leaves++;return true;
    }
    if(arc.depth>=countlimit){
        c.show(cerr);cerr<<" FAIL "<<arc.a<<"/"<<arc.den()<<endl;return false;
    }
    return cover(c,arc.child(0))&&cover(c,arc.child(1));
}
int main(){
    init_lp();
    int total=0,bad=0;
    for(int n:{24,60})for(int mode:{0,1,2})if(mode!=1||n==24){
        G.init(n,mode);
        for(int u=0;u<(mode==2?3:1);u++){
            rec={};int ran=0,miss=0;
            for(int x=0;x<n;x++)for(int y=x;y<n;y++)for(int z=y;z<n;z++){
                Case c;if(!c.valid(x,y,z,u))continue;
                int depth=mode==0&&n==24?1:0;
                if(!cover(c,{-1,depth})||!cover(c,{0,depth}))bad++,miss++;
                ran++;total++;
            }
            cout<<"group "<<n<<" mode "<<mode<<" u "<<u<<" configurations "<<ran<<" failed "<<miss
                <<" intervals "<<rec.leaves<<" depth "<<rec.depth
                <<" linear_certificates "<<rec.certificates<<endl;
        }
    }
    cout<<"TOTAL "<<total<<" bad "<<bad<<endl;return bad||total!=5050?1:0;
}
