// Exclusion by integer interval bounds and nonnegative linear combinations.
// See interval.md. Only the search for multipliers uses floating point.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Compile with assertions enabled.
#endif
using Z = int64_t;
using W = __int128_t;
constexpr Z K=Z(1)<<42;
constexpr Z eps=4096;
constexpr Z rad=K/8192;
constexpr int limit=28;
using V=array<Z,4>;
using M=array<V,4>;
using A=array<Z,5>; // 1 s v w alpha
using P=array<A,4>;

A operator+(A a,const A&b){for(int k=0;k<5;k++)a[k]+=b[k];return a;}
A operator-(A a,const A&b){for(int k=0;k<5;k++)a[k]-=b[k];return a;}
P operator+(P a,const P&b){for(int k=0;k<4;k++)a[k]=a[k]+b[k];return a;}
P operator-(P a,const P&b){for(int k=0;k<4;k++)a[k]=a[k]-b[k];return a;}
P cycle(const P&x,int k){
    if(k==1)return {x[2],x[0],x[1],x[3]};
    return {x[1],x[2],x[0],x[3]};
}
P applyM(const M&R,const P&x,bool transp=false){
    P y;
    for(int i=0;i<4;i++)for(int k=0;k<5;k++){
        W s=0;
        for(int j=0;j<4;j++)s+=W(transp?R[j][i]:R[i][j])*x[j][k];
        assert(s>=-W(1000)*K*K && s<=W(1000)*K*K);
        y[i][k]=Z(s/K);
    }
    return y;
}
constexpr A one{K,0,0,0,0},s{0,K,0,0,0},v{0,0,K,0,0},w{0,0,0,K,0},a{0,0,0,0,K},b{0,0,0,0,K/3};
const P X{one+b,b,b,A{}-one-a},Y{b-s,b+v,b+w,s-a-v-w};
constexpr Z high=(1155*K+999)/1000;
constexpr A upper{high,0,0,0,0};

M quat(V z,int sign){
    auto [w0,x,y,u]=z;
    Z n=w0*w0+x*x+y*y+u*u;
    assert(n>0);
    Z B[3][3]={{n-2*(y*y+u*u),2*(x*y-u*w0),2*(x*u+y*w0)},
               {2*(x*y+u*w0),n-2*(x*x+u*u),2*(y*u-x*w0)},
               {2*(x*u-y*w0),2*(y*u+x*w0),n-2*(x*x+y*y)}};
    constexpr int H[4][3]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
    M R{};
    for(int i=0;i<4;i++)for(int j=0;j<4;j++){
        Z t=0;
        for(int r=0;r<3;r++)for(int q=0;q<3;q++)t+=H[i][r]*H[j][q]*B[r][q];
        R[i][j]=Z(W(n+sign*t)*K/(4*n));
    }
    return R;
}
// tan(theta/2)/sqrt(3) = u/d. A rotation around the 3-axis.
M spin(Z u,Z d){
    Z n=d*d+3*u*u;
    Z x=Z(W(d*d-u*u)*K/n),y=Z(W(2*u*(u-d))*K/n),z=Z(W(2*u*(u+d))*K/n);
    return {V{x,y,z,0},V{z,x,y,0},V{y,z,x,0},V{0,0,0,K}};
}

struct Root{M sixJ;};
vector<Root> local;
void init_local(){
    // The same list as local.py. Column i of the permutation goes to row q[i].
    V q{0,1,2,3};
    do{
        if(q[0]==3)continue;
        M r{};
        for(int i=0;i<4;i++)r[q[i]][i]=6;
        local.push_back({r});
        int pos=1000*q[0]+100*q[1]+10*q[2]+q[3];
        if(pos==321 || pos==2301 || pos==132 || pos==1032){
            V n{1,1,1,-3};
            for(int i=0;i<4;i++)for(int j=0;j<4;j++)r[q[i]][j]-=n[i]*n[j];
            local.push_back({r});
        }
    }while(next_permutation(q.begin(),q.end()));
    assert(local.size()==22);
}
// Upward integer square root for the quaternion error bound.
Z rootceil(W a){
    assert(a>0);
    int bits=0;
    for(W u=a;u;u>>=1)bits++;
    Z x=Z(1)<<((bits+1)/2);
    for(;;){
        Z y=Z((x+a/x)/2);
        if(y>=x)return x+(W(x)*x<a);
        x=y;
    }
}
bool near(const M&J,const M&S,Z dj,Z ds){
    if(dj>rad||ds>rad||S[1][0]>rad)return false;
    W t=0;
    for(int i=0;i<4;i++)for(int k=0;k<4;k++){
        Z e=S[i][k]-(i==k?K:0);
        t+=W(e)*e;
    }
    if(t>W(rad-ds-4)*(rad-ds-4)||rad<ds+4||rad<dj+4)return false;
    for(auto&r:local){
        W bound=W(36)*(rad-dj-4)*(rad-dj-4);
        bool ok=true;
        for(int i=0;i<4&&ok;i++)for(int k=0;k<4;k++){
            Z e=6*J[i][k]-K*r.sixJ[i][k];
            bound-=W(e)*e;
            if(bound<0){ok=false;break;}
        }
        if(ok)return true;
    }
    return false;
}


// A trial dual simplex basis. Its only path to a proof is through cert().
using Row=array<double,6>;
struct LP{
    int n;
    A m[64];
    Row r[64];
    void add(A u,bool hard=false){
        assert(n<64);
        m[n]=u;
        for(int k=0;k<5;k++)r[n][k]=double(u[k])/K;
        r[n][5]=hard?0.:-1.;
        ++n;
    }
    void adderr(A u,Z j=0,Z t=0,Z h=0){
        // j*(1+s) + t*(1+alpha) + h + uniform fixed-point allowance
        u[0]+=eps+j+t+h;
        u[1]+=j;
        u[4]+=t;
        add(u);
    }
    void inT(const P&q,Z j,Z t=0,Z h=0){
        for(int i=0;i<3;i++)adderr(q[i],j,t,h);
        adderr(upper+one+q[3],j,t,h);
    }
    void fill(const M&J,const M&S,Z dj,Z ds){
        n=0;
        add(A{},true); // dummy
        add(s,true); add(v,true); add(w,true); add(a,true);
        add(one);
        add(upper-a);
        add(upper-s);
        add(one+s-v-w);
        Z j=(5*dj+3)/4,t=(5*ds+3)/4,small=(2*ds+2)/3;
        P C=applyM(J,X-Y);
        for(int i=0;i<3;i++)adderr(C[i]-b,j);
        adderr(one+a+C[3],j);
        inT(applyM(S,X),0,0,small);
        inT(applyM(S,Y),t);
        inT(applyM(S,C),j,0,small);
        for(int k=1;k<=2;k++){
            P G=applyM(J,cycle(X,k)-Y);
            P D=Y+applyM(J,cycle(Y,k),true);
            P U=applyM(J,cycle(C,k)-Y);
            inT(applyM(S,G),j+t);
            adderr(D[1]-b,j);
            adderr(D[2]-b,j);
            adderr(D[3]+one+a,j);
            inT(applyM(S,D),j,t);
            inT(applyM(S,U),2*j+t);
        }
        assert(n==55);
    }
    bool cert(const int*idx,const Row*base)const{
        // Multiply a few exact rows by nonnegative integers, then bound the
        // result on the full [0,3]^4. No check uses a tolerance.
        W out[5]{};
        for(int i=1;i<=5;i++){
            double u=-base[i][5];
            if(!isfinite(u)||u>65536)return false;
            Z weight=Z(max(0.,u)*K+.5);
            assert(0<=weight&&weight<=(65536LL*K));
            for(int k=0;k<5;k++)out[k]+=W(m[idx[i]][k])*weight;
        }
        W total=out[0];
        for(int k=1;k<=4;k++)total+=3*max(W(0),out[k]);
        return total<0;
    }
    static double dot(const Row&u,const Row&v){
        double z=0;for(int i=0;i<6;i++)z+=u[i]*v[i];return z;
    }
    bool excludes()const{
        Row base[6]{};
        int indices[6]={0,1,2,3,4,5};
        for(int i=0;i<5;i++)base[i][i]=1;
        base[0][5]=1;base[5][5]=-1;
        for(int it=0;it<60;it++){
            if(base[0][5]<-1e-12 && cert(indices,base))return true;
            int k=1;
            while(k<n&&dot(r[k],base[0])>=-1.e-12)k++;
            if(k==n)return false;
            int j=0;
            double best=0;
            for(int i=1;i<=5;i++){
                double v=dot(r[k],base[i]);
                if(v<=1.e-12)continue;
                double score=-base[i][5]/v;
                if(!j||score<best-1e-13||(abs(score-best)<1e-13&&indices[i]<indices[j]))
                    j=i,best=score;
            }
            if(!j)return false;
            double scale=1./dot(r[k],base[j]);
            indices[j]=k;
            for(auto&x:base[j])x*=scale;
            for(int i=0;i<=5;i++)if(i!=j){
                double coeff=dot(r[k],base[i]);
                for(int u=0;u<6;u++)base[i][u]-=coeff*base[j][u];
            }
        }
        return false;
    }
};
struct Stats{
    int64_t boxes=0,dual=0,local=0;
    int depth=0;
};
Stats stats;
LP lp;
bool run(int sign,int pivot,V q,Z phi,int depth){
    assert(depth<=limit);
    stats.depth=max(stats.depth,depth);
    stats.boxes++;
    Z r=Z(1)<<depth;
    // q is the centre in a cube with three half-widths 1 and q[pivot]=r.
    assert(q[pivot]==r&&phi>0&&phi<2*r);
    Z n=0;for(Z x:q){assert(x>=-r&&x<=r);n+=x*x;}
    Z dj=rootceil((12*W(K)*K+n-1)/n);
    Z ds=(7*K+12*r-1)/(12*r);
    M J=quat(q,sign),S=spin(phi,6*r);
    if(near(J,S,dj,ds)){stats.local++;return true;}
    lp.fill(J,S,dj,ds);
    if(lp.excludes()){stats.dual++;return true;}
    if(depth==limit){
        cerr<<"Unresolved orientation "<<sign<<" "<<pivot<<" "<<phi;
        for(Z x:q)cerr<<" "<<x;
        cerr<<endl;
        return false;
    }
    for(int c=0;c<16;c++){
        V child{};
        int h=0;
        for(int i=0;i<4;i++){
            child[i]=2*q[i];
            if(i!=pivot)child[i]+=((c>>h++)&1?1:-1);
        }
        if(!run(sign,pivot,child,2*phi+(c&8?1:-1),depth+1))return false;
    }
    return true;
}
int main(int argc,char**argv){
    init_local();
    int start=0,end=8;
    if(argc==2){start=atoi(argv[1]);end=start+1;assert(start>=0&&start<8);}
    Z total=0;
    cout<<"chart boxes dual local depth"<<endl;
    for(int i=start;i<end;i++){
        stats={};
        V q{};q[i%4]=1;
        if(!run(i<4?1:-1,i%4,q,1,0))return 1;
        Z leaves=stats.local+stats.dual;
        assert(16*leaves==15*stats.boxes+1);
        total+=leaves;
        cout<<i<<" "<<stats.boxes<<" "<<stats.dual<<" "<<stats.local<<" "<<stats.depth<<endl;
    }
    if(start==0&&end==8)cout<<"PASS all orientations, leaves "<<total<<endl;
    return 0;
}
