#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <cassert>
#include <set>
#include <map>
#include <string>
using namespace std;
using V=array<int,3>;
using X=array<int,5>;
using Mat=array<V,3>;
using Perm=array<int,4>;
constexpr int n=48;
#ifdef NDEBUG
#error Keep assertions enabled
#endif
constexpr int P=3,Q=7,rt=2;
int mul[n][n],iv[n],ar[1024],po[1024];
int goalnums[24][n];
Mat G[n];
Perm ps[24];
int invmod(int x){for(int i=1;i<Q;i++)if(x*i%Q==1)return i;abort();}
V applymat(Mat a,V v){
    V z{};for(int i=0;i<3;i++)for(int j=0;j<3;j++)z[i]+=a[i][j]*v[j];
    return z;
}
void setup(){
    V v[]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
    Perm p={0,1,2,3};int c=0;
    for(int i=1;i<Q;i++)ar[i]=invmod(i);
    po[0]=1;for(int i=1;i<=P;i++)po[i]=po[i-1]*rt%Q;
    assert(po[P]==1);
    do{
        ps[c]=p;
        Mat g{};
        for(int i=0;i<3;i++)for(int j=0;j<3;j++){
            for(int k=0;k<4;k++)g[i][j]+=v[p[k]][i]*v[k][j];
            g[i][j]/=4;
        }
        G[c]=g;
        for(auto&row:g)for(auto&x:row)x=-x;
        G[c+24]=g;
        c++;
    }while(next_permutation(p.begin(),p.end()));
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        auto v=ps[j%24];for(int&x:v)x=ps[i%24][x];
        int k=lower_bound(ps,ps+24,v)-ps+(i/24==j/24?0:24);mul[i][j]=k;
        if(k==0)iv[i]=j;
    }
    for(int q=0;q<24;q++){
        fill(goalnums[q],goalnums[q]+n,-1);c=0;
        for(int i=0;i<n;i++)if(goalnums[q][i]<0){
            int j=i;do{goalnums[q][j]=c;j=mul[j][q];}while(j!=i);c++;
        }
    }
}
int full(int a[n][72],int m){
    int r=0;
    for(int j=0;j<m;j++){
        int q=r;while(q<n&&!a[q][j])q++;
        if(q==n)continue;
        if(q!=r)for(int l=j;l<m;l++)swap(a[q][l],a[r][l]);
        int u=ar[a[r][j]];
        for(int i=r+1;i<n;i++)if(a[i][j]){
            int w=Q-u*a[i][j]%Q;
            for(int l=j+1;l<m;l++)a[i][l]=(a[i][l]+a[r][l]*w)%Q;
        }
        if(++r==n)return true;
    }
    return false;
}
struct Check{
    X x;
    int mode,m;
    int cols[48][5],goal[48];
    Check(X t,int a,int h):x(t),mode(a){
        m=n;
        for(int i=0;i<n;i++){
            for(int j=0;j<5;j++)cols[i][j]=mul[i][x[j]];
            goal[i]=goalnums[h][i];m=max(m,goal[i]+n+1);
        }
    }
    bool resolved(V u,V v,V z)const{
        int t[48][72];
        for(int i=0;i<48;i++){
            fill(t[i],t[i]+m,0);t[i][goal[i]+48]=1;
            for(int j=0;j<5;j++){
                int g=cols[i][j];
                int r=1;
                if(j>=mode){
                    V a=applymat(G[g],j==4?v:u);
                    int w=0;for(int b=0;b<3;b++)w+=a[b]*z[b];
                    r=po[(w%P+P)%P];
                }
                t[i][g]=(t[i][g]+r)%Q;
            }
        }
        return full(t,m);
    }
};
using UV=array<int,6>;
void generate(vector<UV>&out,UV a,int i,bool first){
    if(i==6){if(!first)out.push_back(a);return;}
    for(int j=0;j<(first?2:P);j++){a[i]=j;generate(out,a,i+1,first&&j==0);}
}
int main(){
    setup();vector<UV> samp;generate(samp,{},0,true);
    vector<V> Z;
    for(int x=0;x<=P/2;x++)for(int y=x;y<=P/2;y++)for(int z=max(y,1);z<=P/2;z++)Z.push_back({x,y,z});
    reverse(Z.begin(),Z.end());
    assert(Z.size()==3&&samp.size()==364);
    for(auto mode:{0,1}){
        X row[]={{0,7,17},{0,9,18}};
        X t=row[mode];int a=mode?2:3;
        int h=mode==0?17:t[1];int init=0,zero=0,left=0,dir=0;
        V axis{};
        {
            Mat l=G[mul[h][h]];
            for(int i=0;i<3;i++)if(l[i][i]==1)axis[i]=1;
        }
        auto preserves=[&](int x){V w=applymat(G[x],axis);return w==axis||w==V{-axis[0],-axis[1],-axis[2]};};
        for(int r=0;r<48;r++)for(int s=0;s<48;s++){
            if(preserves(r)&&preserves(s))continue;
            t[3]=r;t[4]=s;if(a==2)t[2]=mul[row[mode][2]][r];
            Check c(t,a,h);init++;
            if(c.resolved({},{},{}))continue;
            zero++;vector<UV> remain;
            for(auto y:samp){
                bool ok=false;
                for(auto z:Z)if(c.resolved({y[0],y[1],y[2]},{y[3],y[4],y[5]},z)){ok=true;break;}
                if(!ok)remain.push_back(y);
            }
            if(remain.empty())continue;
            left++;dir+=remain.size();
            cout<<mode<<" "<<r<<" "<<s<<" "<<remain.size();
            for(auto v:remain){cout<<" ";for(auto x:v)cout<<x;}
            cout<<endl;
        }
        cerr<<mode<<" "<<init<<" zero "<<zero<<" left "<<left<<" dirs "<<dir<<endl;
    }
}
