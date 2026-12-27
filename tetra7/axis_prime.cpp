#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>
using namespace std;
// Each pair is (number of placements at a residue, signs summed there).
using V=pair<int,int>;
int p,n,m;
int pos[32],w[32][32],distp[32][32],cnt[32],r,r0;
V z[32];
bool used[32];
long long outer,inner,cnormal,check,spread,survivors,enumerated;
int modp(int x,int mod){ int y=x%mod;return y<0?y+mod:y; }
using BS=vector<vector<int>>;
int suffix[32][20],nf;
V moduli[20];
// Assign distinct positions modulo p, beginning with 0 and 1.
// cnt[d] is the weight of pairs already placed at distance d.
void place(int i){
    if(i==n){
        for(int j=1;j<=m;j++)if(cnt[j]!=r0)return;
        cout<<"candidate p "<<p<<" r "<<r<<" n "<<n<<"   ";
        for(int j=0;j<n;j++)cout<<pos[j]<<":"<<z[j].first<<","<<z[j].second<<" ";
        cout<<endl;
        survivors++;
        return;
    }
    enumerated++;
    int a=i<2?i:max(2,(z[i]==z[i-1])?pos[i-1]+1:2),b=i<2?i+1:p;
    for(int x=a;x<b;x++)if(!used[x]){
        used[x]=true;pos[i]=x;
        for(int j=0;j<i;j++)cnt[distp[x][pos[j]]]+=w[i][j];
        // The weight of every unassigned pair goes to exactly one bin.
        int g=0;
        for(;g<nf;g++){
            int md=moduli[g].first,mu=moduli[g].second;
            int sum=0;
            for(int k=1;k<=m;k++){
                sum+=modp((r0-cnt[k])*mu,md);
                if(sum>suffix[i+1][g])break;
            }
            if(sum>suffix[i+1][g])break;
        }
        if(g==nf)place(i+1);
        for(int j=0;j<i;j++)cnt[distp[x][pos[j]]]-=w[i][j];
        used[x]=false;
    }
}
// Partition the residues according to equality modulo p^(e-1).
// slack bounds how many odd-weight pairs may lie across classes.
void shells(int i,BS&groups,int slack){
    if(i==n){
        int sum=0,nsing=0,nnz=0;
        for(const auto &v:groups){
            int L=0,D=0;
            for(int j:v){
                L+=z[j].first;D+=z[j].second;
                for(int k:v)if(k<j&&w[j][k]){nnz++;nsing+=w[j][k]==r0;}
            }
            sum+=L*D;
        }
        if(sum!=p*r0||nsing<2*m-nnz)return;
        for(int md=2;md<=8;md++)for(int mu=1;mu<md;mu++){
            int sumres=0;
            for(const auto &v:groups)for(int j:v)for(int k:v)
                if(k<j)sumres+=modp(mu*w[j][k],md);
            if(sumres<m*modp(mu*r0,md))return;
        }
        if(groups.size()>1){
            spread++;return;
        }
        check++;
        nf=0;
        for(int md:{2,3,5})for(int mu=1;mu<md;mu++){
            moduli[nf]={md,mu};
            suffix[n][nf]=0;
            for(int j=n-1;j>=0;j--){
                suffix[j][nf]=suffix[j+1][nf];
                for(int k=0;k<j;k++)suffix[j][nf]+=modp(w[j][k]*mu,md);
            }
            nf++;
        }
        place(0);return;
    }
    int odd=0;
    for(int j=0;j<i;j++)odd+=w[i][j]%2!=0;
    int count=groups.size();
    for(int a=0;a<=count;a++){
        int avail=slack-odd;
        if(a<count)for(int t:groups[a])avail+=(w[i][t]%2!=0);
        if(avail<0)continue;
        if(a==count)groups.emplace_back();
        groups[a].push_back(i);shells(i+1,groups,avail);groups[a].pop_back();
        if(a==count)groups.pop_back();
    }
}
// r0 is the coefficient of zero modulo p^e.  It is odd.
void consider(const vector<V> &q){
    n=q.size();r=r0=0;
    int oddgroups=0;
    for(auto v:q){
        r+=v.second;r0+=v.first*v.second;
        oddgroups+=v.first%2;
    }
    if(r<=0)return;
    outer++;
    if(oddgroups<3)return;
    if(r!=r0&&n*(n-1)<3*p-1)return;
    copy(q.begin(),q.end(),z);
    stable_sort(z,z+n,[](V a,V b){
        return V(a.first%2,(a.first+a.second)%4)>V(b.first%2,(b.first+b.second)%4);
    });
    int odd=0,nnz=0;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        w[i][j]=(z[i].first*z[j].second+z[i].second*z[j].first)/2;
        odd+=(w[i][j]%2!=0);nnz+=(w[i][j]!=0);
    }
    if(odd<m || (r!=r0&&nnz<(3*p-1)/2))return;
    inner++;
    for(int md=2;md<=8;md++)for(int mu=1;mu<md;mu++){
        int sum=0;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)sum+=modp(mu*w[i][j],md);
        if(sum<m*modp(mu*r0,md)+p*modp(mu*((r-r0)/2),md))return;
    }
    cnormal++;
    BS groups;groups.reserve(n);
    shells(0,groups,odd-m);
}
// Enumerate multisets in lexical order.
void search(int k,vector<V>&q){
    if(k==0){consider(q);return;}
    V v=q.empty()?V(2,-2):q.back();
    for(int l=v.first;l<=k;l++)for(int d=l==v.first?v.second:-l;d<=l;d+=2){
        q.emplace_back(l,d);search(k-l,q);q.pop_back();
    }
}
int main(){
    vector<int> ps={7,11,13,17,19,23};
    const vector<long long> expected={0,0,0,0,6,4};
    int index=0;
    for(int prime:ps){
        p=prime;m=(p-1)/2;
        for(int x=0;x<p;x++)for(int y=0;y<p;y++)distp[x][y]=min(abs(x-y),p-abs(x-y));
        outer=inner=cnormal=check=spread=survivors=enumerated=0;
        vector<V> q;search(p,q);
        cout<<"p "<<p<<" groups "<<outer<<" parity "<<inner<<" residues "<<cnormal<<" spread "<<spread<<" single "<<check<<" nodes "<<enumerated<<" candidates "<<survivors<<endl;
        if(spread || survivors!=expected[index++])return 1;
    }
}
