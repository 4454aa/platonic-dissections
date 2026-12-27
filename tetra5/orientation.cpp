// Exact dyadic interval check for the last orientation lemma.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
using namespace std;

using L=int64_t;
constexpr L unit=1<<19;
struct I{
    L a,b;
    I():a(0),b(0){}
    I(int z):a(z*unit),b(z*unit){}
    I(L x,L y):a(x),b(y){ assert(x<=y); }
};
I operator+(I x,I y){return {x.a+y.a,x.b+y.b};}
I operator-(I x,I y){return {x.a-y.b,x.b-y.a};}
I operator*(int n,I x){return n>=0?I(n*x.a,n*x.b):I(n*x.b,n*x.a);}
I operator*(I x,I y){
    L p=x.a*y.a,q=x.a*y.b,r=x.b*y.a,s=x.b*y.b;
    L a=min({p,q,r,s}), b=max({p,q,r,s});
    return {(a-(a<0?unit-1:0))/unit,(b+(b>0?unit-1:0))/unit};
}
I sq(I x){
    I a=x*x;
    if (a.a<0) a.a=0;
    return a;
}
I imin(I x,I y){return {min(x.a,y.a),min(x.b,y.b)};}
constexpr int H[4][3]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
struct Test {
    int l,sign,mode,k,sg;
    bool check(array<I,3> box) const {
        I t=mode?I(1):box[0], w=mode?box[0]:I(1);
        I u[3];u[k]=sg;u[(k+1)%3]=box[1];u[(k+2)%3]=box[2];
        I V=sq(u[0])+sq(u[1])+sq(u[2]),D=sq(w)+sq(t)*V;
        I A[3][3],F[4][4],U[4][4];
        for(int i=0;i<3;++i){
            int j=(i+1)%3, h=(i+2)%3;
            A[i][i]=I(0)-t*(sq(u[j])+sq(u[h]));
            A[i][j]=t*(u[i]*u[j])-w*u[h];
            A[j][i]=t*(u[i]*u[j])+w*u[h];
        }
        for(int i=0;i<4;++i) for(int j=0;j<4;++j){
            for(int a=0;a<3;++a) for(int b=0;b<3;++b)
                F[i][j]=F[i][j]+(H[i][a]*H[j][b])*A[a][b];
            U[i][j]=sign>0?(i==j?2:0)*D+t*F[i][j]:
                             (i==j?-1:1)*D-t*F[i][j];
        }
        // U = 2D R. Exclude boxes that violate the necessary assumptions.
        I mn;
        for(int i=0;i<4;++i){
            I v(100);
            for(int j=0;j<4;++j) if(j!=l){
                if(i<2){
                    if(U[i][j].b<U[i][l].a) return true;
                    if(sign>0 && i!=l && i!=j && F[i][j].b<F[i][l].a) return true;
                }
                if(i!=j && i!=l && (U[i][i]-U[i][j]-D).b<=0) return true;
                v=imin(v,U[i][j]);
            }
            mn=mn+v;
        }
        if((3*mn+D).b<0) return true;
        if(l!=3 || sign<0) return false;
        I d=F[2][2]-imin(F[2][0],F[2][1]);
        I b=F[2][2]-F[3][2], c=F[0][2]-F[3][2], e=F[0][2]-F[0][3];
        I Y=2*D+t*b;
        if(d.a<=0 || c.a<0 || Y.a<=0) return false;
        for(int j:{0,1,3})
            if((D+2*(t*(F[2][2]-F[2][j]))).a<0) return false;
        // b + (Y/(2D))*(d-e/2) - c/6 > 0.
        return (2*(D*(6*b-c))+3*(Y*(2*d-e))).a>0;
    }
};
L count_test=0,remaining=0,depth_max=0;
void verify(Test t,array<I,3> box,L depth=0) {
    ++count_test;
    if(t.check(box)) return;
    if(depth>depth_max) depth_max=depth;
    int k=0;
    for(int i=1;i<3;++i) if(box[i].b-box[i].a>box[k].b-box[k].a) k=i;
    if(box[k].b-box[k].a<=1 || depth>=45) {
        if(remaining++<10){
            cout<<"bad "<<t.l<<" "<<t.sign<<" "<<t.mode<<" "<<t.k<<" "<<t.sg<<": ";
            for(auto i:box) cout<<"["<<double(i.a)/unit<<","<<double(i.b)/unit<<"]";
            cout<<endl;
        }
        return;
    }
    L a=box[k].a,b=box[k].b,m=(a+b)/2;
    box[k]=I(a,m);verify(t,box,depth+1);
    box[k]=I(m,b);verify(t,box,depth+1);
}
int main(){
    for(int l:{0,3}) for(int sign:{-1,1}) for(int mode:{0,1}){
        L start=count_test;
        for(int k:{0,1,2}) for(int sg:{-1,1}){
            verify({l,sign,mode,k,sg},{I(0,unit),I(-unit,unit),I(-unit,unit)});
            if(remaining>0) return 1;
        }
        cout<<l<<" "<<sign<<" "<<mode<<" "<<count_test-start<<endl;
    }
    cout<<"boxes "<<count_test<<" depth "<<depth_max<<" residual "<<remaining<<endl;
    cout<<(remaining?"FAIL":"PASS")<<endl;
    return remaining?1:0;
}
