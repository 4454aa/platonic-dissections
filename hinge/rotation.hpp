#pragma once
#include "linear.hpp"
using D=array<Z,4>;
using Matrix=array<D,4>;
const P Wvar={var(1),var(2),var(3),var(4)};
const A eta=var(1)+var(2)+var(3)+var(4)-one;
const P orig=position(0,eta);
constexpr Z rounding=16384;
Z mul(Z a,Z b){return Z(Wide(a)*b/scale);}
A mul(A x,Z b){for(auto&c:x)c=mul(c,b);return x;}
Z up(Z a,Z b){assert(a>=0 && b>=0);return Z((Wide(a)*b+scale-1)/scale);}
Z root(Wide a){
    assert(a>=0 && a<(Wide(1)<<120));
    if(!a)return 0;
    Z x=Z(sqrt(double(a)));
    while(Wide(x)*x<a)++x;
    while(Wide(x-1)*(x-1)>=a)--x;
    return x;
}
Z norm(D a){
    Wide t=0;for(Z x:a)t+=Wide(x)*x;
    return root(t);
}
Matrix numerator(D q,int sign){
    auto [w,x,y,z]=q;
    Z n=w*w+x*x+y*y+z*z;
    Z B[3][3]={{n-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)},
               {2*(x*y+w*z),n-2*(x*x+z*z),2*(y*z-w*x)},
               {2*(x*z-w*y),2*(y*z+w*x),n-2*(x*x+y*y)}};
    constexpr int H[4][3]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
    Matrix R;
    for(int i:all)for(int j:all){
        Z t=0;
        for(int r=0;r<3;r++)for(int k=0;k<3;k++)t+=H[i][r]*H[j][k]*B[r][k];
        R[i][j]=n+sign*t;
    }
    return R;
}
struct Ball{ P x; A tol; };
struct Rotation {
    Matrix R,G[3];
    bool precise=false;
    Z dr,kappa,coarse;
    D low;
    void setup(D q,int chart,int depth){
        int pivot=chart%4,sign=chart<4?1:-1;
        assert(depth<=27&&q[pivot]==(Z(1)<<depth));
        Z n=0;for(Z u:q){assert(abs(u)<=q[pivot]);n+=u*u;}
        Matrix N=numerator(q,sign);
        for(int i:all)for(int j:all)R[i][j]=Z(Wide(N[i][j])*scale/(4*n));
        dr=root((12*Wide(scale)*scale+n-1)/n);
        assert(dr<scale);
        kappa=Z((Wide(dr)*dr+2*scale-dr-1)/(2*scale-dr));
        coarse=(3*dr+1)/2+rounding;
        for(int l=0,j=0;l<4;l++)if(l!=pivot){
           D b=q,h{};
           b[l]++;h[l]=1;
           Matrix U=numerator(b,sign),T=numerator(h,sign);
           for(int i:all)for(int k:all){
               Wide num=Wide(U[i][k]-N[i][k]-T[i][k])*scale;
               G[j][i][k]=Z((num-Wide(8)*q[l]*R[i][k])/(4*n));
           }
           j++;
        }
        // Z = W + R(e1-e0) >= 0 and W >= 0.
        for(int i:all)low[i]=max(Z(0),R[i][0]-R[i][1]-coarse);
    }
    P centerrot(const P &x,bool trans=false)const{
        P out;
        for(int i:all)for(int k=0;k<8;k++){
           Wide s=0;
           for(int j:all)s+=Wide(trans?R[j][i]:R[i][j])*x[j][k];
           assert(s>=-Wide(1024)*scale*scale&&s<=Wide(1024)*scale*scale);
           out[i][k]=Z(s/scale);
        }
        return out;
    }

    Ball turn(P x,bool trans=false)const{
        // First order around W=low and normalized quaternion offsets t=0.
        // The error is affine because every W_i-low_i is nonnegative.
        Wide size=0;
        for(const A& a:x)for(int k=0;k<8;k++)size+=Wide(abs(a[k]))*(k?2:1);
        assert(size<=1024*scale);
        D c{},u;
        for(int i:all){
            c[i]=x[i][0];
            for(int k=1;k<=4;k++)c[i]+=mul(x[i][k],low[k-1]);
            for(int k=5;k<=7;k++)c[i]+=x[i][k];
            assert(abs(c[i])<64*scale);
        }
        Z guard=rounding;
        if(precise)guard=64+Z((4*size+36*Wide(norm(c))+scale-1)/scale);
        A err=cn(guard+up(kappa,norm(c)));
        for(int k=1;k<=7;k++){
            for(int j:all)u[j]=x[j][k];
            Z d=up(dr,norm(u));
            if(k<=4){err[0]-=mul(d,low[k-1]);err[k]+=d;}
            else err[0]+=d;
        }
        P out=centerrot(x,trans);
        for(int i:all)for(int k=0;k<3;k++){
           Wide d=0;
           for(int j:all)d+=Wide(trans?G[k][j][i]:G[k][i][j])*c[j];
           Z v=Z(d/scale);
           out[i][5+k]+=v;out[i][0]-=v;
        }
        return {out,err};
    }
    Ball h(const Ball& b,bool inv=false)const{
        Ball y=turn(inv?b.x-Wvar:b.x-position(0),inv);
        return {y.x+(inv?position(0):Wvar),y.tol+b.tol};
    }
};
