
// A linear upper bound on variation using nonnegative slacks.
// An approximate change of basis is converted to fixed point and the
// decomposition residual is bounded with directed integer arithmetic.
struct Frame{
    A row[7];
    double inv[7][7]{};
    bool ok=false;
    Basis pt;
    struct Candidate{ int index; array<double,7> a; double scale2; };
    void choose(const Basis& a,const LP& lp){
        ok=false;pt=a;
        vector<Candidate> u;u.reserve(lp.n);
        for(int i=1;i<lp.n;i++){
            const Row &t=lp.r[i];
            double y=0;for(int k=1;k<8;k++)y+=t[k]*t[k];
            if(y<1.e-18)continue;
            double off=abs(value(lp.m[i],a));
            double m=off+sqrt(y)*.0004;
            Candidate c{i,{},1./(m*m)};
            for(int k=1;k<8;k++)c.a[k-1]=t[k];
            u.push_back(c);
        }
        double h[7][14]{};
        for(int l=0;l<7;l++){
            int best=-1;double score=1.e-12,d=0;
            for(int i=0;i<int(u.size());i++){
                double x=0;
                for(double v:u[i].a)x+=v*v;
                if(x*u[i].scale2>score)score=x*u[i].scale2,best=i,d=x;
            }
            if(best==-1)return;
            const auto& v=u[best];
            row[l]=lp.m[v.index];
            for(int i=0;i<7;i++)h[l][i]=lp.r[v.index][i+1];
            h[l][7+l]=1;
            auto z=v.a;
            for(double &r:z)r/=sqrt(d);
            for(auto& w:u){
                double q=0;
                for(int k=0;k<7;k++)q+=w.a[k]*z[k];
                for(int k=0;k<7;k++)w.a[k]-=q*z[k];
            }
        }
        for(int l=0;l<7;l++){
            int b=l;
            for(int i=l+1;i<7;i++)if(abs(h[i][l])>abs(h[b][l]))b=i;
            if(abs(h[b][l])<=1.e-7)return;
            if(l!=b)swap(h[b],h[l]);
            double c=h[l][l];
            for(double& f:h[l])f/=c;
            for(int j=0;j<7;j++)if(j!=l){
                c=h[j][l];
                for(int k=0;k<14;k++)h[j][k]-=c*h[l][k];
            }
        }
        for(int i=0;i<7;i++)for(int j=0;j<7;j++){
            inv[i][j]=h[i][7+j];
            if(!(abs(inv[i][j])<32768.))return;
        }
        ok=true;
    }
    bool expand(const P& x,D&c,A&err,Z dr)const{
        if(!ok)return false;
        P rem=x;
        err=cn(rounding);
        for(int k=0;k<7;k++){
            D d;
            for(int j:all){
                double v=0;
                for(int i=0;i<7;i++)v+=double(x[j][i+1])*inv[i][k];
                if(!(abs(v)<128.*scale))return false;
                d[j]=Z(v);
            }
            Z t=up(dr,norm(d));
            for(int h=0;h<8;h++){
                if(abs(row[k][h])>=128*scale)return false;
                err[h]+=mul(t,row[k][h]);
                for(int j:all)rem[j][h]-=mul(d[j],row[k][h]);
            }
        }
        for(int j:all){
            c[j]=rem[j][0];
            if(abs(c[j])>=64*scale)return false;
        }
        Z loss=256;
        for(int i=1;i<8;i++){
            D a;for(int j:all)a[j]=rem[j][i];
            Z v=norm(a);
            if(v>scale)return false;
            loss+=2*v;
        }
        err[0]+=up(dr,loss)+128;
        for(Z t:err)if(abs(t)>512*scale)return false;
        return true;
    }
} frame;
Ball narrow(Ball q,bool inv=false)const{
    P x=inv?q.x-Wvar:q.x-position(0);
    Ball z=turn(x,inv);
    D c;A err;
    if(frame.expand(x,c,err,dr)){
        err[0]+=up(kappa,norm(c));
        if(value(err,frame.pt)<value(z.tol,frame.pt)){
            z.x=centerrot(x,inv);
            for(int i:all)for(int k=0;k<3;k++){
                Wide d=0;
                for(int j:all)d+=Wide(inv?G[k][j][i]:G[k][i][j])*c[j];
                Z t=Z(d/scale);
                z.x[i][5+k]+=t;z.x[i][0]-=t;
            }
            z.tol=err;
        }
    }
    return {z.x+(inv?position(0):Wvar),z.tol+q.tol};
}
