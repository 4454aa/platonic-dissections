#pragma once
// Additional pivot selections. No failure may be used to prune without an integer witness.
struct Robust:LP{
    inline static Z stuck=0,alter=0;
    bool optimum(const Basis& b)const{
        if(!usable(b))return false;
        for(int i=1;i<n;i++)if(!(value(m[i],b)>=-1.e-8))return false;
        return true;
    }
    bool alternate(Basis &b,double threshold,int mode)const{
        b=Basis{};
        for(int it=0;it<240;it++){
            if(b.t[0][8]<-1e-11&&cert(b))return false;
            int k=-1;
            double m=1.e-10;
            for(int i=n-1;i>=1;i--){
                double y=-dot(r[i],b.t[0]);
                if(mode==1)y/=sqrt(dot(r[i],r[i])+1.e-14);
                if(y>m){m=y;k=i;if(mode==2)break;}
            }
            if(k<0)return true;
            int j=0;
            double best=0,d0=0;
            for(int i=1;i<=8;i++){
                double v=dot(r[k],b.t[i]);if(v<=threshold)continue;
                double score=-b.t[i][8]/v;
                if(!j||score<best-1e-10||(abs(score-best)<1e-10&&v>d0))
                    j=i,best=score,d0=v;
            }
            if(!j)return true;
            double d=1./dot(r[k],b.t[j]);
            b.idx[j]=k;
            for(auto&x:b.t[j])x*=d;
            for(int i=0;i<=8;i++)if(i!=j){
                double coeff=dot(r[k],b.t[i]);
                for(int u=0;u<9;u++)b.t[i][u]-=coeff*b.t[j][u];
            }
            ++iterations;
        }
        return true;
    }
    bool possible(Basis& b,int from=1)const{
        if(!pivot(b,from,1.e-9))return false;
        if(optimum(b))return true;
        ++alter;
        for(int mode:{0,2,1}){
            if(!alternate(b,1.e-7,mode))return false;
            if(optimum(b))return true;
        }
        ++stuck;
        if(!usable(b))b=Basis{};
        return true;
    }
};
