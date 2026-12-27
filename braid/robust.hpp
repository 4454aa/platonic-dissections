    bool fits(const Basis& a)const{
        if(!usable(a))return false;
        for(int k=1;k<n;k++)if(!(dot(r[k],a.t[0])>=-2.e-10))return false;
        return true;
    }
    bool fresh(Basis& b,int strategy)const{
        b=Basis{};
        for(int iter=0;iter<250;iter++){
            if(b.t[0][8]<-1.e-12&&cert(b))return false;
            int k=0;
            double worst=-1.e-11;
            for(int l=1;l<n;l++){
                int i=strategy&1?n-l:l;
                double x=dot(r[i],b.t[0]);
                if(x<worst){
                    k=i;worst=x;
                    if(strategy>1)break;
                }
            }
            if(!k)return true;
            int j=0;double best=0.,large=0.;
            for(int i=1;i<=8;i++){
                double v=dot(r[k],b.t[i]);
                if(v<=1.e-12)continue;
                double cost=-b.t[i][8]/v;
                if(!j||cost<best-1.e-14||
                    (abs(cost-best)<=1.e-14&&(strategy&1?b.idx[i]<b.idx[j]:v>large)))
                    j=i,best=cost,large=v;
            }
            if(!j)return true;
            double d=1./dot(r[k],b.t[j]);
            b.idx[j]=k;
            for(auto& z:b.t[j])z*=d;
            for(int i=0;i<=8;i++)if(i!=j){
                double v=dot(r[k],b.t[i]);
                for(int l=0;l<9;l++)b.t[i][l]-=v*b.t[j][l];
            }
            iterations++;
        }
        return true;
    }
    bool possible(Basis& b,int from=1)const{
        if(!LP::possible(b,from))return false;
        if(index<3||fits(b))return true;
        for(int k=0;k<4;k++){
            if(!fresh(b,k))return false;
            if(index<3||fits(b))return true;
        }
        b=Basis{};return true;
    }
