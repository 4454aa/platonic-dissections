    bool robust(double offset){
        Basis K;
        vector<Vec> A;
        A.reserve(size());
        for(auto x:rows){
            Vec v=db.value(x);
            if(A.size()>D){
                v[D]=-1;
                v[0]+=offset;
            }
            A.push_back(v);
        }
        for(int iter=0;iter<90;iter++){
            int j=1;
            double score=-eps;
            for(int i=1;i<size();i++){
                double s=dot(A[i],K.x[0]);
                if(s<score){j=i;score=s;}
            }
            if(score>=-eps){
                if(K.x[0][D]>=-eps)return false;
                array<Row*,8> R;
                Vec w{};
                for(int i=1;i<=D;i++){
                    R[i-1]=rows[K.tight[i]];
                    w[i-1]=-K.x[i][D];
                }
                R[7]=rows[0];
                return negative(R,w);
            }
            auto r=A[j];
            double best=0;int b=0;
            for(int i=1;i<=D;i++){
                double c=dot(K.x[i],r);
                if(c<=eps)continue;
                double v=-K.x[i][D]/c;
                if(!b||v<best-eps||(abs(v-best)<=eps&&K.tight[i]<K.tight[b]))b=i,best=v;
            }
            if(!b)return false;
            K.tight[b]=j;
            K.x[b]=(1./dot(K.x[b],r))*K.x[b];
            for(int i=0;i<=D;i++)if(i!=b)
                K.x[i]=K.x[i]-dot(K.x[i],r)*K.x[b];
        }
        return false;
    }
