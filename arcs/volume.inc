    // Slicing between the two corner cones in Q and in gQ.
    struct Sleeve{
        Form width;
        array<Poly,3> rate{};
        I prod;
        map<int,Row*> by;
    };
    vector<Sleeve> sleeves;
    void slices(){
        for(int side=0;side<2;side++){
            int i0=side?3:0;
            auto&Y=side?C:B;
            // X -> T is R or Rt. Rates at the opposite apex are
            // L(M^T(e_{i1}-e_j)).
            const auto&M=side?Rt:R;
            vector<array<int,3>> V={{1,1,1},{1,2,2},{2,1,2},{2,2,1},
                {2,1,1},{1,2,1},{1,1,2},{3,1,1},{1,3,1},{1,1,3},
                {4,3,3},{3,4,3},{3,3,4},{1,0,0},{0,1,0},{0,0,1},
                {0,1,1},{1,0,1},{1,1,0}};
            for(auto v:V){
                Sleeve b;
                b.prod=v[0]*v[1]*v[2];
                for(int k=0;k<3;k++){
                    int i=i0?k:k+1;
                    b.width=b.width+v[k]*Y[i];
                    for(int j=0;j<3;j++)for(int t=0;t<5;t++)
                        b.rate[j][t]=b.rate[j][t]+(M[3-i0][i][t]-M[i0?j+1:j][i][t])*v[k];
                }
                sleeves.push_back(std::move(b));
            }
        }
    }
    void addvolume(LP&lp){
        auto&tr=lp.tr;
        if(sleeves.empty())slices();
        Poly P{};
        for(int i=0;i<5;i++)P[i]=base[i];
        array<Big,ND+1> denoms;
        for(int j=0;j<=ND;j++)denoms[j]=tr.upper(P,j);
        for(auto&v:sleeves){
            I b=1;
            for(int i=0;i<3;i++){
                Poly u{};
                for(int a=0;a<5;a++)u[a]=v.rate[i][a]*(-1);
                I m=10000;
                for(int j=0;j<=ND;j++){
                    Big x=-tr.upper(u,j);
                    if(x<=0||denoms[j]<=0){m=0;break;}
                    m=min(m,I(600*x/denoms[j]));
                }
                if(!m){b=0;break;}
                b*=m;
            }
            if(!b)continue;
            I a=v.prod*600*600*600;
            I k=I(cbrt(pow(sqrt(double(a))+sqrt(double(b)),2)/5)/10);
            auto good=[&](I h){
                I w=5000*h*h*h-a-b;
                return w<=0||Big(w)*w<=Big(4)*a*b;
            };
            assert(k<2000&&k>=0);
            while(!good(k))k--;
            if(!k)continue;
            auto &r=v.by[k];
            if(!r)r=db.add(v.width-variable(0,int(k),60));
            lp.rows.push_back(r);
        }
    }
