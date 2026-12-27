int tried=0;
bool witness(Point x,int src,int depth,Issue&u) {
    if(++tried>25000)return false;
    int mark=u.n;
    double g=1.e8;
    if(blockD(x,u,g))return true;
    if(blockD(tr(x,1),u,g)&&blockD(tr(x,3),u,g))return true;
    u.n=mark;
    if(depth==0)return false;
    for(int i=0;i<5;i++)if(i!=src){
        Point y=i==4?x:tr(x,i+4);
        for(int j=0;j<5;j++)if(i!=j){
            Point z=j==4?y:tr(y,j+8);
            if(*min_element(z.x.begin(),z.x.end())<=limit)continue;
            if(blockD(z,u,g)){u.n=mark;continue;}
            for(int k=0;k<5;k++)if(k!=j){
                Point m=k==4?z:tr(z,k+4);
                if(*min_element(m.x.begin(),m.x.end())<=limit)continue;
                bool ok=true;
                for(int r=0;r<5;r++)if(r!=k){
                    if(!witness(r==4?m:tr(m,8+r),r,depth-1,u)){
                        ok=false;break;
                    }
                }
                if(ok){
                   for(int l:all)u.add(m,24+l);
                   return true;
                }
                u.n=mark;if(tried>25000)return false;
            }
        }
    }
    return false;
}
bool aim(Point y,Issue&u,int type){
    tried=0;
    for(int i=0;i<5;i++)if(type==-1||type==i)
        if(!witness(i==4?y:tr(y,8+i),i,2,u))return false;
    return true;
}
