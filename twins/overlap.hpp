// Every placement of an actual prototype point avoids the interior of every other placement.
// Denial is witnessed by one alternative appearing in a forced open ball.
bool overlapPoint(Point x,int source,Issue &a,double &score)const{
   if(blockD(x,a,score))return true;
   int mark=a.n;
   double v=score;
   if(blockD(tr(x,1),a,score)&&blockD(tr(x,3),a,score))return true;
   a.n=mark;score=v;
   double hi=limit;
   Issue trial;
   Issue best;
   for(int i=0;i<5;i++){
      Point y=(i==4?x:tr(x,4+i));
      for(int j=0;j<5;j++)if(j!=i){
         Point z=(j==4?y:tr(y,8+j));
         if(*min_element(z.x.begin(),z.x.end())<=hi)continue;
         for(int k=0;k<5;k++)if(k!=j){
            Point m=(k==4?z:tr(z,4+k));
            double g=*min_element(m.x.begin(),m.x.end());
            if(g<=hi)continue;
            trial.n=0;
            for(int r=0;r<5;r++)if(r!=k){
               if(!blockD(r==4?m:tr(m,8+r),trial,g)||g<=hi){g=-1;break;}
            }
            if(g>hi){
               for(int u:all)trial.add(m,24+u);
               best.n=trial.n;
               copy(trial.val,trial.val+trial.n,best.val);
               hi=g;
            }
         }
      }
   }
   if(best.n){
      assert(a.n+best.n<96);
      copy(best.val,best.val+best.n,a.val+a.n);
      a.n+=best.n;
      score=min(score,hi);return true;
   }
   return false;
}
bool testoverlap(Point y,Issue&u,double &score,int first=-1)const{
    for(int i=0;i<5;i++)if(first<0||first==i){
       Point x=i==4?y:tr(y,8+i);
       if(!overlapPoint(x,i,u,score))return false;
    }
    return true;
}
