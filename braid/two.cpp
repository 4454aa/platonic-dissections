// 3+1: forced (0,1),(0,2),(1,0). Here slot 2 is the singleton.
#include "../hinge/rotation.hpp"
#include <iomanip>
struct Two: Rotation,LP{
    int sign=0;
    Z boxes[25]{},split[25]{},near[25]{},bad=0;
    bool local(){
        constexpr Z radius=scale/2048;
        if(dr+4>radius)return false;
        V used{};
        Wide rem=Wide(radius-dr-4)*(radius-dr-4);
        for(int i:all){
            int j=int(max_element(R[i].begin(),R[i].end())-R[i].begin());
            if(used[j]++)return false;
            for(int k:all){
                Z x=R[i][k]-(j==k?scale:0);
                rem-=Wide(x)*x;
            }
        }
        return rem>=0;
    }
    void pos(const Ball& y){for(A a:y.x)add(a+y.tol);}
    void cap(const Ball& y){
        pos(y);
        for(int j:{0,1,3})add(3*one+eta-3*y.x[j]+3*y.tol);
    }
    void req(int i,int j){
        Ball y{position(i)+position(j,eta),{}};
        pos(h(y,true));
    }
    bool solve(){
        reset();
        for(int j:{5,6,7})add(2*one-var(j));
        add(eta);add(cn(scale/2)-eta);
        Ball Y[4]={{Wvar,{}}};
        for(int i=1;i<4;i++)Y[i]=h({position(i),{}});
        for(int i:all){
            if(i){
                Z a=min(R[i][2],R[i][3]),b=min(R[i][0],R[i][1]);
                if(a>b+coarse)return false;
                for(int j:{2,3})if(R[i][5-j]-R[i][j]>coarse)
                    for(int k:{0,1})add(Y[k].x[i]-Y[j].x[i]+Y[k].tol+Y[j].tol);
            }
            Z mx=*max_element(R[i].begin(),R[i].end());
            add(14*(Wvar[i]+cn(mx-R[i][0]+coarse))-one-eta);
        }
        cap(Y[0]);cap(Y[1]);
        req(0,1);req(0,2);req(1,0);
        for(int k:{1,2,3}){
            A shift=mul(eta,2*scale/3);
            cap(h({position(0,one-shift)+position(k,shift),{}}));
        }
        Basis s;
        if(!possible(s))return false;
        int mark=n;
        add(one-3*eta);
        Basis v=s;
        if(possible(v,mark)){point=v;return true;}
        n=mark;
        for(int j:all){
            P x={eta,eta,eta,eta};
            x[j]=x[j]+one-3*eta;
            pos(h({x,{}},true));
        }
        if(!possible(s,mark))return false;
        point=s;return true;
    }
    Basis point;
    void run(int chart,int depth,D q,int stop){
        boxes[depth]++;
        if(depth>=4){
            setup(q,chart,depth);
            if(local()){near[depth]++;return;}
            if(!solve())return;
        }
        if(depth>=stop){
            if(++bad<=10){
                cout<<chart<<" "<<depth;for(Z x:q)cout<<" "<<x;
                for(double y:point.t[0])cout<<" "<<y;cout<<"\n";
            }
            return;
        }
        split[depth]++;
        for(int c=0;c<8;c++){
            D child{};int h=0;
            for(int i:all){
                child[i]=2*q[i];
                if(i!=chart%4)child[i]+=((c>>h++)&1?1:-1);
            }
            run(chart,depth+1,child,stop);
        }
    }
};
Two test;
int main(){
    constexpr int stop=18;
    for(int c=0;c<8;c++){D q{};q[c%4]=1;test.run(c,0,q,stop);}
    for(int i=0;i<=stop;i++){
        assert(test.boxes[i]==(i?8*test.split[i-1]:8));
        cout<<i<<" "<<test.boxes[i]<<" "<<test.split[i]<<" "<<test.near[i]<<endl;
    }
    cout<<"open="<<test.bad<<" proofs="<<LP::proofs<<endl;
    return test.bad?1:0;
}
