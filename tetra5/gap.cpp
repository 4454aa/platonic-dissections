// Uniform separation from signed permutation directions in the one-apex case.
#define CORNER_LIBRARY
#include "corner.cpp"
#include <sstream>

// Sparse integer combinations of target-box equations.
// Every low-coordinate sum is at most n, in units delta / sum(v).
void volume(istream& in,Proofs& e) {
    int count;in>>count;assert(in&&count==4);
    for(int k:I){
        char kind;in>>kind;assert(in&&kind=='L');
        L v;for(Z& z:v)in>>z;
        assert(v==(k==0?sumv:basis(k-1)));
        int n,m;in>>n>>m;assert(in&&n==(k==0?6:4));
        int size=4*(n+1)*(n+2)*(n+3)/6;
        assert(0<m&&m<=size);
        vector<Z> w(size);
        for(int i=0;i<m;++i){
            int j;Z c;in>>j>>c;
            assert(in&&j>=0&&j<size&&!w[j]&&c&&abs(c)<1000000);
            w[j]=c;
        }
        stringstream buffer;
        for(Z x:v)buffer<<x<<' ';
        buffer<<n<<' ';for(Z x:w)buffer<<x<<' ';
        e.read_lp(buffer);
    }
    assert(e.excluded.size()==4);
}
bool run(Patterns& p,S h,istream& in) {
    Movements f{p,Map(h),1,true};Proofs e(f);
    volume(in,e);
    Problem q(e);
    for(int i=1;i<4;++i){
        Y x=f.m.gi(perm(p.P[i],{0,f.m.b}));
        inside(q.root,x);
        f.qtest(q.root,x);
        q.orbits.push_back(f.orbit(x));
    }
    ++jobs;
    Cone c=Cone::orthant(0);
    // The last three parameters represent the infinitesimal rotation, here zero.
    for(int k=3;k<6;++k)c=c.cut(-basis(k));
    for(auto& row:q.root)if(row.size()==1)c=c.cut(row.front());
    return q.solve(c);
}
int main(int argc,char**argv) {
    ifstream in(argc>1?argv[1]:"gap.dat");assert(in);
    S x=I;
    do{group.push_back(x);if(!x[0])H.push_back(x);}while(next_permutation(x.begin(),x.end()));
    int k=-1,total=0;
    for(S a:group)if(a[0]==1)
    for(S b:group)if(b[0]==2)
    for(S c:group)if(c[0]==3){
        ++total;Pack w{I,a,b,c};
        if(!canonical(w))continue;
        ++k;if(subgroup(w))continue;
        Patterns p(w);
        for(int j=0;j<6;++j){
            int m,l;in>>m>>l;assert(in&&m==k&&l==j);
            if(!run(p,H[j],in)){cerr<<"FAIL "<<k<<' '<<j<<endl;return 1;}
        }
    }
    cout<<"placements="<<total<<" normalized="<<k+1<<" systems="<<jobs<<endl;
    cout<<"volume_certificates="<<4*jobs<<" nodes="<<nodes<<" max_depth="<<depthmax<<endl;
    cout<<"volume_conflicts="<<vols<<endl;
    cout<<"PASS"<<endl;
}
