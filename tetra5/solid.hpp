#pragma once
// Exact clipping inside a tetrahedral parameter domain.
// Coefficients of a cut are values at its four original vertices.
namespace solid {
using Vertex=array<W,4>;
using Tags=uint64_t;
W dot(const Vertex& a,X b){
    W s=0;for(int i:I)s+=a[i]*b[i];return s;
}
Vertex cross(X a,X b,X c){
    Vertex x{};
    for(int i:I){
        int j=(i+1)%4,k=(i+2)%4,l=(i+3)%4;
        x[i]=W(a[j])*(b[k]*c[l]-b[l]*c[k])+W(a[k])*(b[l]*c[j]-b[j]*c[l])+W(a[l])*(b[j]*c[k]-b[k]*c[j]);
        if(i%2)x[i]=-x[i];
    }
    W s=0;for(W z:x)s+=z;
    if(s<0)for(W& z:x)z=-z;
    for(W z:x)assert(z>=0);
    return x;
}
struct Point { Vertex x;Tags facets; };
struct Poly {
    vector<Point> v;
    vector<X> rows;
    Poly(){
        for(int j:I){
            X b{};b[j]=1;rows.push_back(b);
            if((kind==3&&j==2)||(kind==5&&j==1))continue;
            Vertex x{};x[j]=1;v.push_back({x,15^bit(j)});
        }
    }
    bool proper()const{
        bool a=false,b=false,s=false;
        for(const auto& z:v){
            if(z.x[1])a=true;
            if(z.x[2])b=true;
            if(z.x[2]||z.x[3])s=true;
        }
        return s&&(!(kind&2)||a)&&(!(kind&4)||b);
    }
    bool cut(X w){
        assert(lo(w)>=-650000000&&hi(w)<=650000000);
        if(lo(w)>=0)return true;
        if(hi(w)<0)return false;
        bool outside=false;
        for(const auto& a:v)if(dot(a.x,w)<0){outside=true;break;}
        if(!outside)return true;
        if(rows.size()>=63)return true;  // Ignoring an extra necessary cut is safe.
        Tags label=bit(int(rows.size()));
        vector<Point> t;t.reserve(v.size()+2);
        for(const auto& a:v){
            W u=dot(a.x,w);
            if(u<0)continue;
            t.push_back(a);
            if(u==0){t.back().facets|=label;continue;}
            for(const auto& b:v){
                Tags c=a.facets&b.facets;
                if(__builtin_popcountll(c)<2||dot(b.x,w)>=0)continue;
                bool adjacent=true;
                for(const auto& z:v)if(&z!=&a&&&z!=&b&&(z.facets&c)==c){adjacent=false;break;}
                if(!adjacent)continue;
                int i=__builtin_ctzll(c);
                bool done=false;
                for(Tags r=c&(c-1);r;r&=r-1){
                    int j=__builtin_ctzll(r);
                    Vertex q=cross(w,rows[i],rows[j]);
                    if(q!=Vertex{}){
                        t.push_back({q,c|label});
                        done=true;break;
                    }
                }
                assert(done);
            }
        }
        swap(t,v);rows.push_back(w);
        return !v.empty();
    }
};
}
