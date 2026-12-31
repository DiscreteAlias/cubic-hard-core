#pragma once
#include "../../audit/table.hpp"
using namespace pressure;
using I=int64_t;
using Z=__int128_t;
using List=vector<I>;
constexpr I B=I(1)<<58, H=I(1)<<48, T=1000000000000LL;
constexpr int anchor=30521;
int size_of(int m){return __builtin_popcount(unsigned(m));}
// The iteration only proposes two vectors. No convergence estimate is used.
void propose(const vector<Node>&g,List& a,List& h){
    List v(N);
    fill(a.begin(),a.end(),B/4);
    fill(h.begin(),h.end(),H);
    for(int k=0;k<150;k++){
        #pragma omp parallel for
        for(int i=0;i<N;i++){
            I z=B;
            for(int j:g[i].dest)if(j>=0)z=Z(z)*(B-a[j])/B;
            v[i]=(a[i]+I(Z(B)*z/(B+z)))/2;
        }
        a.swap(v);
    }
    for(int k=0;k<60;k++){
        I top=0;
        #pragma omp parallel for reduction(max:top)
        for(int i=0;i<N;i++){
            I z=0;
            for(int j:g[i].dest)if(j>=0)z+=h[j];
            v[i]=Z(a[i])*z/B;
            top=max(top,v[i]);
        }
        assert(top>0);
        for(I& x:v)x=Z(x)*H/top;
        h.swap(v);
    }
}
I sum(const Node& v,const List& h){
    I z=0;
    for(int j:v.dest)if(j>=0)z+=h[j];
    return z;
}
void test(const vector<Node>&g,const List& a,const List& h){
    int active=0;
    for(int i=0;i<N;i++){
        assert(0<=h[i] && h[i]<=H && Z(40)*a[i]>=B && a[i]<=B/2);
        if(h[i]){
            assert(h[i]>=H/25+1);
            active++;
        }else{
            assert(!g[i].mask || size_of(g[i].mask)==1);
            I exact=g[i].mask?B/3:B/2;
            assert(exact-4<=a[i] && a[i]<=exact+4);
            for(int j:g[i].dest)if(j>=0)assert(!g[j].mask);
        }
    }
    I worst=0;
    for(int i=0;i<N;i++)if(h[i]){
        I lo=B,hi=B;
        for(int j:g[i].dest)if(j>=0){
            // Inactive vertices are leaves or have a single leaf.
            I l=h[j]?a[j]:g[j].mask?B/3:B/2;
            I r=l+int(!h[j] && g[j].mask);
            lo=Z(lo)*(B-r)/B;
            hi=(Z(hi)*(B-l)+B-1)/B;
        }
        assert(0<lo && lo<=hi && hi<=B);
        I left=Z(B+lo)*(B-a[i])/B;
        I right=(Z(B+hi)*(B-a[i])+B-1)/B;
        worst=max({worst,B-left,right-B});
        // Do not multiply a 109-bit product by 10^9.
        I low=Z(a[i])*sum(g[i],h)/B;
        assert(Z(low)*1000000000>=Z(h[i])*1000000595);
        assert(Z(low+1)*1000000000<=Z(h[i])*1000000598);
    }
    cout<<"active "<<active<<" residual units "<<worst<<endl;
    assert(active==359219 && h[anchor]>0 && h[0]>0 && worst<=140);
    // Forward powers in the row convention, applied to an anchor column.
    List b(N),next(N);
    b[anchor]=h[anchor];
    for(int k=1;k<=11;k++){
        I low=T*100;
        for(int i=0;i<N;i++)if(h[i]){
            next[i]=Z(a[i])*sum(g[i],b)/B;
            assert(0<=next[i] && next[i]<=2*H);
            low=min(low,I(Z(T)*next[i]/h[i]));
        }
        b.swap(next);
        if(k>=10){
            cout<<"step "<<k<<" anchor mass at least "<<low<<"/"<<T<<endl;
            assert(low>=1500000000);
        }
    }
}
