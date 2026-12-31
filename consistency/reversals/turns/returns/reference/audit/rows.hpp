// Independent reader and integer tests for the prescribed memory-ten table.
#pragma once
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using U = uint64_t;
using Wide = __uint128_t;
using Vec = vector<U>;
constexpr int N=359225;
constexpr U B=1ULL<<58, H=1ULL<<48, E=100000000000ULL;
constexpr U delta=(B+E-1)/E;
struct State {
    int in,degree;
    array<int,5> child{-1,-1,-1,-1,-1};
    U p,d;
};
using Graph = vector<State>;
inline U ceildiv(Wide a,U b){return U((a+b-1)/b);}
inline U scaled(Wide t,bool up){return U((t+(up?B-1:0))/B);}
inline Graph read_graph(const char* path){
    ifstream f(path);
    int n;
    assert(f>>n && n==N);
    Graph g(n);
    vector<array<int,5>> dest(n);
    for(int i=0;i<n;++i){
        auto& v=g[i];
        assert(f>>v.in>>v.degree);
        assert(0<=v.in && v.in<5 && 0<=v.degree && v.degree<=5);
        for(int j=0;j<v.degree;++j)assert(f>>dest[i][j] && 0<=dest[i][j] && dest[i][j]<n);
    }
    string extra;
    assert(g[0].in==0 && !(f>>extra) && f.eof());
    for(int i=0;i<n;++i)for(int j=0;j<g[i].degree;++j){
        int x=dest[i][j],a=g[x].in;
        assert(g[i].child[a]<0);
        g[i].child[a]=x;
    }
    return g;
}
inline U sumrow(const State& s,const Vec& w){
    U n=0;
    for(int j:s.child)if(j>=0)n+=w[j];
    return n;
}
// Reproduce the dyadic proposals so the proof concerns the same local solution.
inline void proposals(Graph& g){
    Vec v(N,B/4),tmp(N);
    for(int step=0;step<150;++step){
        for(int i=0;i<N;++i){
            U u=B;
            for(int j:g[i].child)if(j>=0)u=scaled(Wide(u)*(B-v[j]),false);
            tmp[i]=(v[i]+U(Wide(u)*B/(B+u)))/2;
        }
        v.swap(tmp);
    }
    for(int i=0;i<N;++i)g[i].p=v[i];
    fill(v.begin(),v.end(),H);
    for(int step=0;step<60;++step){
        for(int i=0;i<N;++i)tmp[i]=scaled(Wide(g[i].p)*sumrow(g[i],v),false);
        U m=*max_element(tmp.begin(),tmp.end());
        assert(m!=0);
        for(int i=0;i<N;++i)v[i]=U(Wide(tmp[i])*H/m);
    }
    for(int i=0;i<N;++i)g[i].d=v[i];
}
inline void certify(const Graph& g){
    int active=0;
    U residual=0,lo_ratio=2*E,hi_ratio=0;
    Vec h(N),b(N),power(N);
    for(int i=0;i<N;++i){
        auto& v=g[i];
        assert(v.p>=B/40+1 && v.p<=B/2 && v.d<=H);
        if(v.d){
            ++active;
            assert(25*v.d>=H);
        }else{
            assert(v.degree<=1);
            for(int j:v.child)if(j>=0)assert(g[j].degree==0);
            U exact=B/(v.degree?3:2);
            assert(exact<=v.p+4 && v.p<=exact+4);
        }
        h[i]=v.d;
    }
    for(auto& v:g)if(v.d){
        U low=B,high=B;
        for(int j:v.child)if(j>=0){
            U p=g[j].d ? g[j].p : B/(g[j].degree?3:2);
            U right=p+(!g[j].d && g[j].degree);
            low=scaled(Wide(low)*(B-right),false);
            high=scaled(Wide(high)*(B-p),true);
        }
        Wide lhs=Wide(B+low)*(B-v.p),rhs=Wide(B+high)*(B-v.p),target=Wide(B)*B;
        if(lhs<target) residual=max(residual,ceildiv(target-lhs,B));
        if(rhs>target) residual=max(residual,ceildiv(rhs-target,B));
        U m=scaled(Wide(v.p)*sumrow(v,h),false);
        lo_ratio=min(lo_ratio,U(Wide(m)*E/v.d));
        hi_ratio=max(hi_ratio,ceildiv(Wide(m+1)*E,v.d));
    }
    cout<<"active "<<active<<" residual "<<residual<<" / "<<B<<" row ratios "<<lo_ratio<<" "<<hi_ratio<<" / "<<E<<endl;
    assert(active==359219 && residual<=7 && lo_ratio>=E+59500 && hi_ratio<=E+59800);
    constexpr int anchor=30521;
    assert(h[0] && h[anchor]);
    b[anchor]=h[anchor];
    for(int k=1;k<=11;++k){
        U share=100*E;
        for(int i=0;i<N;++i)if(h[i]){
            power[i]=scaled(Wide(g[i].p)*sumrow(g[i],b),false);
            assert(power[i]<=2*H);
            share=min(share,U(Wide(power[i])*E/h[i]));
        }
        b.swap(power);
        if(k>=10){
            cout<<"anchor "<<k<<" at least "<<share<<" / "<<E<<endl;
            assert(share>=150000000);
        }
    }
}
// Symbols in the frame are +X, +Y, -Y, +Z, -Z.
// A turn takes X to the selected step, Y to old X, and Z to the signed spare axis.
using Point=array<int,3>;
inline Point unit(int j){
    Point a{};
    a[(j+1)/2]=(j && !(j&1))?-1:1;
    return a;
}
inline Point undo(int previous,int move,Point x){
    if(!move)return {x[0]+1,x[1],x[2]};
    int a=(move+1)/2;
    Point r{};
    r[0]=x[1];
    r[a]=(move&1?1:-1)*(1+x[0]);
    r[3-a]=((32262998>>(5*previous+move))&1?-1:1)*x[2];
    return r;
}
inline int norm(Point x){return abs(x[0])+abs(x[1])+abs(x[2]);}
