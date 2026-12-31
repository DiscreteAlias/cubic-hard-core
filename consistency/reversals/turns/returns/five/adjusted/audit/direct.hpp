#pragma once
#ifdef NDEBUG
#error "Recompile with assertions"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using I = int64_t;
using Wide = __int128;
constexpr int S=8, B=1<<24, C=1000000000, N=359225, K=16, L=1000000;
constexpr I D=1LL<<32;
using Line=array<int,K>;
using Pair=array<Line,2>;
using Base=array<Line,3>;
static_assert(sizeof(Line)==64 && sizeof(Base)==192);
struct Row { int i,d; int v[5]; int first=0; };
struct Cell {
    int lo,hi;
    int t[2];
    struct { I p[2]; int cost; } part[2];
};
vector<Cell> grid;
int M,depth,q,A,immediate;
int cut,stop;
static_assert(C%10000==0 && D%S==0);

template<class T> vector<T> read_table(const char* path) {
    vector<T> x(N);
    ifstream file(path,ios::binary);
    assert(file.read(reinterpret_cast<char*>(x.data()), N*sizeof(T)));
    assert(file.peek()==EOF && file.eof());
    return x;
}

// In source coordinates use physical signed offsets encoded by balanced digits mod 7.
// Envelope comes from counting the blocked arms for each legal outer subset.
int shell(const Row &r, const vector<Row> &all) {
    constexpr int dx[5]={1,7,-7,49,-49};
    int arms[197]={};
    for(int a:r.v) {
        const Row &arm=all[a];
        int f=dx[arm.i], b=arm.i?1:7, c=(arm.i>=3)?7:49;
        if(arm.i && ((32262998>>(5*r.i+arm.i))&1)) c=-c;
        int step[5]={f,b,-b,c,-c};
        for(int j=0;j<arm.d;++j) {
            int s=f+step[all[arm.v[j]].i];
            assert(s && s>=-98 && s<=98);
            arms[98+s]|=1<<arm.i;
        }
    }
    I ways[32]={1};
    for(int a:arms) if(a) for(int u=31;u>=0;--u) ways[u|a]+=ways[u];
    I both=0,occ=0;
    for(int u=0;u<32;u++) {
        occ+=ways[u];
        both+=ways[u]*(1+(1<<(5-__builtin_popcount(u))));
    }
    assert(1<=occ && occ<=(1<<17) && 2*occ<=both);
    return (C*occ+both-1)/both;
}
vector<Row> walk(const char* path) {
    ifstream file(path);
    int n;
    assert(file>>n && n==N);
    vector<Row> all(n);
    for(Row& r:all) {
        assert(file>>r.i>>r.d && 0<=r.i && r.i<5 && 0<=r.d && r.d<=5);
        for(int j=0;j<r.d;++j) assert(file>>r.v[j] && 0<=r.v[j] && r.v[j]<n);
    }
    file>>ws; assert(file.eof());
    int full=0;
    for(Row& r:all) {
        int used=0;
        for(int j=0;j<r.d;++j) used|=1<<all[r.v[j]].i;
        assert(__builtin_popcount(used)==r.d);
        if(r.d==5) {
            int cap=shell(r,all);
            while(r.first<int(grid.size()) && grid[r.first].lo>cap) ++r.first;
            ++full;
        }
    }
    assert(full==115654 && all[0].i==0);
    return all;
}
void read_grid(const char* path) {
    ifstream file(path);
    int eta,scale;
    assert(file>>M>>eta>>scale && scale==S && eta==q && M==2048 && B%M==0);
    grid.resize(7*M/2);
    for(auto &c:grid) {
        assert(file>>c.lo>>c.hi>>c.t[0]>>c.t[1]);
        assert(0<c.lo && c.lo<c.hi && c.hi<=C/2);
        assert(0<c.t[1] && c.t[1]<c.t[0] && c.t[0]<S*B);
        for(auto& part:c.part){
            assert(file>>part.p[0]>>part.p[1]>>part.cost);
            assert(0<part.p[1] && part.p[1]<part.p[0] && part.p[0]<3*D/5);
            assert(0<=part.cost && part.cost<=2000*S);
        }
    }
    file>>ws;assert(file.eof());
    while(cut<int(grid.size()) && grid[cut].lo>335000000) ++cut;
    stop=int(grid.size());
    while(stop>0 && grid[stop-1].hi<115000000) --stop;
    for(int i=cut+1;i<stop-1;++i)
        assert(grid[i].lo>=115000000 && grid[i].hi<=335000000);
    assert(0<cut && cut+1<stop && stop<int(grid.size()));
}

// Search the maximum of P(s)*H(s)/eta - mu*k*B*T(s)/divisor, where H is the
// minimum of the child lines. Its derivative has the sign of
// (j+mu*k*eta)B/divisor - (1-P)H on a piece with slope jB/divisor. This expression
// decreases, including downward jumps at changes of child slope.
// mu = mul/L can scale the parent slopes when testing Jg directly.
// Width=16 reproduces the integer slopes. Wider meshes use slope j/divisor.
template<size_t Width>
void cover(array<int,Width>& out,const array<int,Width>& child,int begin,int end,bool mark,int mul=L) {
    if(begin>=end) return;
    static_assert(Width==16 || Width==32 || Width==64);
    constexpr int K=Width, divisor=K/16;
    assert(B%(M*divisor)==0);
    const int step=B/(M*divisor), rate=mark?q:10000;
    // At integer x=B*s/divisor, retain exactly the lower envelope of child[j]+j*x.
    int start[K]={},slot[K]={K-1},n=1;
    for (int j=K-2;j>=0;--j) {
        int pos=0;
        while(n) {
            int i=slot[n-1];
            int cost=child[j]-child[i];
            pos=cost<=0?0:(cost-1)/(i-j)+1;
            if(pos>start[n-1]) break;
            --n;
        }
        start[n]=pos;slot[n]=j;++n;
    }
    auto choose=[&](int x) {
        int i=0;
        while(i+1<n && start[i+1]<=x) ++i;
        return slot[i];
    };
    for(int k=0;k<K;++k) {
        int left=begin,right=end;
        int cushion=0;
        while(right-left>1) {
            int m=(left+right)/2;
            int x=step*m,j=choose(x);
            I h=child[j]+j*x;
            Wide d=Wide(10000LL*j*L+I(rate)*k*mul)*B*(C/10000);
            int pl=grid[m-1].lo,pu=grid[m].hi;
            assert(pl<=pu && pu-pl<=2);
            if(d>=Wide(C-pl)*h*L*divisor) left=m;
            else if(d<=Wide(C-pu)*h*L*divisor) right=m;
            else {
                // The maximum exceeds the value at m by at most 8 units,
                // since 3.5*0.5*(2/C)*(125.125 B)/0.94 < 8.
                left=m;right=m+1;cushion=8;
            }
        }
        const Cell& c=grid[left];
        const auto& coef=c.part[mark];
        int x=step*left;
        int i=choose(x),h=choose(x+step);
        auto val=[&](int s,int side) {
            I a=I(child[s])+s*(x+side*step);
            I y=(coef.p[side]*a+D/S-1)/(D/S)+(s*coef.cost+divisor-1)/divisor;
            assert(y>=0 && y<=14*B*S);
            return int(y);
        };
        int v0=val(i,0),v1=val(h,1),mid=0;
        if (i!=h) {
            int alt0=val(h,0),alt1=val(i,1);
            I a=alt0-v0,b=alt1-v1;
            assert(b>=0);
            if (a>0 && b>0) {
                int y=(v0*b+alt1*a+a+b-1)/(a+b);
                int t=(c.t[0]*b+c.t[1]*a)/(a+b);
                mid=max<I>(0,y-I(k)*t*mul/(L*divisor));
            }
            v0=min(v0,alt0);v1=min(v1,alt1);
        }
        I best=max<I>(mid,max(v0-I(k)*c.t[0]*mul/(L*divisor),v1-I(k)*c.t[1]*mul/(L*divisor)));
        out[k]=max<I>(out[k],(best+S-1)/S+cushion);
    }
}
