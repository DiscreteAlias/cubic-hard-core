// Complete radius-three overlap, cubic recursive walks. Compile without NDEBUG.
#include "frame.hpp"
#include <map>
#include <stdexcept>
#include <iomanip>
#include <numeric>
#include <cstdlib>
#include <utility>
using U=uint64_t;
using I=int64_t;
using W=__int128;
using Count=long long;
constexpr U ONE=1;
constexpr int cap=115000000;
Point P[63];
map<Point,int> num;
U shell[4]={}, arriving, nextknown, disk;
int norm(Point x){return abs(x[0])+abs(x[1])+abs(x[2]);}
U site(Point x){return ONE<<num.at(x);}
struct Triple {U mid,mask[32];};
struct Edge {
    U start,deleted,move[8][256],src[63];
    Triple t[5];
    U carry(U x) const {
        x&=~deleted;
        U r=0;
        for(int i=0;i<8;i++)r|=move[i][(x>>(8*i))&255];
        return r;
    }
};
Edge E[5][5];
void setup(){
    int n=0;
    for(int d=0;d<=3;d++)for(int i=-3;i<=3;i++)for(int j=-3;j<=3;j++)for(int k=-3;k<=3;k++){
        Point x{i,j,k};if(norm(x)!=d)continue;
        num[x]=n;P[n]=x;shell[d]|=ONE<<n;
        if(norm(plus_pt(x,standard[0]))<=3)nextknown|=ONE<<n;
        n++;
    }
    assert(n==63 && __builtin_popcountll(nextknown)==38);
    disk=(ONE<<63)-1;arriving=disk^nextknown;
    for(int p=0;p<5;p++)for(int a=0;a<5;a++){
        auto& e=E[p][a];int d=direction(a);
        Point x=step(standard,d); e.start=site(x);
        Frame f=turn(standard,p,a);
        e.deleted=site({})|site(step(standard,1));
        for(int j=0;orders[p][j]-'0'!=d;j++)
            e.deleted|=site(step(standard,orders[p][j]-'0'));
        for(int i=0;i<63;i++) {
            Point y=x;
            for(int j=0;j<3;j++)for(int k=0;k<3;k++)y[j]+=P[i][k]*f[k][j];
            if(norm(y)>3)continue;
            int r=num.at(y);
            e.src[i]=ONE<<r;
            for(int b=0;b<256;b++)if((b>>(r&7))&1)e.move[r/8][b]|=ONE<<i;
        }
        U gone=0;for(int i=0;i<63;i++)if(e.deleted&e.src[i])gone|=ONE<<i;
        assert(e.carry(disk)==(nextknown&~gone));
        for(int b=0;b<5;b++){
            Point y=plus_pt(x,step(f,direction(b)));
            auto& t=e.t[b];t.mid=site(y);assert(norm(y)==2);
            Frame g=turn(f,a,b);
            for(int c=0;c<5;c++){
                Point z=plus_pt(y,step(g,direction(c)));
                for(int m=0;m<32;m++)if(m>>c&1)t.mask[m]|=site(z);
            }
        }
    }
}
