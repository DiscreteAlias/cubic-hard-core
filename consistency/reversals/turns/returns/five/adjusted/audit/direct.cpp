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

// Search the maximum of P(s)*H(s)/eta - mu*k*B*T(s), where H is the
// minimum of the child lines. Its derivative has the sign of
// jB+mu*kB*eta - (1-P)H on a piece with slope jB. This expression
// decreases, including downward jumps at changes of child slope.
// mu = mul/L can scale the parent slopes when testing Jg directly.
void cover(Line& out,const Line& child,int begin,int end,bool mark,int mul=L) {
    if(begin>=end) return;
    const int step=B/M, rate=mark?q:10000;
    // At integer x=B*s, retain exactly the lower envelope of child[j]+j*x.
    int start[K]={},slot[K]={15},n=1;
    for (int j=14;j>=0;--j) {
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
            if(d>=Wide(C-pl)*h*L) left=m;
            else if(d<=Wide(C-pu)*h*L) right=m;
            else {
                // The maximum exceeds the value at m by at most 8 units,
                // since 3.5*0.5*(2/C)*(122.5 B)/0.94 < 8.
                left=m;right=m+1;cushion=8;
            }
        }
        const Cell& c=grid[left];
        const auto& coef=c.part[mark];
        int x=step*left;
        int i=choose(x),h=choose(x+step);
        auto val=[&](int s,int side) {
            I a=I(child[s])+s*(x+side*step);
            I y=(coef.p[side]*a+D/S-1)/(D/S)+s*coef.cost;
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
                mid=max<I>(0,y-I(k)*t*mul/L);
            }
            v0=min(v0,alt0);v1=min(v1,alt1);
        }
        I best=max<I>(mid,max(v0-I(k)*c.t[0]*mul/L,v1-I(k)*c.t[1]*mul/L));
        out[k]=max<I>(out[k],(best+S-1)/S+cushion);
    }
}

I ratio(const Line& a,const Line& b,int hundredths){
    I best=0;
    for(int k=0;k<K;++k) {
        I z=(B*hundredths/100)*k, den=b[k]+z;
        best=max(best, (L*(a[k]+z)+den-1)/den);
    }
    return best;
}

int main(int argc,char** argv) {
    assert(argc==6);
    depth=atoi(argv[5]);
    switch(depth) {
        case 1:q=9400;A=1947889;immediate=1637818;break;
        case 6:q=9738;A=1962473;immediate=1416076;break;
        case 7:q=9738;A=1978519;immediate=1420590;break;
        case 8:q=9875;A=1768515;immediate=1347260;break;
        case 9:q=9970;A=1685933;immediate=1311579;break;
        default: assert(false);
    }
    read_grid(argv[2]);
    auto rows=walk(argv[1]);
    auto base=read_table<Base>(argv[3]);
    auto proposal=read_table<Line>(argv[4]);
    cout<<"horizon "<<depth<<", eta "<<q<<", grid "<<M<<", mark "<<cut<<" through "<<stop-1<<endl;
    vector<Line> close(N);
    vector<Pair> prev(N),next(N);
    I spread=0,init=0,now=0;
    I slack=INT64_MAX;
    int binding=-1,slope=-1;
    for(int r=0;r<N;++r) {
        assert(base[r][1]==base[r][2]);
        for(auto& line:base[r]) for(int a:line) assert(a>=B/10000 && a<=12*B);
        for(int k=0;k<K;++k) assert(proposal[r][k]>=base[r][1][k] && proposal[r][k]<=14*B);
        spread=max(spread,ratio(proposal[r],base[r][1],depth==1?12:3));
        if(rows[r].d==5) {
            Line sum{};
            for(int a:rows[r].v) for(int k=0;k<K;++k) sum[k]+=proposal[a][k];
            int lo=max(cut,rows[r].first);
            cover(close[r],sum,lo,stop,true);
            now=max(now,ratio(close[r],base[r][1],12));
            Line scaled{};
            cover(scaled,sum,lo,stop,true,immediate);
            for(int k=0;k<K;++k) {
                I diff=I(base[r][1][k])*immediate-I(scaled[k])*L;
                if(diff<slack) {slack=diff; binding=r; slope=k;}
            }
        }
    }
    cout<<"spread "<<spread<<" same-slope "<<now<<endl;
    cout<<"direct D "<<immediate<<" slack "<<slack<<" at "<<binding<<"/"<<slope<<endl;
    assert(spread<=A && slack>=0);
    for(int m=1;m<=depth;++m) {
        int peak=0;
        #pragma omp parallel for num_threads(2) schedule(static) reduction(max:peak)
        for(int u=0;u<N;++u) {
            const Row& r=rows[u];
            auto& f=next[u][0];
            auto& a=next[u][1];
            f.fill(0);
            // On a nonfull source, for all incoming flags use the reset flag 0.
            if(r.d) {
                Line sum{};
                for(int skip=0;skip<(r.d==5?5:1);++skip) {
                    Line candidate{};
                    for(int j=0;j<r.d;++j) if(r.d<5 || j!=skip)
                        for(int k=0;k<K;++k) candidate[k]+=prev[r.v[j]][0][k];
                    for(int k=0;k<K;++k) sum[k]=max(sum[k],candidate[k]);
                }
                if(sum[0]) cover(f,sum,0,(694*M*min(r.d,4)+999)/1000,false);
            }
            a=f;
            if(r.d==5) {
                Line sum{};
                for(int v:r.v) for(int k=0;k<K;++k) sum[k]+=prev[v][1][k];
                if(sum[0]) {
                    int lo=r.first;
                    cover(f,sum,lo,int(grid.size()),false);
                    cover(a,sum,lo,cut+1,false);
                    cover(a,sum,max(lo,stop-1),int(grid.size()),false);
                }
                for(int k=0;k<K;++k) a[k]=max(a[k],close[u][k]);
            }
            for(const auto& line:next[u]) for(int c:line) {
                assert(c>=0 && c<=14*B);
                peak=max(peak,c);
            }
        }
        swap(prev,next);
        cout<<"depth "<<m<<" peak "<<peak<<endl;
    }
    int maxdiff=-14*B,reject=0,bad=-1,badk=-1;
    for(int r=0;r<N;++r){
        init=max(init,ratio(prev[r][0],base[r][0],3));
        for(int k=0;k<K;++k) {
            int diff=prev[r][1][k]-proposal[r][k];
            if(diff>maxdiff) {maxdiff=diff;bad=r;badk=k;}
            if (diff>0 && reject<12) cout<<"row "<<r<<" k "<<k<<" deficit "<<diff<<" immediate "<<close[r][k]-proposal[r][k]<<endl;
            reject+=diff>0;
        }
    }
    cout<<"fresh "<<init<<" maxdiff "<<maxdiff<<" at "<<bad<<"/"<<badk<<" failed "<<reject<<endl;
    assert(!reject && init<=A);
    cout<<"PASS "<<depth<<endl;
}
