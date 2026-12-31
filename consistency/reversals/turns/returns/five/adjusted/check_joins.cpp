// Sharp arithmetic-mean switch bounds via knots of concave envelopes.
// Usage: check_joins p1.bin p3.bin p5.bin isolated-fresh.bin
#ifdef NDEBUG
#error assertions required
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <array>
using namespace std;
using big=__int128_t;
using i64=int64_t;
constexpr int N=359225,K=16,B=1<<24;
constexpr int scale=1000000;
using Row=array<int32_t,K>;
// Scaled coordinate X=B t=n/d.  The envelope height returns dB H(X/B).
struct X{ i64 n,d; };
constexpr X L{B,33},R{7*B,10};
bool operator<(X a,X b){return a.n*b.d<b.n*a.d;}
i64 h(const Row& f,X x){
    i64 a=x.d*f[0];
    for(int k=1;k<K;k++) a=min(a,x.d*f[k]+x.n*k);
    return a;
}
// Construct the lower envelope on the entire line, removing redundant
// lines even in ties.  Only interior knots remain, endpoints separately.
template<class Eval> void scan(const Row& f,Eval eval){
    int w[K]; X x[K]; int sz=0;
    for(int j=K-1;j>=0;--j){
        X u{0,1};
        while(sz>0){
            int v=w[sz-1];
            u={f[j]-f[v],v-j};
            if(sz<2||x[sz-1]<u) break;
            --sz;
        }
        x[sz]=u;w[sz++]=j;
    }
    eval(L);eval(R);
    for(int i=1;i<sz;i++) if(L<x[i] && x[i]<R)eval(x[i]);
}
struct Worst{
    i64 amount=0;int at=-1;
    void feed(big n,big d,int i){
        assert(n>=0&&d>0);
        i64 value=(scale*n+d-1)/d;
        if(value>amount){at=i;amount=value;}
    }
};
int main(int argc,char**argv){
    assert(argc==5);
    FILE *fp[4];
    for(int k=0;k<4;++k){fp[k]=fopen(argv[k+1],"rb");assert(fp[k]);}
    Worst gb,bg,ig,bi,ib;
    for(int i=0;i<N;++i){
        Row f[4][3];
        for(int j=0;j<4;j++)for(int u=0;u<(j==3?1:3);++u){
            Row& r=f[j][u];
            assert(fread(r.data(),sizeof(int32_t),K,fp[j])==K);
            for(int v:r)assert(v>=B/10000&&v<=12*B);
        }
        assert(f[0][1]==f[0][2]);
        const auto &p=f[0][0], &s=f[1][0], &t=f[2][0], &a=f[3][0];
        const auto &pp=f[0][2], &ss=f[1][2], &tt=f[2][2];
        auto g_b=[&](X x){gb.feed(200*h(ss,x)+601*h(tt,x),801*h(pp,x),i);};
        auto i_b=[&](X x){ib.feed(200*h(s,x)+601*h(t,x),801*h(a,x),i);};
        auto harmonic=[&](X x,Worst& out,i64 y){
            i64 S=h(s,x),T=h(t,x);
            out.feed(big(y)*(200*T+601*S),big(801)*S*T,i);
        };
        scan(ss,g_b);scan(tt,g_b);
        scan(s,i_b);scan(t,i_b);
        scan(p,[&](X x){
            ig.feed(h(p,x),h(a,x),i);
            harmonic(x,bg,h(p,x));
        });
        scan(a,[&](X x){harmonic(x,bi,h(a,x));});
    }
    for(auto f:fp){assert(fgetc(f)==EOF);fclose(f);}
    assert(gb.amount==3078345&&bg.amount==1162171&&ig.amount==1949565);
    assert(bi.amount==1039627&&ib.amount==2044252);
    for(Worst x:{gb,bg,ig,bi,ib}) printf("%lld (%d) ",(long long)x.amount,x.at);
    puts("in millionths at first maximizing row, GB BG IG BI IB");
}
