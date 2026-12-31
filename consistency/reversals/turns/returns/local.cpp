// Lower witnesses for the exact one-vertex optimization at unit activity.
// Build with -I pointing to turns/audit, or put this file beside verify.cpp.
#include <cmath>
#include <limits>
#if __has_include("../audit/table.hpp")
#include "../audit/table.hpp"
#else
#include "table.hpp"
#endif
using namespace pressure;
using Int = int64_t;
using Wide = __int128_t;
using Row = array<Int,5>;
constexpr Int scale = 100000000, limit = 1LL<<29;
constexpr Int D = 1LL<<15, M = D*D, lo = 5705, hi = 23170;
static_assert(33*lo*lo>=M && 2*hi*hi<=M);
constexpr int flags[5] = {0,26,24,18,10};
int mark[5][5][5];

// Recover the shared directions by rotating the old frame into a child's.
void prepare(){
    for(int l=1;l<5;l++)for(int h=0;h<5;h++)for(int j=1;j<5;j++)if(j!=h){
        int m=0;
        for(int a=0;a<5;a++)for(int k=0;k<5;k++)if(k!=j && k!=h)
            if(reorient(axes(l,j),axis[a])==axis[k])m|=1<<a;
        int f=1;
        while(f<5 && flags[f]!=m)++f;
        assert(f<5);
        mark[l][h][j]=f;
    }
}

// For nonnegative child amplitudes t, try x_i=k_i/D and return a lower
// bound on (sum t_i x_i) sqrt(P/(1+P)), P=product(1-x_i^2).
// Floating point proposes k_i and a floor, both checked with integers.
Int trial(const Row& t,int n){
    double q=0,s=0;
    for(int i=0;i<n;i++){
        assert(0<=t[i] && t[i]<=limit);
        q+=double(t[i])*t[i];
        s+=t[i];
    }
    if(s==0)return 0;
    double L=sqrt(q)*(.86-.4*q/(s*s));
    Int P=M,S=0;
    for(int i=0;i<n;i++){
        double u=t[i],x=2*u/(L+sqrt(L*L+4*u*u));
        assert(0<=x && x<=1.001);
        Int k=clamp(Int(x*D+.5),lo,hi);
        assert(lo<=k && k<=hi);
        S+=k*t[i];
        P=P*(M-k*k)/M;
    }
    assert(0<P && P<=M);
    double r=double(S)/D*sqrt(double(P)/(M+P));
    assert(0<=r && r<2.0*limit);
    Int a=Int(r);
    Wide b=Wide(S)*S*P;
    auto cost=[P](Int z){return Wide(z)*z*M*(M+P);};
    if(cost(a)>b)--a;
    assert(a>=0 && a<=limit && cost(a)<=b);
    return a;
}

int size_of(int bits){return __builtin_popcount(unsigned(bits));}

// Use only legal lower witnesses. No assertion of optimality or of
// monotonicity of the rounded trial is needed.
Row advance_row(const Node& v,const vector<Row>& prev,const vector<Int>& terminal){
    int d=size_of(v.mask),l=v.incoming;
    Row base{},stop{};
    for(int j=0;j<5;j++)if(v.mask>>j&1){
        int a=v.dest[j];
        base[j]=prev[a][0];
        stop[j]=max(base[j],terminal[a]);
    }
    Row sorted=base;
    sort(sorted.begin(),sorted.end(),greater<Int>());
    Int best=0;
    for(int k=1;k<=d;k++)best=max(best,trial(sorted,k));
    if(l && d>=4)for(int hole=0;hole<5;hole++)if((v.mask|(1<<hole))==31){
        Row t{};
        int k=0;
        for(int j=0;j<5;j++)if(j!=hole)
            t[k++]=prev[v.dest[j]][mark[l][hole][j]];
        assert(k==4);
        best=max(best,trial(t,4));
    }
    Row out;
    out.fill(best);
    if(l)for(int f=1;f<5;f++){
        Row t{};
        for(int j=0;j<5;j++)t[j]=(flags[f]>>j&1)?stop[j]:base[j];
        Row all=t;
        sort(all.begin(),all.end(),greater<Int>());
        for(int k=1;k<=min(2,d);k++)out[f]=max(out[f],trial(all,k));
        int skip=l==1?0:l==3?3:-1;
        bool remove=skip>=0 && (v.mask>>skip&1);
        if(d-int(remove)>=3){
            if(remove)t[skip]=0;
            sort(t.begin(),t.end(),greater<Int>());
            out[f]=max(out[f],trial(t,3));
        }
    }
    return out;
}

int main(int argc,char**argv){
    assert(argc==2 || argc==3);
    auto g=read_table(argv[1]);
    vector<char> mask(N,1);
    if(argc==3){
        ifstream input(argv[2],ios::binary);
        assert(input.read(mask.data(),N) && input.peek()==EOF && input.eof());
        for(char x:mask)assert(x==0 || x==1);
        assert(count(mask.begin(),mask.end(),1)==75475);
    }
    prepare();
    vector<Row> a(N),b(N);
    vector<Int> w(N,scale);
    for(int v=0;v<N;v++)if(!mask[v])w[v]=0;
    for(int pass=1;pass<=3;pass++){
        fill(a.begin(),a.end(),Row{});
        for(int step=1;step<=17;step++){
            for(int v=0;v<N;v++)b[v]=advance_row(g[v],a,w);
            a.swap(b);
        }
        int count=0;
        Int low=numeric_limits<Int>::max(),top=0;
        for(int v=0;v<N;v++){
            Int x=mask[v]?a[v][0]:0,y=w[v];
            assert(0<=x && x<=limit && 0<=y && y<=limit);
            if(pass==3)assert(Wide(100)*x*x>=Wide(102)*y*y);
            if(y){
                ++count;
                Wide ratio=(Wide(1000000)*x*x)/(Wide(y)*y);
                assert(ratio<=numeric_limits<Int>::max());
                low=min(low,Int(ratio));
            }
            top=max(top,x);
            w[v]=x;
        }
        assert(count && top);
        cout<<"pass "<<pass<<" positive inputs "<<count<<" max amplitude "<<top
            <<" min squared ratio "<<low<<"/1000000"<<endl;
    }
    cout<<"Exact one-vertex majorant at 17 grows by at least 1.02 in squared units"<<endl;
}
