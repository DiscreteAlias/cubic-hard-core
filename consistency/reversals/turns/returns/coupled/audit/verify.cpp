// Independently check the proposed M=32 terminal intercepts. See README.md.
#ifdef NDEBUG
#error Assertions required.
#endif
#include "walk.hpp" // returns/audit. Cartesian coordinates and walk obligations.
#include <cassert>
#include <limits>
#include <numeric>

using namespace std;
using namespace walk;
using Z = int64_t;
#ifdef REFINED
constexpr int M=64;
constexpr int start=28, last=30;
constexpr int rates[]={9846,9963,10000};
#else
constexpr int M=32;
constexpr int start=16, last=29;
constexpr int rates[]={9462,9495,9527,9558,9589,9617,9645,9672,9701,9731,9761,9795,9893,10000};
#endif
static_assert(sizeof(rates)/sizeof(rates[0])==last-start+1);
constexpr int K=64, B=1<<22, cells=M*7/2, unit=B/M, denom=1<<30, limit=46*B;
using Line=array<int,K>;
using Index=array<int,5>;
static_assert(sizeof(Line)==K*4);
static_assert(Z(5)*limit < INT32_MAX);
static_assert(Z(5)*limit+Z(K-1)*unit*cells < INT32_MAX);
static_assert((Z(5)*limit+Z(K-1)*unit*cells)*(denom*51LL/100)+denom < INT64_MAX);
static_assert((K-1)*Z(B)<INT32_MAX);

struct Bound { int p,t; };
Bound edge[2*cells];

void add(Line& a,const Line& b) {
    for (int k=0;k<K;++k) a[k]+=b[k];
}
void include_max(Line& a,const Line& b) {
    for (int k=0;k<K;++k) a[k]=max(a[k],b[k]);
}

// Partition the cells by chosen child slope. Slope j lasts up to, but not
// including, the first midpoint >= (a[j-1]-a[j])/B. No global minimum needed.
void transform(Line& out,const Line& a) {
    int m=0;
    for (int j=K-1;j>=0 && m<cells;--j) {
        int stop=cells;
        if (j) {
            assert(a[j-1]>=a[j]);
            stop=min(cells,(a[j-1]-a[j]+unit/2-1)/unit);
        }
        for (;m<stop;++m) {
            if constexpr(M==64) {
                // Evaluate the two endpoints together on the finer mesh.
                auto [p,t]=edge[2*m];
                auto [q,u]=edge[2*m+1];
                int y=int((Z(p)*(a[j]+j*unit*m)+denom-1)>>30);
                int w=int((Z(q)*(a[j]+j*unit*(m+1))+denom-1)>>30);
                #pragma omp simd
                for (int k=0;k<K;++k) out[k]=max(out[k], max(y-k*t,w-k*u));
            } else for (int e=0;e<2;++e) {
                auto [p,t]=edge[2*m+e];
                Z product=Z(p)*(a[j]+j*unit*(m+e));
                int y=int((product+denom-1)>>30);
                #pragma omp simd
                for (int k=0;k<K;++k) out[k]=max(out[k], y-k*t);
            }
        }
    }
    assert(m==cells);
}

struct Mask {
    bool arm_ok=false;
    Index sends{};
};
Mask choices[5][32];

vector<Index> prepare(const vector<Row>& rows,int& count) {
    for(int l=0;l<5;++l) for(int y=1;y<32;++y) {
        auto& opt=choices[l][y];
        opt.arm_ok=arm(l,y);
        for(int j=0;j<5;++j) if(y & bit(j)) {
            opt.sends[j]=flag(l,y,j);
            assert(!opt.arm_ok || !opt.sends[j]);
        }
    }
    vector<Index> idx(n);
    for(auto& v:idx) v.fill(-1);
    for(int i=0;i<n;++i) {
        idx[i][0]=0;
        const auto& v=rows[i];
        for(int y=1;y<32;++y) if((y&v.allowed)==y)
            for(int j=0;j<5;++j) if(y&bit(j))
                idx[v.next[j]][choices[v.in][y].sends[j]]=0;
    }
    count=0;
    for(auto& v:idx) for(int& i:v) if(!i) i=count++;
    return idx;
}

void update(const vector<Index>& idx, int i, const Row& v,
            const vector<Line>& term, const vector<Line>& prev, vector<Line>& cur) {
    // Group 0 is continuation. Groups 1..4 separately enumerate arm choices.
    array<Line,5> groups{}, both{};
    for(int j=0;j<5;++j) if(v.allowed&bit(j)) {
        int u=v.next[j];
        both[j]=term[u];
        include_max(both[j],prev[idx[u][0]]);
    }
    for(int y=1;y<32;++y) if((y&v.allowed)==y) {
        const auto& rule=choices[v.in][y];
        for(int f=0;f<5;++f) {
            if(f && (!rule.arm_ok || idx[i][f]<0)) continue;
            Line sum{};
            for(int j=0;j<5;++j) if(y&bit(j)) {
                int s=idx[v.next[j]][rule.sends[j]];
                assert(s>=0);
                add(sum,(masks[f]&bit(j)) ? both[j] : prev[s]);
            }
            include_max(groups[f],sum);
        }
    }
    Line base{};
    transform(base,groups[0]);
    for(int f=0;f<5;++f) if(idx[i][f]>=0) {
        Line& z=cur[idx[i][f]];
        z=base;
        if(f) transform(z,groups[f]);
        assert(z[0]<limit && z[K-1]>=0 && is_sorted(z.rbegin(),z.rend()));
    }
}

struct Result { Z slack=INT64_MAX; int i=-1,k=-1; };
Result measure(const vector<Index>& idx, const vector<Line>& cur,
               const vector<Line>& term,int r) {
    Result result;
    for(int i=0;i<n;++i) for(int k=0;k<K;++k) {
        const auto& a=cur[idx[i][0]];
        int j=r*k/10000, rem=r*k%10000;
        assert(0<=j && j<K && (!rem || j+1<K));
        Z s=Z(r)*term[i][k]-10000LL*a[j];
        if(rem) s+=Z(rem)*(a[j]-a[j+1]);
        if(s<result.slack) result={s,i,k};
    }
    return result;
}

int main(int argc,char** argv) {
    assert(argc==4);
    auto rows=read(argv[1]);
    // The first sweep proves walk inclusion once for both meshes.
    if constexpr(M==32) check_absence(rows);
    ifstream grid(argv[2]);
    for(auto& [p,t]:edge) {
        assert(grid>>p>>t);
        assert(p>0 && p<=denom*51LL/100 && t>0 && t<B);
    }
    string tail;
    assert(!(grid>>tail) && grid.eof());
    vector<Line> term(n);
    ifstream raw(argv[3],ios::binary);
    for(auto& row:term) {
        assert(raw.read(reinterpret_cast<char*>(row.data()),sizeof row));
        for(int w:row) assert(w>=B/4 && w<=18*B);
        assert(is_sorted(row.rbegin(),row.rend()));
    }
    assert(raw.peek()==EOF && raw.eof());
    int count;
    auto idx=prepare(rows,count);
    cout<<"states "<<count<<", terminal lines "<<n*K<<endl;
    vector<Line> prev(count),cur(count);
    for(int depth=1;depth<=last;++depth) {
        #pragma omp parallel for schedule(static,1024)
        for(int i=0;i<n;++i) update(idx,i,rows[i],term,prev,cur);
        if(depth>=start) {
            int r=rates[depth-start];
            auto ans=measure(idx,cur,term,r);
            cout<<"depth "<<depth<<" rate "<<r<<"/10000 slack "<<ans.slack
                <<" row "<<ans.i<<" slope "<<ans.k<<endl;
            // The last depth is only a diagnostic at rate one.
            if(depth<last) assert(ans.slack>=0);
        }
        prev.swap(cur);
    }
}
