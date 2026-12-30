// Build the memory-ten trie with extra words, before direction quotienting.
// The final inequalities use only integers. Run with assertions enabled.
#include "walks.hpp"
#include <fstream>
using i64 = int64_t;
using i128 = __int128_t;
constexpr int cap[6] = {0,1715730,2117852,2299808,2403682,2470880};
constexpr i64 unit = 1000000000000LL;
enum Band {middle, high, low};
Band band[5][32];
int degree[32];

void stars(int test) {
    ifstream in("../feasibility/drift.txt");
    int mask[15], c[5][6][32]={};
    for(int &s:mask) {in>>s; assert(in && s>=0 && s<32);}
    for(int a=0;a<5;++a) for(int d=3;d<=5;++d) {
        int i,j;
        in>>i>>j;
        assert(in && i==a && j==d);
        for(int s:mask) {in>>c[a][d][s]; assert(in);}
    }
    int extra;
    assert(!(in>>extra));
    int h=0,l=0;
    for(int a=0;a<5;++a) for(int y=1;y<32;++y) {
        int d=degree[y]=__builtin_popcount(y);
        bool H=d<=2 || (a==0 && d==4) ||
            (d==3 && !(a==1 && (y&1)) && !(a==3 && (y&8)));
        bool L=(d==4 && a!=0) || (d==5 && (a==3 || a==4 || (test && a==0)));
        assert(!(H && L));
        band[a][y]=H ? high : L ? low : middle;
        // Given the free subset f of the star there are 1 + 2^|f| choices.
        for(int f=y;;f=(f-1)&y) {
            i64 den=1+(1<<__builtin_popcount(f));
            i64 num=den*c[a][d][0];
            for(int z=f;z;z=(z-1)&f)
                num+=i64(c[a][d][z])*(1<<__builtin_popcount(f^z));
            if(H) {assert(num>=0); ++h;}
            if(L) {assert(num < -145000*den); ++l;}
            if(f==0) break;
        }
    }
    cout<<"Conditional stars H="<<h<<" L="<<l<<" PASS"<<endl;
}

struct Label {int last=-1, mask=0; bool full=false;};
vector<Label> labels;
template<class T> using Pair = array<T,2>; // 0 is armed, 1 is waiting

// After observing H, wait for L. After observing L, arm for H.
// In tests 1 and 2 the exceptional edges also return to waiting.
template<class T>
Pair<T> row(int i,const vector<Pair<T>>& w,int test,T t,T den) {
    auto [l,m,full]=labels[i];
    Pair<T> sum[32],best={0,0};
    sum[0]={0,0};
    // Enumerate submasks in ascending order, reusing sums.
    for(int y=(-m)&m; y; y=(y-m)&m) {
        int j=__builtin_ctz(y), k=trie[i][j];
        auto b=w[k];
        if(l==0 && ((test==1 && j==2) ||
                    (test==2 && full && (j==1 || j==2)))) b[0]=b[1];
        auto &z=sum[y],&v=sum[y&(y-1)];
        z[0]=v[0]+b[0];
        z[1]=v[1]+b[1];
        auto r=band[l][y];
        if(test==2 && degree[y]==3 && r!=high) r=low;
        T scale=cap[degree[y]];
        best[0]=max(best[0],scale*(r==high ? t*z[1] : den*z[0]));
        // For the third test the (1,5) row is either low or has a tighter cap.
        if(test==2 && l==1 && y==31)
            best[1]=max(best[1],den*max(scale*z[0],T(2332000)*z[1]));
        else
            best[1]=max(best[1],scale*den*(r==low ? z[0] : z[1]));
    }
    return best;
}
void verify(int test,int penalty,int q) {
    int n=labels.size();
    vector<Pair<double>> x(n,{1,1}),y(n);
    for(int it=0;it<38;++it) {
        double top=0;
        for(int i=1;i<n;++i) {
            y[i]=row<double>(i,x,test,1.,penalty);
            top=max({top,y[i][0],y[i][1]});
        }
        for(int i=1;i<n;++i) for(double &v:y[i]) v=v/top+1.e-9;
        x.swap(y);
    }
    vector<Pair<i128>> w(n);
    for(int i=1;i<n;++i) for(int j=0;j<2;++j) {
        w[i][j]=llround(x[i][j]*unit);
        assert(w[i][j]>0 && w[i][j]<=2*unit);
    }
    i64 count=0;
    for(int i=1;i<n;++i) {
        auto v=row<i128>(i,w,test,1,penalty);
        for(int j=0;j<2;++j) {
            assert(v[j]*1000000<=i128(10000000)*penalty*q*w[i][j]);
        }
        count+=(1<<degree[labels[i].mask])-1;
    }
    assert(count==22455479);
    cout<<"Reset="<<test<<" labels="<<n-1<<" rows="<<count<<" bits=2 t=1/"
        <<penalty<<" Q="<<q<<"/1000000 PASS"<<endl;
}
int main() {

    words(10,true);
    complete_automaton();
    assert(trie.size()==1507393);
    labels.resize(trie.size());
    for(int i=0;i<(int)trie.size();++i) for(int j=0;j<5;++j) {
        int k=trie[i][j];
        if(k<=0) continue;
        labels[i].mask|=1<<j;
        auto &a=labels[k].last;
        assert(a<0 || a==j);
        a=j;
    }
    for(int i=1;i<(int)labels.size();++i) assert(labels[i].last>=0);
    {
        int count=0;
        for(int i=1;i<(int)labels.size();++i) {
            bool full=labels[i].mask==31;
            for(int k:trie[i]) if(k>0 && labels[k].mask!=31) full=false;
            labels[i].full=full;
            count+=full;
        }
        assert(count==30666);
        stars(2);
        verify(2,10000,999340);
    }
    stars(0);
    verify(0,50,995440);
    stars(1);
    verify(1,4000,999916);
}
