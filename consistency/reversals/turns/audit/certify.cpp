// Independent checker of the marked walk estimate at activity one.
#include "table.hpp"
using namespace pressure;
using Wide = int64_t;
constexpr int M=18, K=71, B=100000000, S=694;
constexpr int scale=1000000;
constexpr int q=999300;
constexpr int flags[5]={0,26,24,18,10};
using Prices=array<int32_t,K>;
using Heights=array<Prices,5>;
using Grid=array<Wide,S+1>;
static_assert(sizeof(Heights)==4*K*5);
struct Mesh {Grid p,t;};
int marking(int i,int j,int y) {
    if(!i || !j || __builtin_popcount(unsigned(y))!=4) return 0;
    int mask=0;
    Frame frame=axes(i,j);
    for(int k=0;k<5;++k)if(k!=j && (y & (1<<k)))
        for(int a=0;a<5;++a)
            if(reorient(frame,axis[a])==axis[k])mask|=1<<a;
    for(int f=1;f<5;++f) if(flags[f]==mask)return f;
    abort();
}
bool target(int i,int y) {
    int d=__builtin_popcount(unsigned(y));
    if(i==0 || d>3)return false;
    if(d==3 && i==1 && (y&1))return false;
    if(d==3 && i==3 && (y&8))return false;
    return true;
}
// Each marked child uses any one of its lines, transformed to the slope
// of the requested sum. Optimize over these lines once per child.
Prices discount(const Prices& D) {
    Prices m{};
    for(int k=0;k<K;++k) {
        Wide z=INT64_MAX;
        for(int r=0;r<K;++r){
            int slope=r-M-40*(k-M);
            z=min(z,Wide(16)*D[r]+int64_t(slope)*(slope>0?69314800:3076800));
        }
        auto rounded=z>0 ? (z+639)/640 : z/640;
        assert(rounded>=-2*B && rounded<=2*B);
        m[k]=int32_t(rounded);
    }
    return m;
}
// Compute a maximum over subsets at each common slope.
// Group 5 denotes all rows that cannot charge the incoming flag.
struct Pack { Prices v{}; bool used=false; };
using Groups=array<Pack,6>;
Groups collect(const Node& node, const vector<Heights>& H, const vector<Prices>& reduced) {
    Groups group{};
    int i=node.incoming;
    for(int y=1;y<32;++y)if((node.mask&y)==y) {
        bool mark=target(i,y);
        int labels[5],nf=0;
        const Prices *p[5], *r[5];
        for(int j=0;j<5;++j)if(y&(1<<j)){
            int a=node.dest[j];
            labels[nf]=1<<j;
            p[nf]=&H[a][marking(i,j,y)];
            r[nf]=&reduced[a];
            ++nf;
        }
        for(int f=mark?0:5;f<(mark?5:6);++f) {
            Prices b{};
            int mask=mark?flags[f]:0;
            for(int j=0;j<nf;++j) {
                auto& a=*((mask&labels[j])?r[j]:p[j]);
                for(int k=0;k<K;++k)b[k]+=a[k];
            }
            if(group[f].used){
                for(int k=0;k<K;++k)group[f].v[k]=max(group[f].v[k],b[k]);
            }else group[f]={b,true};
        }
    }
    return group;
}
// Use a single valid affine upper bound on both ends of each cell.
// We choose local minima at midpoints. Validity is independent of optimality.
void dominate(Grid& a,const Pack& group) {
    if(!group.used)return;
    auto& c=group.v;
    int k=K-1;
    for(int j=0;j<S;++j) {
        int h=15625*(2*j+1);
        while(k>0 && c[k-1] <= c[k]+h)--k;
        Wide slope=31250*(k-M);
        Wide left=c[k]+slope*j;
        a[j]=max(a[j],left);
        a[j+1]=max(a[j+1],left+slope);
    }
}
// Independent of any hull of D. Check all 71 parent lines by maximizing
// the required intercept over mesh nodes. The maximizing index increases
// weakly with the slope. Recurse on the two smaller index ranges.
struct Parent {
    const Grid& t;
    const Prices& D;
    Prices* result;
    Grid rhs;
    Wide worst=INT64_MIN;
    void verify(int k0,int k1,int l,int r) {
        int k=(k0+k1)/2;
        int a=k-M, best=l;
        Wide hi=rhs[l]-q*Wide(a)*t[l];
        for(int j=l+1;j<=r;++j) {
            Wide z=rhs[j]-q*Wide(a)*t[j];
            if(z>hi) {hi=z;best=j;}
        }
        if(a<0)hi-=q*Wide(a); // use the upper rather than lower t
        Wide gap=hi-q*Wide(16)*D[k];
        worst=max(worst,gap);
        if(result && gap>0) {
            Wide d=D[k]+(gap+16*q-1)/(16*q);
            assert(d<=2*B);
            (*result)[k]=int32_t(d);
        }
        if(k>k0)verify(k0,k-1,l,best);
        if(k<k1)verify(k+1,k1,best,r);
    }
};
Wide test(const Heights& D,Heights* next,const Groups& group,const Mesh& g) {
    Grid common{};
    dominate(common,group[5]);
    Wide top=INT64_MIN;
    for(int f=0;f<5;++f) {
        Grid a=common;
        dominate(a,group[f]);
        Parent check{g.t,D[f],next?&(*next)[f]:nullptr,{}};
        for(int j=0;j<=S;++j) {
            assert(0<=a[j] && a[j]<=23LL*B);
            auto cap=(g.p[j]*a[j]+B-1)/B+307;
            check.rhs[j]=16*scale*cap;
        }
        check.verify(0,K-1,0,S);
        top=max(top,check.worst);
    }
    return top;
}
void extras(const vector<Node>& walk,const vector<Heights>& H) {
    int near=0,four=0;
    Wide low=INT64_MAX,delta=INT64_MAX;
    int upper=0,second=0;
    for(int u=0;u<N;++u){
        auto& v=walk[u];
        bool core=(v.incoming==3 && (v.mask&29)==29);
        bool broad=v.incoming && __builtin_popcount(unsigned(v.mask))>=4;
        near+=core;four+=broad;
        for(auto& D:H[u]){
            upper=max<int>(upper,D[M]); second=max<int>(second,D[32]);
            for(int k=0;k<K;++k){
                Wide d=16*Wide(D[k]);
                if(core)for(Wide t:{13000000,15000000})low=min(low,d+(k-M)*t);
                if(broad)for(Wide t:{6000000,9600000})
                    delta=min(delta,d+(k-M)*t-16*(t*17/20-2400000));
            }
        }
    }
    cout<<near<<" core rows, lower "<<low<<"/1600000000, global cap "<<upper<<"/100000000\n";
    cout<<four<<" four-child candidates, slack "<<delta<<"/1600000000, line 32 cap "<<second<<"/100000000\n";
    assert(near==22430 && four==166913 && low>=160000000 && delta>=0 && upper<=65000000 && second<=40000000);
}
#ifndef TURNS_VERIFY_LIBRARY
int main(int argc,char** argv) {
    assert(argc==4 || argc==5);
    auto g=read_table(argv[1]);
    Mesh grid;
    ifstream mesh(argv[2]);
    for(int j=0;j<=S;++j){
        assert(mesh>>grid.p[j]>>grid.t[j]);
        assert(grid.p[j]>0 && grid.p[j]<=B && grid.t[j]>0 && grid.t[j]<B);
        assert(j==0 || grid.t[j-1]>grid.t[j]);
    }
    string rem;
    assert(!(mesh>>rem) && mesh.eof());
    ifstream table(argv[3],ios::binary);
    vector<Heights> H(N);
    auto bytes=streamsize(sizeof(Heights))*N;
    assert(table.read(reinterpret_cast<char*>(H.data()),bytes));
    assert(table.peek()==EOF && table.eof());
    table.close();
    int subsets=0;
    for(auto& e:g)subsets+=(1<<__builtin_popcount(unsigned(e.mask)))-1;
    assert(subsets==6077036);
    for(auto& h:H)for(auto& d:h) {
        assert(d[M]>0);
        for(auto z:d) assert(z>=-2*B && z<=2*B);
    }
    vector<Prices> reduced(N);
    vector<Heights> newer(N);
    vector<char> touch(N,1);
    bool proof=false;
    for(int it=0;it<80;++it){
        Wide loss=INT64_MIN;
        int failures=0,tested=0;
        vector<char> change(N);
        #pragma omp parallel for
        for(int i=0;i<N;++i)if(touch[i] || proof)reduced[i]=discount(H[i][0]);
        #pragma omp parallel for reduction(max:loss) reduction(+:failures,tested)
        for(int i=0;i<N;++i){
            if(!proof && it) {
                bool active=false;
                for(auto j:g[i].dest)if(j>=0 && touch[j])active=true;
                if(!active)continue;
            }
            if(!proof)newer[i]=H[i];
            auto group=collect(g[i],H,reduced);
            auto gap=test(H[i],proof?nullptr:&newer[i],group,grid);
            ++tested;
            loss=max(loss,gap);
            if(gap>0) {change[i]=1;++failures;}
        }
        cerr<<it<<" visited "<<tested<<" failures "<<failures<<" max gap "<<loss<<"\n";
        if(proof){
            assert(!failures && tested==N && loss<=0);
            extras(g,H);
            if(argc==5) {
                ofstream out(argv[4],ios::binary);
                out.write(reinterpret_cast<const char*>(H.data()),bytes);
                out.close();assert(out);
            }
            cout<<subsets<<" subsets, "<<Wide(N)*5*S<<" cells, gap "<<loss
                <<", Q="<<q<<"/"<<scale<<" PASS\n";
            return 0;
        }
        for(int i=0;i<N;++i)if(change[i])H[i]=newer[i];
        touch.swap(change);
        proof=!failures;
    }
    abort();
}
#endif
