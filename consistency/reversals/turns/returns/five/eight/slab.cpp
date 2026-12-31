// Counts on subgraphs of a 4 by 5 by 11 box. See box.md.
#ifdef NDEBUG
#error "Enable assertions"
#endif
#include <array>
#include <cassert>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>
using namespace std;
using U=uint64_t;
using W=__uint128_t;
using Plane=vector<U>;
using Key=array<unsigned,5>;
constexpr unsigned width=20,all=(1<<width)-1;
constexpr unsigned sites=6743;
struct Transfer{
    vector<unsigned> masks;
    vector<pair<unsigned,unsigned>> arcs;
    vector<int> odd;
    array<map<Key,Plane>,6> saved;
    Transfer(){
        vector<unsigned> id(1<<width,sites);
        for(unsigned m=0;m<=all;m++){
            if(m&(m<<4))continue;
            if(m&(m<<1)&0xeeeee)continue;
            id[m]=masks.size();
            if(__builtin_parity(m))odd.push_back(masks.size());
            masks.push_back(m);
        }
        assert(masks.size()==sites);
        for(unsigned j=1;j<=all;j<<=1)for(unsigned m:masks)if(m&j){
            assert(id[m^j]<sites);
            arcs.emplace_back(id[m^j],id[m]);
        }
        W bound=1;
        for(int i=0;i<5;i++)bound*=sites;
        assert(bound<=UINT64_MAX);
        saved[0][{}]=Plane(sites,1);
    }
    // Upward subset sums, Mobius sign, then downward subset sums.
    // Unsigned arithmetic implements inclusion-exclusion modulo 2^64.
    void transform(Plane& v){
        for(auto [a,b]:arcs)v[a]+=v[b];
        for(int a:odd)v[a]=U(0)-v[a];
        for(auto [a,b]:arcs)v[b]+=v[a];
    }
    const Plane& prefix(Key key,int k){
        auto& cache=saved[k];
        auto it=cache.find(key);
        if(it!=cache.end())return it->second;
        assert(k>0);
        Key shorter=key;
        unsigned allowed=shorter[k-1];shorter[k-1]=0;
        Plane p=prefix(shorter,k-1);
        for(unsigned j=0;j<sites;j++)if(masks[j]&~allowed)p[j]=0;
        transform(p);
        // Reserve room for both calls to the final layer by value in count().
        if(cache.size()>=600)cache.clear();
        return cache.emplace(key,move(p)).first->second;
    }
    W count(const unsigned* layers){
        Key a{},b{};
        for(int i=0;i<=10;i++)assert(layers[i]<=all);
        for(int i=0;i<5;i++){a[i]=layers[i];b[i]=layers[10-i];}
        Plane left=prefix(a,5); // The second call may clear a cache.
        const auto& right=prefix(b,5);
        W sum=0;
        for(unsigned i=0;i<sites;i++)if(!(masks[i]&~layers[5])){
            W term=W(left[i])*right[i];
            assert(~W(0)-sum>=term);
            sum+=term;
        }
        return sum;
    }
};
extern "C" void count_box(const unsigned* layers,U* out){
    static Transfer T;
    W z=T.count(layers);
    out[0]=U(z);out[1]=U(z>>64);
}
