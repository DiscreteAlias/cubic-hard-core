// Effects of fourth-shell deletions in the unit-activity five-ball.
// Compile with g++ -std=c++17 -O3 local.cpp -lgmpxx -lgmp.
#ifdef NDEBUG
#error This verifier requires assertions.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <tuple>
#include <vector>
#include <gmpxx.h>
using namespace std;
using Site = array<int,3>;
using Mask = uint64_t;
using Wide = __uint128_t;

int dist(Site x, Site y={}) {
    return abs(x[0]-y[0])+abs(x[1]-y[1])+abs(x[2]-y[2]);
}
bool tip(Site x) {
    return dist(x)==4 && max({abs(x[0]),abs(x[1]),abs(x[2])})==4;
}
vector<Site> ball() {
    vector<Site> sites;
    for (int i=-5;i<=5;i++) for (int j=-5;j<=5;j++) for (int k=-5;k<=5;k++)
        if (dist({i,j,k})<=5) sites.push_back({i,j,k});
    assert(sites.size()==231);
    return sites;
}

// Each entry counts a set of partial assignments on at most 231 sites.
struct Count {
    Wide lo=0,hi=0;
    void add(const Count& w,int s) {
        assert(s>=0 && s<64);
        Wide old=lo;
        lo+=w.lo<<s;
        hi+=(w.hi<<s)+(s?w.lo>>(128-s):0)+(lo<old);
        assert((hi>>104)==0);
    }
    mpz_class exact() const {
        Wide limbs[2]={lo,hi};
        mpz_class z;
        mpz_import(z.get_mpz_t(),2,-1,sizeof(Wide),0,0,limbs);
        return z;
    }
};

// Keep a small set of local spins to the end of the elimination.
vector<mpz_class> count_table(const vector<Site>& local,bool upper) {
    vector<Site> even,odd;
    for (Site x:ball()) {
        if (dist(x)%2) odd.push_back(x);
        else if (dist(x)!=4) even.push_back(x);
        else if (find(local.begin(),local.end(),x)==local.end() &&
                 (upper || (tip(local[0]) && !tip(x)))) even.push_back(x);
    }
    auto rank=[](Site x){return make_tuple(x[0]+x[1]+x[2],x[0],-x[1]);};
    sort(even.begin(),even.end(),[&](Site a,Site b){return rank(a)<rank(b);});
    unsigned split=even.size();
    even.insert(even.end(),local.begin(),local.end());
    vector<vector<int>> adj(even.size());
    vector<int> last(odd.size(),-1),pos(odd.size(),-1);
    for (unsigned i=0;i<even.size();i++) for (unsigned j=0;j<odd.size();j++)
        if (dist(even[i],odd[j])==1) {
            adj[i].push_back(j);
            last[j]=i;
        }
    // Each live bit records if an odd site is blocked by an occupied
    // even neighbor. An isolated odd site contributes a common factor.
    Mask live=0;
    auto masks=[&](unsigned i) {
        Mask nbr=0,done=0;
        for (int j:adj[i]) {
            if (pos[j]<0) {
                assert(~live);
                pos[j]=__builtin_ctzll(~live);
                live|=Mask(1)<<pos[j];
            }
            Mask b=Mask(1)<<pos[j];
            nbr|=b;
            if (last[j]==int(i)) done|=b;
        }
        return make_pair(nbr,done);
    };
    vector<Mask> keys{0},next;
    vector<Count> weights{{1,0}},acc;
    vector<int> index;
    for (unsigned i=0;i<split;i++) {
        auto [nbr,done]=masks(i);
        size_t size=4;
        while (size<keys.size()*4) size*=2;
        index.assign(size,-1);
        next.clear();
        acc.clear();
        auto put=[&](Mask w,const Count& z) {
            Mask k=w&~done;
            size_t h=(k*11400714819323198485ULL)>>(64-__builtin_ctzll(size));
            while (index[h]>=0 && next[index[h]]!=k) h=(h+1)&(size-1);
            if (index[h]<0) {
                assert(next.size()<size_t(INT32_MAX));
                index[h]=next.size();
                next.push_back(k);
                acc.emplace_back();
            }
            // Two choices per unblocked odd site at its last encounter.
            acc[index[h]].add(z,__builtin_popcountll(done&~w));
        };
        for (size_t j=0;j<keys.size();j++) {
            if (!upper || dist(even[i])) put(keys[j],weights[j]);
            put(keys[j]|nbr,weights[j]);
        }
        live&=~done;
        keys.swap(next);
        weights.swap(acc);
    }
    vector<Mask> blocked{0};
    for (unsigned i=split;i<even.size();i++) {
        Mask w=masks(i).first;
        for (int j=0,n=blocked.size();j<n;j++) blocked.push_back(blocked[j]|w);
    }
    vector<mpz_class> out;
    for (Mask w:blocked) {
        Count z;
        for (size_t j=0;j<keys.size();j++)
            z.add(weights[j],__builtin_popcountll(live&~(keys[j]|w)));
        out.push_back(z.exact());
    }
    // Sum over every subset of present peers, preserving the test spin.
    for (unsigned b=2;b<out.size();b*=2)
        for (unsigned i=0;i<out.size();i++) if (i&b) out[i]+=out[i^b];
    return out;
}

int main() {
    const vector<Site> reps{{4,0,0},{3,1,0},{2,2,0},{2,1,1}};
    const int caps[]={74,405,598,1009};
    const int peers[]={0,7,6,8};
    const mpz_class N("25838122265672122154463086309841924194588480");
    const mpz_class Z("538299430260151344327134383639215551021991226");
    assert(N*10000<Z*481);
    for (unsigned h=0;h<reps.size();h++) {
        Site x=reps[h];
        vector<Site> local{x};
        if (!tip(x)) for (Site y:ball())
            if (dist(y)==4 && dist(y,x)==2) local.push_back(y);
        assert(local.size()==size_t(1+peers[h]));
        auto lo=count_table(local,false), hi=count_table(local,true);
        assert(lo.size()==hi.size() && hi.size()==(1u<<local.size()));
        assert(hi[hi.size()-1]+hi[hi.size()-2]==N);
        mpq_class worst=0;
        for (unsigned i=0;i<lo.size();i+=2) {
            assert(lo[i]>0 && hi[i]>0);
            mpq_class a(lo[i+1],lo[i]), b(hi[i+1],hi[i]);
            a.canonicalize();
            b.canonicalize();
            assert(a<=b);
            mpq_class cost=(b-a)/(1+b);
            if (cost>worst) worst=cost;
        }
        assert(48100*worst<caps[h]);
        cout<<x[0]<<x[1]<<x[2]<<" profiles "<<lo.size()/2
            <<" loss below "<<caps[h]<<"/1000000"<<endl;
    }
    cout<<"PASS five-ball deletion costs"<<endl;
}
