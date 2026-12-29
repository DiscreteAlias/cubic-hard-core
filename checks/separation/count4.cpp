// Exact weighted-independent-set counts in a single sweep of all 231 sites.
// Every state is a mask of future sites forbidden by the chosen prefix.
// The postpass also counts all occupied-site marginals on B3.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <map>
#include <vector>
#include <string>
#include <gmpxx.h>
#include <sys/resource.h>
using namespace std;

using Vertex = array<int,3>;
int length(Vertex a) {return abs(a[0])+abs(a[1])+abs(a[2]);}
int diagonal(Vertex a) {return a[0]-a[1]+a[2];}
int kind(Vertex a) {
    if(length(a)<5) return 5;
    // Terminal orbit read from the partition of 5 into three parts.
    int m=max({abs(a[0]),abs(a[1]),abs(a[2])});
    if(m==5) return 0;
    if(m==4) return 1;
    if(m==3) return a[0]*a[1]*a[2]==0 ? 2:3;
    assert(m==2);return 4;
}
using word=mp_limb_t;
static_assert(GMP_NUMB_BITS==64);
struct Integer {
    word z[8];
    void increase(const Integer& u,word w,int digits) {
        if(!w) return;
        word over=w==1 ? mpn_add_n(z,z,u.z,digits) : mpn_addmul_1(z,u.z,digits,w);
        assert(!over);
    }
    void times_add(const Integer& a,const Integer& b,int d) {
        int da=d,db=d;
        while(da && a.z[da-1]==0) da--;
        if(!da) return;
        while(db && b.z[db-1]==0) db--;
        if(!db) return;
        word p[16]={};
        if(da>=db) mpn_mul(p,a.z,da,b.z,db);
        else mpn_mul(p,b.z,db,a.z,da);
        for(int j=d;j<da+db;j++) assert(!p[j]);
        word over=mpn_add_n(z,z,p,d); assert(!over);
    }
    mpz_class value() const {
        mpz_class y;mpz_import(y.get_mpz_t(),8,-1,sizeof(word),0,0,z);return y;
    }
};
struct Layer {
    Vertex x;
    vector<array<int,2>> edge;
    size_t next;
    vector<Integer> prefix;
};
vector<Layer> graph;
vector<Vertex> sites;
void compile() {
    for(int a=-5;a<=5;a++)for(int b=-5;b<=5;b++)for(int c=-5;c<=5;c++){
        Vertex x={a,b,c}; if(length(x)<=5) sites.push_back(x);
    }
    assert(sites.size()==231);
    sort(sites.begin(),sites.end(),[](Vertex a,Vertex b){
        return pair{diagonal(a),a}<pair{diagonal(b),b};
    });
    size_t arcs=0,total=0,peak=0,remember=0;
    // Lookup for each layer. A nonnegative index identifies the entire 64-bit mask.
    vector<uint64_t> prev{0},next;
    for(size_t i=0;i<sites.size();i++){
        Vertex a=sites[i];uint64_t bans=0;
        for(size_t j=i+1;j<sites.size();j++){
            Vertex b=sites[j];
            if(length({a[0]-b[0],a[1]-b[1],a[2]-b[2]})==1){
                assert(j-i<=64); bans|=uint64_t{1}<<(j-i-1);arcs++;
            }
        }
        size_t size=8;while(size<4*prev.size())size*=2;
        vector<int> loc(size,-1);
        auto get=[&](uint64_t m){
            size_t k=(m*0x9e3779b97f4a7c15ULL >> 19)&(size-1);
            while(loc[k]>=0 && next[loc[k]]!=m)k=(k+1)&(size-1);
            if(loc[k]<0){loc[k]=next.size();next.push_back(m);}
            return loc[k];
        };
        Layer g{a,{},0,{}};
        g.edge.reserve(prev.size()); next.clear();
        for(uint64_t m:prev){
            int clear=get(m>>1);
            int take=m&1 ? -1 : get((m>>1)|bans);
            g.edge.push_back({clear,take});
        }
        total+=prev.size();peak=max(peak,prev.size());
        if(length(a)<=3){
            g.prefix.resize(prev.size());
            remember+=prev.size();
        }
        g.next=next.size();
        graph.push_back(move(g));prev.swap(next);
    }
    assert(arcs==510 && prev.size()==1 && prev[0]==0);
    cerr<<"vertices "<<graph.size()<<" edges "<<arcs<<" states "<<total
        <<" peak "<<peak<<" remembered "<<remember<<"\n";
}
using Profile=array<array<word,2>,6>;
using Pin=map<Vertex,int>;
void solve(Profile field, const Pin& pin, bool with_marginals) {
    vector<array<word,2>> coeff;
    mpz_class limit=1;
    for(auto a:sites){
        auto w=field[kind(a)];
        if(pin.count(a))w[1-pin.at(a)]=0;
        coeff.push_back(w);
        limit*=w[0]+w[1];
    }
    int digits=(mpz_sizeinbase(limit.get_mpz_t(),2)+63)/64;
    assert(1<=digits && digits<=8);
    vector<Integer> current(1),next;
    current.front().z[0]=1;
    for(size_t i=0;i<graph.size();i++){
        Layer& g=graph[i]; next.assign(g.next,Integer{});
        assert(current.size()==g.edge.size());
        if(length(g.x)<=3 && (with_marginals || length(g.x)==0)) g.prefix=current;
        auto [vac,occ]=coeff[i];
        for(size_t j=0;j<current.size();j++){
            auto [a,b]=g.edge[j];
            next[a].increase(current[j],vac,digits);
            if(b>=0)next[b].increase(current[j],occ,digits);
        }
        current.swap(next);
    }
    assert(current.size()==1);
    auto grand=current.front().value();
    assert(grand>0 && grand<=limit);
    map<Vertex,mpz_class> ones;
    if(pin.size()!=63){
        current.front()=Integer{};current.front().z[0]=1;
        for(int i=(int)graph.size()-1;i>=0;--i) {
            Layer& g=graph[i]; auto [vac,occ]=coeff[i];
            next.assign(g.edge.size(),Integer{});
            assert(current.size()==g.next);
            bool keep=length(g.x)<=3 && (with_marginals || length(g.x)==0);
            Integer in{};
            for(size_t j=0;j<next.size();j++){
                auto [a,b]=g.edge[j];
                next[j].increase(current[a],vac,digits);
                if(b>=0 && occ){
                    next[j].increase(current[b],occ,digits);
                    if(keep){assert(occ==1);in.times_add(g.prefix[j],current[b],digits);}
                }
            }
            current.swap(next);
            if(keep){
                ones[g.x]=in.value(); assert(ones[g.x]<=grand);
                if(pin.count(g.x))assert(ones[g.x]==pin.at(g.x)*grand);
                if(!with_marginals)break;
            }
        }
        if(with_marginals)assert(ones.size()==63 && current.size()==1 && current.front().value()==grand);
        else assert(ones.size()==1);
    }
    cout<<" "<<grand;
    for(auto& [a,b]:ones)cout<<" "<<b;
    cout<<endl;
}
int main(){
    compile();
    map<int,Profile> profiles;
    for(int i=0;i<51;i++){
        Profile t{};
        for(int j=0;j<5;j++){
            word a,b;cin>>a>>b;
            assert(cin && a<=b && b>0 && b<128);
            t[j]={b,a};
        }
        t[5]={1,1};profiles[i]=t;
    }
    string tag;int spin,mode,n,f;
    int rows=0;
    while(cin>>tag>>spin>>mode>>n>>f){
        Pin pin;
        for(int u=0;u<n;u++){
            int a,b,c,x;cin>>a>>b>>c>>x;Vertex v={a,b,c};
            assert(cin && !pin.count(v) && length(v)<=4 && 0<=x && x<=1);
            pin[v]=x;
        }
        for(int l=0;l<f;l++){
            int i;cin>>i;assert(cin && profiles.count(i));
            cout<<i<<" "<<tag<<" "<<spin;
            solve(profiles.at(i),pin,mode==1);
            rows++;
        }
        rusage r{};getrusage(RUSAGE_SELF,&r);
        cerr<<"completed "<<tag<<" "<<spin<<" rows "<<rows<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<" peak_kib "<<r.ru_maxrss<<endl;
    }
    assert(cin.eof() && rows>0);
}
