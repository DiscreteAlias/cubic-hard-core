// Full reconstruction and exact tests on uncompressed labelled masks.
// Build via replay.sh, which supplies the signed walk functions.
#include <walk_prefix.hpp>
#include <gmp.h>
#include <iomanip>
#include <limits>
#include <unordered_map>
#include <omp.h>


struct Ref { double r,v; };
struct State { uint64_t mask; int raw,link; };
using Place=std::array<int,3>;
struct Projection {
    uint64_t neighbor;
    uint64_t table[8][256];
    uint64_t apply(uint64_t x)const{
        uint64_t y=0;
        for(auto& t:table){y|=t[x%256];x/=256;}
        return y;
    }
};
using Maps=std::array<std::array<Projection,5>,5>;


void proof(const vector<Row>&,vector<uint64_t>&,const Maps&);
void verify(vector<Row>&,vector<int>&,vector<State>&,vector<Row>&,const Place*);
void construct(vector<Row>&,vector<int>&,vector<Ref>&,double);


int main(){
    std::ios::sync_with_stdio(false);
    words(12,true);
    complete_automaton();
    int n=trie.size();
    assert(n==20376419);
    vector<int> previous(n,-1);
    for(auto& row:trie)for(int a=0;a<5;a++)if(row[a]!=-1){
        int j=row[a];
        assert(0<j&&j<n);
        assert(previous[j]==-1||previous[j]==a);
        previous[j]=a;
    }
    for(int i=1;i<n;i++)assert(0<=previous[i]&&previous[i]<5);
    assert(previous[1]==0);
    cout<<"Walk labels "<<n<<", incoming symbols checked"<<endl;
    vector<Ref> x(n,{0.3,1.0}),y(n);
    double rho=0;
    for(int iter=0;iter<62;iter++){
        rho=0;
        #pragma omp parallel for reduction(max:rho)
        for(int i=0;i<n;i++){
            double den=1,sum=0;
            for(int j:trie[i])if(j>0){
                den*=1+x[j].r;
                sum+=x[j].v;
            }
            y[i]={.44*x[i].r+.56/den,sum/(1+den)};
            rho=max(rho,y[i].v);
        }
        #pragma omp parallel for
        for(int i=0;i<n;i++)y[i].v/=rho;
        x.swap(y);
        if((iter+1)%10==0)cerr<<"Reference iteration "<<(iter+1)<<endl;
    }
    vector<Ref>().swap(y);
    cout<<setprecision(15)<<"Raw iteration 62, rho "<<rho<<" seed "<<x[1].r<<' '<<x[1].v<<endl;
    construct(trie,previous,x,rho);
    return 0;
}

namespace {
using Bits=uint64_t;
constexpr Bits bit(int i){return Bits(1)<<i;}
int norm3(Place x){return abs(x[0])+abs(x[1])+abs(x[2]);}
// Convert child coordinates to the parent's frame, including the translation.
Place outward(int p,int a,Place h={}) {
    int t=h[0]+1;
    if(!a)return {t,h[1],h[2]};
    if(!(a&1))t=-t;
    int z=((32262998>>(5*p+a))&1)?-h[2]:h[2];
    if(a<3)return {h[1],t,z};
    return {h[1],z,t};
}
constexpr int order[5][5]={{0,4,2,3,1},{0,2,4,3,1},{2,0,4,3,1},{0,3,2,4,1},{0,3,4,2,1}};
struct Route {int a,b,c;};
struct List { Route path[6]; int n; };
struct Motion {
    Bits transfer[8][256];
    Bits apply(Bits x)const{
        Bits r=0;
        for(auto& t:transfer){r|=t[x&255];x>>=8;}
        return r;
    }
};
struct Geometry {
    Place point[63];
    List routes[5][25]{};
    Motion move[5][5]{};
    Bits first[5],root,origin,back;
    int index(Place x)const{
        return find(point,point+63,x)-point;
    }
    Geometry(){
        int n=0;
        for(int fresh=0;fresh<2;fresh++){
            for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++){
                if(norm3({x,y,z})<=3&&(norm3({x+1,y,z})>3)==fresh)point[n++]={x,y,z};
            }
            assert(n==(fresh?63:38));
        }
        origin=bit(index({0,0,0}));
        back=bit(index({-1,0,0}));
        root=(bit(38)-1)^back^bit(index({-2,0,0}));
        for(int a=0;a<5;a++)first[a]=bit(index(outward(0,a)));
        for(int p=0;p<5;p++){
            Bits skip=origin|back;
            for(int a:order[p]){
                for(int i=0;i<38;i++){
                    int k=index(outward(p,a,point[i]));
                    assert(k<63);
                    if(skip&bit(k))continue;
                    for(int j=0;j<256;j++)if((j>>(k%8))&1)
                        move[p][a].transfer[k/8][j]|=bit(i);
                }
                skip|=first[a];
            }
            for(int a=0;a<5;a++)for(int b=0;b<5;b++)for(int c=0;c<5;c++){
                int k=index(outward(p,a,outward(a,b,outward(b,c))));
                assert(k<63);
                if(k<38)continue;
                auto& r=routes[p][k-38];
                assert(r.n<6);
                r.path[r.n++]={a,b,c};
            }
        }
    }
};
// Propagate the change in response directly.
double change(Ref x,double q,double child,double rho) {
    return ((q-1)*x.v+q*x.r*child/rho)/(1+q*x.r);
}
int test(int i,const List& routes,const Row* graph,const Ref* x,double rho,double& closest) {
    double q=1,delta=0;
    bool has=false;
    for(int k=0;k<routes.n;){
        int a=routes.path[k].a;
        int j=graph[i][a];
        double ratio=1,response=0;
        do {
            auto [a0,b,c]=routes.path[k++];
            if(j<0)continue;
            int v=graph[j][b];
            if(v<0)continue;
            int w=graph[v][c];
            if(w<0)return 0;
            has=true;
            double factor=1+x[w].r;
            ratio*=(1+x[v].r)/(1+x[v].r*factor);
            response+=change(x[v],factor,-x[w].v,rho);
        }while(k<routes.n&&routes.path[k].a==a);
        if(j>=0){
            q*=(1+x[j].r)/(1+x[j].r*ratio);
            delta+=change(x[j],ratio,response,rho);
        }
    }
    if(!has)return 0;
    double score=change(x[i],q,delta,rho)-1.540*log1p((q-1)*x[i].r/(1+x[i].r));
    assert(isfinite(score));
    closest=min(closest,abs(score));
    return score>0?-1:1;
}
}
void construct(vector<Row>& graph,vector<int>& previous,vector<Ref>& x,double rho){
    const int n=graph.size();
    Geometry g;
    vector<Bits> new_sites(n);
    long long available=0,omitted=0;
    double closest=1;
    #pragma omp parallel for reduction(+:available,omitted) reduction(min:closest)
    for(int i=1;i<n;i++){
        Bits m=0;
        for(int r=0;r<25;r++){
            int decision=test(i,g.routes[previous[i]][r],graph.data(),x.data(),rho,closest);
            if(decision==1)m|=bit(38+r);
            available+=(decision!=0);
            omitted+=(decision<0);
        }
        new_sites[i]=m;
    }
    vector<Ref>().swap(x);
    assert(available==392562542&&omitted==4363196);
    cout<<"Policy A, eligible "<<available<<", omitted "<<omitted<<", least absolute score "<<closest<<endl;
    vector<State> states;
    vector<Row> edges;
    const int capacity=60000000;
    states.reserve(capacity);
    edges.reserve(capacity);
    // Index a 63-bit key using multiplicative hashing. Test the raw label
    // and the complete mask for equality on every candidate match.
    static_assert(sizeof(uint64_t)==8);
    assert(n<(1<<25));
    vector<int> heads(1<<26,-1);
    auto add=[&](int u,Bits inherited){
        assert(u>0&&u<n&&inherited<bit(38));
        Bits mask=inherited|new_sites[u];
        Bits key=(Bits(u)<<38)|inherited;
        int h=(key*0x9e3779b97f4a7c15ULL)>>38;
        for(int k=heads[h];k>=0;k=states[k].link)
            if(states[k].raw==u&&states[k].mask==mask)return k;
        int j=states.size();
        assert(j<capacity);
        states.push_back({mask,u,heads[h]});
        heads[h]=j;
        return j;
    };
    int seed=add(1,g.root);
    assert(seed==0);
    long long count=0;
    for(int i=0;i<int(states.size());i++){
        auto [m,u,link]=states[i];
        assert((m&g.origin)&&!(m&g.back));
        Row row;
        for(int a=0;a<5;a++){
            row[a]=-1;
            if(!(m&g.first[a]))continue;
            row[a]=add(graph[u][a],g.move[previous[u]][a].apply(m));
            ++count;
        }
        edges.push_back(row);
        if(i%5000000==0)cerr<<"Expanded "<<i<<" of "<<states.size()<<endl;
    }
    cout<<"Complete labelled masks "<<states.size()<<", directed edges "<<count<<endl;
    vector<int>().swap(heads);
    vector<Bits>().swap(new_sites);
    verify(graph,previous,states,edges,g.point);
}

namespace {
using Word=uint64_t;
// Project each parent site into the child's frame by dot products, with axes
// and deletion orders obtained directly from the walk generator.
struct View {
    Word source[38],target[38];
    Word neighbor,deleted;
    void init(int p,int a,const Place* points){
        auto at=[&](Place z){
            int k=find(points,points+63,z)-points;
            assert(k<63);
            return Word(1)<<k;
        };
        int d=direction(a);
        Place x=step(standard,d);
        neighbor=at(x);
        deleted=at({})|at(step(standard,1));
        for(int k=0;orders[p][k]-'0'!=d;k++){
            assert(k<4);
            deleted|=at(step(standard,orders[p][k]-'0'));
        }
        Frame f=turn(standard,p,a);
        int n=0;
        Word all=0;
        for(int i=0;i<63;i++){
            Place t=plus_pt(points[i],flip(x,true));
            if(abs(t[0])+abs(t[1])+abs(t[2])>3)continue;
            Place h{};
            for(int k=0;k<3;k++)for(int b=0;b<3;b++)h[k]+=f[k][b]*t[b];
            assert(n<38);
            source[n]=Word(1)<<i;
            target[n]=at(h);
            all|=target[n];
            ++n;
        }
        assert(n==38&&all==(Word(1)<<38)-1);
    }
};
}
void verify(vector<Row>& graph,vector<int>& previous,vector<State>& states,
                       vector<Row>& edges,const Place* points) {
    View view[5][5]{};
    for(int p=0;p<5;p++)for(int a=0;a<5;a++)view[p][a].init(p,a,points);
    auto site=[&](Place y){
        int i=find(points,points+63,y)-points;
        assert(i<63);
        return Word(1)<<i;
    };
    Word center=site({}),rear=site({-1,0,0});
    assert(states[0].raw==1&&previous[1]==0);
    assert((states[0].mask&((Word(1)<<38)-1))==((Word(1)<<38)-1-rear-site({-2,0,0})));
    assert(edges.size()==states.size());
    long long count=0;
    #pragma omp parallel for reduction(+:count)
    for(int i=0;i<int(states.size());i++) {
        const auto& v=states[i];
        assert((v.mask&center)&&!(v.mask&rear)&&!(v.mask>>63));
        int p=previous[v.raw];
        for(int a=0;a<5;a++){
            auto& r=view[p][a];
            int j=edges[i][a];
            assert((j>=0)==bool(v.mask&r.neighbor));
            if(j<0){assert(j==-1);continue;}
            assert(size_t(j)<states.size());
            const auto& child=states[j];
            assert(child.raw==graph[v.raw][a]&&previous[child.raw]==a);
            Word after=v.mask&~r.deleted;
            unsigned errors=0;
            for(int k=0;k<38;k++)errors+=bool(after&r.source[k])!=bool(child.mask&r.target[k]);
            assert(errors==0);
            count++;
        }
    }
    cout<<"Walk edges checked "<<count<<", overlap equalities "<<38*count<<endl;
    assert(edges.size()==58227567&&count==209920789);
    // Stopping means keeping only the inherited sites at this node and
    // at each descendant. Encode the previous symbol above these 38 bits.
    Maps continuation{};
    for(int p=0;p<5;p++)for(int a=0;a<5;a++){
        auto& m=continuation[p][a];
        auto& r=view[p][a];
        m.neighbor=r.neighbor;
        for(int k=0;k<38;k++){
            if(r.source[k]&r.deleted)continue;
            int b=__builtin_ctzll(r.source[k]);
            for(int h=0;h<256;h++)if((h>>(b%8))&1)
                m.table[b/8][h]|=r.target[k];
        }
    }
    vector<Word> stopped(states.size());
    for(size_t i=0;i<states.size();i++){
        stopped[i]=(states[i].mask&((Word(1)<<38)-1))|(Word(previous[states[i].raw])<<38);
    }
    vector<State>().swap(states); vector<Row>().swap(graph); vector<int>().swap(previous);
    proof(edges,stopped,continuation);
}

namespace {
struct Guess {double center,width;};
struct Bounds {unsigned long lo,hi;};
constexpr unsigned long S=100000000000000UL;
static_assert(numeric_limits<unsigned long>::digits>=64);
constexpr double pad=2e-10;

// Generate a comparison pair. This is the only floating-point step after
// building the graph. Widths here denote half the difference.
vector<Bounds> propose(const vector<Row>& edges,double radius){
    const int n=edges.size();
    vector<Guess> x(n,{.24,radius+pad}),y(n);
    double alpha=1;
    for(int it=0;it<110;it++){
        double worst=1;
        #pragma omp parallel for reduction(min:worst)
        for(int i=0;i<n;i++){
            double a=1,b=1;
            for(int j:edges[i])if(j>=0){
                double vacancy=1-x[j].center,w=alpha*x[j].width-pad;
                a*=vacancy-w;
                b*=vacancy+w;
            }
            a/=1+a; b/=1+b;
            double t=x[i].center,r=alpha*x[i].width-pad;
            worst=min({worst,(t-r)-a,b-(t+r)});
            y[i]={.46*t+.27*(a+b),.5*(b-a)};
        }
        if(it%10==0)cerr<<"Iteration "<<it<<", least proposed slack "<<worst
                         <<", width ratio "<<y[0].width/radius<<endl;
        if(worst>1e-11){
            cout<<"Comparison proposal at step "<<it<<", requested half-gap "<<radius<<endl;
            vector<Guess>().swap(y);
            vector<Bounds> ret(n);
            #pragma omp parallel for
            for(int i=0;i<n;i++){
                double t=x[i].center,r=alpha*x[i].width-pad;
                assert(t-r>=0&&t-r<=1&&t+r>=0&&t+r<=1);
                ret[i]={static_cast<unsigned long>(llround(S*(t-r))),
                        static_cast<unsigned long>(llround(S*(t+r)))};
            }
            return ret;
        }
        assert(y[0].width>0);
        alpha=(radius+pad)/y[0].width;
        x.swap(y);
    }
    return {};
}

// Evaluate each cross product exactly over the integers. For each degree
// d, the two differences have the common denominator S^(d+1).
void exact(const vector<Row>& edges,const vector<Bounds>& b) {
    assert(b.size()==edges.size());
    for(auto v:b)assert(v.lo<=S&&v.hi<=S/2);
    mpz_t powers[6];
    for(int k=0;k<=5;k++){
        mpz_init(powers[k]);
        mpz_ui_pow_ui(powers[k],S,k);
    }
    unsigned long least=S,ordered=0,checked=0;
    #pragma omp parallel reduction(min:least) reduction(+:ordered,checked)
    {
        mpz_t low,high,tmp;
        mpz_inits(low,high,tmp,nullptr);
        #pragma omp for
        for(int i=0;i<int(edges.size());i++){
            auto [l,u]=b[i];
            ordered+=u>l;
            mpz_set_ui(low,S-l);
            mpz_set_ui(high,S-u);
            int d=0;
            for(int j:edges[i])if(j>=0){
                assert(size_t(j)<b.size());
                mpz_mul_ui(low,low,S-b[j].hi);
                mpz_mul_ui(high,high,S-b[j].lo);
                ++d;
            }
            // low = l*S^d - (S-l)*prod(S-u_child)
            mpz_mul_ui(tmp,powers[d],l);
            mpz_sub(low,tmp,low);
            // high = (S-u)*prod(S-l_child) - u*S^d
            mpz_submul_ui(high,powers[d],u);
            assert(mpz_sgn(low)>0&&mpz_sgn(high)>0);
            // Only a summary statistic is rounded, after acceptance.
            mpz_fdiv_q(tmp,mpz_cmp(low,high)<0?low:high,powers[d]);
            assert(mpz_fits_ulong_p(tmp));
            least=min(least,mpz_get_ui(tmp));
            ++checked;
        }
        mpz_clears(low,high,tmp,nullptr);
    }
    for(auto& p:powers)mpz_clear(p);
    assert(checked==edges.size());
    cout<<"Exact comparison pairs "<<checked<<", with L < U "<<ordered
        <<", least scaled slack rounded down "<<least<<endl;
    auto [l,u]=b[0];
    assert(u>l&&u-l>=6600020000000UL&&500*(u-l)>33*S&&least>=24867);
    cout<<"Root L="<<l<<"/"<<S<<" U="<<u<<"/"<<S<<" gap="<<(u-l)<<"/"<<S<<endl;
    cout<<"Verified gap > 0.066 for vacant versus free cuts at every depth"<<endl;
}
// One product and one exact rational division per bound. Each factor is
// the complement of an integer probability supplied on the same grid.
struct Evaluate {
    mpz_t a,b,r;
    Evaluate(){mpz_inits(a,b,r,nullptr);}
    ~Evaluate(){mpz_clears(a,b,r,nullptr);}
    unsigned long value(int n,const unsigned long* child,bool ceil) {
        mpz_set_ui(a,1);
        for(int k=0;k<n;k++){
            assert(child[k]<=S);
            mpz_mul_ui(a,a,S-child[k]);
        }
        mpz_ui_pow_ui(b,S,n);
        mpz_add(b,b,a);
        mpz_mul_ui(a,a,S);
        if(ceil)mpz_cdiv_q(r,a,b);
        else mpz_fdiv_q(r,a,b);
        assert(mpz_fits_ulong_p(r));
        return mpz_get_ui(r);
    }
};
struct Ending {unsigned long lower,upper; int depth;};
struct Stop {
    const Maps& maps;
    unordered_map<uint64_t,Ending> memo;
    Evaluate eval;
    Stop(const Maps& m):maps(m){memo.reserve(5000000);}
    Ending evaluate(uint64_t key){
        auto h=memo.find(key);
        if(h!=memo.end())return h->second;
        int p=key>>38;
        uint64_t x=key&((uint64_t(1)<<38)-1);
        assert(x&&p>=0&&p<5);
        unsigned long l[5],u[5];
        int count=0,depth=0;
        for(int a=0;a<5;a++){
            auto& map=maps[p][a];
            if(!(x&map.neighbor))continue;
            auto y=map.apply(x);
            assert(y&&y<(uint64_t(1)<<38)&&__builtin_popcountll(y)<__builtin_popcountll(x));
            auto c=evaluate(y|(uint64_t(a)<<38));
            l[count]=c.lower; u[count]=c.upper; count++;
            depth=max(depth,1+c.depth);
        }
        Ending z{eval.value(count,u,false),eval.value(count,l,true),depth};
        assert(z.lower<=z.upper&&z.upper<=S/2);
        memo.emplace(key,z);
        return z;
    }
};
void finite(const vector<Row>& edges,const vector<Bounds>& box,
            vector<uint64_t>& stopped,const Maps& maps) {
    const int n=edges.size();
    // low is an upper bound for an attainable low probability.
    // high is a lower bound for an attainable high probability.
    vector<unsigned long> low(n),high(n);
    int height=0;
    {
        Stop stop(maps);
        for(int i=0;i<n;i++){
            auto w=stop.evaluate(stopped[i]);
            high[i]=w.lower; low[i]=w.upper;
            height=max(height,w.depth);
        }
        cout<<"Distinct stopped subproblems "<<stop.memo.size()<<", maximum height "<<height<<endl;
    }
    vector<uint64_t>().swap(stopped);
    assert(height<=6);
    vector<unsigned long> next_high(n);
    for(int level=0;level<=24;level++){
        long min_margin=long(S);
        long misses=0;
        #pragma omp parallel for reduction(+:misses) reduction(min:min_margin)
        for(int i=0;i<n;i++){
            long a=long(high[i])-long(box[i].hi),b=long(box[i].lo)-long(low[i]);
            misses+=min(a,b)<0;
            min_margin=min({min_margin,a,b});
        }
        cout<<"Extra steps "<<level<<", uncovered "<<misses<<", least margin "<<min_margin<<endl;
        if(misses==0){
            assert(height+level<=9&&min_margin>=20000);
            cout<<"Unpinned continuations verified to height at most "<<height+level<<endl;
            return;
        }
        // Keep both source vectors unchanged until each pass has finished.
        // Both new bounds therefore cost at most one additional tree level.
        #pragma omp parallel
        {
            Evaluate eval;
            #pragma omp for
            for(int i=0;i<n;i++){
                unsigned long v[5];
                int d=0;
                for(int j:edges[i])if(j>=0)v[d++]=low[j];
                next_high[i]=max(high[i],eval.value(d,v,false));
            }
            #pragma omp for
            for(int i=0;i<n;i++){
                unsigned long v[5];
                int d=0;
                for(int j:edges[i])if(j>=0)v[d++]=high[j];
                low[i]=min(low[i],eval.value(d,v,true));
            }
        }
        high.swap(next_high);
    }
    assert(false&&"finite check inconclusive");
}

}
void proof(const vector<Row>& edges,vector<uint64_t>& stopped,const Maps& maps){
    auto b=propose(edges,.0330001);
    assert(!b.empty());
    exact(edges,b);
    finite(edges,b,stopped,maps);
}
