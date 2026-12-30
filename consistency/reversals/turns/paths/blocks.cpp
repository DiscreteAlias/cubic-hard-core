// Additional verification of a two-edge sum, starting from candidate walk heights.
#ifndef TURNS_BLOCK_LIBRARY
#define TURNS_VERIFY_LIBRARY
#include "../audit/certify.cpp"
#endif
namespace pair_check {
constexpr int L=19,off=6;
using Support=array<int32_t,L>;
using Arm=array<Support,6>;
constexpr int bad=-1600000000;
constexpr int rate=997000;
constexpr int cap=8, cell_low=178;
struct Compare {
    const Grid& t;
    Grid w;
    Support& a;
    void visit(int l,int h,int left,int right){
        int m=(l+h)/2, best=left;
        // max of w + slope*t. t decreases as the index increases.
        Wide top=INT64_MIN;
        for(int j=left;j<=right;j++){
            Wide v=16*w[j]+(m-off)*t[j];
            if(v>top){top=v;best=j;}
        }
        top+=max(m-off,0);
        Wide ceil=(top>=0?(top+15)/16:top/16);
        assert(ceil>=-B && ceil<=5*B);
        a[m]=int32_t(ceil);
        if(l<m)visit(l,m-1,best,right);
        if(m<h)visit(m+1,h,left,best);
    }
};
void build(const Node& v,const vector<Heights>& h,const Mesh& mesh,Arm& estimates){
    for(int j=0;j<L;j++){
        Wide z=(j-off)*(mesh.t[0]+(j>=off));
        estimates[0][j]=int32_t(z>=0?(z+15)/16:z/16);
    }
    int maxd=__builtin_popcount(unsigned(v.mask));
    Pack best[6]{};
    // At slope k each size d uses the d largest successor intercepts.
    for(int k=0;k<K;k++){
        int32_t order[5]={};
        int count=0;
        for(int x:v.dest)if(x>=0){
            int a=h[x][0][k],i=count++;
            while(i&&a>order[i-1]){order[i]=order[i-1];--i;}
            order[i]=a;
        }
        for(int d=1;d<=count;d++){
            best[d].v[k]=best[d-1].v[k]+order[d-1];
            best[d].used=true;
        }
    }
    for(int d=1;d<=maxd;d++){
        Grid z{};
        dominate(z,best[d]);
        Compare cmp{mesh.t,{},estimates[d]};
        int left=6*d,right=min(139*d,S);
        for(int j=left;j<=right;j++){
            assert(z[j]>=0 && z[j]<=23LL*B);
            cmp.w[j]=(mesh.p[j]*z[j]+B-1)/B+600;
        }
        cmp.visit(0,L-1,left,right);
    }
}
void collect_four(const Node& u,const vector<Node>& walk,const vector<Arm>& cost,Support& out){
    out.fill(bad);
    for(int omit=0;omit<5;omit++)if((u.mask|(1<<omit))==31){
        // At most m exits across all included children.
        Support dp[cap+1]{};
        for(int i=0;i<5;i++)if(i!=omit){
            int v=u.dest[i],deg=__builtin_popcount(unsigned(walk[v].mask));
            const auto& a=cost[v];
            for(int m=cap;m>=0;m--){
                Support r;
                for(int j=0;j<L;j++)r[j]=dp[m][j]+a[0][j];
                for(int d=1;d<=min(deg,m);d++)
                    for(int j=0;j<L;j++)r[j]=max(r[j],dp[m-d][j]+a[d][j]);
                dp[m]=r;
            }
        }
        for(int j=0;j<L;j++)out[j]=max(out[j],dp[cap][j]);
    }
}
Wide block(const Node& u,const vector<Node>& walk,const vector<Arm>& cost,
           const Mesh& mesh,const Heights& current,Heights* next){
    Support a;
    collect_four(u,walk,cost,a);
    // Upper bound on both ends of each parent cell. Pick the best line at mid-cell.
    constexpr int stop=555;
    Grid w{};
    for(int j=cell_low;j<stop;j++){
        int k=0;
        for(int b=1;b<L;b++)if(Wide(a[b])-a[k]<(b-k)*15625*(2*j+1))k=b;
        for(int r=j;r<=j+1;r++)w[r]=max(w[r],a[k]-Wide(k-off)*31250*r);
    }
    // Require the same bound even with a pending flag.
    Prices low=current[0];
    for(int f=1;f<5;f++)for(int k=0;k<K;k++)low[k]=min(low[k],current[f][k]);
    Prices floor=low;
    Parent check{mesh.t,low,next?&floor:nullptr,{}};
    for(int j=cell_low;j<=stop;j++){
        assert(w[j]>=0 && w[j]<=30LL*B);
        Wide target=(mesh.p[j]*w[j]+B-1)/B+400;
        check.rhs[j]=16*scale*((target*q+rate-1)/rate);
    }
    check.verify(0,K-1,cell_low,stop);
    if(next && check.worst>0)for(auto& y:*next)
        for(int k=0;k<K;k++)y[k]=max(y[k],floor[k]);
    return check.worst;
}
}

#ifndef TURNS_BLOCK_LIBRARY
int main(int argc,char **argv){
    using namespace pair_check;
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
    // Bound *all* successor data before any parallel accumulation.
    // Later repairs only raise intercepts, with 2B checked in Parent.
    for(const auto& h:H)for(const auto& d:h){
        assert(d[M]>0);
        for(int z:d)assert(-2*B<=z && z<=2*B);
    }
    vector<Prices> reduced(N);
    vector<Heights> newer(N);
    vector<Arm> arms(N);
    vector<char> touch(N,1),rebuild(N),needed(N);
    int subsets=0;
    for(auto& e:g)subsets+=(1<<__builtin_popcount(unsigned(e.mask)))-1;
    assert(subsets==6077036);
    int rows=0;
    for(auto& v:g)if(v.incoming && __builtin_popcount(unsigned(v.mask))>=4){
        ++rows;
        for(int x:v.dest)if(x>=0)needed[x]=1;
    }
    assert(rows==166913);
    bool proof=false;
    for(int it=0;it<80;++it){
        Wide loss=INT64_MIN,jump=INT64_MIN;
        int failures=0,tested=0,extra=0,failed_blocks=0;
        vector<char> change(N);
        #pragma omp parallel for
        for(int i=0;i<N;i++){
            if(touch[i] || proof)reduced[i]=discount(H[i][0]);
            bool active=proof||!it;
            for(int j:g[i].dest)if(j>=0 && touch[j])active=true;
            rebuild[i]=active;
            if(active&&needed[i])build(g[i],H,grid,arms[i]);
        }
        #pragma omp parallel for reduction(max:loss,jump) reduction(+:failures,tested,extra,failed_blocks)
        for(int i=0;i<N;i++){
            bool two=g[i].incoming && __builtin_popcount(unsigned(g[i].mask))>=4;
            if(two && it && !proof){
                two=false;
                for(int j:g[i].dest)if(j>=0&&rebuild[j])two=true;
            }
            if(!rebuild[i] && !two)continue;
            if(!proof)newer[i]=H[i];
            Heights *repair=proof?nullptr:&newer[i];
            Wide e=INT64_MIN,b=INT64_MIN;
            if(rebuild[i]){
                auto group=collect(g[i],H,reduced);
                e=test(H[i],repair,group,grid);
                ++tested;
                loss=max(loss,e);
            }
            if(two){
                b=block(g[i],g,arms,grid,H[i],repair);
                ++extra;failed_blocks+=b>0;
                jump=max(jump,b);
            }
            if(e>0||b>0){change[i]=1;++failures;}
        }
        cerr<<it<<" checked "<<tested<<"/"<<extra<<" failed "<<failures<<" (blocks "<<failed_blocks<<") gaps "<<loss<<" "<<jump<<endl;
        if(proof){
            assert(!failures && tested==N && loss<=0 && extra==rows && jump<=0);
            extras(g,H);
            if(argc==5){
                ofstream save(argv[4],ios::binary);
                save.write(reinterpret_cast<const char*>(H.data()),bytes);
                save.close();
                assert(save);
            }
            cout<<"Full sweep "<<N<<" rows, "<<rows<<" sources, degree sum at most "<<cap<<endl
                <<"One-step Q="<<q<<"/1000000, two-step cap "<<rate<<"/1000000 PASS"<<endl;
            return 0;
        }
        for(int i=0;i<N;++i)if(change[i])H[i]=newer[i];
        touch.swap(change);
        proof=!failures;
    }
    abort();
}
#endif
