// Second five-site implementation. Reuse the independent lower envelope utilities.
#include "envelope.hpp"

using Bound=array<I,50>;
struct Label {
    int type,prev,absent,exit[5],i,k,m,end[5],u;
};
Bound price(const Row& arm,const vector<Record>& height,const Label& c,int j,bool weighted){
    Line z{};
    int first=count(c.exit[j])*6,stop=c.end[j];
    assert(0<first && first<stop && stop<=555);
    for(int b=0;b<5;b++)if(c.exit[j]>>b&1){
        assert(arm.mask>>b&1);
        auto& a=height[arm.child[b]][0];
        for(int k=0;k<K;k++){
            if(weighted && j==c.m && b==c.u){
                I left=16LL*65000000-96LL*(k-18)*3076800;
                I right=16LL*65000000-96LL*(k-18)*69314800;
                z[k]+=up(max(left,right),1536);
            }else z[k]+=a[k];
        }
    }
    Grid w{};
    overlay(z,w,first,stop);
    int n=1,d=1;
    if(weighted){
        if(j==c.i)n=2,d=7;
        if(j==c.k)d=64;
        if(j==c.m)n=3,d=2;
    }
    Bound best;
    best.fill(INT64_MIN);
    // Every allowed mesh node at every support slope.
    for(int a=first;a<=stop;a++){
        assert(0<=w[a] && w[a]<=23LL*B);
        I base=16*(up(n*P[a]*w[a],I(d)*B)+(n==3?960:750));
        I t=T[a];
        #pragma omp simd
        for(int l=0;l<50;l++)best[l]=max(best[l],base+(l-37)*t);
    }
    for(int l=0;l<50;l++)best[l]=up(best[l]+max(l-37,0),16);
    return best;
}

I verify(const Bound& a,int klass,const Record& src){
    int first=klass==3?162:klass==2?183:195;
    Grid w{};
    Envelope<50> cuts;
    for(int l=0;l<50;l++)cuts.add(l,a[l]);
    for(int j=first;j<555;j++){
        int l=cuts.arg(-15625LL*(2*j+1),true);
        I b=(37-l)*31250LL;
        for(int h=j;h<j+2;h++)w[h]=max(w[h],a[l]+h*b);
    }
    Line low=src[0];
    for(auto& d:src)for(int k=0;k<K;k++)low[k]=min(low[k],d[k]);
    return check(low,w,first,555,klass==4?9740:9970,700);
}
int main(int argc,char**argv){
    assert(argc==5);
    ifstream walk(argv[1]),mesh(argv[2]),raw(argv[3],ios::binary);
    string rem;
    for(int j=0;j<=J;j++){
        assert(mesh>>P[j]>>T[j]);
        assert(P[j]>0 && P[j]<=B && T[j]>0 && T[j]<=B);
        if(j)assert(T[j]<T[j-1]);
    }
    assert(!(mesh>>rem) && mesh.eof());
    vector<Row> g(N);
    vector<char> needed(N);
    vector<array<int,5>> to(N);
    int n;
    assert(walk>>n && n==N);
    for(int v=0;v<N;v++){
        int d;
        assert(walk>>g[v].i>>d && g[v].i>=0 && g[v].i<=4 && d>=0 && d<=5);
        to[v].fill(-1);
        for(int j=0;j<d;j++)assert(walk>>to[v][j] && to[v][j]>=0 && to[v][j]<N);
    }
    assert(!(walk>>rem) && walk.eof() && g[0].i==0);
    for(int v=0;v<N;v++){
        for(int w:to[v])if(w>=0){
            int j=g[w].i;assert(!(g[v].mask>>j&1));
            g[v].mask|=1<<j;g[v].child[j]=w;
        }
        if(g[v].i && count(g[v].mask)>=4)for(int w:to[v])if(w>=0)needed[w]=1;
    }
    vector<Record> heights(N);
    static_assert(sizeof(Record)==5*71*4);
    assert(raw.read(reinterpret_cast<char*>(heights.data()),sizeof(Record)*N));
    assert(raw.peek()==EOF && raw.eof());
    for(auto &r:heights)for(auto &d:r){
        assert(d[18]<=65000000);
        for(int v:d)assert(-2*B<=v && v<=2*B);
    }
    array<vector<Label>,5> sets;
    ifstream cat(argv[4]);
    for(int a=0;a<698;a++){
        Label c;
        assert(cat>>c.type>>c.prev>>c.absent);
        assert(c.prev>0 && c.prev<=4 && c.type>=0 && c.type<=3 && c.absent>=0 && c.absent<=4);
        for(int& u:c.exit)assert(cat>>u && u>=0 && u<32);
        assert(cat>>c.i>>c.k>>c.m);
        for(int& u:c.end)assert(cat>>u);
        assert(cat>>c.u);
        sets[c.prev].push_back(c);
    }
    assert(!(cat>>rem) && cat.eof());
    array<I,5> minmargin;
    minmargin.fill(INT64_MAX);
    array<int,5> sums{},seen{};
    #pragma omp parallel
    {
        array<I,5> worst;
        worst.fill(INT64_MAX);
        array<int,5> local{},common{};
        #pragma omp for schedule(dynamic,64)
        for(int v=0;v<N;v++){
            auto& r=g[v];
            if(!r.i || count(r.mask)<4)continue;
            Bound caps[5],memo[5][32];
            for(auto& b:caps)b.fill(INT64_MIN);
            int upto[5][32]{};
            for(auto& c:sets[r.i]){
                unsigned need=31-(1<<c.absent);
                if((r.mask&need)!=need)continue;
                bool match=true;
                for(int j=0;j<5;j++)if(need>>j&1){
                    int ok=g[r.child[j]].mask;
                    if((c.exit[j]&ok)!=c.exit[j])match=false;
                }
                if(!match)continue;
                for(int type=c.type;type<=4;type+=4){
                    local[type]++;
                    Bound sum{};
                    for(int j=0;j<5;j++)if(need>>j&1){
                        auto& child=g[r.child[j]];
                        int mask=c.exit[j];
                        if(upto[j][mask]!=c.end[j]){
                            memo[j][mask]=price(child,heights,c,j,false);
                            upto[j][mask]=c.end[j];
                        }
                        if(type==4 && (j==c.i || j==c.m || j==c.k)){
                            auto w=price(child,heights,c,j,true);
                            for(int k=0;k<50;k++)sum[k]+=w[k];
                        }else for(int k=0;k<50;k++)sum[k]+=memo[j][mask][k];
                    }
                    for(int l=0;l<50;l++)caps[type][l]=max(caps[type][l],sum[l]);
                }
            }
            for(int i=0;i<5;i++)if(caps[i][0]!=INT64_MIN){
                common[i]++;
                worst[i]=min(worst[i],verify(caps[i],i,heights[v]));
            }
        }
        #pragma omp critical
        for(int i=0;i<5;i++){
            minmargin[i]=min(minmargin[i],worst[i]);
            sums[i]+=local[i];
            seen[i]+=common[i];
        }
    }
    for(int i=0;i<5;i++)cout<<i<<" matched "<<sums[i]<<" on "<<seen[i]<<" rows, minimum margin "<<minmargin[i]<<endl;
    assert((sums==array<int,5>{724758,4407157,3831991,229021,724758}));
    assert((seen==array<int,5>{127186,149325,156395,130103,127186}));
    assert(*min_element(minmargin.begin(),minmargin.end())>=0);
}
