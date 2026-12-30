// Read-only verification. Inputs: walk, integer mesh, candidate heights.
#ifdef NDEBUG
#error "Enable assertions"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using I=int64_t;
constexpr int K=71,N=359225,J=694,B=100000000;
using Line=array<int32_t,K>;
using Record=array<Line,5>;
using Grid=array<I,J+1>;
using Bounds=array<int32_t,19>;
using Arm=array<Bounds,6>;
struct Row{int i,mask=0;array<int,5> child{};};
Grid P,T;
int count(int a){return __builtin_popcount(unsigned(a));}
I up(I a,I b){return a/b+(a%b>0);}
constexpr int flags[5]={0,26,24,18,10};
int outgoing(int i,int j,int y){
    if(i==0 || j==0 || count(y)!=4)return 0;
    int hole=__builtin_ctz(unsigned(y^31));
    if(hole==0)return 2;
    if((j<=2)==(hole<=2))return 1;
    bool reversed=(32262998u>>(5*i+j))&1u;
    return 3+((hole%2==0)^reversed);
}
// Minimize z[k]+k*x in order of decreasing x. A middle line is redundant
// when the switch from its predecessor occurs no earlier than the switch
// to its successor. Compare rational intersections by cross multiplication.
template<int n> struct Envelope {
    I z[n];int ids[n],size=0,at=0;
    void add(int i,I a){
        z[i]=a;
        while(size>1){
            int u=ids[size-2],v=ids[size-1];
            if((z[u]-z[v])*(i-v)>(z[v]-z[i])*(v-u))break;
            --size;
        }
        ids[size++]=i;
    }
    int arg(I x,bool earlier=false){
        while(at+1<size){
            int u=ids[at],v=ids[at+1];
            if(z[u]-z[v]<(v-u)*x+earlier)break;
            ++at;
        }
        return ids[at];
    }
};
// Choose a single upper line per cell and include both endpoint values.
// Use reversed indices to minimize at the decreasing arguments -s.
void overlay(const Line &c, Grid& w,int lo,int hi){
    Envelope<K> h;
    for(int i=0;i<K;++i)h.add(i,c[K-1-i]);
    for(int j=lo;j<hi;++j){
        int k=K-1-h.arg(-15625LL*(2*j+1));
        I b=(k-18)*31250LL;
        w[j]=max(w[j],c[k]+b*j);
        w[j+1]=max(w[j+1],c[k]+b*(j+1));
    }
}
Line discount(const Line &d){
    Line c;
    array<I,2> best{INT64_MAX,INT64_MAX};
    constexpr int t[]={3076800,69314800};
    for(int i=0;i<2;++i)for(int k=0;k<K;++k)
        best[i]=min(best[i],I(16)*d[k]+I(k-18)*t[i]);
    for(int k=0;k<K;++k){
        I v=INT64_MAX;
        if(k<=17 || k>=20){
            int i=k<=17;
            v=best[i]-I(40)*(k-18)*t[i];
        }else for(int r=0;r<K;++r){
            I b=r-18-40*(k-18);
            v=min(v,I(16)*d[r]+b*t[b>0]);
        }
        v=up(v,640);
        assert(-2*B<=v && v<=2*B);
        c[k]=v;
    }
    return c;
}
I check(const Line& d,const Grid& w,int lo,int hi,int q,int bonus){
    Envelope<K> h;
    for(int k=0;k<K;++k)h.add(k,16LL*d[k]+min(k-18,0));
    I gap=INT64_MAX;
    for(int j=lo;j<=hi;++j){
        int k=h.arg(T[j]);
        I y=h.z[k]+(k-18)*T[j];
        assert(0<=w[j] && w[j]<=30LL*B);
        I target=up(P[j]*w[j],B)+bonus;
        gap=min(gap,I(q)*y-160000*target);
    }
    return gap;
}
I ordinary(const Row& v,const vector<Record>& h,const Record& source,const vector<Line>& reduced){
    array<Line,6> c;
    bool used[6]={};
    for(auto &a:c)a.fill(INT32_MIN);
    for(int y=v.mask;y;y=(y-1)&v.mask){
        bool eligible=v.i && (count(y)<3 || (count(y)==3 &&
                      (v.i!=1 || !(y&1)) && (v.i!=3 || !(y&8))));
        int label[5]{};
        for(int j=0;j<5;j++)if(y>>j&1)label[j]=outgoing(v.i,j,y);
        for(int f=eligible?0:5;f<(eligible?5:6);f++){
            Line b{};
            for(int j=0;j<5;j++)if(y>>j&1){
                int x=v.child[j];
                auto& d=(eligible && (flags[f]>>j&1)) ? reduced[x] :h[x][label[j]];
                for(int k=0;k<K;k++)b[k]+=d[k];
            }
            for(int k=0;k<K;k++)c[f][k]=max(c[f][k],b[k]);
            used[f]=true;
        }
    }
    Grid base{};
    if(used[5])overlay(c[5],base,0,J);
    I slack=INT64_MAX;
    for(int f=0;f<5;f++){
        Grid w=base;
        if(used[f])overlay(c[f],w,0,J);
        slack=min(slack,check(source[f],w,0,J,9993,307));
    }
    return slack;
}
// Enumerate arm subsets directly, then maximize each support over all nodes.
void arm(const Row& v,const vector<Record>& h,Arm& a){
    Line c[6];for(auto& d:c)d.fill(INT32_MIN);
    for(int y=v.mask;y;y=(y-1)&v.mask){
        Line g{};
        for(int j=0;j<5;j++)if(y>>j&1){
            auto& d=h[v.child[j]][0];
            for(int k=0;k<K;k++)g[k]+=d[k];
        }
        int n=count(y);
        for(int k=0;k<K;k++)c[n][k]=max(c[n][k],g[k]);
    }
    for(int d=0;d<=count(v.mask);d++){
        int lo=6*d,hi=min(J,139*d);
        Grid w{};
        if(d)overlay(c[d],w,lo,hi);
        I opt[19];fill(opt,opt+19,INT64_MIN);
        for(int j=lo;j<=hi;j++){
            assert(w[j]>=0 && w[j]<23LL*B);
            I y=16*(up(P[j]*w[j],B)+(d>0?600:0));
            for(int l=0;l<19;l++)opt[l]=max(opt[l],y+(l-6)*T[j]);
        }
        for(int l=0;l<19;l++){
            I y=up(opt[l]+max(l-6,0),16);
            assert(y>=-B && y<=5*B);
            a[d][l]=y;
        }
    }
}
// Split four arms into two pairs and split the total degree budget eight
// between them. Within each pair enumerate both degrees explicitly.
I block(const Row& v,const vector<Row>& g,const Record& src,const vector<Arm>& a){
    Bounds support;
    support.fill(INT32_MIN);
    for(int subset=v.mask;subset;subset=(subset-1)&v.mask)if(count(subset)==4){
        int ids[4],n=0;
        for(int i=0;i<5;i++)if(subset>>i&1)ids[n++]=v.child[i];
        Bounds part[2][9];
        for(int which=0;which<2;which++){
            int x=ids[2*which],y=ids[2*which+1];
            auto& p=part[which];
            for(auto& t:p)t.fill(INT32_MIN);
            for(int d=0;d<=count(g[x].mask);d++)
                for(int e=0;e<=count(g[y].mask) && d+e<=8;e++)
                    for(int l=0;l<19;l++)p[d+e][l]=max(p[d+e][l],a[x][d][l]+a[y][e][l]);
            for(int u=1;u<=8;u++)
                for(int l=0;l<19;l++)p[u][l]=max(p[u][l],p[u-1][l]);
        }
        for(int u=0;u<=8;u++)
            for(int l=0;l<19;l++)
                support[l]=max(support[l],part[0][u][l]+part[1][8-u][l]);
    }
    Grid w{};
    Envelope<19> e;
    for(int i=0;i<19;i++)e.add(i,support[i]);
    for(int j=178;j<555;j++){
        int l=e.arg(-15625LL*(2*j+1),true);
        I slope=(6-l)*31250LL;
        for(int r=j;r<=j+1;r++)w[r]=max(w[r],support[l]+slope*r);
    }
    Line low=src[0];
    for(auto& d:src)for(int k=0;k<K;k++)low[k]=min(low[k],d[k]);
    return check(low,w,178,555,9970,400);
}
int main(int argc,char**argv){
    assert(argc==4);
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
    vector<Line> reduced(N);
    vector<Arm> costs(N);
    #pragma omp parallel for
    for(int v=0;v<N;v++){
        reduced[v]=discount(heights[v][0]);
        if(needed[v])arm(g[v],heights,costs[v]);
    }
    cerr<<"Checked supports"<<endl;
    I single=INT64_MAX,pairgap=INT64_MAX;
    int four=0;
    #pragma omp parallel for reduction(min:single,pairgap) reduction(+:four)
    for(int v=0;v<N;v++){
        auto& row=g[v];
        single=min(single,ordinary(row,heights,heights[v],reduced));
        if(row.i && count(row.mask)>=4){
            ++four;
            pairgap=min(pairgap,block(row,g,heights[v],costs));
        }
    }
    cout<<N<<" ordinary rows and "<<four<<" two-step rows, minimum margins "
        <<single<<" and "<<pairgap<<" in units of 1/(160000*10^8)"<<endl;
    assert(four==166913 && single>=0 && pairgap>=0);
}
