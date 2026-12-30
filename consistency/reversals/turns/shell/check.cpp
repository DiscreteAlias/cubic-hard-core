// Two-step constraints for actual five-site contacts. See proof.md.
#define TURNS_VERIFY_LIBRARY
#include "../audit/certify.cpp"

namespace shell {
constexpr int L=50,offset=37,limit=997000;
constexpr int start[5]={195,195,183,162,195};
using Support=array<Wide,L>;
struct Case {
    int tag,ell,hole,mask[5],i,k,m,high[5],special;
};
using Cases=array<vector<Case>,5>;
Cases load(const char* path){
    Cases book;
    ifstream in(path);
    array<int,4> counts{};
    for(int r=0;r<698;r++){
        Case a;
        assert(in>>a.tag>>a.ell>>a.hole);
        assert(0<=a.tag && a.tag<4 && 1<=a.ell && a.ell<=4 && 0<=a.hole && a.hole<5);
        for(int& m:a.mask)assert(in>>m && m>=0 && m<32);
        assert(in>>a.i>>a.k>>a.m);
        for(int& x:a.high)assert(in>>x && x>=0 && x<=555);
        assert(in>>a.special);
        if(!a.tag){
            assert(0<=a.i && a.i<5 && 0<=a.k && a.k<5 && 0<=a.m && a.m<5);
            assert(a.special>=0 && a.special<5 && (a.mask[a.m]&(1<<a.special)));
        }
        counts[a.tag]++;
        book[a.ell].push_back(a);
    }
    assert((counts==array<int,4>{34,332,316,16}));
    string rem;
    assert(!(in>>rem) && in.eof());
    return book;
}
struct Compare {
    const Grid& t;
    Grid w;
    Support& a;
    void visit(int l,int h,int left,int right){
        int m=(l+h)/2,best=left;
        Wide top=INT64_MIN;
        for(int j=left;j<=right;j++){
            Wide v=16*w[j]+(m-offset)*t[j];
            if(v>top){top=v;best=j;}
        }
        top+=max(m-offset,0);
        a[m]=top>=0?(top+15)/16:top/16;
        if(l<m)visit(l,m-1,best,right);
        if(m<h)visit(m+1,h,left,best);
    }
};
// An upper line for one ninety-sixth of the terminal potential.
int special_line(int k){
    Wide b=k-M;
    Wide z=16LL*65000000-96*b*(b>0?3076800:69314800);
    return int(z>=0?(z+1535)/1536:z/1536);
}
void arm(const Node& v,const vector<Heights>& H,const Mesh& mesh,
         int mask,int high,int num,int den,int special,Support& answer){
    int left=6*__builtin_popcount(unsigned(mask));
    assert(mask && left<high && high<=555);
    Pack pack{};
    pack.used=true;
    for(int b=0;b<5;b++)if(mask&(1<<b)){
        const auto& t=H[v.dest[b]][0];
        for(int k=0;k<K;k++)pack.v[k]+=b==special?special_line(k):t[k];
    }
    Grid z{};
    dominate(z,pack);
    Compare cmp{mesh.t,{},answer};
    Wide div=Wide(B)*den;
    for(int y=left;y<=high;y++){
        assert(0<=z[y] && z[y]<=23LL*B);
        cmp.w[y]=(mesh.p[y]*z[y]*num+div-1)/div+(num>den?960:750);
    }
    cmp.visit(0,L-1,left,high);
}
Wide bound(const Support& a,int first,const Mesh& mesh,const Heights& current,Heights* next){
    constexpr int stop=555;
    Grid w{};
    for(int j=first;j<stop;j++){
        int k=0;
        for(int b=1;b<L;b++)if(a[b]-a[k]<Wide(b-k)*15625*(2*j+1))k=b;
        for(int r=j;r<=j+1;r++)w[r]=max(w[r],a[k]-Wide(k-offset)*31250*r);
    }
    Prices low=current[0];
    for(int f=1;f<5;f++)for(int k=0;k<K;k++)low[k]=min(low[k],current[f][k]);
    Prices floor=low;
    Parent check{mesh.t,low,next?&floor:nullptr,{}};
    for(int j=first;j<=stop;j++){
        assert(w[j]>=0 && w[j]<=30LL*B);
        Wide target=(mesh.p[j]*w[j]+B-1)/B+700;
        check.rhs[j]=16*scale*((target*q+limit-1)/limit);
    }
    check.verify(0,K-1,first,stop);
    if(next && check.worst>0)for(auto& y:*next)
        for(int k=0;k<K;k++)y[k]=max(y[k],floor[k]);
    return check.worst;
}
struct Result {
    int instances=0,rows=0,fail=0;
    Wide worst=INT64_MIN;
    void add(const Result& r){
        instances+=r.instances;rows+=r.rows;fail+=r.fail;worst=max(worst,r.worst);
    }
};
using Totals=array<Result,5>;
bool inspect(int r,const vector<Node>& graph,const vector<Heights>& H,const Mesh& mesh,
             const Cases& book,int last,Totals& stats,Heights* next){
    auto& row=graph[r];
    if(!row.incoming || __builtin_popcount(unsigned(row.mask))<4)return false;
    int cache[5][32]{};
    Support stored[5][32],hull[5];
    for(auto& x:hull)x.fill(INT64_MIN);
    for(auto& c:book[row.incoming]){
        if(c.tag>max(0,last) || (row.mask|(1<<c.hole))!=31)continue;
        bool ok=true;
        for(int j=0;j<5;j++)if(j!=c.hole && (c.mask[j]&~graph[row.dest[j]].mask))ok=false;
        if(!ok)continue;
        Support cost{},weighted{};
        for(int j=0;j<5;j++)if(j!=c.hole){
            int mask=c.mask[j];
            auto& p=stored[j][mask];
            auto& child=graph[row.dest[j]];
            if(cache[j][mask]!=c.high[j]){
                cache[j][mask]=c.high[j];
                arm(child,H,mesh,mask,c.high[j],1,1,-1,p);
            }
            for(int b=0;b<L;b++)cost[b]+=p[b];
            if(!c.tag){
                Support alt;
                const Support* take=&p;
                if(j==c.i || j==c.k || j==c.m){
                    int num=j==c.i?2:j==c.k?1:3,den=j==c.i?7:j==c.k?64:2;
                    arm(child,H,mesh,mask,c.high[j],num,den,j==c.m?c.special:-1,alt);
                    take=&alt;
                }
                for(int b=0;b<L;b++)weighted[b]+=(*take)[b];
            }
        }
        auto join=[&](int z,const Support& a){
            ++stats[z].instances;
            for(int b=0;b<L;b++)hull[z][b]=max(hull[z][b],a[b]);
        };
        if(last>=0)join(c.tag,cost);
        if(!c.tag)join(4,weighted);
    }
    bool fail=false;
    for(int z=0;z<5;z++)if(hull[z][0]!=INT64_MIN){
        Wide gap=bound(hull[z],start[z],mesh,H[r],next);
        auto& a=stats[z];
        a.rows++;a.fail+=gap>0;
        a.worst=max(a.worst,gap);
        fail|=gap>0;
    }
    return fail;
}
}

#ifndef SHELL_LIBRARY
int main(int argc,char** argv){
    using namespace shell;
    assert(argc==6);
    auto g=read_table(argv[1]);
    Mesh mesh;
    ifstream in(argv[2]);
    for(int j=0;j<=S;j++){
        assert(in>>mesh.p[j]>>mesh.t[j]);
        assert(mesh.p[j]>0 && mesh.p[j]<=B && mesh.t[j]>0 && mesh.t[j]<B);
        assert(!j || mesh.t[j-1]>mesh.t[j]);
    }
    string rem;
    assert(!(in>>rem) && in.eof());
    ifstream table(argv[3],ios::binary);
    vector<Heights> H(N);
    assert(table.read(reinterpret_cast<char*>(H.data()),streamsize(sizeof(Heights))*N));
    assert(table.peek()==EOF && table.eof());
    for(const auto& h:H)for(const auto& d:h){
        assert(d[M]>0 && d[M]<=65000000);
        for(int z:d)assert(-2*B<=z && z<=2*B);
    }
    auto book=load(argv[4]);
    string mode=argv[5];
    assert(mode=="signed" || mode=="exceptions" || mode=="all");
    int last=mode=="signed"?-1:mode=="exceptions"?0:3;
    Totals total{};
    #pragma omp parallel
    {
        Totals local{};
        #pragma omp for schedule(dynamic,200)
        for(int r=0;r<N;r++)inspect(r,g,H,mesh,book,last,local,nullptr);
        #pragma omp critical
        for(int z=0;z<5;z++)total[z].add(local[z]);
    }
    constexpr int count[5]={724758,4407157,3831991,229021,724758};
    constexpr int rows[5]={127186,149325,156395,130103,127186};
    for(int z=0;z<5;z++)if(z<=last || z==4){
        auto& a=total[z];
        cout<<"Class "<<z<<", "<<a.instances<<" instances, "<<a.rows<<" rows, "<<a.fail<<" failed, gap "<<a.worst<<endl;
        assert(a.instances==count[z] && a.rows==rows[z] && !a.fail && a.worst<=0);
        if(z==4)assert(a.worst<=-16LL*q*1560000);
    }

}
#endif
