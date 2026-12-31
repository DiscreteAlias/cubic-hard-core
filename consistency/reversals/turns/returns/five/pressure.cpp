// Common occupation on the two sides of every step, with a capped count of preceding full vertices.
#include "table.hpp"
#include <omp.h>
using namespace pressure;
using I=int64_t;
constexpr int K=16,M=16,B=1<<24,L=M*7/2,D=1<<30;
using V=array<int,K>;
struct Heights {V fresh,once,after;};
// Index zero carries no multiplier. For a full source use the union
// of possible two-step destinations, counting shared corners just once.
int p[502][2*L],t[2*L];
int shell(const Node& r,const vector<Node>& g){
    if(r.mask!=31)return 0;
    uint64_t arm[5]={};
    auto id=[](int a){return a>0?a-1:2-a;};
    for(int k=0;k<5;k++){
        auto f=axes(r.incoming,k);
        for(int j=0;j<5;j++)if(g[r.dest[k]].dest[j]>=0){
            int a=axis[k], b=reorient(f,axis[j]);
            assert(a!=-b);
            int i=id(a),h=id(b);
            arm[k]|=uint64_t(1)<<(6*min(i,h)+max(i,h));
        }
    }
    uint64_t used[32]={};
    for(int x=1;x<32;x++)used[x]=used[x&(x-1)]|arm[__builtin_ctz(x)];
    int n=__builtin_popcountll(used[31]);
    assert(n<=17);
    int z=0;
    for(auto m:used)z+=1<<(n-__builtin_popcountll(m));
    int unit=1<<n;
    return (1000*unit+(unit+z)-1)/(unit+z);
}


int q,alpha,band,bonus;
bool turns;

void grid(const char* path){
    ifstream in(path);
    for(int m=0;m<L;m++){
        int a[2];
        for(int j=0;j<2;j++){
            assert(in>>a[j]>>t[2*m+j]);
            assert(a[j]>0 && a[j]<D*51LL/100 && t[2*m+j]>0 && t[2*m+j]<B);
        }
        int u=(I(a[0])*10000+D-1)/D;
        int r=max(u-2250,2450-u), delta=alpha*10000+r*r;
        for(int j=0;j<2;j++){
            p[0][2*m+j]=(I(a[j])*10000+q-1)/q;
            p[501][2*m+j]=(I(a[j])*bonus+q-1)/q;
            for(int b=1;b<=500;b++){
                int fee=delta+40*max(0,10*b-u+200);
                if(r>band)fee=100000000;
                assert(fee>0 && fee<=160000000);
                p[b][2*m+j]=(I(a[j])*fee+q*10000-1)/(q*10000);
                assert(p[b][2*m+j]<D);
            }
        }
    }
    string rem;
    assert(!(in>>rem) && in.eof());
}

// Each chosen slope is used at both ends. No minimization assumption.
void support(const V& g,int flag,V& out){
    int j=K-1;
    for(int m=0;m<L;m++){
        while(j>0 && g[j-1]<=g[j]+(2*m+1)*(B/(2*M)))--j;
        int x=(I(g[j]+j*m*(B/M))*p[flag][2*m]+D-1)/D;
        int y=(I(g[j]+j*(m+1)*(B/M))*p[flag][2*m+1]+D-1)/D;
        #pragma omp simd
        for(int k=0;k<K;k++)out[k]=max(out[k],max(x-k*t[2*m],y-k*t[2*m+1]));
    }
}

int main(int argc,char**argv){
    assert(argc==8 || argc==9);
    q=atoi(argv[3]);
    alpha=atoi(argv[4]);
    band=atoi(argv[5]);
    turns=atoi(argv[6])!=0;
    bonus=atoi(argv[7]);
    assert(bonus==0 || (bonus>=10000 && bonus<=12500));
    assert(9700<=q && q<=13000 && alpha>=5000 && alpha<=15000);
    assert(band>=0 && band<=10000);
    assert((alpha>=10000 && band==10000) || (alpha<=9000 && band<=2000)
        || (alpha==9600 && band==1100 && q==10000 && !turns && !bonus));
    cout<<"rate "<<q<<" base "<<alpha<<" radius "<<band<<" turns "<<turns<<" bonus "<<bonus<<endl;
    auto g=read_table(argv[1]);
    grid(argv[2]);
    int full=0;
    vector<int> index;
    for(auto& row:g){
        full+=row.mask==31;
        index.push_back(shell(row,g));
    }
    if(argc==9){
        ifstream existing(argv[8]);
        assert(!existing);
        ofstream out(argv[8]);
        for(int b:index)out<<b<<"\n";
        out.close();
        assert(out);
    }
    cout<<N<<" rows, "<<full<<" possible five-child rows"<<endl;
    vector<Heights> w(N),next(N);
    constexpr int cap=4*B;
    for(auto& r:w){r.fresh.fill(cap);r.after=r.once=r.fresh;}
    // The final pass bounds every line from one immutable input table.
    for(int iter=1;iter<=55;iter++){
        int best=0,fail=0,gap=INT32_MIN;
        for(auto& h:w)for(auto& v:{h.fresh,h.once,h.after})
            for(auto a:v)assert(a>=B/10000 && a<=12*B);
        #pragma omp parallel for reduction(max:best,gap) reduction(+:fail) schedule(static,512)
        for(int r=0;r<N;r++){
            auto& row=g[r];
            V hi{},lo{},once{},five{};
            lo.fill(INT32_MAX);
            for(int v:row.dest)if(v>=0){
                for(int j=0;j<K;j++){
                    hi[j]+=w[v].fresh[j];
                    lo[j]=min(lo[j],w[v].fresh[j]);
                    once[j]+=w[v].once[j];
                    five[j]+=w[v].after[j];
                }
            }
            auto& out=next[r];
            if(row.mask==31)for(int j=0;j<K;j++)hi[j]-=lo[j];
            V common{};
            support(hi,0,common);
            out.fresh=out.once=out.after=common;
            if(row.mask==31){
                support(once,0,out.fresh);
                int c=turns && row.incoming==0 ? 0 : index[r];
                support(five,c,out.once);
                if(bonus)support(five,501,out.after);
                else out.after=out.once;
            }
            int worst=INT32_MIN;
            for(int k=0;k<K;k++){
                worst=max({worst,out.once[k]-w[r].once[k],out.fresh[k]-w[r].fresh[k],out.after[k]-w[r].after[k]});
            }
            gap=max(gap,worst);
            fail+=worst>0;
            best=max(best,out.fresh[0]);
        }
        assert(best>B/4 && best<=12*B);
        if(iter%5==0 || !fail)cout<<iter<<" top "<<best<<" failing rows "<<fail<<" gap "<<gap<<endl;
        if(!fail){
            assert(gap<=0);
            if(const char* dst=getenv("EXPORT_PRICE")){
                static_assert(sizeof(Heights)==3*16*4);
                ifstream existing(dst);
                assert(!existing);
                ofstream fp(dst,ios::binary);
                fp.write(reinterpret_cast<const char*>(w.data()), w.size()*sizeof(Heights));
                fp.close();
                assert(fp);
            }
            cout<<"PASS "<<q<<" "<<alpha<<endl;
            return 0;
        }
        #pragma omp parallel for
        for(int r=0;r<N;r++)for(int j=0;j<3;j++){
            auto& v=j==2?next[r].once:j?next[r].after:next[r].fresh;
            auto& u=j==2?w[r].once:j?w[r].after:w[r].fresh;
            for(int k=0;k<K;k++){
                if(iter>=25){
                    if(v[k]>u[k])u[k]=v[k]+32;
                }else{
                    I z=I(k)*best;
                    int m=min<I>(z/cap,K-1);
                    I a=z%cap;
                    I val=((cap-a)*v[m]+a*v[min(m+1,K-1)]+best-1)/best;
                    assert(val<=12*B);
                    u[k]=max(B/10000,int(val));
                }
            }
        }
    }
    return 1;
}
