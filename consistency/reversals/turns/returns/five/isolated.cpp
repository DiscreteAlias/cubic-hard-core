// Common occupation on the two sides of every step, with a capped count of preceding full vertices.
#include "table.hpp"
#include <omp.h>
using namespace pressure;
using I=int64_t;
constexpr int K=16,M=16,B=1<<24,L=M*7/2,D=1<<30;
using V=array<int,K>;
struct Heights {V fresh,once,after;};
// Charge a nonfull vertex following a run of exactly one full vertex.
constexpr int q=9996,alpha=4100;
int p[2][2*L],t[2*L];
void grid(const char* path){
    ifstream in(path);
    for(int r=0;r<2*L;r++){
        int a;
        assert(in>>a>>t[r]);
        assert(a>0 && a<D*51LL/100 && t[r]>0 && t[r]<B);
        p[0][r]=(I(a)*10000+q-1)/q;
        p[1][r]=(I(a)*alpha+q-1)/q;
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
    assert(argc==3);
    auto g=read_table(argv[1]);
    grid(argv[2]);
    cout<<N<<" rows"<<endl;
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
            // All flags reset to zero at a nonfull source.
            out.fresh=out.after=common;
            out.once.fill(0);
            support(hi,1,out.once);
            if(row.mask==31){
                support(once,0,out.fresh);
                support(five,0,out.once);
                support(five,0,out.after);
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
            if(const char* dst=getenv("EXPORT_ISOLATED")){
                static_assert(sizeof(V)==64);
                ifstream existing(dst);assert(!existing);
                ofstream fp(dst,ios::binary);
                for(const auto& row:w)fp.write(reinterpret_cast<const char*>(row.fresh.data()),sizeof(V));
                fp.close();assert(fp);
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
