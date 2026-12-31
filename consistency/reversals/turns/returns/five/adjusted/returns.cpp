#include "table.hpp"
#include <omp.h>
using namespace pressure;
using I=int64_t;
constexpr int K=16,M=16,B=1<<24,L=56,D=1<<30;
using V=array<int,K>;
int a0[2*L],p[2*L],t[2*L],q,l=0,h=L;

// Upper bound in thousandths with the unblocked walk shell.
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


void grid(const char* path){
    ifstream in(path);
    for(int m=0;m<L;m++){
        int a[2];
        for(int j=0;j<2;j++){
            assert(in>>a[j]>>t[2*m+j]);
            assert(a[j]>0 && a[j]<D*51LL/100 && t[2*m+j]>0 && t[2*m+j]<B);
            a0[2*m+j]=a[j];p[2*m+j]=(I(a[j])*10000+q-1)/q;
        }
        int u=(I(a[0])*10000+D-1)/D;
        if(u-200>3350)l=m+1;
        if(u<1150)h=min(h,m);
    }
    string rem;assert(!(in>>rem) && in.eof());
}

// A single child slope for both endpoints of a cell.
void support(const V& g,V& out, int l, int h,const int *p){
    int j=K-1;
    for(int m=l;m<h;m++){
        while(j>0 && g[j-1]<=g[j]+(2*m+1)*(B/(2*M)))--j;
        int x=(I(g[j]+j*m*(B/M))*p[2*m]+D-1)/D;
        int y=(I(g[j]+j*(m+1)*(B/M))*p[2*m+1]+D-1)/D;
        #pragma omp simd
        for(int k=0;k<K;k++)out[k]=max(out[k],max(x-k*t[2*m],y-k*t[2*m+1]));
    }
}
struct Z{V fresh,after;};
int main(int argc,char**argv){
    assert(argc==6);
    q=atoi(argv[4]);assert(q>=9000 && q<=10000);
    int depth=atoi(argv[5]);assert(depth>=1 && depth<=32);
    auto g=read_table(argv[1]);grid(argv[2]);
    ifstream in(argv[3],ios::binary);
    vector<V> base(N),fresh(N),w,next(N);
    for(int i=0;i<N;i++){
        V a[3];assert(in.read((char*)a,sizeof(a)));assert(a[1]==a[2]);
        for(auto v:a)for(int j:v)assert(j>=B/10000 && j<=12*B);
        base[i]=next[i]=a[2]; fresh[i]=a[0];
    }
    assert(in.peek()==EOF);
    // Lower endpoint for the sum of child log vacancies, from the
    // shared unblocked shell. Keep every cell meeting the physical set.
    assert(l==10 && h==33);
    vector<int> start(N),end(N);
    for(int i=0;i<N;i++){
        int cap=shell(g[i],g);
        if(cap)while(start[i]<L && I(a0[2*start[i]+1])*10000>I(D)*(10*cap+2))++start[i];
        int d=min(4,__builtin_popcount(unsigned(g[i].mask)));
        end[i]=(d*111+9)/10;
    }
    w=base;
    cout<<q<<" cells "<<l<<" to "<<h-1<<endl;
    vector<vector<Z>> z(4,vector<Z>(N));
    for(int it=1;it<=130;it++){
        int maxv=0,gap=0,fail=0,ratio=0,first=0,atmark=0;
        #pragma omp parallel for schedule(static,512)
        for(int r=0;r<N;r++){
            auto& row=g[r];
            V mark{};
            if(row.mask==31){
                V f{};
                for(int v:row.dest)for(int j=0;j<K;j++)f[j]+=w[v][j];
                support(f,mark,max(l,start[r]),h,p);
            }
            assert(mark[0]<=14*B);
            z[1][r].after=mark;
        }
        // Layer 1 stays fixed. Alternate buffers after a barrier at every horizon.
        // Only marks carry 1/eta, already included in the terminal layer.
        for(int m=2;m<=depth;m++){
            auto& now=z[2+m%2];
            auto& prev=z[m==2?1:2+(m-1)%2];
            #pragma omp parallel for schedule(static,512)
            for(int r=0;r<N;r++){
                auto& row=g[r];
                V hi{},lo{},five{};
                lo.fill(INT32_MAX);
                for(int v:row.dest)if(v>=0){
                    for(int j=0;j<K;j++){
                        hi[j]+=prev[v].fresh[j];
                        lo[j]=min(lo[j],prev[v].fresh[j]);
                        five[j]+=prev[v].after[j];
                    }
                }
                if(row.mask==31)for(int j=0;j<K;j++)hi[j]-=lo[j];
                Z& a=now[r]; a=Z{};
                // After a nonfull step, two more steps are needed.
                if(m>=3)support(hi,a.fresh,0,end[r],a0);
                a.after=a.fresh;
                if(row.mask==31){
                    for(int k=0;k<K;k++)a.after[k]=max(a.after[k],z[1][r].after[k]);
                    support(five,a.fresh,start[r],L,a0);
                    support(five,a.after,start[r],l+1,a0);
                    support(five,a.after,max(h-1,start[r]),L,a0);
                }
                assert(a.fresh[0]<=14*B && a.after[0]<=14*B);
            }
        }
        #pragma omp parallel for reduction(max:gap,maxv,ratio,first,atmark) reduction(+:fail) schedule(static,512)
        for(int r=0;r<N;r++){
            int d=0;
            for(int k=0;k<K;k++){
                int y=z[depth==1?1:2+depth%2][r].after[k];
                d=max(d,y-w[r][k]);
                int& a=next[r][k];a=max(y,w[r][k]);
                if(a>w[r][k] && it>12)a+=400;
                maxv=max(maxv,a);
                // Horizon one need only raise marked states.
                I u=k*(I(B)*(depth==1?12:3)/100);
                // Bound the immediate operator divided by eta in units of h.
                I v=k*(I(B)*12/100);
                I close=z[1][r].after[k];
                atmark=max(atmark,int(((close+v)*1000000+base[r][k]+v-1)/(base[r][k]+v)));
                I start=z[depth==1?1:2+depth%2][r].fresh[k];
                first=max(first,int(((start+u)*1000000+fresh[r][k]+u-1)/(fresh[r][k]+u)));
                ratio=max(ratio,int(((a+u)*1000000+base[r][k]+u-1)/(base[r][k]+u)));
            }
            gap=max(gap,d);fail+=d>0;
        }
        if(it<4 || it%3==0 || !fail)cout<<it<<" gap "<<gap<<" max "<<maxv<<" ratio "<<ratio<<" fresh "<<first<<" failing "<<fail<<endl;
        if(!fail){
            assert(maxv<=14*B && ratio<=2000000 && first<=2000000);
            if(const char* name=getenv("EXPORT_ADJUSTED")){
                static_assert(sizeof(V)==64);
                ifstream existing(name);assert(!existing);
                ofstream output(name,ios::binary);
                output.write(reinterpret_cast<const char*>(w.data()),sizeof(V)*N);
                output.close();assert(output);
            }
            cout<<"marked "<<atmark<<endl;
            cout<<"PASS "<<q<<" horizon "<<depth<<endl;
            return 0;
        }
        if(maxv>14*B || ratio>2010000 || first>2010000)break;
        swap(w,next);
    }
    return 1;
}
