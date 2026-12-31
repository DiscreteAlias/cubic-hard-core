#include "../../audit/table.hpp"
#include <omp.h>
using namespace pressure;
#ifdef FINE
constexpr int K=64,M=32,B=1<<22,limit=46;
#else
constexpr int K=32,M=16,B=1<<24,limit=20;
#endif
constexpr int L=M*7/2;
using V=array<int,K>;
using State=array<V,5>;
constexpr int flags[]={0,26,24,18,10};
int pop(int x){return __builtin_popcount(unsigned(x));}
int label[5][5][5];
int formula(int prev,int h,int j){
    if(!j||!prev)return 0;
    if(!h)return 2;
    if((h<=2)==(j<=2))return 1;
    return 3+int((h%2==0)^bool(orientation&(1u<<(5*prev+j))));
}
constexpr int D=1<<30;
using I=int64_t;
int p[2*L],t[2*L];
int need[N];
// Only flags emitted by legal four-arm masks need to be computed.
void init(const vector<Node>&g,const char* grid){
 for(int i=0;i<5;i++)for(int h=0;h<5;h++)for(int j=0;j<5;j++)label[i][h][j]=formula(i,h,j);
 ifstream m(grid);
 for(int z=0;z<2*L;z++)assert(m>>p[z]>>t[z] && p[z]>0 && p[z]<=D*51LL/100 && t[z]>0 && t[z]<B);
 string tail;
 assert(!(m>>tail)&&m.eof());
 for(auto & v:g)if(v.incoming && pop(v.mask)>=4)
    for(int h=0;h<5;h++)if((v.mask|(1<<h))==31)
      for(int j=0;j<5;j++)if(h!=j)need[v.dest[j]]|=1<<label[v.incoming][h][j];
}
// Use one line per cell and the two endpoint tests on its tangent.
V upper(const V& in){
    V w{};
    int j=K-1;
    for(int m=0;m<L;m++){
        int h=(2*m+1)*(B/(2*M));
        while(j>0 && in[j-1]<=in[j]+h) --j;
        int a=((I(in[j])+I(j*m)*(B/M))*p[2*m]+D-1)/D;
        int b=((I(in[j])+I(j*(m+1))*(B/M))*p[2*m+1]+D-1)/D;
        #pragma omp simd
        for(int k=0;k<K;k++)
          w[k]=max(w[k],max(a-k*t[2*m],b-k*t[2*m+1]));
    }
    return w;
}

// A second calculation of both groups used in the last pass.
// Exhaust all legal subsets. Rotate arms using the original axes.
int marks[5][32][5];
bool possible[5][32];
void subsets(){
    for(int l=0;l<5;l++)for(int y=1;y<32;y++){
        int d=pop(y);
        possible[l][y]=l && (d<3 || (d==3 && !(l==1 && (y&1)) && !(l==3 && (y&8))));
        if(!l || d!=4)continue;
        int h=__builtin_ctz(31^y);
        for(int j=1;j<5;j++)if(y>>j&1){
            int mask=0;
            for(int k=0;k<5;k++)if(k!=j && (y>>k&1))
                for(int e=0;e<5;e++)if(reorient(axes(l,j),axis[e])==axis[k])mask|=1<<e;
            int f=1;
            while(f<5 && flags[f]!=mask)f++;
            assert(f<5 && f==label[l][h][j]);
            marks[l][y][j]=f;
        }
    }
}
State enumerate(const Node& v,const vector<State>&dp,const vector<V>&w,int wanted){
    State check{};
    for(int y=v.mask;y;y=(y-1)&v.mask){
        V sum{};
        int l=v.incoming;
        for(int b=y;b;b&=b-1){
            int j=__builtin_ctz(unsigned(b));
            auto& a=dp[v.dest[j]][marks[l][y][j]];
            for(int k=0;k<K;k++)sum[k]+=a[k];
        }
        for(int k=0;k<K;k++)check[0][k]=max(check[0][k],sum[k]);
        if(possible[l][y])for(int f=1;f<5;f++)if(wanted>>f&1){
            V t=sum;
            for(int z=y&flags[f];z;z&=z-1){
                int i=v.dest[__builtin_ctz(unsigned(z))];
                for(int k=0;k<K;k++)t[k]+=max(w[i][k]-dp[i][0][k],0);
            }
            for(int k=0;k<K;k++)check[f][k]=max(check[f][k],t[k]);
        }
    }
    return check;
}

void step(const vector<Node>& g,const vector<State>&dp,const vector<V>& w,vector<State>&next,bool verify){
 #pragma omp parallel for schedule(static,1024)
 for(int r=0;r<N;r++){
    const auto& v=g[r]; int l=v.incoming,d=pop(v.mask);
    State a{},b{};
    V full{};
    for(int j=0;j<5;j++)if(v.mask>>j&1){
        int x=v.dest[j];
        a[j]=dp[x][0];
        for(int k=0;k<K;k++){b[j][k]=max(a[j][k],w[x][k]); full[k]+=a[j][k];}
    }
    if(l && d>=4)for(int h=0;h<5;h++)if((v.mask|(1<<h))==31){
       V group{};
       for(int j=0;j<5;j++)if(h!=j){
          auto& child=dp[v.dest[j]][label[l][h][j]];
          for(int k=0;k<K;k++)group[k]+=child[k];
       }
       for(int k=0;k<K;k++)full[k]=max(full[k],group[k]);
    }
    State check;
    if(verify){
       check=enumerate(v,dp,w,need[r]);
       assert(full==check[0]);
    }
    auto& out=next[r];
    out[0]=upper(full);
    if(l==0){continue;}
    int skip=l==1?0:l==3?3:-1;
    for(int f=1;f<5;f++)if(need[r]>>f&1){
       V x{},y{},z{},extra{};
       for(int j=0;j<5;j++){
          const V& e=(flags[f]>>j&1)?b[j]:a[j];
          if(j==skip){extra=e;continue;}
          for(int k=0;k<K;k++){
             int val=e[k];
             z[k]=max(z[k],min(y[k],val));y[k]=max(y[k],min(x[k],val));x[k]=max(x[k],val);
          }
       }
       V marked;
       for(int k=0;k<K;k++)marked[k]=max(extra[k],y[k]+z[k])+x[k];
       if(verify)assert(marked==check[f]);
       out[f]=upper(marked);
       for(int k=0;k<K;k++)out[f][k]=max(out[f][k],out[0][k]);
    }
 }
}
// Bound alpha times the minimum of support lines at integer slope k.
// Alpha=num/den. The result is multiplied by den.
I scaled(const V& out,int k,I num,I den){
 I a=k*den;
 if(a>=(K-1)*num)return num*out[K-1];
 int i=a/num;
 return out[i]*(num-(a-i*num))+out[i+1]*(a-i*num);
}
// Only the final sweep needs to be a certificate. The first three fit w.
#ifdef FINE
constexpr int goal=18*B, floor_price=B/4;
constexpr int horizon=28, fit_depth=28;
constexpr int rates[]={9462,9495,9527,9558,9589,9617,9645,9672,9701,9731,9761,9795,9893};
#else
constexpr int goal=9*B, floor_price=B/8;
constexpr int horizon=26, fit_depth=23;
constexpr int rates[]={9210,9238,9266,9293,9320,9347,9426,9539,9679,9857,9962};
#endif
static_assert(sizeof(rates)/sizeof(rates[0])==horizon-15);
int main(int argc,char**argv){
    assert(argc==3);
    auto g=read_table(argv[1]);init(g,argv[2]);subsets();
    vector<State> a(N),b(N);
    vector<V>w(N);
    for(auto& row:w)row.fill(goal);
    for(int h=1;h<=4;h++){
        bool verify=h==4;
        for(const V& r:w)for(int x:r)assert(floor_price<=x && x<=goal);
        fill(a.begin(),a.end(),State{});
        for(int depth=1;depth<=(verify?horizon:fit_depth);depth++){
            step(g,a,w,b,verify);
            a.swap(b);
            int high=0;
            #pragma omp parallel for reduction(max:high)
            for(int i=0;i<N;i++){
                for(int f=0;f<5;f++)if(!f || (need[i]>>f&1)){
                    const auto& r=a[i][f];
                    assert(r.back()>=0);
                    for(int k=1;k<K;k++)assert(r[k]<=r[k-1]);
                    high=max(high,r[0]);
                }
            }
            assert(high<limit*B);
            if(verify && depth>=16){
                int rate=rates[depth-16];
                I margin=INT64_MAX;
                #pragma omp parallel for reduction(min:margin)
                for(int i=0;i<N;i++)for(int k=0;k<K;k++){
                    // Interpolate at slope k*rate/10000 for an upper line.
                    int j=k*rate/10000,d=k*rate-10000*j;
                    assert(rate>0 && rate<10000 && 0<=j && j+1<K);
                    auto& q=a[i][0];
                    I gap=I(rate)*w[i][k]-I(10000-d)*q[j]-I(d)*q[j+1];
                    margin=min(margin,gap);
                }
                assert(margin>=0);
                cout<<"horizon "<<depth<<" rate "<<rate<<"/10000 minimum slack "<<margin<<endl;
            }
        }
        if(verify)break;
        int high=0;
        for(auto& row:a)high=max(high,row[0][0]);
        assert(0<high && high<limit*B);
        for(int i=0;i<N;i++)for(int k=0;k<K;k++){
            I z=(scaled(a[i][0],k,goal,high)+high-1)/high;
            assert(z>=0 && z<=goal);
            w[i][k]=max(floor_price,int(z));
        }
        cout<<"proposal "<<h<<" peak "<<high<<endl;
    }
    cout<<"All subset comparisons and return inequalities PASS"<<endl;
}
