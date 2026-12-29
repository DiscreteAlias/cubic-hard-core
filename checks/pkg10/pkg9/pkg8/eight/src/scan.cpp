#include "index.hpp"
#include <immintrin.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <iomanip>
using LL=long long;
using Pair=array<Mass,2>;
using Law=array<array<float,10>,2>;
using Nine=array<int,9>;
using VI=__m512i;using V=__m512d;using W=__m512;
template<class T> const T* mapping(string name,size_t len){
 int f=open(name.c_str(),O_RDONLY);struct stat b{};
 assert(f>=0&&!fstat(f,&b)&&b.st_size==len*sizeof(T));
 void *x=mmap(NULL,b.st_size,PROT_READ,MAP_SHARED,f,0);
 assert(x!=MAP_FAILED);close(f);return (const T*)x;
}
const int total=70827327,nn=18351968;
const double tol=1e-10;
struct Data:Sym{
 const Block *e;const Pair *m;const Law *y;const U *extra;const Oct *o;
 double p[10],d[10];vector<U> gates[63];
 void init(){
    e=mapping<Block>("work/next",3762176);
    #ifdef REFIT
    m=mapping<Pair>("work/refit.mass",nn);
    #else
    m=mapping<Pair>("work/mass",nn);
    #endif
    y=mapping<Law>("work/law",nn);
    extra=mapping<U>("work/additions",total);
    o=mapping<Oct>("scratch/eight.bin",total);
    #ifdef REFIT
    auto t=readfile<double>("work/refit.par");
    #else
    auto t=readfile<double>("scratch/trial.par");
    #endif
    assert(t.size()==20);
    for(int k=0;k<10;k++){
        p[k]=t[k];d[k]=t[10+k];assert(p[k]>0&&p[k]<1&&abs(d[k])<10);
    }
    for(int i=0;i<62;i++)if(dist(this->V[i])==3)for(auto dir:this->V)if(dist(dir)==1){
        Site a;for(int j=0;j<3;j++)a[j]=this->V[i][j]+dir[j];
        if(dist(a)==4){
            U b=0;for(int j=0;j<62;j++)if(dist(a,this->V[j])==1)b|=bit[j];
            gates[i].push_back(b);
        }
    }
 }
 bool closed(int q,U vacant,U occupied)const{
    U seen=bit[q],todo=seen,exclude=vacant|occupied;
    for(U b=occupied;b;b&=b-1)exclude|=nbr[countr_zero(b)];
    assert(!(seen&exclude));
    while(todo){
        int i=countr_zero(todo);todo&=todo-1;
        for(U g:gates[i])if(!(g&occupied))return false;
        U a=nbr[i]&~(exclude|seen);seen|=a;todo|=a;
    }
    return true;
 }
};
Data T;
inline VI exch(VI x){return _mm512_shuffle_epi32(x,_MM_PERM_BADC);}
inline V flip(V x){return _mm512_permute_pd(x,0x55);}
inline VI minusI(VI a,VI b){return _mm512_sub_epi64(a,exch(b));}
inline V score(VI x){
  // Input (p_l,p_u,d_l,d_u) twice, output (-s_l,s_u) for root 0,1,free,1.
  VI f=_mm512_add_epi64(x,_mm512_shuffle_i64x2(x,x,0x4e));
  VI n=_mm512_permutex2var_epi64(x,_mm512_setr_epi64(2,3,6,7,10,11,6,7),f);
  n=_mm512_mask_sub_epi64(n,0x55,_mm512_setzero_si512(),n);
  VI l=_mm512_permutex2var_epi64(x,_mm512_setr_epi64(0,0,4,4,8,8,4,4),f);
  VI h=_mm512_permutex2var_epi64(x,_mm512_setr_epi64(1,1,5,5,9,9,5,5),f);
  VI z=_mm512_setzero_si512();
  VI b=_mm512_mask_blend_epi64(_mm512_cmpgt_epi64_mask(n,z),h,l);
  auto illegal=_mm512_cmpeq_epi64_mask(h,z),unc=_mm512_cmple_epi64_mask(l,z);
  auto den=_mm512_mask_set1_epi64(b,unc,1);
  V r=_mm512_div_pd(_mm512_cvtepi64_pd(n),_mm512_cvtepi64_pd(den));
  r=_mm512_mask_mov_pd(r,unc,_mm512_set1_pd(80.));
  r=_mm512_min_pd(_mm512_set1_pd(80.),_mm512_max_pd(r,_mm512_set1_pd(-80.)));
  return _mm512_mask_mov_pd(r,illegal,_mm512_set1_pd(-1000.));
}
struct Stats{
 LL count=0,ind=0,lo=0,hi=0,bad=0,pend=0,zeros=0,zlab=0,peak=0;
 double high=0,low=1;
 void merge(const Stats&u){
    count+=u.count;ind+=u.ind;lo+=u.lo;hi+=u.hi;bad+=u.bad;pend+=u.pend;zeros+=u.zeros;zlab+=u.zlab;peak+=u.peak;
    high=max(high,u.high);low=min(low,u.low);
 }
};
inline W get(int key,int r){return _mm512_mask_loadu_ps(_mm512_set1_ps(.1f),1023,T.y[key][r].data());}
inline W mul(W x,float y){return _mm512_mul_ps(x,_mm512_set1_ps(y));}
inline Mass ninth(const Nine&s,const unsigned *ids,int r){
    W a[9];for(int i=0;i<9;i++)a[i]=get(ids[511^(1<<i)]>>6,r);
    W lo=_mm512_setzero_ps(),hi=_mm512_set1_ps(1);
    for(int i=1;i<9;i++)for(int j=0;j<i;j++){
        const int u=1<<i,v=1<<j;
        W z=get(ids[511^u^v]>>6,r);
        W c=_mm512_div_ps(a[i]*a[j],z);
        if(T.sign[s[i]]!=T.sign[s[j]]){hi=_mm512_min_ps(hi,c);continue;}
        lo=_mm512_max_ps(lo,c);
        for(int k=0;k<9;k++)if(k!=j&&k!=i){
            const int b=1<<k;
            W x=get(ids[511^u^b]>>6,r)-a[i];
            W y=get(ids[511^v^b]>>6,r)-a[j];
            W d=get(ids[511^u^v^b]>>6,r)-z;
            W q=_mm512_div_ps(x*y,d);
            W h=mul(a[k],1.f+0x1p-18f)-mul(q,1.f-0x1p-18f);
            hi=_mm512_min_ps(hi,h);
        }
    }
    alignas(64) float l[16],h[16];
    _mm512_store_ps(l,mul(lo,1.f-0x1p-19f));_mm512_store_ps(h,mul(hi,1.f+0x1p-19f));
    double pl=0,ph=0,dl=0,dh=0;
    for(int i=0;i<10;i++){
       assert(0<l[i]&&l[i]<=h[i]&&h[i]<.1);
       pl+=T.p[i]*l[i];ph+=T.p[i]*h[i];dl+=T.d[i]*(T.d[i]<0?h[i]:l[i]);dh+=T.d[i]*(T.d[i]<0?l[i]:h[i]);
    }
    Mass m{I(pl*unit)-1000,I(ph*unit)+1000,I(dl*unit)-1000,I(dh*unit)+1000};
    assert(m.h<=unit&&m.l>=0&&m.a>=-unit&&m.b<=unit&&m.a<=m.b);
    return m;
}

#ifdef REFIT
static constexpr double cutoff=.999705;
#else
static constexpr double cutoff=.99980;
#endif
struct Context{
   Nine s;int width=9;int prefix,last;unsigned errors;
   U whole,filled[512];int stab[48],n=-1;
   int status=0,q=0,pattern=0;double mx=0;
   void setup(){
     if(n>=0)return;
     n=0;filled[0]=0;
     for(int h=0;h<width;h++)for(int j=0;j<1<<h;j++)filled[j+(1<<h)]=filled[j]|T.bit[s[h]];
     whole=filled[(1<<width)-1];
     for(int h=0;h<48;h++)if(T.image(whole,h)==whole)stab[n++]=h;
     assert(n>0&&48%n==0);
   }
   __attribute__((noinline)) void issue(Stats&z,int j,int k,int r,double lhs,double rhs){
      setup();int ask=k==9?62:s[k];
      double l=-lhs-tol,h=rhs+tol;
      if(l<=0&&h>=0){
         U vac=(whole^filled[j])|(r==0?T.root:0),occ=(filled[j]&~T.bit[ask])|(r==1?T.root:0);
         if(T.closed(ask,vac,occ)){
            int f=0;
            for(int i=0;i<n;i++){
                int g=stab[i];if(T.act[g][ask]==ask&&T.image(filled[j],g)==filled[j])f++;
            }
            z.zeros+=f*(48/n);z.zlab+=48/n;return;
         }
      }
      if(l<=0)errors|=1;
      if(h>=1)errors|=2;
      if(l>1||h<0){
        errors|=4;
        printf("fail %d %d %d %d %d %.16g %.16g\n",prefix,last,r,ask,j,l,h);
      }
      if(h>=cutoff)printf("near %d %d %d %d %d %.17g %.17g\n",prefix,last,r,ask,j,l,h);
      if(h>mx){mx=h;status=r;q=ask;pattern=j;}
   }
};
inline void checkEdge(Context&c,Stats&z,V x,int j,int k,V &best,V lim){
   unsigned m=_mm512_mask_cmp_pd_mask(63,x,lim,_CMP_GE_OQ);
   if(__builtin_expect(m!=0,0)){
      while(m){
          int r=countr_zero(m)/2;m&=~(3u<<(2*r));
          c.issue(z,j,k,r,x[2*r],x[2*r+1]);
          x=_mm512_mask_mov_pd(x,3u<<(2*r),_mm512_set1_pd(-1000));
      }
   }
   best=_mm512_max_pd(best,x);
}
inline void transfer(VI*x){
  for(int b=1;b<256;b*=2)for(int u=0;u<256;u+=2*b)
      for(int i=u;i<u+b;i++)x[i]=minusI(x[i],x[i+b]);
}
struct Work{
    alignas(64) VI a[256],b[256];
    alignas(64) V value[512];
    alignas(64) unsigned ids[512];
    Context ctx;
    U seen,ban;
    void load(int i){
        auto v=T.o[i];ctx.prefix=i;ids[0]=64;seen=0;ban=0;
        for(int j=0;j<8;j++){
           int x=v[j];ctx.s[j]=x;seen|=T.bit[x];ban|=T.nbr[x];
           int b=1<<j;
           for(int k=0;k<b;k++)ids[k+b]=T.follow(T.e,ids[k],x);
        }
        for(int k=0;k<256;k++)a[k]=_mm512_load_si512(T.m+(ids[k]>>6));
        transfer(a);
    }
    void scan(int s,Stats&z,const Pair *direct=nullptr){
        ctx.last=s;ctx.s[8]=s;ctx.errors=0;ctx.mx=0;ctx.n=-1;z.count++;
        for(int k=0;k<255;k++){
           unsigned h=ids[k];
           ids[256+k]=T.e[h>>6][T.act[h&63][s]];
        }
        for(int k=0;k<255;k++)b[k]=_mm512_load_si512(T.m+(ids[256+k]>>6));
        const bool ind=!((seen|T.bit[s])&(ban|T.nbr[s]));
        if(ind){
           z.ind++;
           Pair v{};
           if(direct)v=*direct;
           else{
              v[0]=ninth(ctx.s,ids,0);
              if(!((ban|T.nbr[s])&T.root))v[1]=ninth(ctx.s,ids,1);
           }
           b[255]=_mm512_loadu_si512(&v);
        }else{assert(!direct);b[255]=_mm512_setzero_si512();}
        transfer(b);
        V lim=_mm512_setr_pd(-tol,cutoff-tol,-tol,cutoff-tol,-tol,cutoff-tol,-tol,cutoff-tol);
        V best=_mm512_set1_pd(-1000.);
        for(int j=0;j<256;j++){
            auto u=b[j];value[j]=score(minusI(a[j],u));value[256+j]=score(u);
        }
        for(int j=0;j<512;j++){
           V v=value[j];
           double l=v[2]+v[1],h=v[3]+v[0];
           if(__builtin_expect(l>=-tol||h>=cutoff-tol,0))ctx.issue(z,j,9,3,l,h);
           else{z.low=min(z.low,-l-tol);z.high=max(z.high,h+tol);}
        }
        for(int k=0;k<9;k++){
            int q=1<<k;
            if(T.sign[ctx.s[k]]>0){
                for(int h=0;h<512;h+=2*q)for(int j=h;j<h+q;j++)
                    checkEdge(ctx,z,value[j+q]+flip(value[j]),j+q,k,best,lim);
            }else{
                for(int h=0;h<512;h+=2*q)for(int j=h;j<h+q;j++)
                    checkEdge(ctx,z,value[j]+flip(value[j+q]),j+q,k,best,lim);
            }
        }
        for(int j=0;j<6;j+=2){z.low=min(z.low,-best[j]-tol);z.high=max(z.high,best[j+1]+tol);}
        if(ctx.errors||ctx.mx>=cutoff){
           printf("row %d %d %d %d %d %d %d %.16g\n",ctx.prefix,s,ind,ctx.errors,ctx.status,ctx.q,ctx.pattern,ctx.mx);
           z.pend+=ctx.errors!=0;z.lo+=!!(ctx.errors&1);z.hi+=!!(ctx.errors&2);z.bad+=!!(ctx.errors&4);z.peak+=ctx.mx>=cutoff;
        }
    }
};
using Key=array<int,2>;
#ifndef MIXED
int main(int argc,char**argv){
    double start=omp_get_wtime();T.init();
    int step=argc>=2?atoi(argv[1]):1,beg=argc>=3?atoi(argv[2]):0,end=argc>=4?atoi(argv[3]):total;
    assert(step>0&&beg>=0&&beg<end&&end<=total);
    vector<Key>L;vector<Pair> extra;
    bool edited=argc>=5;
    if(edited){
        L=readfile<Key>(string(argv[4])+".idx");extra=readfile<Pair>(string(argv[4])+".H");
        assert(L.size()==extra.size());
        for(int j=0;j<L.size();j++){
             auto [u,s]=L[j];assert(u>=0&&u<total&&s>=0&&s<62&&(T.extra[u]&T.bit[s]));
             if(j)assert(L[j-1]<L[j]);
             for(auto v:extra[j])assert(v.l>=0&&v.h<=unit&&v.l<=v.h&&v.a>=-unit&&v.a<=v.b&&v.b<=unit);
        }
        end=L.size();assert(beg==0&&step==1);
    }
    Stats z;
    int width=(1<<17)*min(step,512);
    for(int f=beg;f<end;f+=width){
        int g=min(f+width,end);
        #pragma omp parallel
        {
           Work w;Stats u;
           #pragma omp for schedule(dynamic,32)
           for(int i=f;i<g;i+=step){
              if(edited){auto [j,x]=L[i];w.load(j);w.scan(x,u,&extra[i]);continue;}
              U t=T.extra[i];if(!t)continue;
              w.load(i);
              for(;t;t&=t-1)w.scan(countr_zero(t),u);
           }
           #pragma omp critical
           z.merge(u);
        }
        cerr<<"at "<<g<<" time "<<omp_get_wtime()-start<<" shapes "<<z.count<<" ind "<<z.ind<<" issues "<<z.pend<<" low "<<z.lo<<" high "<<z.hi<<" fail "<<z.bad<<" peaks "<<z.peak<<endl;
        fflush(stdout);
    }
    cout<<setprecision(16)<<"summary "<<step<<" "<<beg<<" "<<end<<" "<<edited<<" total "<<z.count<<" independent "<<z.ind<<" pending "<<z.pend<<" lower "<<z.lo<<" upper "<<z.hi<<" fail "<<z.bad<<" peaks "<<z.peak<<" zero_times48 "<<z.zeros<<" zero_labels "<<z.zlab<<" other "<<z.low<<" "<<z.high<<endl;
}

#endif
