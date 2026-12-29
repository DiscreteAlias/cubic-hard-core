// Ten-site extension of the checked eight-pin index and responses.
#define REFIT
#define MIXED
#include "../../eight/src/scan.cpp"
#include <memory>
using Ten=array<int,10>;using Box=array<Pair,11>;using Key10=array<int,3>;
constexpr int FULL=1023;
#ifndef SCREEN
#define SCREEN 0.99984
#endif
constexpr double ceiling10=SCREEN;
struct Trace {
 LL count=0,ind=0,rootfree=0,over=0,under=0,unclear=0,fail=0,close=0;
 LL zero=0,labels=0,inc=0,fills=0,first=0;
 void add(const Trace&b){
  count+=b.count;ind+=b.ind;rootfree+=b.rootfree;over+=b.over;under+=b.under;
  unclear+=b.unclear;fail+=b.fail;close+=b.close;zero+=b.zero;labels+=b.labels;
  inc+=b.inc;fills+=b.fills;first+=b.first;
 }
 void print(ostream &o)const{
  o<<" total "<<count<<" independent "<<ind<<" rootopen "<<rootfree<<" pending "<<unclear
   <<" low "<<under<<" high "<<over<<" fail "<<fail<<" peaks "<<close<<" zero_x48 "<<zero<<" labels "<<labels
   <<" with9 "<<inc<<" calls "<<fills<<" prefixes "<<first<<endl;
 }
};
struct Perm {
 U early[63][48]{};
 unsigned char inv[63][48]{};
 Perm(){for(int j=0;j<48;j++)for(int k=0;k<62;k++){
    int x=T.act[j][k];inv[x][j]=k;
    for(int l=x+1;l<62;l++)early[l][j]|=T.bit[k];
 }}
};
const Perm perm;
inline bool earlier(U a,U b){return a!=b && (a&T.bit[countr_zero(a^b)]);}
struct Prefix {
 U mask,imgs[48];
 int parent;
 void init(int p){
    parent=p;mask=0;
    for(int h=0;h<8;h++)mask|=T.bit[T.o[p][h]];
    for(int h=0;h<48;h++)imgs[h]=T.image(mask,h);
 }
 U allowed(int s){
   if(s>=61)return 0;
   U z=T.root-T.bit[s+1],w=mask|T.bit[s];
   for(int h=1;h<48&&z;h++){
      U y=imgs[h]|T.sym[h][s];
      if(y==w){
         for(U p=z;p;p&=p-1){int j=countr_zero(p);if(T.act[h][j]<j)z^=T.bit[j];}
      }else{
         int l=countr_zero(y^w);assert(w&T.bit[l]);
         z&=~perm.early[l][h];int k=perm.inv[l][h];
         if((z&T.bit[k])&&earlier(y|T.sym[h][k],w|T.bit[k]))z^=T.bit[k];
      }
   }
   return z;
 }
};
struct Span{W l,h;};
inline Span padded(W lo,W hi){
    return {mul(lo,1.f-0x1p-19f),mul(hi,1.f+0x1p-19f)};
}
inline Mass combine(Span x){
    alignas(64) float a[16],b[16];
    _mm512_store_ps(a,x.l);_mm512_store_ps(b,x.h);
    double pl=0,ph=0,dl=0,dh=0;float largest=0;
    for(int i=0;i<10;i++){
       assert(0<a[i]&&a[i]<=b[i]&&b[i]<.1f);
       largest=max(largest,b[i]);pl+=T.p[i]*a[i];ph+=T.p[i]*b[i];dl+=T.d[i]*(T.d[i]<0?b[i]:a[i]);dh+=T.d[i]*(T.d[i]<0?a[i]:b[i]);
    }
    I gap=2+I(2048.*largest);
    Mass m{I(pl*unit)-gap,I(ph*unit)+gap,I(dl*unit)-gap,I(dh*unit)+gap};
    assert(m.h<=unit&&m.a>=-unit&&m.b<=unit&&m.a<=m.b);
    return m;
}
struct Terms {
   Ten s;
   const unsigned *ids[4];
   inline W raw(int absent,int r) const{
      return get(ids[3^(absent>>8)][255^(absent&255)]>>6,r);
   }
   Span nine(int hole,int r) const{
      int u=1<<hole;
      W a[10],b[10][10];
      W lo=_mm512_setzero_ps(),hi=_mm512_set1_ps(1);
      for(int i=0;i<10;i++)if(i!=hole){
         a[i]=raw(u|(1<<i),r);
         for(int j=0;j<i;j++)if(j!=hole)b[i][j]=b[j][i]=raw(u|(1<<i)|(1<<j),r);
      }
      for(int i=1;i<10;i++)if(i!=hole)for(int j=0;j<i;j++)if(j!=hole){
         W z=b[i][j];
         W c=_mm512_div_ps(a[i]*a[j],z);
         if(T.sign[s[i]]!=T.sign[s[j]]){hi=_mm512_min_ps(hi,c);continue;}
         lo=_mm512_max_ps(lo,c);
         int p=u|(1<<i)|(1<<j);
         for(int k=0;k<10;k++)if(!(p&(1<<k))){
            W x=b[i][k]-a[i],y=b[j][k]-a[j],d=raw(p|(1<<k),r)-z;
            W q=_mm512_div_ps(x*y,d);
            W h=mul(a[k],1.f+0x1p-18f)-mul(q,1.f-0x1p-18f);
            hi=_mm512_min_ps(hi,h);
         }
      }
      return padded(lo,hi);
   }
   Span ten(const Span* a,int r)const{
     W b[10][10];
     for(int i=1;i<10;i++)for(int j=0;j<i;j++)b[i][j]=b[j][i]=raw((1<<i)|(1<<j),r);
     W lo=_mm512_setzero_ps(),hi=_mm512_set1_ps(1);
     for(int i=1;i<10;i++)for(int j=0;j<i;j++){
        W z=b[i][j];
        if(T.sign[s[i]]!=T.sign[s[j]]){
            hi=_mm512_min_ps(hi,_mm512_div_ps(a[i].h*a[j].h,z));
            continue;
        }
        lo=_mm512_max_ps(lo,_mm512_div_ps(a[i].l*a[j].l,z));
        int p=(1<<i)|(1<<j);
        for(int k=0;k<10;k++)if(!(p&(1<<k))){
           W x=mul(b[i][k],1.f-0x1p-21f)-a[i].h;
           W y=mul(b[j][k],1.f-0x1p-21f)-a[j].h;
           W d=raw(p|(1<<k),r)-z;
           W q=_mm512_div_ps(_mm512_max_ps(x,_mm512_setzero_ps())*_mm512_max_ps(y,_mm512_setzero_ps()),d);
           W h=mul(a[k].h,1.f+0x1p-19f)-mul(q,1.f-0x1p-18f);
           hi=_mm512_min_ps(hi,h);
        }
     }
     return padded(lo,hi);
   }
};


struct Event {
    Ten x;int i;
    int sym[48],n=-1;
    U mask,all[1024];
    unsigned errors;bool high;double best;
    void init(){
       if(n>=0)return;
       n=0;all[0]=0;
       for(int t=0;t<10;t++)for(int b=0;b<(1<<t);b++)all[b|(1<<t)]=all[b]|T.bit[x[t]];
       mask=all[FULL];for(int k=0;k<48;k++)if(T.image(mask,k)==mask)sym[n++]=k;
       assert(n>0&&48%n==0);
    }
    __attribute__((noinline)) void record(Trace&z,int occ,int pos,int r,double l,double h){
       init();int q=pos==10?62:x[pos];
       if(l<=0&&h>=0){
          U vac=(mask^all[occ])|(r==0?T.root:0),on=(all[occ]&~T.bit[q])|(r==1?T.root:0);
          if(T.closed(q,vac,on)){
              int f=0;
              for(int j=0;j<n;j++){int g=sym[j];f+=T.act[g][q]==q&&T.image(all[occ],g)==all[occ];}
              z.zero+=f*(48/n);z.labels+=48/n;return;
          }
       }
       if(l<=0)errors|=1;
       if(h>=1)errors|=2;
       if(l>1||h<0){
          errors|=4;printf("fail %d %d %d %d %d %d %.16g %.16g\n",i,x[8],x[9],r,q,occ,l,h);
       }
       if(h>=ceiling10){
          high=true;printf("near %d %d %d %d %d %d %.16g %.16g\n",i,x[8],x[9],r,q,occ,l,h);
       }
       best=max(best,h);
    }
};
using Sm=__m256;
inline Sm simple(VI x){
   VI f=_mm512_add_epi64(x,_mm512_shuffle_i64x2(x,x,0x4e));
   VI n=_mm512_permutex2var_epi64(x,_mm512_setr_epi64(2,3,6,7,10,11,6,7),f);
   VI z=_mm512_setzero_si512();
   n=_mm512_mask_sub_epi64(n,0x55,z,n);
   VI l=_mm512_permutex2var_epi64(x,_mm512_setr_epi64(0,0,4,4,8,8,4,4),f);
   VI h=_mm512_permutex2var_epi64(x,_mm512_setr_epi64(1,1,5,5,9,9,5,5),f);
   VI b=_mm512_mask_blend_epi64(_mm512_cmpgt_epi64_mask(n,z),h,l);
   auto illegal=_mm512_cmpeq_epi64_mask(h,z),unc=_mm512_cmple_epi64_mask(l,z);
   auto den=_mm512_mask_set1_epi64(b,unc,1);
   Sm d=_mm512_cvtepi64_ps(den);
   Sm v=_mm256_div_ps(_mm512_cvtepi64_ps(n),d);
   v=_mm256_mask_mov_ps(v,unc,_mm256_set1_ps(5.f));
   v=_mm256_max_ps(_mm256_set1_ps(-5.f),_mm256_min_ps(v,_mm256_set1_ps(5.f)));
   return _mm256_mask_mov_ps(v,illegal,_mm256_set1_ps(-1000.f));
}
constexpr double cushion=0.000003;
struct Grid {
 alignas(64) Sm v[1024];
 Event e;
 Trace *z;
 void scores(VI*A,VI*B,VI*C,VI*D){
   for(int j=0;j<256;j++){
      VI d=D[j],c=minusI(C[j],d),b=minusI(B[j],d),a=minusI(minusI(A[j],B[j]),c);
      v[j]=simple(a);v[j+256]=simple(b);v[j+512]=simple(c);v[j+768]=simple(d);
   }
 }
 __attribute__((noinline)) void check(int j,int k,int r){
    int occ=k==10?j:j|(1<<k),a=occ,b=k==10?j:j&~(1<<k);
    int u=k==10?1:r,t=k==10?0:r;
    if(k!=10&&T.sign[e.x[k]]<0)swap(a,b);
    double l=-double(v[a][2*u])-v[b][2*t+1],h=double(v[a][2*u+1])+v[b][2*t];
    if(l < -100||h < -100)return;
    if(l<=cushion || h>=ceiling10-cushion)
        e.record(*z,occ,k,r,l-cushion,h+cushion);
 }
 __attribute__((noinline)) void exception(int j,int k,int mask){
   for(int i=0;i<2;i++)for(int r=0;r<3;r++)
      if(mask&(3<<(8*i+2*r)))check(j+i,k,r);
 }
 void scan(){
    W lim=_mm512_setr_ps(-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,1e25f,1e25f,
                         -4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,1e25f,1e25f);
    for(int j=0;j<1024;j+=2){
       W a=_mm512_load_ps(&v[j]);
       W x=_mm512_permute_ps(a,0x4e)+_mm512_permute_ps(a,0xb1);
       int m=_mm512_cmp_ps_mask(x,lim,_CMP_GE_OQ)&0x303;
       if(m&3)check(j,10,3);
       if(m&768)check(j+1,10,3);
       W y=a+_mm512_permute_ps(_mm512_shuffle_f32x4(a,a,0x4e),0xb1);
       int h=_mm512_cmp_ps_mask(y,lim,_CMP_GE_OQ)&(T.sign[e.x[0]]>0?0x3f00:0x3f);
       if(h)exception(j,0,h);
    }
    for(int k=1;k<10;k++){
       int d=1<<k;bool pos=T.sign[e.x[k]]>0;
       for(int t=0;t<1024;t+=2*d){
          auto *a=v+t+(pos?d:0),*b=v+t+(pos?0:d);
          for(int j=0;j<d;j+=2){
             W y=_mm512_load_ps(a+j)+_mm512_permute_ps(_mm512_load_ps(b+j),0xb1);
             int mask=_mm512_cmp_ps_mask(y,lim,_CMP_GE_OQ);
             if(__builtin_expect(mask!=0,0))exception(t+j,k,mask);
          }
       }
    }
 }
};
#ifdef COMPACT
#include "compact.hpp"
#else
using Compact=Grid;
#endif
struct Slab {
  alignas(64) unsigned id[256];
  alignas(64) VI mass[256];
  bool ready;
  Span cap[2];
};
struct Sweep : Terms {
  Slab raw0,side[62],pair;
  U base,adj;
  Compact g;
  void init(int p){
     raw0.id[0]=64;adj=base=0;
     for(int i=0;i<8;i++){
        int x=s[i]=T.o[p][i];int b=1<<i;base|=T.bit[x];adj|=T.nbr[x];
        for(int j=0;j<b;j++)raw0.id[j+b]=T.follow(T.e,raw0.id[j],x);
     }
     for(int j=0;j<256;j++)raw0.mass[j]=_mm512_load_si512(T.m+(raw0.id[j]>>6));
     transfer(raw0.mass);ids[0]=raw0.id;
     for(auto &x:side)x.ready=false;
     g.e.i=p;
  }
  void slab(int p,int bit,Trace& z,const Box *edit){
     auto &a=side[p];ids[bit]=a.id;
     if(a.ready&&!edit)return;
     a.ready=true;
     for(int j=0;j<255;j++){
       unsigned k=a.id[j]=T.follow(T.e,raw0.id[j],p);
       a.mass[j]=_mm512_load_si512(T.m+(k>>6));
     }
     int hole=bit==1?9:8;
     Pair v{};
     if(!((base|T.bit[p])&(adj|T.nbr[p]))){
        if(edit)v=(*edit)[hole];
        else for(int r=0;r<2;r++)if(!r||!((adj|T.nbr[p])&T.root)){
           a.cap[r]=nine(hole,r);
           v[r]=combine(a.cap[r]);z.fills++;
        }
     }
     a.mass[255]=_mm512_loadu_si512(&v);transfer(a.mass);
  }
  void run(int u,int v,Trace&z,const Box *edit=nullptr){
     s[8]=u;s[9]=v;z.count++;
     slab(u,1,z,edit);slab(v,2,z,edit);ids[3]=pair.id;
     for(int k=0;k<255;k++){
        if(__builtin_expect(popcount(unsigned(k))==7,0))continue;
        unsigned x=ids[1][k];
        auto code=pair.id[k]=T.e[x>>6][T.act[x&63][v]];
        pair.mass[k]=_mm512_load_si512(T.m+(code>>6));
     }
     U full=base|T.bit[u]|T.bit[v],nbor=adj|T.nbr[u]|T.nbr[v],overlap=full&nbor;
     bool independent=!overlap;int block=!!(nbor&T.root);
     z.ind+=independent;z.rootfree+=independent&&!block;
     int any=0;Span ar[2][10];
     for(int i=0;i<8;i++){
        Pair w{};int q=255^(1<<i);
        if(independent||!(overlap&~(T.bit[s[i]]|T.nbr[s[i]]))){
          U smaller=full^T.bit[s[i]];
          // An uncovered edge may join two different neighbors of the deleted
          // vertex only if there is a triangle, impossible in the cubic graph.
          any++;
          if(edit)w=(*edit)[i];
          else for(int r=0;r<2;r++)if(!r||!(smaller&T.nbr[62])){
             ar[r][i]=nine(i,r);z.fills++;
             w[r]=combine(ar[r][i]);
          }
        }
        pair.mass[q]=_mm512_loadu_si512(&w);
     }
     z.inc+=any||!(base&adj)&&(!(adj&T.bit[u])||!(adj&T.bit[v]));
     Pair top{};
     if(independent){
        if(edit)top=(*edit)[10];
        else for(int r=0;r<2;r++)if(!r||!block){
           ar[r][8]=side[v].cap[r];ar[r][9]=side[u].cap[r];
           top[r]=combine(ten(ar[r],r));
        }
     }
     pair.mass[255]=_mm512_loadu_si512(&top);
     transfer(pair.mass);
     auto &e=g.e;e.n=-1;e.x=s;e.high=false;e.errors=0;e.best=0;
     g.z=&z;
     #ifdef COMPACT
     if(overlap)g.packed(raw0.mass,side[u].mass,side[v].mass,pair.mass,_pext_u64(overlap,full));
     else
     #endif
     {g.scores(raw0.mass,side[u].mass,side[v].mass,pair.mass);g.scan();}
     if(e.errors||e.high){
        z.under+=!!(e.errors&1);z.over+=!!(e.errors&2);z.close+=e.high;z.unclear+=!!e.errors;z.fail+=!!(e.errors&4);
        printf("row %d %d %d %d %d %.16g\n",e.i,u,v,independent,e.errors,e.best);
     }
  }
};


#ifndef SUBROUTINE
int main(int argc,char**argv){
  double start=omp_get_wtime();T.init();Trace z;
  U layer=0;for(int i=0;i<62;i++)if(dist(T.V[i])==3)layer|=T.bit[i];
  int step=argc>1?atoi(argv[1]):1,begin=argc>2?atoi(argv[2]):0,end=argc>3?atoi(argv[3]):total;
  bool direct=argc>4;
  const Key10* test=nullptr;const Box* exact=nullptr;
  assert(begin>=0&&end<=total&&step>0&&begin<end);
  if(direct){
     assert(step==1&&begin==0);
     string base=argv[4];struct stat info;
     assert(!stat((base+".idx").c_str(),&info)&&info.st_size%12==0);
     end=info.st_size/12;test=mapping<Key10>(base+".idx",end);
     exact=mapping<Box>(base+".box",end);
  }
  int width=min(step,256)*32768;
  for(int beg=begin;beg<end;beg+=width){
      int last=min(beg+width,end);
      #pragma omp parallel
      {
        auto w=make_unique<Sweep>();Trace z0;Prefix g;
        #pragma omp for schedule(dynamic,16)
        for(int i=beg;i<last;i+=step){
            if(direct){
               auto [p,a,b]=test[i];if(i)assert(test[i-1]<test[i]);
               g.init(p);assert(T.extra[p]&T.bit[a]);assert(g.allowed(a)&T.bit[b]);
               w->init(p);w->run(a,b,z0,exact+i);continue;
            }
            U m=T.extra[i]&~T.bit[61];if(!m)continue;
            g.init(i);bool init=false;
            #if MODE==1
            if(g.mask&~layer)continue;
            m&=layer;
            #endif
            #if MODE>=2
            U adj=0;for(U b=g.mask;b;b&=b-1)adj|=T.nbr[countr_zero(b)];
            #if MODE==2
            if(adj&g.mask)continue;
            m&=~adj;
            #endif
            #endif
            for(;m;m&=m-1){
               int a=countr_zero(m);U allowed=g.allowed(a);
               #if MODE==1
               allowed&=layer;
               #elif MODE==2
               allowed&=~(adj|T.nbr[a]);
               if(!((g.mask|T.bit[a])&~layer))allowed&=~layer;
               #elif MODE==3
               if(!(adj&(g.mask|T.bit[a])))allowed&=(adj|T.nbr[a]);
               #endif
               if(allowed&&!init){w->init(i);init=true;z0.first++;}
               for(;allowed;allowed&=allowed-1){
                  int b=countr_zero(allowed);
                  w->run(a,b,z0);
               }
            }
        }
        #pragma omp critical
        z.add(z0);
      }
      fflush(stdout);cerr<<"at "<<last<<" seconds "<<omp_get_wtime()-start;z.print(cerr);
  }
  cout<<"summary "<<step<<" "<<begin<<" "<<end<<" "<<direct;z.print(cout);
}
#endif

