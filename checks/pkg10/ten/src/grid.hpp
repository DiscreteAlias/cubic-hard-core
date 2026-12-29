struct Event11 {
    Sites11 x;
    int sym[48],n=-1;
    U mask,all[2048];
    unsigned errors;bool high;double best;
    void init(){
       if(n>=0)return;
       n=0;all[0]=0;
       for(int t=0;t<11;t++)for(int b=0;b<(1<<t);b++)all[b|(1<<t)]=all[b]|T.bit[x[t]];
       mask=all[2047];for(int k=0;k<48;k++)if(T.image(mask,k)==mask)sym[n++]=k;
       assert(n>0&&48%n==0);
    }
    __attribute__((noinline)) void record(Trace&z,int occ,int pos,int r,double l,double h){
       init();int q=pos==11?62:x[pos];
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
          errors|=4;printf("fail %llu %d %d %d %.16g %.16g\n",(unsigned long long)mask,r,q,occ,l,h);
       }
       if(h>=ceiling10){
          high=true;
#ifndef SILENT_NEAR
          printf("near %llu %d %d %d %.16g %.16g\n",(unsigned long long)mask,r,q,occ,l,h);
#endif
       }
       best=max(best,h);
    }
};
struct Grid11 {
 alignas(64) Sm v[2048];
 Event11 e;
 Trace *z;
 __attribute__((noinline)) void check(int j,int k,int r){
    int occ=k==11?j:j|(1<<k),a=occ,b=k==11?j:j&~(1<<k);
    int u=k==11?1:r,t=k==11?0:r;
    if(k!=11&&T.sign[e.x[k]]<0)swap(a,b);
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
    for(int j=0;j<2048;j+=2){
       W a=_mm512_load_ps(&v[j]);
       W x=_mm512_permute_ps(a,0x4e)+_mm512_permute_ps(a,0xb1);
       int m=_mm512_cmp_ps_mask(x,lim,_CMP_GE_OQ)&0x303;
       if(m&3)check(j,11,3);
       if(m&768)check(j+1,11,3);
       W y=a+_mm512_permute_ps(_mm512_shuffle_f32x4(a,a,0x4e),0xb1);
       int h=_mm512_cmp_ps_mask(y,lim,_CMP_GE_OQ)&(T.sign[e.x[0]]>0?0x3f00:0x3f);
       if(h)exception(j,0,h);
    }
    for(int k=1;k<11;k++){
       int d=1<<k;bool pos=T.sign[e.x[k]]>0;
       for(int t=0;t<2048;t+=2*d){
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
