// Omit rows implied verbatim by the already checked preceding layer.
// W has the endpoints of all edges in this support. No occupied vertex
// of W may be a fixed pin in an irreducible row.
struct Compact:Grid {
 struct Pattern{
    int h,n,pos[10],which[10],where[11];
    unsigned short from[1024];
    void init(unsigned w){
       unsigned z=1023^w;
       h=popcount(z);n=1<<h;
       int f=0;
       for(int i=0;i<10;i++)if(z>>i&1)pos[f++]=i;
       for(int i=0;i<10;i++)if(w>>i&1)pos[f++]=i;
       where[10]=0;
       for(int i=0;i<10;i++){
          where[i]=i<h?1<<i:(i-h+1)*n;
          which[i]=1<<pos[i];
       }
       for(int i=0;i<n;i++)from[i]=_pdep_u32(i,z);
       for(int i=h;i<10;i++)for(int j=0;j<n;j++)
          from[j+where[i]]=from[j]+which[i];
    }
 };
 struct Patterns{
    Pattern p[1024];
    Patterns(){for(int i=0;i<1024;i++)p[i].init(i);}
 };
 inline static const Patterns tables{};
 const Pattern *c;
 // j is the location with query spin zero, except for the first compressed bit.
 __attribute__((noinline)) void test(int j,int k,int r){
    int d=c->where[k],a=j|d,b=j&~d;
    int occ=c->from[a],real=k==10?10:c->pos[k];
    int u=k==10?1:r,t=k==10?0:r;
    if(k!=10&&T.sign[e.x[real]]<0)swap(a,b);
    double l=-double(v[a][2*u])-v[b][2*t+1],h=double(v[a][2*u+1])+v[b][2*t];
    if(l < -100||h < -100)return;
    if(l<=cushion || h>=ceiling10-cushion)
        e.record(*z,occ,real,r,l-cushion,h+cushion);
 }
 __attribute__((noinline)) void ex(int j,int k,int mask){
   for(int i=0;i<2;i++)for(int r=0;r<3;r++)
      if(mask&(3<<(8*i+2*r)))test(j+i,k,r);
 }
 inline void packed(VI*A,VI*B,VI*C,VI*D,int w){
   assert(w>=1 && w<=1023);
   if(w==1023){scores(A,B,C,D);scan();return;}
   c=tables.p+w;
   int count=c->n,freebits=c->h;
   int length=(11-freebits)*count;
   const int nl=1<<popcount(unsigned(255&~w));
   for(int i=0;i<length;i+=nl){
      int b=c->from[i]>>8;
      const auto*o=c->from+i;Sm*p=v+i;
      switch(b){
       case 0:
       for(int k=0;k<nl;k++){
          int j=o[k]&255;
          p[k]=simple(minusI(minusI(A[j],B[j]),minusI(C[j],D[j])));
       }
       break;
       case 1:for(int k=0;k<nl;k++){int j=o[k]&255;p[k]=simple(minusI(B[j],D[j]));}break;
       case 2:for(int k=0;k<nl;k++){int j=o[k]&255;p[k]=simple(minusI(C[j],D[j]));}break;
       default:for(int k=0;k<nl;k++)p[k]=simple(D[o[k]&255]);break;
      }
   }
   W lim=_mm512_setr_ps(-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,1e25f,1e25f,
                        -4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,1e25f,1e25f);
   for(int j=0;j<count;j+=2){
      W a=_mm512_load_ps(&v[j]);
      W x=_mm512_permute_ps(a,0x4e)+_mm512_permute_ps(a,0xb1);
      int m=_mm512_cmp_ps_mask(x,lim,_CMP_GE_OQ)&0x303;
      if(m&3)test(j,10,3);
      if(m&768)test(j+1,10,3);
      W y=a+_mm512_permute_ps(_mm512_shuffle_f32x4(a,a,0x4e),0xb1);
      int h=_mm512_cmp_ps_mask(y,lim,_CMP_GE_OQ)&(T.sign[e.x[c->pos[0]]]>0?0x3f00:0x3f);
      if(h)ex(j,0,h);
   }
   for(int k=1;k<10;k++){
      int d=c->where[k],n=min(count,d);
      bool pos=T.sign[e.x[c->pos[k]]]>0;
      for(int t=0;t<count;t+=2*n){
         auto *a=v+t+(pos?d:0),*b=v+t+(pos?0:d);
         for(int j=0;j<n;j+=2){
            W y=_mm512_load_ps(a+j)+_mm512_permute_ps(_mm512_load_ps(b+j),0xb1);
            int mask=_mm512_cmp_ps_mask(y,lim,_CMP_GE_OQ);
            if(__builtin_expect(mask!=0,0))ex(t+j,k,mask);
         }
      }
   }
 }
};

