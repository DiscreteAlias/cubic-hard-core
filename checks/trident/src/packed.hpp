// The second first-shell site occupies bit 6. For each choice of the other ten spins,
// keep root 0,1,free with that site vacant and a single pair for its occupied
// state. In the latter case occupied root is impossible and root 0 equals free.
#pragma once
inline Sm together(VI x,VI y){
   VI f=_mm512_add_epi64(x,_mm512_shuffle_i64x2(x,x,0x4e));
   f=_mm512_shuffle_i64x2(f,y,0x44);
   VI n=_mm512_permutex2var_epi64(x,_mm512_setr_epi64(2,3,6,7,10,11,14,15),f);
   VI z=_mm512_setzero_si512();
   n=_mm512_mask_sub_epi64(n,0x55,z,n);
   VI l=_mm512_permutex2var_epi64(x,_mm512_setr_epi64(0,0,4,4,8,8,12,12),f);
   VI h=_mm512_permutex2var_epi64(x,_mm512_setr_epi64(1,1,5,5,9,9,13,13),f);
   VI b=_mm512_mask_blend_epi64(_mm512_cmpgt_epi64_mask(n,z),h,l);
   auto illegal=_mm512_cmpeq_epi64_mask(h,z),unc=_mm512_cmple_epi64_mask(l,z);
   auto den=_mm512_mask_set1_epi64(b,unc,1);
   Sm d=_mm512_cvtepi64_ps(den);
   Sm v=_mm256_div_ps(_mm512_cvtepi64_ps(n),d);
   v=_mm256_mask_mov_ps(v,unc,_mm256_set1_ps(5.f));
   v=_mm256_max_ps(_mm256_set1_ps(-5.f),_mm256_min_ps(v,_mm256_set1_ps(5.f)));
   return _mm256_mask_mov_ps(v,illegal,_mm256_set1_ps(-1000.f));
}
struct PairedGrid {
 alignas(64) Sm v[1024];
 Event11 e;
 Trace *z;
 static int expand(int j){return (j&63)|((j&~63)*2);}
 static int shrink(int b){return (b&63)|((b>>1)&~63);}
 inline float value(int b,int r,int side)const{
    if(b&64){if(r==1)return -1000.f;r=3;}
    return v[shrink(b)][2*r+side];
 }
 __attribute__((noinline)) void check(int j,int k,int r){
    int occ=k==11?j:j|(1<<k),a=occ,b=k==11?j:j&~(1<<k);
    int u=k==11?1:r,t=k==11?0:r;
    if(k!=11&&T.sign[e.x[k]]<0)swap(a,b);
    double l=-double(value(a,u,0))-value(b,t,1),h=double(value(a,u,1))+value(b,t,0);
    if(l < -100||h < -100)return;
    if(l<=cushion || h>=ceiling10-cushion)
        e.record(*z,occ,k,r,l-cushion,h+cushion);
 }
 __attribute__((noinline)) void exception(int j,int k,unsigned flags){
    unsigned todo=(flags|(flags>>1))&0x5555;
    for(;todo;todo&=todo-1){
        int i=countr_zero(todo)/2, r=i&3, base=expand(j+i/4);
        if(r==3){check(base|64,k,0);check(base|64,k,2);}
        else check(base,k,r);
    }
 }
 void scan(){
    const W lim=_mm512_setr_ps(-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,
                              -4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f);
    // Root: D(root 1)/P(root 1) minus D(root 0)/P(root 0).
    // Packed neighbor: vacancy minus occupation for root 0 and free.
    for(int j=0;j<1024;j+=2){
       W a=_mm512_load_ps(&v[j]);
       W x=_mm512_permute_ps(a,0x4e)+_mm512_permute_ps(a,0xb1);
       int m=_mm512_cmp_ps_mask(x,lim,_CMP_GE_OQ)&0x303;
       if(m&3)check(expand(j),11,3);
       if(m&768)check(expand(j+1),11,3);
       VI idx=_mm512_setr_epi32(7,6,7,6,7,6,7,6,15,14,15,14,15,14,15,14);
       W z=a+_mm512_permutexvar_ps(idx,a);
       int b=_mm512_cmp_ps_mask(z,lim,_CMP_GE_OQ)&0x3333;
       if(__builtin_expect(b!=0,0))exception(j,6,b);
       W y=a+_mm512_permute_ps(_mm512_shuffle_f32x4(a,a,0x4e),0xb1);
       int h=_mm512_cmp_ps_mask(y,lim,_CMP_GE_OQ)&0xff;
       if(__builtin_expect(h!=0,0))exception(j,0,h);
    }
    for(int s=1;s<10;s++){
       int d=1<<s,k=s+(s>=6);bool pos=k==7;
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
