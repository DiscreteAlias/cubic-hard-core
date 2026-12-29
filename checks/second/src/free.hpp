// Keep the legal outer cube for each of the four assignments of the even sites.
// A direction blocked by an occupied even site has only its vacant state.
#pragma once
struct OuterGrid {
    alignas(64) Sm v[4][512];
    Event11 e;
    Trace *z;
    unsigned open[4];
    static int compress(int i){return (i&63)|((i>>2)&448);}
    static int expand(int w){return (w&63)|((w&448)<<2);}
    inline Sm entry(int i) const{
        int h=(i>>6)&3,t=compress(i);
        if(t&~open[h])return _mm256_set1_ps(-1000.f);
        return v[h][_pext_u32(t,open[h])];
    }
    __attribute__((noinline)) void check(int j,int k,int r){
        int occ=k==11?j:j|(1<<k),a=occ,b=k==11?j:j&~(1<<k);
        int u=k==11?1:r,t=k==11?0:r;
        if(k!=11&&T.sign[e.x[k]]<0)swap(a,b);
        auto x=entry(a),y=entry(b);
        double l=-double(x[2*u])-y[2*t+1],h=double(x[2*u+1])+y[2*t];
        if(l < -100||h < -100)return;
        if(l<=cushion || h>=ceiling10-cushion)
            e.record(*z,occ,k,r,l-cushion,h+cushion);
    }
    __attribute__((noinline)) void exception(int c,int j,int k,int mask){
        for(int i=0;i<2;i++){
            int flags=(mask>>(i*8))&63;if(!flags)continue;
            int word=expand(_pdep_u32(j+i,open[c]))|(c<<6);
            int pos=countr_zero(unsigned(expand(_pdep_u32(1u<<k,open[c]))));
            for(int r=0;r<3;r++)if(flags&(3<<(2*r)))check(word,pos,r);
        }
    }
    inline void scanCube(unsigned c){
        const W lim=_mm512_setr_ps(-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,1e25f,1e25f,
                                -4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,-4e-6f,ceiling10-4e-6f,1e25f,1e25f);
        int n=1<<popcount(open[c]);Sm *u=v[c];
        if(n==1)check(c<<6,11,3);
        else for(int j=0;j<n;j+=2){
            W a=_mm512_load_ps(u+j);
            W x=_mm512_permute_ps(a,0x4e)+_mm512_permute_ps(a,0xb1);
            int m=_mm512_cmp_ps_mask(x,lim,_CMP_GE_OQ)&0x303;
            if(__builtin_expect(m!=0,0)){
                if(m&3)check((c<<6)|expand(_pdep_u32(j,open[c])),11,3);
                if(m&768)check((c<<6)|expand(_pdep_u32(j+1,open[c])),11,3);
            }
            W y=a+_mm512_permute_ps(_mm512_shuffle_f32x4(a,a,0x4e),0xb1);
            int h=_mm512_cmp_ps_mask(y,lim,_CMP_GE_OQ)&0x3f;
            if(__builtin_expect(h!=0,0))exception(c,j,0,h);
        }
        for(int k=1,d=2;d<n;k++,d*=2){
            for(int t=0;t<n;t+=2*d){
                for(int j=t;j<t+d;j+=2){
                    W y=_mm512_load_ps(u+j)+_mm512_permute_ps(_mm512_load_ps(u+j+d),0xb1);
                    int mask=_mm512_cmp_ps_mask(y,lim,_CMP_GE_OQ);
                    if(__builtin_expect(mask!=0,0))exception(c,j,k,mask);
                }
            }
        }
        for(unsigned bit=c;bit;bit&=bit-1){
            int k=countr_zero(bit);
            int next=c^(1<<k);
            unsigned compat=_pext_u32(open[c],open[next]);
            assert(popcount(compat)==popcount(open[c]));
            auto *a=v[next];
            Sm threshold=_mm512_castps512_ps256(lim);
            for(int j=0;j<n;j++){
                Sm y=u[j]+_mm256_permute_ps(a[_pdep_u32(j,compat)],0xb1);
                int mask=_mm256_cmp_ps_mask(y,threshold,_CMP_GE_OQ);
                if(__builtin_expect(mask!=0,0)){
                    int word=(c<<6)|expand(_pdep_u32(j,open[c]));
                    for(int r=0;r<3;r++)if(mask&(3<<(2*r)))check(word,k+6,r);
                }
            }
        }
    }
    template<int tail> __attribute__((noinline)) void fillcube(int c,VI **p){
        int count=1<<popcount(open[c]&63);
        auto *u=v[c];
        for(int i=0;i<count;i++){
            int j=64*c+_pdep_u32(i,open[c]&63);
            VI w[8];
            for(int t=0;t<8;t++)if(!(t&~tail))w[t]=p[t][j];
            for(int d=1;d<=4;d*=2)if(tail&d)
                for(int t=0;t<8;t++)if(!(t&(~tail|d)))w[t]=minusI(w[t],w[t+d]);
            int r=0;
            for(int t=0;t<8;t++)if(!(t&~tail))u[i+(r++)*count]=simple(w[t]);
        }
    }
    void scan(U m,VI **p){
        open[0]=511;open[1]=(~_pext_u64(ids[1].bad,m))&511;
        open[2]=(~_pext_u64(ids[2].bad,m))&511;open[3]=open[1]&open[2];
        for(int c=0;c<4;c++){
            switch(open[c]>>6){
#define CASE(i) case i: fillcube<i>(c,p);break
               CASE(0); CASE(1); CASE(2); CASE(3); CASE(4); CASE(5); CASE(6); CASE(7);
#undef CASE
            }
            scanCube(c);
        }
    }
};
