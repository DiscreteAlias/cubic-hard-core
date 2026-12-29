#define MODEL
#ifndef SCREEN
#define SCREEN .96
#endif
#define SUBROUTINE
#include "../../nine/src/ten.cpp"
using Sites11=array<int,11>;
#include "peaks.hpp"
#include "../prior/outer.hpp"
#include <deque>
outer::Canonical h;
unsigned binom[39][12],off[12];
inline unsigned rankSet(U subset) {
    int k=0;unsigned n=0;
    for(;subset;subset&=subset-1)n+=binom[h.ord[countr_zero(subset)]][++k];
    return off[k]+n;
}
#include "space.hpp"
#include <cstring>
void gates(){
   for(int i=0;i<62;i++)if(dist(T.V[i])==3)
    for(auto d:T.V)if(dist(d)==1){
       auto t=T.V[i];for(int k=0;k<3;k++)t[k]+=d[k];
       if(dist(t)!=4)continue;
       U a=0;for(int j=0;j<62;j++)if(dist(T.V[j],t)==1)a|=T.bit[j];
       T.gates[i].push_back(a);
    }

    for(int i=0;i<=38;i++){
        binom[i][0]=1;
        if(i)for(int j=1;j<=11;j++)binom[i][j]=binom[i-1][j-1]+binom[i-1][j];
    }
    for(int k=1;k<=11;k++)off[k]=off[k-1]+binom[38][k-1];
    assert(off[10]==227881004&&off[11]==700614760);
}


struct Index {unsigned plain,first,even,both;};
static Index *table;
int typeID,firstID,otherID;
const Pair *plain,*evens;
const Pair *single,*joint;
vector<U> support;
unsigned fullCount,totalCount;
int shape(int i){auto v=T.V[i];return (*max_element(v.begin(),v.end())==2||*min_element(v.begin(),v.end())==-2)?2:3;}
inline VI loadOne(const Pair *p,unsigned id){
    if(!id)return _mm512_setzero_si512();
    return _mm512_load_si512(p+id-1);
}
template<class P> const P* cache(int k,size_t n,size_t legacy){
    auto file=one::name(k)+".vals";struct stat b{};
    assert(!stat(file.c_str(),&b));
    auto m=static_cast<size_t>(b.st_size)/sizeof(P);
    assert((m==n||m==legacy)&&m*sizeof(P)==size_t(b.st_size));
    return mapping<P>(file,m);
}
struct TopMasks{
    // High-order masks are indexed by their reverse colex rank.
    vector<U> bits;
    vector<unsigned> offset;
    U bad=0;
    unsigned start[10]{},n=0;
    alignas(64) U trans[3][8192][48];
    inline unsigned rankrev(U rev,unsigned d)const{
        unsigned j=0,k=0;
        while(rev){
            unsigned i=countr_zero(rev);rev&=rev-1;
            k+=binom[37-h.ord[61-i]][++j];
        }
        assert(j==d&&k<binom[38][d]);
        return off[d+1]-off[8]-1-k;
    }
    inline U canon(U u)const{
        U v=_pext_u64(u,h.L);
        auto a=trans[0][v&8191],b=trans[1][(v>>13)&8191],c=trans[2][v>>26];
        if(n>8){
           VI best=_mm512_setzero_si512();
           for(unsigned t=0;t<n;t+=8)
              best=_mm512_max_epu64(best,_mm512_ternarylogic_epi64(_mm512_load_si512(a+t),_mm512_load_si512(b+t),_mm512_load_si512(c+t),0xfe));
           return _mm512_reduce_max_epu64(best);
        }
        U z=0;
        for(unsigned i=0;i<n;i++)z=max(z,a[i]|b[i]|c[i]);
        return z;
    }
    inline unsigned lookup(U u,int d)const{
        if(u&bad)return 0;
        unsigned r=rankrev(canon(u),d);U w=bits[r/64],b=U(1)<<(r%64);
        assert(w&b);return offset[r/64]+popcount(w&(b-1))+1;
    }
    void set(const one::Space& z,const U*m,int rot,unsigned slot){
        bad=T.image(z.bad,rot);n=z.ng;
        bits.resize((off[10]-off[8]+63)/64);
        offset.resize(bits.size());
        int inv[62];for(int i=0;i<62;i++)inv[T.act[rot][i]]=i;
        for(unsigned r=0;r<3;r++)for(unsigned t=1;t<8192;t++){
            unsigned j=13*r+countr_zero(t);if(j>=38)continue;
            int i=inv[countr_zero(_pdep_u64(U(1)<<j,h.L))];
            for(unsigned g=0;g<n;g++)trans[r][t][g]=trans[r][t&(t-1)][g]|(U(1)<<(61-T.act[z.group[g]][i]));
        }
        unsigned long long distinct=0;
        #pragma omp parallel for schedule(dynamic,512) reduction(+:distinct)
        for(unsigned j=0;j<z.order[8];j++){
            U a=m[j];assert(!(a&~z.L)&&popcount(a)<8);
            for(unsigned i=0;i<n;i++){
                U u=T.image(a,z.group[i]);if(rot)u=T.image(u,rot);
                auto v=rankSet(u);assert(v<off[8]);auto &val=table[v];auto q=slot==0?&val.plain:slot==1?&val.first:slot==2?&val.even:&val.both;
                auto old=__atomic_exchange_n(q,j+1,__ATOMIC_RELAXED);
                assert(!old||old==j+1);distinct+=old==0;
            }
        }
        unsigned exp=0;
        for(unsigned d=0;d<8;d++)exp+=binom[popcount(z.L)][d];
        assert(distinct==exp);
        unsigned prev=0;
        for(unsigned d=8;d<=9;d++)for(unsigned j=z.order[d];j<z.order[d+1];j++){
            U b=m[j],rev=0;assert(!(b&~z.L)&&popcount(b)==int(d));
            for(;b;b&=b-1)rev|=U(1)<<(61-countr_zero(b));
            auto r=rankrev(rev,d);assert(j==z.order[8]||prev<r);prev=r;
            bits[r/64]|=U(1)<<(r%64);
        }
        unsigned pos=z.order[8];
        for(unsigned i=0;i<bits.size();i++){offset[i]=pos;pos+=popcount(bits[i]);}
        assert(pos==z.order[10]);
        #pragma omp parallel for schedule(static)
        for(unsigned j=z.order[8];j<pos;j++){
             auto u=m[j];if(rot)u=T.image(u,rot);assert(lookup(u,popcount(u))==j+1);
        }
        cout<<"table "<<z.kind<<" low "<<z.order[8]<<" images "<<distinct<<" checked "<<pos-z.order[8]<<endl;
    }
} ids[4];
inline Index widely(U u,int d){
    return {ids[0].lookup(u,d),ids[1].lookup(u,d),ids[2].lookup(u,d),typeID<4?0:ids[3].lookup(u,d)};
}
void indexAll(int kind){
    gates();typeID=kind;
    assert(4<=kind&&kind<=12);
    one::Space base(0),c(kind),full(kind,false,true);
    firstID=full.anchor;otherID=full.other;
    one::Space a(shape(firstID)),b(shape(otherID));
    assert(firstID==a.anchor&&!(T.nbr[firstID]&T.bit[otherID]));
    for(int i=0;i<62;i++)for(int g=0;g<48;g++)assert(h.act[i][g]==T.act[g][i]);
    int rot=0;while(rot<48&&T.act[rot][b.anchor]!=otherID)++rot;assert(rot<48);
    plain=cache<Pair>(0,base.order[10],14644335);
#ifdef LOWDISK
    // In the last domain, optionally read the verified, compressed single diagonal table.
    if(kind==12 && !filesystem::exists("work/domain3.vals")){
       assert(a.kind==3&&b.kind==3&&a.order[10]==19445226&&sizeof(Pair)==64);
       size_t bytes=a.order[10]*sizeof(Pair);
       void *p=aligned_alloc(64,bytes);assert(p);
       FILE *in=popen("zstd -q -d -c work/shared3.zst","r");assert(in);
       assert(fread(p,1,bytes,in)==bytes && getc(in)==EOF && feof(in));
       assert(pclose(in)==0);
       single=static_cast<Pair*>(p);
    }else
#endif
    single=mapping<Pair>(one::name(a.kind)+".vals",a.order[10]);
    evens=b.kind==a.kind?single:mapping<Pair>(one::name(b.kind)+".vals",b.order[10]);
    joint=mapping<Pair>(one::name(kind)+".vals",c.order[10]);
    table=new Index[off[8]]{};
    unsigned i=0;
    for(auto p:{&base,&a,&b,&c}){
       auto& z=*p;
       auto masks=mapping<U>(one::name(z.kind)+".masks",z.order[10]);
       ids[i].set(z,masks,p==&b?rot:0,i);i++;
       assert(!munmap(const_cast<U*>(masks),8*z.order[10]));
    }
    assert((ids[1].bad|ids[2].bad)==ids[3].bad);
    totalCount=full.sizes[9];
    cout<<"full supports "<<totalCount<<" first "<<firstID<<" second "<<otherID<<" group "<<full.ng<<endl;
}
