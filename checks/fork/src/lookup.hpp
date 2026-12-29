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


struct Index {unsigned idx[8];};
static Index *table;
int typeID,firstID,otherID,thirdID;
const Pair *pairs64[8];
const Mass *terms[8];
const char *bytype[52];
vector<U> support;
unsigned fullCount,totalCount;
static_assert(sizeof(Pair)==64&&sizeof(Mass)==32);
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
        return off[d+1]-off[7]-1-k;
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
        bits.resize((off[9]-off[7]+63)/64);
        offset.resize(bits.size());
        int inv[62];for(int i=0;i<62;i++)inv[T.act[rot][i]]=i;
        for(unsigned r=0;r<3;r++)for(unsigned t=1;t<8192;t++){
            unsigned j=13*r+countr_zero(t);if(j>=38)continue;
            int i=inv[countr_zero(_pdep_u64(U(1)<<j,h.L))];
            for(unsigned g=0;g<n;g++)trans[r][t][g]=trans[r][t&(t-1)][g]|(U(1)<<(61-T.act[z.group[g]][i]));
        }
        unsigned long long distinct=0;
        #pragma omp parallel for schedule(dynamic,512) reduction(+:distinct)
        for(unsigned j=0;j<z.order[7];j++){
            U a=m[j];assert(!(a&~z.L)&&popcount(a)<7);
            for(unsigned i=0;i<n;i++){
                U u=T.image(a,z.group[i]);if(rot)u=T.image(u,rot);
                auto v=rankSet(u);assert(v<off[7]);auto q=&table[v].idx[slot];
                auto old=__atomic_exchange_n(q,j+1,__ATOMIC_RELAXED);
                assert(!old||old==j+1);distinct+=old==0;
            }
        }
        unsigned exp=0;
        for(unsigned d=0;d<7;d++)exp+=binom[popcount(z.L)][d];
        assert(distinct==exp);
        unsigned prev=0;
        for(unsigned d=7;d<=8;d++)for(unsigned j=z.order[d];j<z.order[d+1];j++){
            U b=m[j],rev=0;assert(!(b&~z.L)&&popcount(b)==int(d));
            for(;b;b&=b-1)rev|=U(1)<<(61-countr_zero(b));
            auto r=rankrev(rev,d);assert(j==z.order[7]||prev<r);prev=r;
            bits[r/64]|=U(1)<<(r%64);
        }
        unsigned pos=z.order[7];
        for(unsigned i=0;i<bits.size();i++){offset[i]=pos;pos+=popcount(bits[i]);}
        assert(pos==z.order[9]);
        #pragma omp parallel for schedule(static)
        for(unsigned j=z.order[7];j<pos;j++){
             auto u=m[j];if(rot)u=T.image(u,rot);assert(lookup(u,popcount(u))==j+1);
        }
        cout<<"table "<<z.kind<<" low "<<z.order[7]<<" images "<<distinct<<" checked "<<pos-z.order[7]<<endl;
    }
} ids[8];
inline Index widely(U u,int d){
    Index x{};
    for(int a=0;a<8;a++)if(ids[a].n)x.idx[a]=ids[a].lookup(u,d);
    return x;
}
void indexAll(int kind){
    gates();typeID=kind;
    assert(20<=kind&&kind<=51);
    one::Space full(kind,false);
    firstID=full.other;otherID=full.anchor;thirdID=full.third;
    for(int i=0;i<62;i++)for(int g=0;g<48;g++)assert(h.act[i][g]==T.act[g][i]);
    table=new Index[off[7]]{};
    auto pins=[](int a){
        return (a&1?T.bit[firstID]:0)|(a&2?T.bit[otherID]:0)|(a&4?T.bit[thirdID]:0);
    };
    for(int k=0;k<=kind;k++){
        if(k==2||k==3||k==19||(k>=20&&(k<36||k!=kind)))continue;
        one::Space z(k);
        vector<one::Word> m;
        for(int a=0;a<8;a++){
            int g=0;while(g<48&&T.image(z.inside,g)!=pins(a))g++;
            if(g==48)continue;
            assert(!ids[a].n);
            if(m.empty()){
                m=z.masks();
                char *path=getenv(("TABLE"+to_string(k)).c_str());assert(path);
                int fd=atoi(path);struct stat b{};assert(!fstat(fd,&b));
                assert(size_t(b.st_size)==z.order[9]*(z.anchor<0?64:32));
                auto p=mmap(nullptr,b.st_size,PROT_READ,MAP_SHARED,fd,0);assert(p!=MAP_FAILED);
                bytype[k]=(const char*)p;
            }
            assert((z.anchor<0)==!(a&2));
            if(!(a&2))pairs64[a]=(const Pair*)bytype[k];
            else terms[a]=(const Mass*)bytype[k];
            ids[a].set(z,m.data(),g,a);
        }
    }
    for(int a=0;a<8;a++){
        assert(bool(ids[a].n)==!(a&2 && (T.nbr[otherID]&pins(a))));
        if(ids[a].n)assert(ids[a].bad==((a&4?ids[4].bad:0)|(a&1?ids[1].bad:0)));
    }
    assert((h.L&T.nbr[firstID])==ids[1].bad);
    assert((h.L&T.nbr[thirdID])==ids[4].bad);
    totalCount=full.sizes[8];
    cout<<"full supports "<<totalCount<<" first "<<firstID<<" second "<<otherID<<" third "<<thirdID<<" group "<<full.ng<<endl;
}
