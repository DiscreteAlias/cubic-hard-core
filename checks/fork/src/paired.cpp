// Five outer sites, three inner sites, and three more outer sites.
#include "lookup.hpp"
#include "packed.hpp"
struct Plate {
    U m;
    alignas(64) VI x[256];unsigned rank[32];
};
struct Worker:PairedGrid {
    U base=0;
    Plate a,b;deque<Plate> group;
    Plate *sides[62],*pairs[62][62];
    unsigned used=0;
    Plate* obtain(){
        if(used==group.size())group.emplace_back();
        return &group[used++];
    }
    inline void unpack(Plate &p,int j,int n,unsigned ix,int id=-1){
        unsigned index=off[n]+ix;assert(index<off[n+1]);
        U w=p.m;
        if(n>=7)for(int t=j;t;t&=t-1)w|=T.bit[e.x[countr_zero(unsigned(t))]];
        if(n>=7)assert(rankSet(w)==index);
        if(n==8)assert(id>=0&&unsigned(id)<fullCount&&w==support[id]);
        Index row=n>=7?widely(w,n):table[index];
        auto &ixs=row.idx;assert(ixs[0]&&ixs[2]);
        for(int a:{0,1,4,5})p.x[j+32*a]=ixs[a]?_mm512_load_si512(pairs64[a]+ixs[a]-1):_mm512_setzero_si512();
        for(int a:{2,3,6,7})p.x[j+32*a]=ixs[a]?_mm512_maskz_loadu_epi64(15,terms[a]+ixs[a]-1):_mm512_setzero_si512();
    }
    void start(U x){
        used=0;base=x;
        memset(sides,0,sizeof sides);memset(pairs,0,sizeof pairs);
        a.m=0;a.rank[0]=0;
        for(int j=0;j<5;j++,x&=x-1){
            int t=e.x[j]=countr_zero(x);
            for(int k=0;k<1<<j;k++)a.rank[k+(1<<j)]=a.rank[k]+binom[h.ord[t]][1+popcount(unsigned(k))];
        }
        e.x[5]=firstID;e.x[6]=otherID;e.x[7]=thirdID;
        for(int j=0;j<32;j++)unpack(a,j,popcount(unsigned(j)),a.rank[j]);
        transfer(a.x);
    }
    template<int K>inline Plate& plate(Plate &p,int t,int id=-1){
        auto *q=K==3?&b:obtain();
        q->m=p.m|T.bit[t];
        unsigned *c=binom[h.ord[t]];
        for(int j=0;j<32;j++){
            int n=K+popcount(unsigned(j));
            unsigned ix=p.rank[j]+c[n];
            if constexpr(K<3)q->rank[j]=ix;
            unpack(*q,j,n,ix,id);
        }
        transfer(q->x);
        return *q;
    }
    inline Plate& two(int x,int y){
        if(!pairs[x][y])pairs[x][y]=&plate<2>(*sides[x],y);
        return *pairs[x][y];
    }
    void run(int k,Trace&o){
        U m=support[k],r=m;
        for(int i=0;i<5;i++)r&=r-1;
        if((m^r)!=base)start(m^r);
        for(int j=8;j<11;j++,r&=r-1){
            int v=e.x[j]=countr_zero(r);
            if(!sides[v])sides[v]=&plate<1>(a,v);
        }
        int p=e.x[8],q=e.x[9],t=e.x[10];
        auto *A=a.x,*B=sides[p]->x,*C=sides[q]->x,*D=two(p,q).x,
             *E=sides[t]->x,*F=two(p,t).x,*G=two(q,t).x,*H=plate<3>(two(p,q),t,k).x;
        unsigned mask=0,m1=0;for(int i=0;i<11;i++){
           if(T.nbr[thirdID]&T.bit[e.x[i]])mask|=1<<i;
           if(T.nbr[firstID]&T.bit[e.x[i]])m1|=1<<i;
        }
        for(int low:{0,128}){
          for(int j=low;j<low+64;j++){
            int base=shrink(j);
            if((low&&(j&mask))||((j&32)&&(j&m1))){
                auto bad=_mm256_set1_ps(-1000.f);
                for(int h=0;h<1024;h+=128)v[base+h]=bad;
                continue;
            }
            VI x[8],y[8];
            auto finish=[&](VI *dst,int k){
                VI h=H[k],g=minusI(G[k],h),f=minusI(F[k],h),u=minusI(minusI(E[k],F[k]),g);
                VI d=minusI(D[k],h),c=minusI(minusI(C[k],D[k]),g),b=minusI(minusI(B[k],D[k]),f);
                VI w=minusI(minusI(minusI(A[k],B[k]),minusI(C[k],D[k])),u);
                dst[0]=w;dst[1]=b;dst[2]=c;dst[3]=d;dst[4]=u;dst[5]=f;dst[6]=g;dst[7]=h;
            };
            finish(x,j);finish(y,j+64);
            for(int l=0;l<8;l++)v[base+(l<<7)]=together(x[l],y[l]);
          }
        }
        z=&o;e.n=-1;e.high=false;e.errors=0;e.best=0;
        scan();
        o.count++;o.ind+=(typeID>=36&&!(m&(ids[4].bad|ids[1].bad)));
        if(e.high||e.errors){
           o.under+=!!(e.errors&1);o.over+=!!(e.errors&2);o.close+=e.high;o.unclear+=!!e.errors;o.fail+=!!(e.errors&4);
           if(e.errors)printf("row %d %llu %d %d %.16g\n",k,(unsigned long long)(m|T.bit[firstID]|T.bit[otherID]|T.bit[thirdID]),1,e.errors,e.best);
        }
    }
};
#ifndef TESTING
#include "pairedscalar.hpp"
#ifdef RECOVER
#include "resume.hpp"
#endif
int main(int argc,char**argv){
    assert(argc==2||argc==4);double start=omp_get_wtime();
    int k=atoi(argv[1]);assert(20<=k&&k<=51);
    indexAll(k);
    one::Space full(k,false);
    constexpr int end=262144;
    support.reserve(end);
    int lo=argc==4?atoi(argv[2]):0,hi=argc==4?atoi(argv[3]):int(totalCount);
    assert(0<=lo&&lo<hi&&hi<=int(totalCount));
    Trace z;
#ifdef RECOVER
    Journal trial(k,lo,hi);
    unsigned block=0;
#endif
    bool tested=false;
    unsigned long long num=0,processed=0;U past=0;
    auto run=[&](){
        if(support.empty())return;
        fullCount=support.size();
        if(!tested){
            scalar::verify(k);tested=true;
#ifdef RECOVER
            if(argc==2)trial.start("proof/near"+to_string(k)+".txt");
            else
#endif
            if(argc==2||getenv("SAVE_BLOCK")){nearlog=fopen(("proof/near"+to_string(k)+".txt").c_str(),"w");assert(nearlog);}
            collecting=true;
            cerr<<"setup "<<omp_get_wtime()-start<<endl;
        }
#ifdef RECOVER
        if(!trial.read(block++,processed+fullCount,z)){
#endif
        #pragma omp parallel
        {
            auto a=make_unique<Worker>();Trace y;
            #pragma omp for schedule(dynamic,256)
            for(unsigned i=0;i<fullCount;i++)a->run(i,y);
            #pragma omp critical
            z.add(y);
        }
#ifdef RECOVER
            trial.add(processed+fullCount,z);
        }
#endif
        processed+=fullCount;
        cout<<"progress "<<k<<" "<<lo<<" "<<lo+processed;z.print(cout);
        cerr<<"covered "<<lo+processed<<" seconds "<<omp_get_wtime()-start;z.print(cerr);
        if(nearlog)assert(!fflush(nearlog));
        support.clear();
    };
    full.each(8,[&](int t,U v){
        if(t!=8)return;
        assert(!past||earlier(past,v));past=v;
        if(num>=lo&&num<hi)support.push_back(v);
        num++;
        if(support.size()==end)run();
    });
    run();assert(num==totalCount&&processed==hi-lo);
    if(nearlog)assert(!fclose(nearlog));
    cout<<"best_lower "<<hexfloat<<incumbent.load()<<defaultfloat<<endl;
    assert(z.count==hi-lo);
    cout<<"completed "<<k<<" "<<lo<<" "<<hi;z.print(cout);
    assert(z.unclear==0&&z.fail==0);
#ifdef RECOVER
    trial.close();
#endif
}
#endif
