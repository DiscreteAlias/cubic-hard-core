// Rows 0..5 then both interior sites, then outer sites 6..8.
#include "lookup.hpp"
struct Plate {
    U m;
    alignas(64) VI x[256];unsigned rank[64];
};
struct Worker:Grid11 {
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
        if(n>=8)for(int t=j;t;t&=t-1)w|=T.bit[e.x[countr_zero(unsigned(t))]];
        if(n>=8)assert(rankSet(w)==index);
        if(n==9)assert(id>=0&&unsigned(id)<fullCount&&w==support[id]);
        auto s=n<8?table[index]:widely(w,n);assert(s.plain);
        p.x[j]=_mm512_load_si512(plain+s.plain-1);
        p.x[j+64]=loadOne(single,s.first);
        unsigned u=s.both;
        assert(bool(u)==bool(s.first&&s.even));
        p.x[j+128]=s.even?_mm512_load_si512(evens+s.even-1):_mm512_setzero_si512();
        p.x[j+192]=loadOne(joint,u);
    }
    void start(U x){
        used=0;base=x;
        memset(sides,0,sizeof sides);memset(pairs,0,sizeof pairs);
        a.m=0;a.rank[0]=0;
        for(int j=0;j<6;j++,x&=x-1){
            int t=e.x[j]=countr_zero(x);
            for(int k=0;k<1<<j;k++)a.rank[k+(1<<j)]=a.rank[k]+binom[h.ord[t]][1+popcount(unsigned(k))];
        }
        e.x[6]=firstID;e.x[7]=otherID;
        for(int j=0;j<64;j++)unpack(a,j,popcount(unsigned(j)),a.rank[j]);
        transfer(a.x);
    }
    template<int K>inline Plate& plate(Plate &p,int t,int id=-1){
        auto *q=K==3?&b:obtain();
        q->m=p.m|T.bit[t];
        unsigned *c=binom[h.ord[t]];
        for(int j=0;j<64;j++){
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
        for(int i=0;i<6;i++)r&=r-1;
        if((m^r)!=base)start(m^r);
        for(int j=8;j<11;j++,r&=r-1){
            int v=e.x[j]=countr_zero(r);
            if(!sides[v])sides[v]=&plate<1>(a,v);
        }
        int p=e.x[8],q=e.x[9],t=e.x[10];
        auto *A=a.x,*B=sides[p]->x,*C=sides[q]->x,*D=two(p,q).x,
             *E=sides[t]->x,*F=two(p,t).x,*G=two(q,t).x,*H=plate<3>(two(p,q),t,k).x;
        for(int j=0;j<256;j++){
            VI h=H[j],g=minusI(G[j],h),f=minusI(F[j],h),u=minusI(minusI(E[j],F[j]),g);
            VI d=minusI(D[j],h),c=minusI(minusI(C[j],D[j]),g),b=minusI(minusI(B[j],D[j]),f);
            VI y=minusI(minusI(minusI(A[j],B[j]),minusI(C[j],D[j])),u);
            v[j]=simple(y);v[j+256]=simple(b);v[j+512]=simple(c);v[j+768]=simple(d);
            v[j+1024]=simple(u);v[j+1280]=simple(f);v[j+1536]=simple(g);v[j+1792]=simple(h);
        }
        z=&o;e.n=-1;e.high=false;e.errors=0;e.best=0;
        scan();
        o.count++;o.ind+=(!(m&ids[3].bad));
        if(e.high||e.errors){
           o.under+=!!(e.errors&1);o.over+=!!(e.errors&2);o.close+=e.high;o.unclear+=!!e.errors;o.fail+=!!(e.errors&4);
           if(e.errors)printf("row %d %llu %d %d %.16g\n",k,(unsigned long long)(m|T.bit[firstID]|T.bit[otherID]),1,e.errors,e.best);
        }
    }
};
#ifndef TESTING
#include "scalar.hpp"
int main(int argc,char**argv){
    assert(argc==2||argc==4);double start=omp_get_wtime();
    int k=atoi(argv[1]);assert(4<=k&&k<=12);
    indexAll(k);
    one::Space full(k,false,true);
    constexpr int end=262144;
    support.reserve(end);
    int lo=argc==4?atoi(argv[2]):0,hi=argc==4?atoi(argv[3]):int(totalCount);
    assert(0<=lo&&lo<hi&&hi<=int(totalCount));
    Trace z;
    bool tested=false;
    unsigned long long num=0,processed=0;U past=0;
    auto run=[&](){
        if(support.empty())return;
        fullCount=support.size();
        if(!tested){
            scalar::verify(k);tested=true;
            if(argc==2||getenv("SAVE_BLOCK")){nearlog=fopen(("proof/near"+to_string(k)+".txt").c_str(),"w");assert(nearlog);}
            collecting=true;
            cerr<<"setup "<<omp_get_wtime()-start<<endl;
        }
        #pragma omp parallel
        {
            auto a=make_unique<Worker>();Trace y;
            #pragma omp for schedule(dynamic,256)
            for(unsigned i=0;i<fullCount;i++)a->run(i,y);
            #pragma omp critical
            z.add(y);
        }
        processed+=fullCount;
        cout<<"progress "<<k<<" "<<lo<<" "<<lo+processed;z.print(cout);
        cerr<<"covered "<<lo+processed<<" seconds "<<omp_get_wtime()-start;z.print(cerr);
        if(nearlog)assert(!fflush(nearlog));
        support.clear();
    };
    full.each(9,[&](int t,U v){
        if(t!=9)return;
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
}
#endif
