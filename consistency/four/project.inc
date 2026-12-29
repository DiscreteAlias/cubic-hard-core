#include <memory>
#include <atomic>
#include "eval.inc"
#include "price.inc"
#include "site4.inc"
#include "vote.inc"
struct Compact{
    const Table&M;
    vector<unsigned char>last;
    vector<U> chosen;
    vector<Mask> visible;
    vector<Row> graph;
    int count;
    Compact(const Table& m,int c,int d,int g,int o,int rule):M(m){
        Voter v(M,c,d,g,o);
        chosen=v.choices(M,rule);
        last.swap(v.last);
    }
    void reach(int limit){
        int n=M.T.size();
        visible.resize(n,~Mask(0));
        vector<Mask> tmp(n);
        for(int iter=0;iter<limit;iter++){
            Count pop=0;
            #pragma omp parallel for reduction(+:pop)
            for(int i=1;i<n;i++){
                Mask z=0;
                for(int a=0;a<5;a++){
                    int j=M.T[i][a];auto&e=D[last[i]][a];
                    // Preserve an illegal front as a diagnostic if present.
                    z|=e.front;if(j>=0)z|=e.inverse(visible[j])&~e.clear;
                }
                assert(!(z&~visible[i]));
                tmp[i]=z;
                pop+=weight(z&inherited);
            }
            visible.swap(tmp);cout<<"upper mask "<<iter+1<<" inherited "<<pop<<endl;
        }
    }
    static constexpr int MAXN=135000000;
    struct Record{U lo,hi;int u,link;};
    unique_ptr<Record[]> arr;
    atomic<int> used{0};
    vector<int> H;
    static U hash(U x){
        x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);
    }
    int push(int u,Mask bits,bool frozen){
        assert(u>=1);
        Mask z=bits&visible[u];U lo=z,hi=z>>64;
        int& head=H[hash(lo+hi*0x9e3779b97f4a7c15ULL+u*0x123a0f8dd59305efULL)&(H.size()-1)];
        for(;;){
            int h=__atomic_load_n(&head,__ATOMIC_ACQUIRE);
            if(h==-2)continue;
            for(int j=h;j>=0;j=arr[j].link)if(arr[j].u==u&&arr[j].lo==lo&&arr[j].hi==hi)return j;
            assert(!frozen);
            if(!__atomic_compare_exchange_n(&head,&h,-2,false,__ATOMIC_ACQUIRE,__ATOMIC_RELAXED))continue;
            int i=used.fetch_add(1,memory_order_relaxed);
            if(i>=MAXN){__atomic_store_n(&head,h,__ATOMIC_RELEASE);return -1;}
            arr[i]={lo,hi,u,h};
            __atomic_store_n(&head,i,__ATOMIC_RELEASE);
            return i;
        }
    }
    Row step_row(int i,bool frozen){
        Row r={-1,-1,-1,-1,-1};auto [lo,hi,u,link]=arr[i];Mask x=Mask(lo)|(Mask(hi)<<64)|unpack(chosen[u]);
        int p=last[u];
        for(int a=0;a<5;a++){
            auto&e=D[p][a];if(!(x&e.front))continue;
            int v=M.T[u][a];assert(v>0);
            auto y=e.carry(x);
            assert(e.inverse(y)==(x&e.from&~e.clear));
            assert(!(e.inverse(visible[v])&~e.clear&~visible[u]));
            r[a]=push(v,y,frozen);
        }
        return r;
    }
    bool build(){
        arr.reset(new Record[MAXN]);H.assign(1<<26,-1);
        push(1,inherited&~(m4({-1,0,0})|m4({-2,0,0})),false);
        Count edges=0;int depth=0,b=0;
        while(b<used){
            int lim=used;
            #pragma omp parallel for schedule(dynamic,2048) reduction(+:edges)
            for(int i=b;i<lim;i++){
                if(used.load(memory_order_relaxed)>=MAXN)continue;
                auto r=step_row(i,false);
                for(int j:r)edges+=(j>=0);
            }
            if(used>=MAXN){
                cout<<"at least "<<MAXN<<" states by depth "<<depth+1<<endl;
                return false;
            }
            cout<<"levels "<<++depth<<" states "<<used<<" edges "<<edges<<endl;
            b=lim;
        }
        count=used;
        cout<<"completed "<<count<<" edges "<<edges<<endl;
        if(count>91000000)return false;
        graph.resize(count);
        #pragma omp parallel for schedule(static)
        for(int i=0;i<count;i++)graph[i]=step_row(i,true);
        vector<int>().swap(H);arr.reset();vector<Mask>().swap(visible);
        vector<unsigned char>().swap(last);vector<U>().swap(chosen);return true;
    }
    void trial(){
        struct Pair{double R,h;};
        vector<Pair> A(count,{.3,1}),B(count);
        for(int it=0;it<64;it++){
            double mx=0;
            #pragma omp parallel for reduction(max:mx)
            for(int i=0;i<count;i++){
                double f=1,s=0;
                for(int j:graph[i])if(j>=0){f*=1+A[j].R;s+=A[j].h;}
                B[i]={.44*A[i].R+.56/f,s/(1+f)};mx=max(mx,B[i].h);
            }
            #pragma omp parallel for
            for(int i=0;i<count;i++)B[i].h/=mx;
            A.swap(B);
            if(it%4==3)cout<<"iteration "<<it+1<<" diagnostic "<<mx<<" root "<<A[0].R<<" "<<A[0].h<<endl;
        }
    }
};
extern "C" void go(const vector<Row>&tr,const vector<int>&id,const vector<Estimate>&A,double rho,string line){
    setup();init4();Table M{tr,id,A,rho};
    istringstream in(line);int c,d,g,o,r,k;in>>c>>d>>g>>o>>r>>k;
    Compact cp(M,c,d,g,o,r);
    cp.reach(k);if(cp.build())cp.trial();
}
