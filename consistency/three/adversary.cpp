#include "eval.inc"
#include "group.inc"
#include "shrink.inc"
#include "price.inc"
struct State{U bits;int u,link;};
struct Data {
    const Row *tr;
    int n;int mode;
    vector<int> first;
    vector<unsigned char> last;
    vector<State> states;
    vector<Row> G;
    vector<U> enter;
    Data(const Table&M,Price&pr):tr(M.T.data()),n(M.T.size()),mode(pr.center),first(M.T.size()>2000000?1<<26:M.T.size()>150000?1<<22:1<<19,-1),last(n,255),enter(n){
        for(int u=0;u<n;u++)for(int a=0;a<5;a++)if(tr[u][a]>=0){
            auto& c=last[tr[u][a]];
            assert(c==255||c==a);
            c=a;
        }
        int reserve=min(cap,n*6);states.reserve(reserve);G.reserve(reserve);

        long long count=0,num=0;
        #pragma omp parallel for reduction(+:count,num) schedule(static)
        for(int i=1;i<n;i++){
            assert(last[i]<5);
            Gain g[63]{};
            auto legal=M.assess(i,last[i],disk,g);U cut=0;
            for(U z=legal;z;z&=z-1){
                auto& x=g[__builtin_ctzll(z)];
                if(x.dh>pr.value[i]*x.dt)cut|=z&-z;
            }
            count+=__builtin_popcountll(cut);num+=__builtin_popcountll(legal);
            enter[i]=legal&~cut;
        }
        cout<<"slope "<<pr.center<<" "<<pr.decay<<" "<<pr.gain<<" "<<pr.offset<<" "<<pr.sub<<" selections "<<count<<" / "<<num<<endl;
    }
    int add(int u,int p,U known){
        if(u<0)throw runtime_error("forced edge was forbidden");
        assert(!(known&~nextknown) && (known&1));
        if(last[u]==255)last[u]=p;
        assert(last[u]==p);
        int bucket=hash_row(known+uint64_t(u)*0xc2b2ae3d27d4eb4fULL)&(first.size()-1);
        for(int k=first[bucket];k!=-1;k=states[k].link)if(states[k].u==u && (states[k].bits&nextknown)==known)return k;
        if(states.size()>=cap)throw runtime_error("state cap");
        int j=states.size();states.push_back({known,u,first[bucket]});first[bucket]=j;
        return j;
    }
    void late();
    void build(){
        add(1,0,nextknown&~(site({-1,0,0})|site({-2,0,0})));
        for(int k=0;k<int(states.size());k++){
            int u=states[k].u,p=last[u];
            U x=states[k].bits|=enter[u];
            Row row={-1,-1,-1,-1,-1};
            for(int a=0;a<5;a++){
                auto &e=E[p][a];
                if(x&e.start)row[a]=add(tr[u][a],a,e.carry(x));
            }
            G.push_back(row);
            if(k%3000000==0)cerr<<"built "<<k<<" / "<<states.size()<<endl;
        }
        cout<<"mode "<<mode<<" reachable "<<G.size()<<endl;
        vector<int>().swap(first);vector<U>().swap(enter);
    }
    void check();
    void solve();
};
#include "verify3.inc"
#include "late.inc"
#include "gap.inc"
#include "both.inc"
extern "C" void go(const vector<Row>&tr,const vector<int>&id,const vector<Estimate>&A,double rho,string line){
    setup();Table M{tr,id,A,rho};
    istringstream in(line);
    int lo,dec,ga,os,su;
    while(in>>lo>>dec>>ga>>os>>su){
        Price pr(M,lo,dec,ga,os,su);
        Data x(M,pr);
        x.late();x.build();x.check();shrink_graph(x.G);x.solve();
    }
}
