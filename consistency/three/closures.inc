// Finite continuations with no pins. At a stop, discard all entering sites forever.
struct Stop {
    struct Cell{U x; int p; Cert v;};
    vector<Cell>cache;
    unsigned long long misses=0;
    Stop():cache(1<<22){}
    static Cert convert(u64 a,u64 b){
        assert(a<=b && b<=scale);
        return {u64(u128(scale)*a/(scale+a)),u64((u128(scale)*b+scale+b-1)/(scale+b))};
    }
    Cert get(int p,U x){
        assert((x&1) && (x&~nextknown)==0);
        auto& c=cache[hash_row(x+U(p)*0x9e3779b97f4a7c15ULL)&(cache.size()-1)];
        if(c.x==x&&c.p==p)return c.v;
        ++misses;
        u64 a=scale,b=scale;
        for(int i=0;i<5;i++){
            auto&e=E[p][i];
            if(!(e.start&x))continue;
            U child=e.carry(x);
            assert(__builtin_popcountll(child)<__builtin_popcountll(x));
            Cert r=get(i,child);
            a=down(a,scale-r.u);b=up(b,scale-r.l);
        }
        Cert z=convert(a,b);c={x,p,z};return z;
    }
};
struct Finite{
    vector<u64> high,low;
    void compress(Data& x) {
        auto& g=x.G;
        auto id=project(g);
        assert(id[0]==0);
        int m=1+*max_element(id.begin(),id.end());
        high.assign(m,scale);low.assign(m,0);
        int next=0;
        Stop st;
        for(int i=0;i<(int)g.size();i++){
            int j=id[i];auto& node=x.states[i];
            Cert b=st.get(x.last[node.u],node.bits&nextknown);
            high[j]=min(high[j],b.l);low[j]=max(low[j],b.u);
            if(j==next){
                Row row=g[i];for(int& k:row)if(k>=0)k=id[k];
                g[next++]=row;
            }
        }
        assert(next==m);
        vector<State>().swap(x.states);vector<unsigned char>().swap(x.last);
        g.resize(m);g.shrink_to_fit();
        cout<<"projected "<<m<<" stop cache misses "<<st.misses<<endl;
    }
    void test(const vector<Row>&g,const vector<Cert>&c) {
        const int n=g.size();
        // high is a lower bound on an attainable high. low is an upper bound on an attainable low.
        for(int round=0;round<=45;round++){
            I misses=0;I minSlack=scale;
            #pragma omp parallel for reduction(+:misses) reduction(min:minSlack)
            for(int i=0;i<n;i++){
                I v=min(I(high[i])-I(c[i].u),I(c[i].l)-I(low[i]));
                misses+=v<0;minSlack=min(v,minSlack);
            }
            cout<<"finite round "<<round<<" misses "<<misses<<" minSlack "<<minSlack<<endl;
            if(!misses){
                cout<<"UNPINNED FINITE COMPLETIONS VERIFIED, extra height at most "<<(37+2*round)<<endl;return;
            }
            for(int side=0;side<2;side++){
                auto& dst=side?low:high;
                auto& src=side?high:low;
                #pragma omp parallel for schedule(static)
                for(int i=0;i<n;i++){
                    u64 prod=scale;
                    for(int j:g[i])if(j>=0){
                        prod=side?up(prod,scale-src[j]):down(prod,scale-src[j]);
                    }
                    if(side)dst[i]=min(dst[i],u64((u128(prod)*scale+scale+prod-1)/(scale+prod)));
                    else dst[i]=max(dst[i],u64(u128(prod)*scale/(scale+prod)));
                }
            }
        }
        throw runtime_error("finite continuations inconclusive");
    }
} ends_test;
