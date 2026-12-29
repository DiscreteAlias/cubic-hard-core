// Directed integer boxes for a list of assignments on the outer shell.
// Each record gives the support mask, query index, and occupied mask including the query.
#define FILL_LINK
#include "../prior/fill.cpp"
using Bin=array<i64,4>;
struct Check{State m;int q;State w;};
int main(int argc,char**argv){
    assert(argc==2);
    t0=now();setup(".");init();
    vector<Check> tests;unordered_map<State,int> slot;
    request(-1,{},0);
    auto add=[&](State y){
        if(!slot.try_emplace(y,int(jobs.size())).second)return;
        Sites11 s{};int n=0;
        for(;y;y&=y-1){int i=countr_zero(y);assert(tax(win[i])==3&&n<11);s[n++]=i;}
        assert(n);submit(s,n);
    };
    State m,w;int q;
    while(cin>>m>>q>>w){
        assert(m<(State(1)<<62)&&popcount(m)==11&&q>=0&&q<62&&!(w&~m)&&(w>>q&1)&&popcount(w)>=2);
        tests.push_back({m,q,w});
        State base=w^(State(1)<<q),free=m^base;
        for(State s=free;;s=(s-1)&free){add(base|s);if(!s)break;}
    }
    assert(cin.eof()&&!tests.empty()&&slot.size()+1==jobs.size());
    cerr<<"tests "<<tests.size()<<" unique "<<slot.size()<<" operations "<<ops<<endl;
    graph();link();plan();
    ifstream params("work/direct.par");assert(params);
    vector<Bin> vals(jobs.size());
    for(auto [k,f]:fields){
        int id;double wt[4],ctrl[2];params>>id;assert(id==k);
        for(auto&v:wt)params>>v;
        for(auto&v:ctrl)params>>v;
        assert(params);
        auto x=halves(f);auto z=join(x.get());x.reset();
        for(int r=0;r<2;r++)assert(abs(ctrl[r]/z[0][r]-1)<0x1p-31);
        for(int j=1;j<int(z.size());j++)for(int r=0;r<2;r++){
            double c=z[j][r];assert(c>0&&isnormal(c));
            for(int h=0;h<4;h++){
                double y=nextafter(c*wt[h],h%2?INFINITY:-INFINITY);
                assert(abs(y)<grid);
                vals[j][h]+=h%2?i64(ceil(y)):i64(floor(y));
            }
        }
        cerr<<"done "<<k<<" time "<<now()-t0<<endl;
    }
    for(size_t j=1;j<vals.size();j++)for(auto a:vals[j])assert(abs(a)<grid);
    ofstream out(argv[1]);assert(out);
    for(auto [m,q,w]:tests){
        out<<m<<" "<<q<<" "<<w;
        for(int b:{0,1}){
            __int128 sums[4]={};
            State use=w^((State(1)-b)<<q);State free=m^use;
            for(State s=free;;s=(s-1)&free){
                auto &v=vals[slot.at(s|use)];
                bool sub=popcount(s)&1;
                for(int h=0;h<4;h++)sums[h]+=sub?-v[h^1]:v[h];
                if(!s)break;
            }
            assert(sums[0]<=sums[1]&&sums[2]<=sums[3]);
            for(auto z:sums){assert(-grid<z&&z<grid);out<<" "<<i64(z);}
        }
        out<<'\n';
    }
    out.close();assert(out);
}

