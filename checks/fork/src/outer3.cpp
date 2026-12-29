// All simultaneous replacements at one fixed source. The grid is scaled by 10^16.
#define FILL_LINK
#include "../prior/fill.cpp"
using Bin=array<i64,4>;
int main(){
    t0=now();setup(".");init();
    State on,off;int query,n;
    cin>>on>>off>>query>>n;assert(cin&&n==4526&&popcount(on)==2&&popcount(off)==5&&query<62);
    State probe=State(1)<<query;assert(!(on&off)&&!((on|off)&probe));
    auto add=[](State z){
        Sites11 s{};int j=0;
        for(;z;z&=z-1){int i=countr_zero(z);assert(tax(win[i])==3&&j<11);s[j++]=i;}
        submit(s,j);
    };
    request(-1,{},0);
    vector<State> extra(n);
    for(State &m:extra){
        cin>>m;assert(cin&&m<(State(1)<<62)&&popcount(m)<=3&&!(m&(on|off|probe)));
        for(int b:{0,1})for(int v=0;v<32;v++)add(on|m|_pdep_u64(v,off)|(b?probe:0));
    }
    assert(jobs.size()==1+n*64);
    graph();link();plan();
    ifstream params("work/direct.par");assert(params);
    vector<Bin> vals(jobs.size());
    for(auto [k,f]:fields){
        int id;double wt[4],ctrl[2];params>>id;assert(id==k);
        for(auto &v:wt)params>>v;
        for(auto &v:ctrl)params>>v;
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
    ofstream o("work/outer3.txt");assert(o);
    for(int i=0;i<n;i++){
        o<<extra[i];
        for(int b:{0,1}){
            Bin w{};
            for(int t=b;t<2;t++)for(int v=0;v<32;v++){
                auto& x=vals[1+64*i+32*t+v];
                bool sub=(popcount(unsigned(v))+t-b)%2;
                for(int h=0;h<4;h++)w[h]+=sub?-x[h^1]:x[h];
            }
            assert(w[0]>0&&w[0]<=w[1]&&w[2]<=w[3]);
            for(auto z:w)o<<" "<<z;
        }
        o<<'\n';
    }
    o.close();assert(o);
}
