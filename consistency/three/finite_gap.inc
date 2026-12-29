struct Pair { double l,u; };
using u64=uint64_t; using u128=unsigned __int128;
constexpr int bprec=52;
constexpr u64 scale=1ULL<<bprec;
struct Cert {u64 l,u;};
inline u64 down(u64 x,u64 y) { return (u128(x)*y)>>bprec; }
inline u64 up(u64 x,u64 y) { return (u128(x)*y+(scale-1))>>bprec; }

#include "closures.inc"
void rigorous_test(const vector<Row>& g,const vector<Cert>& c) {
    // All arithmetic in this function is integral. Every factor lies in
    // [0,scale]; even a rounded-up product is <=scale. 105 bits suffice.
    assert(c.size()==g.size());
    for(auto e:c)assert(e.l<=scale&&e.u<=scale);
    assert(c[0].u>c[0].l);

    u64 min_margin=scale;
    #pragma omp parallel for reduction(min:min_margin)
    for(size_t i=0;i<g.size();i++) {
        u64 a=scale-c[i].u,b=scale-c[i].l;
        for(int j:g[i])if(j>=0) {
            assert(size_t(j)<g.size());
            a=down(a,scale-c[j].l);
            b=up(b,scale-c[j].u);
        }
        // a <= S(1-U_i) prod (1-L_j)
        // b >= S(1-L_i) prod (1-U_j)
        assert(a>=c[i].u&&b<=c[i].l);
        min_margin=min({a-c[i].u,c[i].l-b,min_margin});
    }
    cout<<"VERIFIED "<<g.size()<<" rows, minimum integer margin "<<min_margin
        <<", root L="<<c[0].l<<"/"<<scale<<" U="<<c[0].u<<"/"<<scale
        <<" gap="<<(c[0].u-c[0].l)<<"/"<<scale<<"\n";
}
void gap(const vector<Row>& g,double radius) {
    const int n=g.size();
    constexpr double pad=1e-11;
    vector<Pair> z(n,{.2-radius,.2+radius}),tmp(n);
    // Floating-point search only. Keep the opening normalized at the root.
    // Average midpoints with their images; rescale the openings and deduct
    // a small uniform margin so terminal states tolerate integer rounding.
    int it=0;
    for(;it<105;it++) {
        double err=-1;
        #pragma omp parallel for reduction(max:err) schedule(static)
        for(int i=0;i<n;i++) {
            double a=1,b=1;
            for(int j:g[i])if(j>=0) {
                a*=1-z[j].u;
                b*=1-z[j].l;
            }
            a/=1+a; b/=1+b;
            err=max(err,max(a-z[i].l,z[i].u-b));
            tmp[i]={.25*(a+b+z[i].l+z[i].u),.5*(b-a)};
        }
        const double ratio=(radius+pad)/tmp[0].u;
        if(it<6||it%10==0||err<0)
            cerr<<"step "<<it<<" delta "<<setprecision(12)<<err<<" root_mid "<<tmp[0].l
                <<" relative_expansion "<<(1/ratio-1)<<"\n";
        if(err < -5e-14)break;
        #pragma omp parallel for schedule(static)
        for(int i=0;i<n;i++) {
            double center=tmp[i].l,r=ratio*tmp[i].u-pad;
            z[i]={center-r,center+r};
        }
    }
    if(it==105)throw runtime_error("probability check inconclusive");
    vector<Cert> cert(n);
    auto grid=[](double x)->u64 {assert(0<=x&&x<=1);return llround(x*scale);};
    for(int i=0;i<n;i++)cert[i]={grid(z[i].l),grid(z[i].u)};

    rigorous_test(g,cert);cout.flush();
    ends_test.test(g,cert);
}
