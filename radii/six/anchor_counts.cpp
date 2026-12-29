// Compute the root probability and worst single-deletion costs for a
// fixed set of omissions on S3. Geometry is supplied by anchors.py.
#include "transfer.hpp"
#include "local.hpp"

Site read_site(int radius) {
    Site x;
    for (auto& a:x) { cin>>a; assert(cin && abs(a)<=radius); }
    assert(dist(x)==radius);
    return x;
}
int main() {
    int id,n,m;
    cin>>id>>n>>m;
    assert(cin && n>=1 && n<=38 && m>0 && m<=66);
    set<p> holes;
    for (int i=0;i<n;i++) {
        Site x=read_site(3);
        holes.insert({x[0],x[1],x[2]});
    }
    assert(int(holes.size())==n);
    auto Z=count_is(5,holes);
    holes.insert({0,0,0});
    mpz_class occ=Z-count_is(5,holes);
    cout<<id<<" C "<<occ<<" "<<Z<<'\n';
    for(int i=0;i<m;i++) {
        Site x=read_site(4);
        vector<Site> omit;
        for(int k=0;k<n;k++)omit.push_back(read_site(3));
        vector<Site> local{x};
        if(!tip(x))for(auto y:ball())
            if(dist(y)==4 && dist(x,y)==2)local.push_back(y);
        auto lo=count_table(local,false,omit), hi=count_table(local,true,omit);
        assert(lo.size()==hi.size() && hi.size()==(1u<<local.size()));
        assert(hi[hi.size()-1]+hi[hi.size()-2]==occ);
        mpq_class worst=0;
        for (unsigned j=0;j<lo.size();j+=2) {
            assert(lo[j]>0 && hi[j]>0);
            mpq_class a(lo[j+1],lo[j]), b(hi[j+1],hi[j]);
            a.canonicalize();
            b.canonicalize();
            assert(a<=b);
            mpq_class cost=(b-a)/(1+b);
            if(cost>worst)worst=cost;
        }
        cout<<id<<" L "<<i<<" "<<worst<<'\n';
    }
    cin>>ws;
    assert(cin.eof());
}
